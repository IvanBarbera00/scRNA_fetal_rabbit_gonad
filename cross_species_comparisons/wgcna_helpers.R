##Helper functions for WGCNA analysis done by Rafael D. Acemel. The last ones were modified or created by Iván Barberá Aura

require(Seurat)
require(SeuratDisk)
require(ggplot2)
require(hdWGCNA)
require(data.table)
require(tibble)
require(tidyverse)
require(purrr)

LoadFromAnndata <- function(
  prefix,
  metadata.suffix = "-metadata.tsv",
  h5ad.suffix = "_toSeurat.h5ad"
) {
  # Guess filenames
  metadata.file <- paste0(prefix, metadata.suffix)
  h5ad.file <- paste0(prefix, h5ad.suffix)
  h5seurat.file <- sub("\\.h5ad$", ".h5seurat", h5ad.file)
  # Convert to h5seurat
  SeuratDisk::Convert(
    source = h5ad.file,
    dest = "h5seurat",
    overwrite = TRUE
  )
  # Load metadata
  metadata <- data.table::fread(file = metadata.file) %>%
    tibble::column_to_rownames("V1")
  # Load seurat
  seurat.object <- SeuratDisk::LoadH5Seurat(
    file = h5seurat.file,
    meta.data = FALSE,
    misc = FALSE
  ) %>%
    Seurat::AddMetaData(metadata) %>%
    Seurat::NormalizeData() %>%
    Seurat::ScaleData()
  return(seurat.object)
}

RunWGCNA <- function(
  seurat.object,
  wgcna.name,
  tom.name,
  reduction = "scVI",
  metacells.groups = "leiden",
  harmony.groups = "sample"
) {
  # Setup and metacells
  Seurat::VariableFeatures(seurat.object) <- rownames(seurat.object)
  seurat.wgcna <- hdWGCNA::SetupForWGCNA(
    seurat.object,
    wgcna_name = wgcna.name,
    features = rownames(seurat.object)
  ) %>%
    hdWGCNA::MetacellsByGroups(
      group.by = metacells.groups,
      reduction = reduction,
      k = 25,
      max_shared = 10,
      ident.group = metacells.groups
    ) %>%
    hdWGCNA::NormalizeMetacells()
  # Get valid clusters (passing min of cells)
  mcells <- hdWGCNA::GetMetacellObject(seurat.wgcna)
  valid.clusters <- unique(mcells[[]][[metacells.groups]])
  # Run WGCNA
  seurat.wgcna <- hdWGCNA::SetDatExpr(
    seurat.wgcna,
    group_name = valid.clusters,
    group.by = metacells.groups,
    assay = "RNA",
    slot = "data"
  ) %>%
    hdWGCNA::TestSoftPowers(networkType = "signed") %>%
    hdWGCNA::ConstructNetwork(
      tom_name = tom.name,
      overwrite_tom = TRUE
    ) %>%
    hdWGCNA::ModuleEigengenes(group.by.vars = harmony.groups) %>%
    hdWGCNA::ModuleConnectivity(group.by = metacells.groups, group_name = valid.clusters)
  # Create assay with MEs
  seurat.wgcna[["WGCNA"]] <- Seurat::CreateAssayObject(
   data = t(hdWGCNA::GetMEs(seurat.wgcna))
  )
  return(seurat.wgcna)
}

PrepareForWGCNA <- function(
  seurat.object,
  wgcna.name,
  reduction = "scVI",
  metacells.groups = "leiden"
) {
  # Setup and metacells
  Seurat::VariableFeatures(seurat.object) <- rownames(seurat.object)
  seurat.wgcna <- hdWGCNA::SetupForWGCNA(
    seurat.object,
    wgcna_name = wgcna.name,
    features = rownames(seurat.object)
  ) %>%
    hdWGCNA::MetacellsByGroups(
      group.by = metacells.groups,
      reduction = reduction,
      k = 25,
      max_shared = 10,
      ident.group = metacells.groups
    ) %>%
    hdWGCNA::NormalizeMetacells()
  # Get valid clusters (passing min of cells)
  mcells <- hdWGCNA::GetMetacellObject(seurat.wgcna)
  valid.clusters <- unique(mcells[[]][[metacells.groups]])
  # Run WGCNA
  seurat.wgcna <- hdWGCNA::SetDatExpr(
    seurat.wgcna,
    group_name = valid.clusters,
    group.by = metacells.groups,
    assay = "RNA",
    slot = "data"
  ) %>%
    hdWGCNA::TestSoftPowers(networkType = "signed")
  NotifyMail(
    subject = sprintf("Finished estimating softpowers for WGCNA %s ", wgcna.name),
    body = sprintf("Finished estimating softpowers for WGCNA %s ", wgcna.name)
  )
  return(seurat.wgcna)
}

RunWGCNANetwork <- function(
  seurat.wgcna,
  wgcna.name,
  tom.name,
  metacells.groups = "leiden",
  harmony.groups = "sample",
  ...
) {
  # Get valid clusters (passing min of cells)
  mcells <- hdWGCNA::GetMetacellObject(seurat.wgcna)
  valid.clusters <- unique(mcells[[]][[metacells.groups]])
  # Run WGCNA Network
  seurat.wgcna <- hdWGCNA::ConstructNetwork(
    seurat_obj = seurat.wgcna,
    tom_name = tom.name,
    overwrite_tom = TRUE,
    ...
  ) %>%
    hdWGCNA::ModuleEigengenes(group.by.vars = harmony.groups) %>%
    hdWGCNA::ModuleConnectivity(group.by = metacells.groups, group_name = valid.clusters)
  # Create assay with MEs
  seurat.wgcna[["WGCNA"]] <- Seurat::CreateAssayObject(
    data = t(hdWGCNA::GetMEs(seurat.wgcna))
  )
  # Mail
  NotifyMail(
    subject = sprintf("Finished WGCNA %s", wgcna.name),
    body = sprintf("WGCNA: %s TOM: %s", wgcna.name, tom.name)
  )
  return(seurat.wgcna)
}

RetrieveKME <- function(
  seurat.object,
  module.names,
  tfs,
  filter.out = c()
) {
  # Create KME names
  kme.names <- paste0("kME_", names(module.names))
  names(kme.names) <- unname(module.names)
  module.df <- hdWGCNA::GetModules(seurat.object) %>%
    dplyr::select(-c(color, kME_grey)) %>%
    dplyr::filter(module != "grey") %>%
    dplyr::mutate(
      module = module.names[as.character(module)],
      TF = gene_name %in% tfs
    ) %>%
    dplyr::rename(dplyr::all_of(kme.names)) %>%
    tidyr::pivot_longer(
      -c(gene_name, module, TF),
      names_to = "module_kME",
      values_to = "kME"
    ) %>%
    dplyr::group_by(module) %>%
    dplyr::mutate(module_size = length(unique(gene_name))) %>%
    dplyr::select(gene_name, module, module_size, TF, everything()) %>%
    dplyr::ungroup()
  return(module.df)
}

TopHubGenes <- function(
  module.df,
  top = 20,
  tf = FALSE,
  ncol = 5,
  only.assigned = FALSE
) {
  if(tf) {
    module.df <- dplyr::filter(module.df, TF)
  }
  if (only.assigned) {
    module.df <- dplyr::filter(module.df, module_kME == module)
  }
  top.genes <- dplyr::group_by(module.df, module_kME) %>%
    dplyr::slice_max(order_by = kME, n = top) %>%
    dplyr::select(gene_name, module_kME)
  return(top.genes)
}

HubGenesBarplot <- function(
  module.df,
  top = 20,
  tf = FALSE,
  ncol = 3
) {
  top.genes <- TopHubGenes(module.df, top = top, tf = tf)
  top.gene.df <- dplyr::inner_join(
    module.df,
    top.genes,
    by = c("gene_name", "module_kME")
  )
  p <- dplyr::group_by(
    top.gene.df,
    module_kME
  ) %>% 
    dplyr::group_map(
      .f = ~ {
        ggplot2::ggplot(
          data = .x,
          aes(x = kME, y = reorder(gene_name, kME))
        ) +
          geom_col() +
          ggtitle(sprintf("%s (n = %s)", .y, .x$module_size[1])) +
          ylab("")
      }
    ) %>%
    patchwork::wrap_plots(ncol = ncol)
  return(p)
}

HubGeneKME <- function(
  module.df,
  top = 5,
  tf = FALSE
) {
  top.genes <- TopHubGenes(module.df, top = top, tf = tf, only.assigned = FALSE) %>% 
    dplyr::pull(gene_name) %>%
    unique()
  kme.matrix <- dplyr::filter(
    module.df,
    gene_name %in% top.genes
  ) %>% 
    tidyr::pivot_wider(
      names_from = module_kME,
      values_from = kME
    ) %>% 
    tibble::column_to_rownames("gene_name")
  return(kme.matrix)
}

ProjectWGCNA <- function(
  seurat.object,
  reference.wgcna,
  clustering.groups,
  group.by.vars,
  projection.name
) {
  valid.clusters <- unique(seurat.object[[]][[clustering.groups]])
  seurat.object <- hdWGCNA::ProjectModules(
    seurat_obj = seurat.object,
    seurat_ref = reference.wgcna,
    group.by.vars = group.by.vars,
    wgcna_name_proj = projection.name
  ) %>%
    hdWGCNA::ModuleConnectivity(
      group.by = clustering.groups,
      group_name = valid.clusters
    )
  # Mail
  NotifyMail(
    subject = sprintf("Finished module projection %s", projection.name),
    body = sprintf("Finished module projection %s", projection.name)
  )
  return(seurat.object)
}

RunNetRep <- function(
  seurat.query,
  seurat.ref,
  name,
  metacells.groups,
  wgcna.name,
  ...
) {
  seurat.query <- hdWGCNA::SetActiveWGCNA(seurat.query, wgcna.name)
  valid.clusters <- unique(seurat.query[[]][[metacells.groups]])
  seurat.query <- hdWGCNA::SetDatExpr(
    seurat.query,
    group_name = valid.clusters,
    group.by = metacells.groups,
    assay = "RNA",
    slot = "data"
  )
  netrep.result <- hdWGCNA::ModulePreservationNetRep(
    seurat_query = seurat.query,
    seurat_ref = seurat.ref,
    name = name,
    wgcna_name = wgcna.name,
    ...
  )
  NotifyMail(
    subject = sprintf("Finished NetRep %s", name),
    body = sprintf("NetRep: %s WGCNA: %s", name, wgcna.name)
  )
  return(netrep.result)
}

PreservationLollipopNamed <- function(
  seurat,
  module.names,
  ...
) {
  plot <- hdWGCNA::PlotModulePreservationLollipop(seurat, ...) +
    Seurat::RotatedAxis() +
    Seurat::NoLegend()
  y.labs <- ggplot2::ggplot_build(plot)$layout$panel_params[[1]]$y$get_labels()
  plot <- plot + ggplot2::scale_y_discrete(labels = module.names[y.labs])
  return(plot)
}

CompareKME <- function(
  kme1,
  kme2,
  species1,
  species2
) {
  kme.column1 <- paste0("kME_", species1)
  kme.column2 <- paste0("kME_", species2)
  member.column1 <- paste0("Member_", species1)
  member.column2 <- paste0("Member_", species2)
  kme.compare <- dplyr::inner_join(
    dplyr::select(kme1, gene_name, module_kME, TF, kME),
    dplyr::select(kme2, gene_name, module_kME, TF, kME),
    by = c("gene_name", "module_kME", "TF"),
    suffix = paste0("_", c(species1, species2))
  ) %>% 
    na.omit() %>% 
    dplyr::mutate(
      "kME_diff" := .data[[kme.column1]] - .data[[kme.column2]],
      "zscore" := (kME_diff - mean(kME_diff)) / sd(kME_diff),
      {{member.column1}} := .data[[kme.column1]] > max(0, quantile(.data[[kme.column1]], 0.75) + 1.5 * IQR(.data[[kme.column1]])),
      {{member.column2}} := .data[[kme.column2]] > max(0, quantile(.data[[kme.column2]], 0.75) + 1.5 * IQR(.data[[kme.column2]])),
      "Member_diff" := dplyr::case_when(
        .data[[member.column1]] == .data[[member.column2]] ~ FALSE,
        kME_diff > 0 ~ kME_diff > quantile(kME_diff, 0.75) + 1.5 * IQR(kME_diff),
        kME_diff < 0 ~ kME_diff < quantile(kME_diff, 0.25) - 1.5 * IQR(kME_diff),
      )
    )
  return(kme.compare)
}

RenameModules <- function(
  seurat.wgcna,
  module.names
) {
  DefaultAssay(seurat.wgcna) <- "WGCNA"
  me.matrix <- Seurat::FetchData(seurat.wgcna, vars = names(module.names))
  colnames(me.matrix) <- module.names[colnames(me.matrix)]
  seurat.wgcna[["WGCNA"]] <- Seurat::CreateAssayObject(data = t(as.matrix(me.matrix)))
  return(seurat.wgcna)
}

ModuleViolinPlot <- function(
  seurat.wgcna,
  group.by,
  palette
) {
  Seurat::DefaultAssay(seurat.wgcna) <- "WGCNA"
  group.metadata <- Seurat::FetchData(seurat.wgcna, vars = group.by)
  group.metadata[[group.by]] <- factor(
    group.metadata[[group.by]],
    levels = names(palette)
  )
  seurat.wgcna <- Seurat::AddMetaData(seurat.wgcna, group.metadata)
  plot <- Seurat::VlnPlot(
    seurat.wgcna,
    features = rownames(seurat.wgcna),
    group.by = group.by,
    pt.size = 0,
    ncol = 2,
    cols = palette
  ) &
    ggplot2::theme(
      axis.title.x = element_blank(),
      axis.title.y = element_blank(),
      plot.margin = ggplot2::unit(c(0.1, 0.1, 0.1, 0.3), "inches")
    )
  return(plot)
}

ModuleFeaturePlot <- function(seurat.wgcna, ...) {
  Seurat::DefaultAssay(seurat.wgcna) <- "WGCNA"
  featureplot <- Seurat::FeaturePlot(
    seurat.wgcna,
    features = rownames(seurat.wgcna),
    ncol = 2,
    raster = TRUE,
    raster.dpi = c(2000, 2000),
    pt.size = 5,
    ...
  ) & viridis::scale_color_viridis()
  return(featureplot)
}

NotifyMail <- function(
  subject,
  body,
  mail = "ibaraur@upo.es"
) {
  cmd <- sprintf(
    'echo "%s" | mailx -s "%s" %s',
    subject, body, mail
  )
  message(cmd)
  system(cmd)
}

PdfPng <- function(
  plot.expression,
  plot.prefix,
  png.res = 500,
  height = 10,
  width = 10
) {
  purrr::map(
    .x = c("pdf", "png"),
    .f = \(extension) {
      plot.file <- sprintf("%s.%s", plot.prefix, extension)
      message(plot.file)
      if (extension == "pdf") {
        grDevices::pdf(plot.file, width = width, height = height)
      } else if (extension == "png") {
        grDevices::png(plot.file, res = png.res, units = "in", width = width, height = height)
      }
      base::eval(plot.expression)
      grDevices::dev.off()
    }
  )
}

ggsavePdfPng <- function(
  file.prefix,
  ...
) {
  purrr::map(
    .x = c("png", "pdf", "svg"),
    .f = \(extension) {
      ggsave(
        filename = sprintf("%s.%s", file.prefix, extension),
        ...
      )
    }
  )
}

#Included by Ivan
ModuleViolinPlotNew <- function(
  seurat.wgcna,
  group.by,
  palette,
  module = NULL,
  title = NULL
) {
  Seurat::DefaultAssay(seurat.wgcna) <- "WGCNA"
  
  modules <- rownames(Seurat::GetAssayData(seurat.wgcna, slot = "data"))
  
  features_to_plot <- if (!is.null(module)) {
    if (!(module %in% modules)) {
      stop(paste("The module", module, "cannot be found"))
    }
    module
  } else {
    modules
  }
  
  group.metadata <- Seurat::FetchData(seurat.wgcna, vars = group.by)
  group.metadata[[group.by]] <- factor(
    group.metadata[[group.by]],
    levels = names(palette)
  )
  seurat.wgcna <- Seurat::AddMetaData(seurat.wgcna, group.metadata)
  
plot <- Seurat::VlnPlot(
  seurat.wgcna,
  features = features_to_plot,
  group.by = group.by,
  pt.size = 0,
  ncol = if(!is.null(module)) 1 else 2,  # Si se plotea solo un módulo, usar una sola columna
  cols = palette
) +
  ggplot2::theme(
    axis.title.x = ggplot2::element_blank(),
    axis.title.y = ggplot2::element_blank(),
    plot.margin = ggplot2::unit(c(0.1, 0.1, 0.1, 0.3), "inches")
  ) +
  ggplot2::ggtitle(title) +
  NoLegend()

  
  return(plot)
}


ModuleFeaturePlotNew <- function(seurat.wgcna, module, size, ...) {
  Seurat::DefaultAssay(seurat.wgcna) <- "WGCNA"
  featureplot <- Seurat::FeaturePlot(
    seurat.wgcna,
    features = module,
    ncol = 1,
    raster = FALSE,
    raster.dpi = c(2000, 2000),
    pt.size = size,
    ...
  ) & viridis::scale_color_viridis(option = "magma") &
     ggplot2::theme(
      # Elimina títulos y textos de ejes
      axis.title.x = ggplot2::element_blank(),
      axis.title.y = ggplot2::element_blank(),
      axis.text.x  = ggplot2::element_blank(),
      axis.text.y  = ggplot2::element_blank(),
      # Elimina ticks y líneas de ejes
      axis.ticks.x = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_blank(),
      axis.line    = ggplot2::element_blank(),
      # Elimina grillas y bordes
      panel.grid   = ggplot2::element_blank(),
      panel.border = ggplot2::element_blank(),
      # Establece fondo blanco sin borde
      panel.background = ggplot2::element_rect(fill = "white", color = NA)
    )
  return(featureplot)
}

HubGenesBarplotNew <- function(
  module.df,
  top = 20,
  tf = FALSE,
  ncol = 3,
  selected_module = NULL
) {
  if (!is.null(selected_module)) {
    module.df <- dplyr::filter(module.df, module_kME == selected_module)
  }
  
  top.genes <- TopHubGenes(module.df, top = top, tf = tf)
  top.gene.df <- dplyr::inner_join(
    module.df,
    top.genes,
    by = c("gene_name", "module_kME")
  )
  
  if (is.null(selected_module)) {
    p <- dplyr::group_by(top.gene.df, module_kME) %>% 
      dplyr::group_map(~ {
        ggplot2::ggplot(
          data = .x,
          aes(x = kME, y = reorder(gene_name, kME))
        ) +
          geom_col() +
          ggtitle(sprintf("%s (n = %s)", .y, .x$module_size[1])) +
          ylab("")
      }) %>%
      patchwork::wrap_plots(ncol = ncol)
  } else {
    p <- ggplot2::ggplot(
      data = top.gene.df,
      aes(x = kME, y = reorder(gene_name, kME))
    ) +
      geom_col() +
      ggtitle(sprintf("%s (n = %s)", selected_module, top.gene.df$module_size[1])) +
      ylab("")
  }
  
  return(p)
}

RetrieveKMEnew <- function(
  seurat.object,
  module.names,
  tfs,
  filter.out = c()
) {
  kme.names <- paste0("kME_", names(module.names))
  names(kme.names) <- unname(module.names)
  kme.names <- kme.names[names(kme.names) != "grey"]

  module.df <- hdWGCNA::GetModules(seurat.object) %>%
    dplyr::select(-c(color, kME_grey)) %>%  # Se elimina la columna kME_grey
    dplyr::filter(module != "grey") %>%
    dplyr::mutate(
      module = module.names[as.character(module)],
      TF = gene_name %in% tfs
    ) %>%
    dplyr::rename(dplyr::all_of(kme.names)) %>%
    tidyr::pivot_longer(
      -c(gene_name, module, TF),
      names_to = "module_kME",
      values_to = "kME"
    ) %>%
    dplyr::group_by(module) %>%
    dplyr::mutate(module_size = length(unique(gene_name))) %>%
    dplyr::select(gene_name, module, module_size, TF, everything()) %>%
    dplyr::ungroup()
  
  return(module.df)
}

#Modification for keepting the grey module and in that way we retain all the genes in the analysis
RetrieveKMEnew2 <- function(
  seurat.object,
  module.names,
  tfs,
  filter.out = c()
) {
  kme.names <- paste0("kME_", names(module.names))
  names(kme.names) <- unname(module.names)
  #kme.names <- kme.names[names(kme.names) != "grey"]

  module.df <- hdWGCNA::GetModules(seurat.object) %>%
    dplyr::select(-c(color)) %>%  # Se elimina la columna kME_grey
    #dplyr::filter(module != "grey") %>%
    dplyr::mutate(
      module = module.names[as.character(module)],
      TF = gene_name %in% tfs
    ) %>%
    dplyr::rename(dplyr::all_of(kme.names)) %>%
    tidyr::pivot_longer(
      -c(gene_name, module, TF),
      names_to = "module_kME",
      values_to = "kME"
    ) %>%
    dplyr::group_by(module) %>%
    dplyr::mutate(module_size = length(unique(gene_name))) %>%
    dplyr::select(gene_name, module, module_size, TF, everything()) %>%
    dplyr::ungroup()

  return(module.df)
}

#More strict selection of genes (increased value that multiplies the IQR from 1.5 to 2.5)
CompareKMEnew <- function(
  kme1,
  kme2,
  species1,
  species2
) {
  kme.column1 <- paste0("kME_", species1)
  kme.column2 <- paste0("kME_", species2)
  member.column1 <- paste0("Member_", species1)
  member.column2 <- paste0("Member_", species2)
  kme.compare <- dplyr::inner_join(
    dplyr::select(kme1, gene_name, module_kME, TF, kME),
    dplyr::select(kme2, gene_name, module_kME, TF, kME),
    by = c("gene_name", "module_kME", "TF"),
    suffix = paste0("_", c(species1, species2))
  ) %>%
    na.omit() %>%
    dplyr::mutate(
      "kME_diff" := .data[[kme.column1]] - .data[[kme.column2]],
      "zscore" := (kME_diff - mean(kME_diff)) / sd(kME_diff),
      {{member.column1}} := .data[[kme.column1]] > max(0, quantile(.data[[kme.column1]], 0.75) + 1.5 * IQR(.data[[kme.column1]])),
      {{member.column2}} := .data[[kme.column2]] > max(0, quantile(.data[[kme.column2]], 0.75) + 1.5 * IQR(.data[[kme.column2]])),
      "Member_diff" := dplyr::case_when(
        .data[[member.column1]] == .data[[member.column2]] ~ FALSE,
        kME_diff > 0 ~ kME_diff > quantile(kME_diff, 0.75) + 2.5 * IQR(kME_diff),
        kME_diff < 0 ~ kME_diff < quantile(kME_diff, 0.25) - 2.5 * IQR(kME_diff),
      )
    )
  return(kme.compare)
}




plot_kme_module <- function(kme.compare, species1, species2, module_name, forced_genes, title, x_lab, y_lab, pdf_path = NULL, svg_path = NULL, width = 10, height = 10, dpi = 300) {
  kme.col1 <- paste0("kME_", species1)
  kme.col2 <- paste0("kME_", species2)

  #Keep the desired module
  df.module <- kme.compare %>%
    filter(module_kME == module_name) %>%
    mutate(
      color_group = case_when(
        Member_female_rabbit & Member_female_mouse ~ "High_in_both",
        Member_diff & Member_female_rabbit  ~ "Rabbit_only",
        Member_diff & Member_female_mouse ~ "Mouse_only",
        TRUE  ~ "None"
      )
    )

  #Scatter plot
  plot <- ggplot(df.module, aes_string(x = kme.col1, y = kme.col2, color = "color_group")) +
    geom_point(alpha = 0.7, size = 2) +
    scale_color_manual(
      values = c(
        "High_in_both"        = "black",
        "Rabbit_only" = "darkgreen",
        "Mouse_only"  = "darkblue",
        "None"       = "grey70"
      ),
      labels = c(
        "High_in_both"  = "Rabbit & Mouse",
        "Rabbit_only" = "Rabbit only",
        "Mouse_only"  = "Mouse only",
        "None"       = "None"
      )
    ) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "black")

  #Add the highlighted gene names (the forced genes will be highlighted and always included so be sure they are in any of the interesting groups)
  plot <- plot +
    geom_text(
      data = df.module %>% filter(gene_name %in% forced_genes),
      aes_string(label = "gene_name", x = kme.col1, y = kme.col2),
      fontface = "bold", size = 4, color = "black",
      check_overlap = FALSE
    )

  #Add the other genes names (of the groups of interest)
  plot <- plot +
    geom_text(
      data = df.module %>% filter(!(gene_name %in% forced_genes) & (Member_diff == TRUE | (Member_female_rabbit == TRUE & Member_female_mouse == TRUE))),
      aes_string(label = "gene_name", x = kme.col1, y = kme.col2),
      vjust = -0.5, hjust = 0.5,
      size = 4, color = "black",
      check_overlap = TRUE
    ) +
    theme_minimal() +
    labs(
      title = title,
      x  = x_lab,
      y  = y_lab,
      color = "Category"
    ) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      legend.position = "right",
      legend.text  = element_text(size = 12),
      legend.key.size = unit(1.2, "lines")
    )

  #Save
  if (!is.null(pdf_path)) {
    ggsave(filename = pdf_path, plot = plot, width = width, height = height, dpi = dpi, device = cairo_pdf())
  }
  if (!is.null(svg_path)) {
    ggsave(filename = svg_path, plot = plot, width = width, height = height, dpi = dpi, device = "svg")
  }
  print(plot)
}




plot_kme_module_new <- function(kme.compare, species1, species2, module_name, forced_genes, title, x_lab, y_lab, legend_species_both, legend_species1, legend_species2, pdf_path = NULL, svg_path = NULL, width = 15, height = 12, dpi = 300) {
  kme.col1 <- paste0("kME_", species1)
  kme.col2 <- paste0("kME_", species2)
  Member_species_1 <- paste0("Member_", species1)
  Member_species_2 <- paste0("Member_", species2)
  

  #Keep the desired module
  df.module <- kme.compare %>%
    filter(module_kME == module_name) %>%
    mutate(
      color_group = case_when(
        .data[[Member_species_1]] & .data[[Member_species_2]] ~ legend_species_both,
        Member_diff  & .data[[Member_species_1]] ~ legend_species1,
        Member_diff  & .data[[Member_species_2]] ~ legend_species2,
        TRUE  ~ "None"
      )
    )

  colors_vec <- c(
    setNames("black",     legend_species_both),
    setNames("darkgreen", legend_species1),
    setNames("darkblue",  legend_species2),
    "None" = "grey70"
  )

  #Scatter plot
  plot <- ggplot(df.module, aes_string(x = kme.col1, y = kme.col2, color = "color_group")) +
    geom_point(alpha = 0.7, size = 2) +
    scale_color_manual(values = colors_vec) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "black")

  #Add the highlighted gene names (the forced genes will be highlighted and always included so be sure they are in any of the interesting groups)
  plot <- plot +
    geom_text(
      data = df.module %>% filter(gene_name %in% forced_genes),
      aes_string(label = "gene_name", x = kme.col1, y = kme.col2),
      fontface = "bold", size = 4, color = "black",
      check_overlap = FALSE
    )

  #Add the other genes names (of the groups of interest)
  plot <- plot +
    geom_text(
      data = df.module %>% filter(!(gene_name %in% forced_genes) & (Member_diff == TRUE | (.data[[Member_species_1]] == TRUE & .data[[Member_species_2]] == TRUE))),
      aes_string(label = "gene_name", x = kme.col1, y = kme.col2),
      vjust = -0.5, hjust = 0.5,
      size = 4, color = "black",
      check_overlap = TRUE
    ) +
    theme_minimal() +
    labs(
      title = title,
      x  = x_lab,
      y  = y_lab,
      color = "Category"
    ) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      legend.position = "right",
      legend.text  = element_text(size = 12),
      legend.key.size = unit(1.2, "lines")
    )

  #Save
  if (!is.null(pdf_path)) {
    ggsave(filename = pdf_path, plot = plot, width = width, height = height, dpi = dpi, device = cairo_pdf())
  }
  if (!is.null(svg_path)) {
    ggsave(filename = svg_path, plot = plot, width = width, height = height, dpi = dpi, device = "svg")
  }
  print(plot)
}



plot_kme_module_new_2 <- function(kme.compare, species1, species2, module_name, forced_genes, title, x_lab, y_lab, legend_species_both, legend_species1, legend_species2, pdf_path = NULL, svg_path = NULL, width = 15, height = 12, dpi = 300) {
  kme.col1 <- paste0("kME_", species1)
  kme.col2 <- paste0("kME_", species2)
  Member_species_1 <- paste0("Member_", species1)
  Member_species_2 <- paste0("Member_", species2)


  #Keep the desired module
  df.module <- kme.compare %>%
    filter(module_kME == module_name) %>%
    mutate(
      color_group = case_when(
        .data[[Member_species_1]] & .data[[Member_species_2]] ~ legend_species_both,
        Member_diff  & .data[[Member_species_1]] ~ legend_species1,
        Member_diff  & .data[[Member_species_2]] ~ legend_species2,
        TRUE  ~ "None"
      )
    )

  colors_vec <- c(
    setNames("black",     legend_species_both),
    setNames("darkgreen", legend_species1),
    setNames("darkblue",  legend_species2),
    "None" = "grey70"
  )

  #Scatter plot
  plot <- ggplot(df.module, aes_string(x = kme.col1, y = kme.col2, color = "color_group")) +
    geom_point(alpha = 0.7, size = 1.5) +
    scale_color_manual(values = colors_vec) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "black")

  #Add the highlighted gene names (the forced genes will be highlighted and always included so be sure they are in any of the interesting groups)
  plot <- plot +
    geom_text(
      data = df.module %>% filter(gene_name %in% forced_genes),
      aes_string(label = "gene_name", x = kme.col1, y = kme.col2),
      fontface = "bold", size = 6, color = "black",
      check_overlap = FALSE
    ) +
    theme_minimal(base_size = 18) +
    labs(
      title = title,
      x  = x_lab,
      y  = y_lab,
      color = "Category"
    ) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      legend.position = "right",
      legend.text  = element_text(size = 16),
      legend.key.size = unit(1.2, "lines")
    )

  #Save
  if (!is.null(pdf_path)) {
    ggsave(filename = pdf_path, plot = plot, width = width, height = height, dpi = dpi, device = cairo_pdf())
  }
  if (!is.null(svg_path)) {
    ggsave(filename = svg_path, plot = plot, width = width, height = height, dpi = dpi, device = "svg")
  }
  print(plot)
}


plot_kme_module_new_3 <- function(kme.compare, species1, species2, module_name, forced_genes, title, x_lab, y_lab, legend_species_both, legend_species1, legend_species2, pdf_path = NULL, svg_path = NULL, width = 15, height = 12, dpi = 300) {
  kme.col1 <- paste0("kME_", species1)
  kme.col2 <- paste0("kME_", species2)
  Member_species_1 <- paste0("Member_", species1)
  Member_species_2 <- paste0("Member_", species2)
  
  
  #Keep the desired module
  df.module <- kme.compare %>%
    filter(module_kME == module_name) %>%
    mutate(
      color_group = case_when(
        .data[[Member_species_1]] & .data[[Member_species_2]] ~ legend_species_both,
        Member_diff  & .data[[Member_species_1]] ~ legend_species1,
        Member_diff  & .data[[Member_species_2]] ~ legend_species2,
        TRUE  ~ "None"
      )
    )
  
  colors_vec <- c(
    setNames("black",     legend_species_both),
    setNames("darkgreen", legend_species1),
    setNames("darkblue",  legend_species2),
    "None" = "grey70"
  )
  
  #Scatter plot
  plot <- ggplot(df.module, aes_string(x = kme.col1, y = kme.col2, color = "color_group")) +
    geom_point(alpha = 0.7, size = 1.5) +
    scale_color_manual(values = colors_vec) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "black")
  
  #Add the highlighted gene names in white boxes with border color = category color
  plot <- plot +
    ggrepel::geom_label_repel(
      data = df.module %>% filter(gene_name %in% forced_genes),
      aes_string(label = "gene_name", x = kme.col1, y = kme.col2, color = "color_group"),
      fill = "white",
      fontface = "bold",
      size = 7,
      label.size = 0.4,
      label.r = unit(0.15, "lines"),
      show.legend = FALSE,
      force = 1,
      box.padding = unit(0.6, "lines"),
      point.padding = unit(0.25, "lines"),
      segment.size = 0.6,
      min.segment.length = 0,
      segment.colour = "grey40",
      arrow = grid::arrow(length = unit(0.02, "inches")),
      max.overlaps = Inf
    ) +
    theme_minimal(base_size = 20) +
    labs(
      title = title,
      x  = x_lab,
      y  = y_lab,
      color = "Category"
    ) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      legend.position = "right",
      legend.text  = element_text(size = 20),
      legend.key.size = unit(2.2, "lines")
    )
  
  #Save
  if (!is.null(pdf_path)) {
    ggsave(filename = pdf_path, plot = plot, width = width, height = height, dpi = dpi, device = cairo_pdf())
  }
  if (!is.null(svg_path)) {
    ggsave(filename = svg_path, plot = plot, width = width, height = height, dpi = dpi, device = "svg")
  }
  print(plot)
}


#Custom heatmap for plotting the module activity per cell type
ModuleActivityHeatmap <- function(
  seurat.wgcna,
  group.by,
  palette,
  scale = c("row", "none", "column"),
  cluster_rows = TRUE,
  cluster_columns = TRUE,
  show_row_names = TRUE,
  show_column_names = TRUE,
  heatmap_colors = NULL,
  color_breaks = c(-2, 0, 2),
  file = NULL,
  height = 8,
  width = 6,
  ...
) {
  scale <- match.arg(scale)
  Seurat::DefaultAssay(seurat.wgcna) <- "WGCNA"
  avg <- Seurat::AverageExpression(
    object = seurat.wgcna,
    assays = "WGCNA",
    features = rownames(seurat.wgcna),
    group.by = group.by,
    slot = "data"
  )
  mat <- as.matrix(avg$WGCNA)
  if (!is.null(names(palette))) {
    cols_order <- intersect(names(palette), colnames(mat))
    if (length(cols_order) == 0) {
      warning("Los nombres de 'palette' no coinciden con los grupos en 'group.by'. Se mantiene el orden de las columnas.")
    } else {
      mat <- mat[, cols_order, drop = FALSE]
    }
  }
  if (scale == "row") {
    mat <- t(scale(t(mat)))
    mat[is.na(mat)] <- 0
  } else if (scale == "column") {
    mat <- scale(mat)
    mat[is.na(mat)] <- 0
  }
  if (is.null(heatmap_colors)) {
    brks <- seq(color_breaks[1], color_breaks[3], length.out = 9)
    heatmap_colors <- circlize::colorRamp2(breaks = brks, colors = pals::coolwarm(length(brks)))
  }
  col_annot <- NULL
  if (!is.null(names(palette))) {
    col_annot <- ComplexHeatmap::HeatmapAnnotation(
      Group = colnames(mat),
      col = list(Group = palette[colnames(mat)]),
      show_legend = FALSE,
      annotation_name_side = "left"
    )
  }
  row_annot <- NULL
  possible_colors <- sub("^.*?-","", rownames(mat))
  if (all(tolower(possible_colors) %in% colors() | TRUE)) {
    row_annot <- NULL
  }
  ht <- ComplexHeatmap::Heatmap(
    matrix = mat,
    name = ifelse(scale == "none", "Mean activity", "Z-score"),
    col = heatmap_colors,
    cluster_rows = cluster_rows,
    cluster_columns = cluster_columns,
    show_row_names = show_row_names,
    show_column_names = show_column_names,
    top_annotation = col_annot,
    use_raster = TRUE,
    raster_device = "png",
    ...
  )
  if (!is.null(file)) {
    ext <- tools::file_ext(file)
    if (tolower(ext) %in% c("pdf")) {
      pdf(file, height = height, width = width)
      ComplexHeatmap::draw(ht)
      dev.off()
    } else if (tolower(ext) %in% c("png","jpg","jpeg","tiff")) {
      png(filename = file, height = height, width = width, units = "in", res = 300)
      ComplexHeatmap::draw(ht)
      dev.off()
    } else {
      warning("Formato de archivo no reconocido. Se dibuja en pantalla pero no se guarda.")
      ComplexHeatmap::draw(ht)
    }
  } else {
    ComplexHeatmap::draw(ht)
  }
  invisible(ht)
}



ModuleMEHeatmap <- function(
  seurat.wgcna,
  group.by,
  patterns,
  palette = NULL,
  scale = c("row", "none"),
  cluster_rows = TRUE,
  cluster_columns = TRUE,
  show_row_names = TRUE,
  show_column_names = TRUE,
  heatmap_colors = NULL,
  file = NULL,
  height = 8,
  width = 6,
  ...
) {
  scale <- match.arg(scale)
  Seurat::DefaultAssay(seurat.wgcna) <- "WGCNA"
  module_names <- rownames(seurat.wgcna)
  
  # Filtrar módulos que no contengan los patrones (case sensitive)
  filtered_modules <- module_names[!grepl(paste(patterns, collapse = "|"), module_names)]
  
  # Si no hay módulos después del filtro, lanzar un warning o error
  if (length(filtered_modules) == 0) {
    stop("No modules left after filtering.")
  }
  
  df <- Seurat::FetchData(seurat.wgcna, vars = c(group.by, filtered_modules))
  df[[group.by]] <- factor(df[[group.by]], levels = if (!is.null(names(palette))) names(palette) else unique(df[[group.by]]))
  agg <- df %>%
    group_by(.data[[group.by]]) %>%
    summarise(across(all_of(filtered_modules), ~ mean(.x, na.rm = TRUE))) %>%
    ungroup()
  mat <- as.matrix(t(as.data.frame(agg[ , -1])))
  rownames(mat) <- filtered_modules
  colnames(mat) <- as.character(agg[[1]])
  if (!is.null(palette) && any(names(palette) %in% colnames(mat))) {
    cols_order <- intersect(names(palette), colnames(mat))
    if (length(cols_order) > 0) mat <- mat[, cols_order, drop = FALSE]
  }
  if (scale == "row") {
    mat <- t(scale(t(mat)))
    mat[is.na(mat)] <- 0
  }
  if (is.null(heatmap_colors)) {
    lim <- max(abs(mat), na.rm = TRUE)
    brks <- seq(-10, 10, length.out = 9)
    heatmap_colors <- circlize::colorRamp2(breaks = brks, colors = pals::coolwarm(length(brks)))
  }
  col_annot <- NULL
  if (!is.null(palette)) {
    group_cols <- palette[colnames(mat)]
    col_annot <- ComplexHeatmap::HeatmapAnnotation(df = data.frame(Group = colnames(mat)), col = list(Group = group_cols), show_legend = FALSE)
  }
  ht <- ComplexHeatmap::Heatmap(
    matrix = mat,
    name = ifelse(scale == "none", "ME mean", "ME Z-score"),
    col = heatmap_colors,
    cluster_rows = cluster_rows,
    cluster_columns = cluster_columns,
    show_row_names = show_row_names,
    show_column_names = show_column_names,
    top_annotation = col_annot,
    use_raster = TRUE,
    raster_device = "png",
    ...
  )
  if (!is.null(file)) {
    ext <- tools::file_ext(file)
    if (tolower(ext) == "pdf") {
      pdf(file, height = height, width = width)
      ComplexHeatmap::draw(ht)
      dev.off()
    } else if (tolower(ext) %in% c("png","jpg","jpeg","tiff")) {
      png(filename = file, height = height, width = width, units = "in", res = 300)
      ComplexHeatmap::draw(ht)
      dev.off()
    } else if (tolower(ext) %in% c("svg", "svgz")) {
      if (requireNamespace("svglite", quietly = TRUE)) {
        svglite::svglite(file = file, width = width, height = height)
      } else {
        grDevices::svg(filename = file, width = width, height = height)
      }
      ComplexHeatmap::draw(ht)
      dev.off()
    } else {
      ComplexHeatmap::draw(ht)
      warning("Formato no reconocido: no se guardó. Se mostró en pantalla.")
    }
  } else {
    ComplexHeatmap::draw(ht)
  }
  invisible(list(heatmap = ht, matrix = mat))
}

ModuleMEHeatmap2 <- function(
    seurat.wgcna,
    group.by,
    patterns,
    palette = NULL,
    scale = c("row", "none"),
    cluster_rows = TRUE,
    cluster_columns = TRUE,
    show_row_names = TRUE,
    show_column_names = TRUE,
    heatmap_colors = NULL,
    file = NULL,
    height = 8,
    width = 6,
    max= 10,
    min = 10,
    ...
) {
  scale <- match.arg(scale)
  Seurat::DefaultAssay(seurat.wgcna) <- "WGCNA"
  module_names <- rownames(seurat.wgcna)
  
  # Filtrar módulos que no contengan los patrones (case sensitive)
  filtered_modules <- module_names[!grepl(paste(patterns, collapse = "|"), module_names)]
  
  # Si no hay módulos después del filtro, lanzar un warning o error
  if (length(filtered_modules) == 0) {
    stop("No modules left after filtering.")
  }
  
  df <- Seurat::FetchData(seurat.wgcna, vars = c(group.by, filtered_modules))
  df[[group.by]] <- factor(df[[group.by]], levels = if (!is.null(names(palette))) names(palette) else unique(df[[group.by]]))
  agg <- df %>%
    group_by(.data[[group.by]]) %>%
    summarise(across(all_of(filtered_modules), ~ mean(.x, na.rm = TRUE))) %>%
    ungroup()
  mat <- as.matrix(t(as.data.frame(agg[ , -1])))
  rownames(mat) <- filtered_modules
  colnames(mat) <- as.character(agg[[1]])
  if (!is.null(palette) && any(names(palette) %in% colnames(mat))) {
    cols_order <- intersect(names(palette), colnames(mat))
    if (length(cols_order) > 0) mat <- mat[, cols_order, drop = FALSE]
  }
  if (scale == "row") {
    mat <- t(scale(t(mat)))
    mat[is.na(mat)] <- 0
  }
  if (is.null(heatmap_colors)) {
    lim <- max(abs(mat), na.rm = TRUE)
    brks <- seq(-min, max, length.out = 9)
    heatmap_colors <- circlize::colorRamp2(breaks = brks, colors = pals::coolwarm(length(brks)))
  }
  col_annot <- NULL
  if (!is.null(palette)) {
    group_cols <- palette[colnames(mat)]
    col_annot <- ComplexHeatmap::HeatmapAnnotation(df = data.frame(Group = colnames(mat)), col = list(Group = group_cols), show_legend = FALSE)
  }
  ht <- ComplexHeatmap::Heatmap(
    matrix = mat,
    name = ifelse(scale == "none", "ME mean", "ME Z-score"),
    col = heatmap_colors,
    cluster_rows = cluster_rows,
    cluster_columns = cluster_columns,
    show_row_names = show_row_names,
    show_column_names = show_column_names,
    top_annotation = col_annot,
    use_raster = TRUE,
    raster_device = "png",
    ...
  )
  if (!is.null(file)) {
    ext <- tools::file_ext(file)
    if (tolower(ext) %in% c("svg", "svgz", "pdf")) {
      if (tolower(ext) == "pdf") {
        cairo_pdf(file, width = width, height = height)
      } else {
        svglite::svglite(file, width = width, height = height)
      }
      ComplexHeatmap::draw(ht)
      dev.off()
    } else {
      ComplexHeatmap::draw(ht)
      warning("Sólo se admite formato 'svg o pdf'; no se guardó. Se mostró en pantalla.")
    }
  } else {
    ComplexHeatmap::draw(ht)
  }
  invisible(list(heatmap = ht, matrix = mat))
}
