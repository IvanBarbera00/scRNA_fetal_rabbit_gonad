##Helper functions for dtwclust analysis done by Iván Barberá Aura

require(dplyr)
require(tidyverse)
require(dtwclust)
require(Seurat)
require(ggplot2)
require(reshape2)
require(viridis)
require(patchwork)
require(svglite)
require(grid)

#Calculate the mean point of the blocks
mean_point <- function(block) {
  edges <- as.numeric(unlist(strsplit(gsub("\\(|\\]", "", block), ",")))
  mean_point <- mean(edges)
  return(mean_point)
}


#Extract scale data for each block
process_groups <- function(seurat_slc_lineage, group_count) {
  results <- data.frame(genes = row.names(seurat_slc_lineage), stringsAsFactors = FALSE)
  
  for (i in 1:group_count) {
    group <- subset(seurat_slc_lineage, subset = rank_points == i)
    
    data_scaled <- GetAssayData(group, assay = "RNA", slot = "scale.data")
    # 
    if (!is.null(data_scaled)) {
      pseudotime <- rowMeans(data_scaled)
      results[[paste0("pseudotime", i)]] <- pseudotime
    }
  }
  
  return(results)
}

##Splitted heatmap plot
plot_split_heatmap <- function(data, x = "variable", y = "genes", fill = "value", cluster = "cluster", limits = c(0, 7.5)) {
  
  plot <- ggplot(data, aes_string(x = x, y = y, fill = fill)) +
    geom_tile() +
    scale_fill_viridis(discrete = FALSE,limits = limits, oob = scales::squish) +
    theme_minimal() +
    labs(x = "Pseudotime",y = "Genes",fill = "Expression") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    facet_wrap(~cluster, ncol = 1, scales = "free_y")
  
  return(plot)
}

##Unsplitted heatmap plot
plot_unsplit_heatmap <- function(data, x = "variable", y = "genes", fill = "value", cluster = "cluster", limits = c(0, 7.5)) {
  
  plot <- ggplot(data, aes_string(x = x, y = y, fill = fill)) +
    geom_tile() +
    scale_fill_viridis(discrete = FALSE,limits = limits, oob = scales::squish) +
    theme_minimal() +
    labs(x = "Pseudotime",y = "Genes",fill = "Expression") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  return(plot)
}

#Both heatmaps together
plot_combined_heatmap <- function(data1, data2,markers, save_prefix, x_col = "variable", y_col = "genes", col = "value", limits = c(0, 7.5),
                                  width = 10, height = 8, dpi = 300) {
  
  levels1 <- levels(data1[[x_col]])
  levels2 <- levels(data2[[x_col]])
  n1 <- length(levels1)
  n2 <- length(levels2)
  
  data1[[y_col]] <- factor(data1[[y_col]], levels = markers)
  data2[[y_col]] <- factor(data2[[y_col]], levels = markers)
  
  #First heatmap
  heatmap1 <- ggplot(data1, aes(x = as.numeric(.data[[x_col]]), y = .data[[y_col]], fill = .data[[col]])) +
    geom_tile() +
    scale_x_continuous(breaks = seq_len(n1), labels = levels1) +
    scale_fill_viridis(discrete = FALSE,limits = limits,oob = scales::squish) +
    theme_minimal() +
    labs(y = NULL, fill = "Expression") +
    theme(panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          axis.text.x = element_blank(),
          axis.ticks.x = element_blank(),
          axis.title.x = element_blank(),
          axis.text.y = element_text(angle = 0, margin = margin(r = -15))) +
    coord_cartesian(clip = "off") +
    annotate("segment", x = 1, xend = n1, y = -0.5, yend = -0.5,
             arrow = grid::arrow(length = grid::unit(0.3, "cm")), color = "black") +
    annotate("text", x = (1 + n1)/2, y = -1,
             label = "Pseudotime lineage 1", vjust = 1, size = 4)
  
  #Second heatmap
  heatmap2 <- ggplot(data2, aes(x = as.numeric(.data[[x_col]]), y = .data[[y_col]], fill = .data[[col]])) +
    geom_tile() +
    scale_x_continuous(breaks = seq_len(n2), labels = levels2) +
    scale_fill_viridis(discrete = FALSE,limits = limits,oob = scales::squish) +
    theme_minimal() +
    labs(y = NULL, fill = "Expression") +
    theme(panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          axis.text.x = element_blank(),
          axis.ticks.x = element_blank(),
          axis.title.x = element_blank(),
          axis.text.y = element_blank(),
          axis.ticks.y = element_blank()) +
    coord_cartesian(clip = "off") +
    annotate("segment", x = 1, xend = n2, y = -0.5, yend = -0.5,
             arrow = grid::arrow(length = grid::unit(0.3, "cm")), color = "black") +
    annotate("text", x = (1 + n2)/2, y = -1,
             label = "Pseudotime lineage 2", vjust = 1, size = 4)
  
  combined <- (heatmap1 + heatmap2) +
    plot_layout(guides = "collect") &
    theme(legend.position = "bottom")
  
  print(combined)
  
  #Save
  ggsave(filename = paste0(save_prefix, ".svg"), plot = combined, device = "svg", width = width, height = height, units = "in")
  ggsave(filename = paste0(save_prefix, ".png"), plot = combined, device = "png", width = width, height = height, units = "in", dpi = dpi)
  ggsave(filename = paste0(save_prefix, ".pdf"), plot = combined, device = cairo_pdf, width = width, height = height, units = "in")
  
}

#Process list of objects with the pseudotime and clustering information
process_data_list <- function(pt_data, hc) {
  pt_data$genes <- rownames(pt_data)
  pt_data_long <- melt(pt_data, id.vars = "genes")
  pt_data_long$cluster <- hc@cluster
  pt_data_long <- pt_data_long %>% arrange(cluster)
  pt_data_long$genes <- factor(pt_data_long$genes, levels = unique(pt_data_long$genes))
  return(pt_data_long)
}

#Prepare the list of objects for plotting
process_object_list <- function(obj) {
  obj$genes <- rownames(obj)
  obj <- melt(obj, id.vars = "genes")
  obj$genes <- factor(obj$genes, levels = unique(obj$genes))
  obj$pseudotime_numeric <- as.numeric(gsub("pseudotime", "", obj$variable))
  return(obj)
}

#Create heatmaps for a list
create_heatmap_list <- function(df) {
  niveles_var <- levels(df$variable)
  start_val <- 1
  end_val <- length(niveles_var)
  
  heatmap_plot <- ggplot(df, aes(x = variable, y = genes, fill = value)) +
    geom_tile() +
    scale_fill_gradient2(low = "blue", mid = "white", high = "red") +
    theme_minimal() +
    labs(x = "Pseudotime", y = "Genes", fill = "Expression") +
    theme(panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          axis.text.x = element_blank(),
          axis.ticks.x = element_blank(),
          axis.title.x = element_blank(),
          axis.text.y = element_blank(),
          axis.ticks.y = element_blank()) +
    coord_cartesian(clip = "off") +
    annotate("segment", x = start_val, xend = end_val, y = -100, yend = -100,
             arrow = arrow(length = unit(0.3, "cm")), color = "black") +
    annotate("text", x = (start_val + end_val) / 2, y = -150, label = "Pseudotime", vjust = 1, size = 4) +
    theme(plot.margin = margin(t = 0.5, r = 0.5, b = 0.7, l = 0.5, unit = "cm"))
  
  return(heatmap_plot)
}

#Createe lineplot highlighting the androgen synthesis genes and PAX8
create_lineplot_list <- function(df) {
  df_otros <- subset(df, !genes %in% c("STAR","CYP17A1", "CYP11A1", "PAX8"))
  df_highlight <- subset(df, genes %in% c("STAR","CYP17A1", "CYP11A1", "PAX8"))
  start_val <- min(df$pseudotime_numeric, na.rm = TRUE)
  end_val <- max(df$pseudotime_numeric, na.rm = TRUE)
  y_arrow <- min(df$value, na.rm = TRUE) - 0.1 * diff(range(df$value, na.rm = TRUE)) + 0.4 #Adjust the value for moving the arrow on the Y axis
  y_text <- min(df$value, na.rm = TRUE) - 0.2 * diff(range(df$value, na.rm = TRUE)) + 0.8
  line_plot <- ggplot() +
    geom_line(data = df_otros, aes(x = pseudotime_numeric, y = value, group = genes), color = "grey", size = 0.5, alpha = 0.4) +
    geom_line(data = df_highlight, aes(x = pseudotime_numeric, y = value, group = genes, color = genes), size = 1.2, alpha = 1) +
    scale_color_manual(values = c("STAR" = "darkred", "CYP17A1" = "purple", "CYP11A1" = "violet", "PAX8" = "blue")) +
    theme_classic() +
    labs(y = "Expression", color = "Highlighted genes") +
    theme(axis.line.x = element_blank(),
          axis.text.x = element_blank(),
          axis.ticks.x = element_blank(),
          axis.title.x = element_blank()) +
    annotate("segment", x = start_val, xend = end_val, y = y_arrow, yend = y_arrow,
             arrow = arrow(length = unit(0.3, "cm")), color = "black") +
    annotate("text", x = (start_val + end_val) / 2, y = y_text, label = "Pseudotime", vjust = 1, size = 4)
  return(line_plot)
}

#Get genes with the highest mean expression value along the trajectory
get_top_genes <- function(df, n_top = 10) {
  df_summary <- df %>%
    group_by(genes) %>%
    summarize(mean_expr = mean(value)) %>%
    arrange(desc(mean_expr))
  
  top_genes <- head(df_summary$genes, n_top)
  return(top_genes)
}

#Create the lineplot with the top genes highlihted
create_lineplot_top <- function(df, top_genes) {
  
  df_otros <- subset(df, !genes %in% top_genes)
  df_highlight <- subset(df, genes %in% top_genes)
  
  start_val <- min(df$pseudotime_numeric, na.rm = TRUE)
  end_val <- max(df$pseudotime_numeric, na.rm = TRUE)
  y_arrow <- min(df$value, na.rm = TRUE) - 0.1 * diff(range(df$value, na.rm = TRUE)) + 0.4 #Adjust the value for moving the arrow on the Y axis
  y_text <- min(df$value, na.rm = TRUE) - 0.2 * diff(range(df$value, na.rm = TRUE)) + 0.8
  
  line_plot <- ggplot() +
    geom_line(data = df_otros,
              aes(x = pseudotime_numeric, y = value, group = genes),
              color = "grey", size = 0.5, alpha = 0.4) +
    geom_line(data = df_highlight,
              aes(x = pseudotime_numeric, y = value, group = genes, color = genes),
              size = 1.2, alpha = 1) +
    scale_color_discrete(name = "Top genes") +
    theme_classic() +
    labs(y = "Expression", color = "Highlighted genes") +
    theme(axis.line.x = element_blank(),
          axis.text.x = element_blank(),
          axis.ticks.x = element_blank(),
          axis.title.x = element_blank()) +
    annotate("segment", x = start_val, xend = end_val, y = y_arrow, yend = y_arrow,
             arrow = arrow(length = unit(0.3, "cm")), color = "black") +
    annotate("text", x = (start_val + end_val) / 2, y = y_text, label = "Pseudotime", vjust = 1, size = 4)
  
  return(line_plot)
}


plot_combined_dotplot <- function(data1, data2, markers, save_prefix,
                                  x_col = "variable", y_col = "genes", col = "value",
                                  size_limits = c(0, 7), color_limits = c(0, 7),
                                  size_range = c(0.5, 5),
                                  width = 10, height = 8, dpi = 300) {

  #Fixed levels
  data1[[y_col]] <- factor(data1[[y_col]], levels = markers)
  data2[[y_col]] <- factor(data2[[y_col]], levels = markers)

  #Levels in the x axis
  levels1 <- levels(data1[[x_col]])
  levels2 <- levels(data2[[x_col]])
  n1 <- length(levels1)
  n2 <- length(levels2)

  #Dotplot 1
  dot1 <- ggplot(data1, aes(x = as.numeric(.data[[x_col]]),
                            y = .data[[y_col]],
                            size = .data[[col]],
                            color = .data[[col]])) +
    geom_point() +
    scale_x_continuous(breaks = seq_len(n1), labels = levels1) +
    scale_size_continuous(limits = size_limits, range = size_range) +
    scale_color_viridis(limits = color_limits, oob = scales::squish) +
    theme_minimal() +
    labs(y = NULL, size = "Expr.", color = "Expr.") +
    theme(panel.grid = element_blank(),
          axis.text.x = element_blank(),
          axis.ticks.x = element_blank(),
          axis.title.x = element_blank(),
          axis.text.y = element_text(margin = margin(r = -15))) +
    coord_cartesian(clip = "off") +
    annotate("segment", x = 1, xend = n1, y = -0.5, yend = -0.5,
             arrow = grid::arrow(length = grid::unit(0.3, "cm")), color = "black") +
    annotate("text", x = (1 + n1)/2, y = -1,
             label = "Pseudotime lineage 1", vjust = 1, size = 4)

#Dotplot 2
  dot2 <- ggplot(data2, aes(x = as.numeric(.data[[x_col]]),
                            y = .data[[y_col]],
                            size = .data[[col]],
                            color = .data[[col]])) +
    geom_point() +
    scale_x_continuous(breaks = seq_len(n2), labels = levels2) +
    scale_size_continuous(limits = size_limits, range = size_range) +
    scale_color_viridis(limits = color_limits, oob = scales::squish) +
    theme_minimal() +
    labs(y = NULL, size = "Expr.", color = "Expr.") +
    theme(panel.grid = element_blank(),
          axis.text.x = element_blank(),
          axis.ticks.x = element_blank(),
          axis.title.x = element_blank(),
          axis.text.y = element_blank(),
          axis.ticks.y = element_blank()) +
    coord_cartesian(clip = "off") +
    annotate("segment", x = 1, xend = n2, y = -0.5, yend = -0.5,
             arrow = grid::arrow(length = grid::unit(0.3, "cm")), color = "black") +
    annotate("text", x = (1 + n2)/2, y = -1,
             label = "Pseudotime lineage 2", vjust = 1, size = 4)

  #Shared legend
  combined <- (dot1 + dot2) +
    plot_layout(guides = "collect") &
    theme(legend.position = "bottom")

  print(combined)
  #Save
  ggsave(paste0(save_prefix, ".svg"), combined, width = width, height = height, units = "in")
  ggsave(paste0(save_prefix, ".png"), combined, width = width, height = height, units = "in", dpi = dpi)
}
