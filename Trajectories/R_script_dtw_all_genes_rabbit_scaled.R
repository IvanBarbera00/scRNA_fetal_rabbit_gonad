#!/bin/bash
#SBATCH --job-name=dtwclust
#SBATCH --partition=LocalQ
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=10
#SBATCH --mem=50G
#SBATCH --output=dtw.out
#SBATCH --error=dtw.err
#SBATCH --export=ALL
#SBATCH --dependency=afterany:30986

Rscript - <<'EOF'

renv::activate()

library(dplyr)
library(tidyverse)
library(dtwclust)
library(Seurat)
library(ggplot2)
library(reshape2)
library(viridis)
library(patchwork)
library(svglite)
library(RcppParallel)

#Global configuration
RcppParallel::setThreadOptions(numThreads = 10)
control <- partitional_control(pam.precompute = FALSE)

#Function for processing each trajectory
process_lineage <- function(seurat_obj, meta_col, lineageName, breakNum = 20) {

  pseudo_df <- as.data.frame(seurat_obj@meta.data[, meta_col, drop = FALSE])
  pseudo_df <- pseudo_df %>% filter(!is.na(get(lineageName)))
  
  pseudo_df$merged_pseudotime <- cut(pseudo_df[[lineageName]], breaks = breakNum)
  pseudo_df$mean_points <- sapply(pseudo_df$merged_pseudotime, function(block) {
    edges <- as.numeric(unlist(strsplit(gsub("\\(|\\]", "", block), ",")))
    mean(edges)
  })
  
  pseudo_df <- pseudo_df %>%
    mutate(rank_points = match(mean_points, sort(unique(mean_points))))
  
  cells <- rownames(pseudo_df)
  seurat_subset <- subset(seurat_obj, cells = cells)
  seurat_subset <- AddMetaData(seurat_subset, pseudo_df)
  return(seurat_subset)
}

#Function for extracting the normalized expression per points
process_groups <- function(seurat_slc_lineage, group_count) {
  results <- data.frame(genes = row.names(seurat_slc_lineage), stringsAsFactors = FALSE)
  for (i in 1:group_count) {
    group <- subset(seurat_slc_lineage, subset = rank_points == i)
    data_scaled <- GetAssayData(group, assay = "scaled", slot = "data")
    if (!is.null(data_scaled)) {
      pseudotime <- rowMeans(data_scaled)
      results[[paste0("pseudotime", i)]] <- pseudotime
    }
  }
  return(results)
}

#List of trajectory objects for proccessing
trajectories <- list(
  list(
    sex = "female", traj = "trajectory1",
    file = "/home/ivanbarbera/disk/rabbit/serge_and_eric_collab_02/diffusion_maps/female_slc_trajectory_diffusion_map_from_coelomic_epithelium_with_slingshot.RDS",
    meta_col1 = 51, meta_col2 = 52, plotDims = c(1, 4)
  ),
  list(
    sex = "female", traj = "trajectory2",
    file = "/home/ivanbarbera/disk/rabbit/serge_and_eric_collab_02/diffusion_maps/female_slc_trajectory_diffusion_map_from_presupporting_with_slingshot.RDS",
    meta_col1 = 51, meta_col2 = 52, plotDims = NULL
  ),
  list(
    sex = "male", traj = "trajectory1",
    file = "/home/ivanbarbera/disk/rabbit/serge_and_eric_collab_02/diffusion_maps/male_slc_trajectory_diffusion_map_from_coelomic_epithelium_with_slingshot.RDS",
    meta_col1 = 46, meta_col2 = 47, plotDims = NULL
  ),
  list(
    sex = "male", traj = "trajectory2",
    file = "/home/ivanbarbera/disk/rabbit/serge_and_eric_collab_02/diffusion_maps/male_slc_trajectory_diffusion_map_from_presupporting_with_slingshot.RDS",
    meta_col1 = 45, meta_col2 = 46, plotDims = NULL
  )
)

#List for storing the results
results_list <- list()

#Loop for processing each trajectory and both lineages
for (traj in trajectories) {
  cat("Processing", traj$sex, traj$traj, "\n")
  
  seurat_obj <- readRDS(file = traj$file)
  
  #Lineage1
  lineage1 <- process_lineage(seurat_obj, traj$meta_col1, "Lineage1", breakNum = 20)
  if (!is.null(traj$plotDims)) {
    p1 <- DimPlot(lineage1, reduction = "diffmap", dims = traj$plotDims, group.by = "mean_points")
    print(p1)
  }
  expr1 <- process_groups(lineage1, 20)
  expr1 <- column_to_rownames(expr1, var = "genes")
  expr1_scaled <- expr1 %>% t() %>% scale() %>% t() %>% as.data.frame() %>% na.omit()
  cluster1 <- tsclust(expr1_scaled, k = 15, distance = "dtw_basic",
                      centroid = "pam", control = control, seed = 0)
  cat("Completed", traj$sex, traj$traj, "Lineage1\n")
  
  #Lineage2
  lineage2 <- process_lineage(seurat_obj, traj$meta_col2, "Lineage2", breakNum = 20)
  if (!is.null(traj$plotDims)) {
    p2 <- DimPlot(lineage2, reduction = "diffmap", dims = traj$plotDims, group.by = "mean_points")
    print(p2)
  }
  expr2 <- process_groups(lineage2, 20)
  expr2 <- column_to_rownames(expr2, var = "genes")
  expr2_scaled <- expr2 %>% t() %>% scale() %>% t() %>% as.data.frame() %>% na.omit()
  cluster2 <- tsclust(expr2_scaled, k = 15, distance = "dtw_basic",
                      centroid = "pam", control = control, seed = 0)
  cat("Completed", traj$sex, traj$traj, "Lineage2\n")

  #Save the objects in a list
  key <- paste(traj$sex, traj$traj, sep = "_")
  results_list[[key]] <- list(
    expr1 = expr1,
    expr2 = expr2,
    expr1_scaled = expr1_scaled,
    expr2_scaled = expr2_scaled,
    cluster1 = cluster1,
    cluster2 = cluster2
  )
}

#Save the object
save.image(file = "/home/ivanbarbera/disk/rabbit/serge_and_eric_collab_02/dtw_results/dtw_all_genes_rabbit_trajectories_scaled_corrected.RData")

EOF
