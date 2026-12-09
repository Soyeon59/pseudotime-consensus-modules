# 01. monocle3 trajectory + pseudotime for each subsample
# root = upper-left cell of UMAP (UMAP1 < 0, max UMAP2). change for other data

library(Seurat)
library(SeuratWrappers)
library(monocle3)
library(ggplot2)

# settings
work_dir <- "work"
n_iter <- 2000
res <- 3e-4          # chosen after testing several resolutions
save_plot <- TRUE

in_dir <- file.path(work_dir, "subsamples")
out_dir <- file.path(work_dir, "pseudotime")
plot_dir <- file.path(work_dir, "plots")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

for (i in 1:n_iter) {
  smc1 <- readRDS(file.path(in_dir, paste0("subsample_", i, ".rds")))
  set.seed(123)

  cds <- as.cell_data_set(smc1)
  fData(cds)$gene_short_name <- rownames(fData(cds))
  cds <- cluster_cells(cds, resolution = res)

  integrated.sub <- as.Seurat(cds, assay = NULL)
  cds2 <- as.cell_data_set(integrated.sub)
  cds2$seurat_clusters <- factor(cds2$seurat_clusters)
  cds2 <- learn_graph(cds2, use_partition = FALSE, verbose = FALSE, close_loop = FALSE)

  # root cell
  umap_coords <- reducedDims(cds2)$UMAP
  negative_umap1_cells <- which(umap_coords[, 1] < 0)
  target_cell <- negative_umap1_cells[which.max(umap_coords[negative_umap1_cells, 2])]
  cds2 <- order_cells(cds2, root_cells = colnames(cds2)[target_cell])

  if (save_plot) {
    for (col_by in c("seurat_clusters", "pseudotime")) {
      p <- plot_cells(cds2, color_cells_by = col_by, cell_size = 1, group_label_size = 0.1,
                      show_trajectory_graph = TRUE, trajectory_graph_color = "grey20",
                      trajectory_graph_segment_size = 2, label_leaves = TRUE, label_branch_points = TRUE)
      ggsave(file.path(plot_dir, paste0("Plot_", col_by, "_", i, ".png")), plot = p, width = 8, height = 6, dpi = 300)
    }
  }

  smc1$pseudotime <- pseudotime(cds2)[colnames(smc1)]
  saveRDS(smc1, file.path(out_dir, paste0("subsample_", i, "_added.rds")))
  print(paste("Processed file:", i))
}
