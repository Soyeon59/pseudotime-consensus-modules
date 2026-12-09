# Step 01: Monocle3 trajectory and pseudotime for every subsample
#
# For each subsample: convert to a Monocle3 cell_data_set, cluster, learn the
# principal graph, pick a root cell with a fixed rule, and order cells.
#
# Root rule: among cells with UMAP_1 < 0, the cell with the largest UMAP_2
# (the upper-left tip of the embedding). This matches the start of the
# trajectory in the dataset the pipeline was built for; change
# `select_root_cell()` for other data.
#
# Input : $PCM_WORK_DIR/subsamples/subsample_<i>.rds
# Output: $PCM_WORK_DIR/pseudotime/subsample_<i>_pseudotime.rds  (Seurat object with $pseudotime)
#         $PCM_WORK_DIR/plots/trajectory_<i>.png, pseudotime_<i>.png

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratWrappers)
  library(monocle3)
  library(ggplot2)
})

work_dir   <- Sys.getenv("PCM_WORK_DIR", "work")
n_iter     <- as.integer(Sys.getenv("PCM_N_ITER", "2000"))
resolution <- as.numeric(Sys.getenv("PCM_MONOCLE_RESOLUTION", "3e-4"))  # chosen after testing several values
save_plots <- Sys.getenv("PCM_SAVE_PLOTS", "TRUE") == "TRUE"

in_dir   <- file.path(work_dir, "subsamples")
out_dir  <- file.path(work_dir, "pseudotime")
plot_dir <- file.path(work_dir, "plots")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
if (save_plots) dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

select_root_cell <- function(cds) {
  umap <- reducedDims(cds)$UMAP
  left <- which(umap[, 1] < 0)
  colnames(cds)[left[which.max(umap[left, 2])]]
}

plot_trajectory <- function(cds, color_by) {
  plot_cells(cds,
             color_cells_by = color_by,
             cell_size = 1,
             group_label_size = 0.1,
             show_trajectory_graph = TRUE,
             trajectory_graph_color = "grey20",
             trajectory_graph_segment_size = 2,
             label_leaves = TRUE,
             label_branch_points = TRUE)
}

for (i in seq_len(n_iter)) {
  obj <- readRDS(file.path(in_dir, sprintf("subsample_%d.rds", i)))
  set.seed(123)

  cds <- as.cell_data_set(obj)
  fData(cds)$gene_short_name <- rownames(fData(cds))
  cds <- cluster_cells(cds, resolution = resolution)

  # Round-trip through Seurat so the CDS carries the Monocle3 clustering
  cds <- as.cell_data_set(as.Seurat(cds, assay = NULL))
  cds$seurat_clusters <- factor(cds$seurat_clusters)

  cds <- learn_graph(cds, use_partition = FALSE, close_loop = FALSE, verbose = FALSE)
  cds <- order_cells(cds, root_cells = select_root_cell(cds))

  if (save_plots) {
    ggsave(file.path(plot_dir, sprintf("trajectory_%d.png", i)),
           plot_trajectory(cds, "seurat_clusters"), width = 8, height = 6, dpi = 300)
    ggsave(file.path(plot_dir, sprintf("pseudotime_%d.png", i)),
           plot_trajectory(cds, "pseudotime"), width = 8, height = 6, dpi = 300)
  }

  obj$pseudotime <- pseudotime(cds)[colnames(obj)]
  saveRDS(obj, file.path(out_dir, sprintf("subsample_%d_pseudotime.rds", i)))

  message(sprintf("pseudotime %d / %d", i, n_iter))
}
