# Step 00: stratified subsampling
#
# Draws N_ITER random subsamples of ~N_CELLS cells from a Seurat object.
# Every cluster in `seurat_clusters` is sampled at the same fraction, so each
# subsample keeps the cluster proportions of the full dataset.
#
# Input : $PCM_INPUT_RDS  Seurat object (already restricted to the lineage of interest)
# Output: $PCM_WORK_DIR/subsamples/subsample_<i>.rds

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
})

input_rds <- Sys.getenv("PCM_INPUT_RDS", "data/seurat_object.rds")
work_dir  <- Sys.getenv("PCM_WORK_DIR", "work")
n_iter    <- as.integer(Sys.getenv("PCM_N_ITER", "2000"))
n_cells   <- as.integer(Sys.getenv("PCM_N_CELLS", "3000"))
base_seed <- 123

# Optional: keep only these clusters before sampling, e.g. PCM_TARGET_CLUSTERS="0,1,2,4"
target_clusters <- Sys.getenv("PCM_TARGET_CLUSTERS", "")

out_dir <- file.path(work_dir, "subsamples")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

obj <- readRDS(input_rds)
if (nzchar(target_clusters)) {
  keep <- trimws(strsplit(target_clusters, ",")[[1]])
  obj <- subset(obj, seurat_clusters %in% keep)
}
obj$seurat_clusters <- droplevels(factor(obj$seurat_clusters))

meta <- obj@meta.data %>% mutate(cell = rownames(obj@meta.data))
sample_fraction <- min(1, n_cells / nrow(meta))

message(sprintf("%d cells in %d clusters; sampling fraction %.4f",
                nrow(meta), nlevels(obj$seurat_clusters), sample_fraction))

for (i in seq_len(n_iter)) {
  set.seed(base_seed + i)  # a different, reproducible seed per iteration

  sampled_cells <- meta %>%
    group_by(seurat_clusters) %>%
    sample_frac(sample_fraction) %>%
    pull(cell)

  sub <- subset(obj, cells = sampled_cells)
  saveRDS(sub, file.path(out_dir, sprintf("subsample_%d.rds", i)))

  if (i %% 100 == 0) message(sprintf("subsample %d / %d", i, n_iter))
}
