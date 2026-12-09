# 00. subsampling smc data for trajectory analysis
# 3000 cells x 2000 times, keeping seurat_clusters proportions

library(Seurat)
library(dplyr)

# settings
input_rds <- "data/seurat_object.rds"
work_dir <- "work"
n_iter <- 2000
n_cell <- 3000
target_clusters <- NULL   # e.g. c(0, 1, 2, 4)

out_dir <- file.path(work_dir, "subsamples")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

smc <- readRDS(input_rds)
if (!is.null(target_clusters)) {
  smc <- subset(smc, seurat_clusters %in% target_clusters)
}
smc$seurat_clusters <- droplevels(factor(smc$seurat_clusters))
table(smc$seurat_clusters)

smc@meta.data <- smc@meta.data %>% mutate(cell = rownames(smc@meta.data))
frac <- min(1, n_cell / ncol(smc))   # same fraction from every cluster

for (i in 1:n_iter) {
  set.seed(123 + i)

  sampled_cells <- smc@meta.data %>%
    group_by(seurat_clusters) %>%
    sample_frac(frac) %>%
    pull(cell)

  sampled_data <- subset(smc, cells = sampled_cells)
  saveRDS(sampled_data, file.path(out_dir, paste0("subsample_", i, ".rds")))
  print(i)
}
