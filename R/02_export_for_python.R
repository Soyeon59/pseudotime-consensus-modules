# 02. seurat object -> files for anndata (python MAGIC step)
# work/runs/<i>/ : VSMC_processed_counts_matrix.mtx, VSMC_metadata.csv, VSMC_pca.csv, VSMC_gene_names.csv

library(Seurat)
library(Matrix)

# settings
work_dir <- "work"
n_iter <- 2000
assay <- "integrated"

process_rds <- function(file_index) {
  vsmc <- readRDS(file.path(work_dir, "pseudotime", paste0("subsample_", file_index, "_added.rds")))
  output_dir <- file.path(work_dir, "runs", file_index)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  vsmc$barcode <- colnames(vsmc)
  vsmc$UMAP_1 <- Embeddings(vsmc, reduction = "umap")[, 1]
  vsmc$UMAP_2 <- Embeddings(vsmc, reduction = "umap")[, 2]
  write.csv(vsmc@meta.data, file = file.path(output_dir, "VSMC_metadata.csv"), quote = FALSE, row.names = FALSE)

  counts <- GetAssayData(vsmc, assay = assay, slot = "data")
  writeMM(counts, file = file.path(output_dir, "VSMC_processed_counts_matrix.mtx"))
  write.table(data.frame(gene = rownames(counts)), file = file.path(output_dir, "VSMC_gene_names.csv"),
              quote = FALSE, row.names = FALSE, col.names = FALSE)

  write.csv(Embeddings(vsmc, reduction = "pca"), file = file.path(output_dir, "VSMC_pca.csv"), quote = FALSE, row.names = FALSE)
  cat("Finished processing", file_index, "\n")
}

for (i in 1:n_iter) {
  process_rds(i)
}
