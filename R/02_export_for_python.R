# Step 02: export each subsample for the Python MAGIC step
#
# Writes, per subsample, the pieces needed to rebuild an AnnData object:
# normalized expression (Matrix Market), metadata (incl. UMAP and pseudotime),
# PCA embedding and gene names.
#
# Input : $PCM_WORK_DIR/pseudotime/subsample_<i>_pseudotime.rds
# Output: $PCM_WORK_DIR/runs/<i>/{expression.mtx, metadata.csv, pca.csv, genes.txt}

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})

work_dir <- Sys.getenv("PCM_WORK_DIR", "work")
n_iter   <- as.integer(Sys.getenv("PCM_N_ITER", "2000"))
assay    <- Sys.getenv("PCM_ASSAY", "integrated")

in_dir  <- file.path(work_dir, "pseudotime")
run_dir <- file.path(work_dir, "runs")

export_run <- function(i) {
  obj <- readRDS(file.path(in_dir, sprintf("subsample_%d_pseudotime.rds", i)))
  out <- file.path(run_dir, i)
  dir.create(out, recursive = TRUE, showWarnings = FALSE)

  umap <- Embeddings(obj, reduction = "umap")
  obj$barcode <- colnames(obj)
  obj$UMAP_1 <- umap[, 1]
  obj$UMAP_2 <- umap[, 2]
  write.csv(obj@meta.data, file.path(out, "metadata.csv"), quote = FALSE, row.names = FALSE)

  expr <- GetAssayData(obj, assay = assay, slot = "data")
  writeMM(expr, file.path(out, "expression.mtx"))
  writeLines(rownames(expr), file.path(out, "genes.txt"))

  write.csv(Embeddings(obj, reduction = "pca"), file.path(out, "pca.csv"),
            quote = FALSE, row.names = FALSE)
}

for (i in seq_len(n_iter)) {
  export_run(i)
  if (i %% 100 == 0) message(sprintf("exported %d / %d", i, n_iter))
}
