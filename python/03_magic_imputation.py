# 03. MAGIC imputation for each subsample (palantir)
# output: work/runs/<i>/magic_imputed_sorted.csv (genes x cells, cells in pseudotime order)
#   python python/03_magic_imputation.py --work-dir work --n-iter 2000

import argparse
import os

import anndata as ad
import numpy as np
import palantir
import pandas as pd
from scipy import io


def process_rds(base_dir):
    # load data
    X = io.mmread(os.path.join(base_dir, "VSMC_processed_counts_matrix.mtx")).transpose().tocsr()
    adata = ad.AnnData(X=X)

    cell_meta = pd.read_csv(os.path.join(base_dir, "VSMC_metadata.csv"))
    adata.obs = cell_meta
    adata.obs_names = adata.obs["barcode"].astype(str)

    with open(os.path.join(base_dir, "VSMC_gene_names.csv")) as f:
        adata.var_names = f.read().splitlines()

    adata.obsm["X_pca"] = pd.read_csv(os.path.join(base_dir, "VSMC_pca.csv")).to_numpy()
    adata.obsm["X_umap"] = adata.obs[["UMAP_1", "UMAP_2"]].to_numpy()

    # pseudotime order
    cell_order = adata.obs["pseudotime"].sort_values().index.to_numpy()

    # diffusion map + MAGIC
    palantir.utils.run_diffusion_maps(adata, n_components=10)
    imputed_X = palantir.utils.run_magic_imputation(adata)

    df = pd.DataFrame(np.asarray(imputed_X).T, index=adata.var_names, columns=adata.obs_names)
    df.loc[:, cell_order].to_csv(os.path.join(base_dir, "magic_imputed_sorted.csv"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--work-dir", default="work")
    parser.add_argument("--n-iter", type=int, default=2000)
    args = parser.parse_args()

    for i in range(1, args.n_iter + 1):
        process_rds(os.path.join(args.work_dir, "runs", str(i)))
        print(f"Finished processing {i}")
