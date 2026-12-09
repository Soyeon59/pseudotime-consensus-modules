"""Step 03: MAGIC imputation for every subsample.

Rebuilds an AnnData object from the files written in step 02, computes
diffusion maps and MAGIC-imputed expression with Palantir, and saves the
imputed matrix (genes x cells) with cells sorted by pseudotime.

Input : <work_dir>/runs/<i>/{expression.mtx, metadata.csv, pca.csv, genes.txt}
Output: <work_dir>/runs/<i>/magic_imputed_sorted.csv

Usage : python 03_magic_imputation.py --work-dir work --n-iter 2000
"""

import argparse
from pathlib import Path

import anndata as ad
import numpy as np
import palantir
import pandas as pd
from scipy import io


def load_run(run_dir: Path) -> ad.AnnData:
    X = io.mmread(run_dir / "expression.mtx").transpose().tocsr()
    adata = ad.AnnData(X=X)

    meta = pd.read_csv(run_dir / "metadata.csv")
    adata.obs = meta
    adata.obs_names = meta["barcode"].astype(str)
    adata.var_names = (run_dir / "genes.txt").read_text().splitlines()

    adata.obsm["X_pca"] = pd.read_csv(run_dir / "pca.csv").to_numpy()
    adata.obsm["X_umap"] = adata.obs[["UMAP_1", "UMAP_2"]].to_numpy()
    return adata


def impute_run(run_dir: Path) -> None:
    adata = load_run(run_dir)
    cell_order = adata.obs["pseudotime"].sort_values().index.to_numpy()

    palantir.utils.run_diffusion_maps(adata, n_components=10)
    imputed = palantir.utils.run_magic_imputation(adata)

    df = pd.DataFrame(np.asarray(imputed).T, index=adata.var_names, columns=adata.obs_names)
    df.loc[:, cell_order].to_csv(run_dir / "magic_imputed_sorted.csv")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--work-dir", type=Path, default=Path("work"))
    parser.add_argument("--n-iter", type=int, default=2000)
    args = parser.parse_args()

    for i in range(1, args.n_iter + 1):
        impute_run(args.work_dir / "runs" / str(i))
        print(f"MAGIC {i} / {args.n_iter}", flush=True)


if __name__ == "__main__":
    main()
