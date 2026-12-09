"""Step 05: gene x run reference-assignment matrix.

For every run, a gene cluster is assigned to its best-matching reference
profile (R1-R5) only if the Pearson correlation is at least `--min-corr`.
Each gene then inherits the reference index of its cluster in that run, or
NaN if its cluster was not assigned.

The result is a genes x runs matrix. Looking across the runs shows which
genes are assigned to the same temporal pattern consistently, independent of
which cells happened to be sampled.

Input : <work_dir>/runs/<i>/{gene_clusters.csv, reference_correlation.csv}
Output: <out>  (CSV; rows = genes, columns = Run_1..Run_N, values = 1-5 or NaN)

Usage : python 05_assignment_matrix.py --work-dir work --n-iter 2000 --min-corr 0.5812
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

MAX_R_COL = 5     # column 6 of reference_correlation.csv: max correlation
BEST_REF_COL = 6  # column 7: index (1-5) of the best-matching reference


def assign_run(run_dir: Path, min_corr: float) -> pd.Series:
    genes = pd.read_csv(run_dir / "gene_clusters.csv")
    corr = pd.read_csv(run_dir / "reference_correlation.csv", header=None)

    cluster_labels = [f"C{k + 1:02d}" for k in range(len(corr))]
    passed = corr[MAX_R_COL].to_numpy() >= min_corr
    ref_of_cluster = {
        label: float(corr.iloc[k, BEST_REF_COL]) if passed[k] else np.nan
        for k, label in enumerate(cluster_labels)
    }
    return pd.Series(genes["Cluster"].map(ref_of_cluster).to_numpy(), index=genes["GeneName"])


def build_matrix(work_dir: Path, n_iter: int, min_corr: float) -> pd.DataFrame:
    runs = {
        f"Run_{i}": assign_run(work_dir / "runs" / str(i), min_corr)
        for i in range(1, n_iter + 1)
    }
    return pd.DataFrame(runs).sort_index()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--work-dir", type=Path, default=Path("work"))
    parser.add_argument("--n-iter", type=int, default=2000)
    parser.add_argument("--min-corr", type=float, default=0.5812)
    parser.add_argument("--out", type=Path, default=Path("work/gene_assignment_matrix.csv"))
    args = parser.parse_args()

    matrix = build_matrix(args.work_dir, args.n_iter, args.min_corr)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    matrix.to_csv(args.out)
    print(f"Saved {matrix.shape[0]} genes x {matrix.shape[1]} runs to {args.out}")


if __name__ == "__main__":
    main()
