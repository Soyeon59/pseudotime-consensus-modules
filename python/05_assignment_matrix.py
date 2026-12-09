# 05. gene x run assignment matrix
# for each run, a gene cluster is assigned to its best reference profile (1-5)
# only if max pearson correlation >= cutoff. otherwise NaN
#   python python/05_assignment_matrix.py --work-dir work --n-iter 2000 --cutoff 0.5812

import argparse
import os

import numpy as np
import pandas as pd


def assign_run(run_dir, cutoff):
    gene_table = pd.read_csv(os.path.join(run_dir, "gene_table_12_clusters.csv"))
    correlation_matrix = pd.read_csv(os.path.join(run_dir, "correlation_matrix2.csv"), header=None)

    max_pearson_correlation = correlation_matrix.iloc[:, 5]   # 6th column
    max_index = correlation_matrix.iloc[:, 6]                 # 7th column

    cluster_to_ref = {}
    for cluster in range(len(correlation_matrix)):
        cluster_label = f"C{cluster + 1:02d}"
        if max_pearson_correlation[cluster] >= cutoff:
            cluster_to_ref[cluster_label] = float(max_index[cluster])
        else:
            cluster_to_ref[cluster_label] = np.nan

    return pd.Series(gene_table["Cluster"].map(cluster_to_ref).to_numpy(), index=gene_table["GeneName"])


def build_matrix(work_dir, n_iter, cutoff):
    runs = {f"Run_{i}": assign_run(os.path.join(work_dir, "runs", str(i)), cutoff) for i in range(1, n_iter + 1)}
    return pd.DataFrame(runs).sort_index()


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--work-dir", default="work")
    parser.add_argument("--n-iter", type=int, default=2000)
    parser.add_argument("--cutoff", type=float, default=0.5812)
    parser.add_argument("--out", default="work/gene_index_assignment_matrix.csv")
    args = parser.parse_args()

    result_df = build_matrix(args.work_dir, args.n_iter, args.cutoff)
    result_df.to_csv(args.out)
    print(f"Finished: {result_df.shape[0]} genes x {result_df.shape[1]} runs")
