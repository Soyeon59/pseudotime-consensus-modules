# pseudotime-consensus-modules

Gene modules along single-cell pseudotime that do not depend on which cells were sampled.

When I ran trajectory analysis on a vascular smooth muscle cell (VSMC) scRNA-seq dataset, the trajectory and the "early" / "late" genes changed depending on which cells were included. To get stable gene modules, I repeated the whole analysis on 2,000 subsamples and recorded which temporal pattern each gene followed in each run.

Code only. The data is unpublished and not included.

## Steps

| | script | |
|---|---|---|
| 00 | `R/00_stratified_subsampling.R` | 2,000 subsamples of 3,000 cells, same fraction from each cluster (seed 123 + i) |
| 01 | `R/01_monocle3_pseudotime.R` | Monocle3 graph + pseudotime (resolution 3e-4, root = upper-left cell of UMAP) |
| 02 | `R/02_export_for_python.R` | Seurat object → mtx / PCA / metadata / gene names |
| 03 | `python/03_magic_imputation.py` | Diffusion map + MAGIC (Palantir), cells sorted by pseudotime |
| 04 | `matlab/step04_gene_clustering.m` | z-score genes → Ward clustering (12 clusters) → median profile → Pearson correlation with 5 reference profiles |
| 05 | `python/05_assignment_matrix.py` | Cluster is assigned to its best reference only if r ≥ 0.5812 → gene × run matrix (1–5 or NaN) |

Reference profiles (`matlab/make_ref_profile.m`), 4 segments along pseudotime:

```
      seg1 seg2 seg3 seg4
R1     1    0    0    0     early
R2     0    1    0    0     early-intermediate
R3     0    0    1    0     late-intermediate
R4     0    0    1    1     late, sustained
R5     0    0    0    1     terminal
```

The segment boundaries come from my data (cells 1–1492, 1493–2073, 2074–2779, 2780–3000 of 3,000). They are rescaled to the actual number of cells in each subsample.

The final output is a gene × 2,000-run matrix. A gene that falls on the same profile in most runs has a temporal pattern that is robust to sampling.

## Run

Settings (paths, number of iterations, etc.) are at the top of each script.

```
Rscript R/00_stratified_subsampling.R
Rscript R/01_monocle3_pseudotime.R
Rscript R/02_export_for_python.R
python python/03_magic_imputation.py --work-dir work
matlab -batch "addpath('matlab'); step04_gene_clustering('work', 2000)"
python python/05_assignment_matrix.py --work-dir work --cutoff 0.5812
```

Requirements: R (Seurat, SeuratWrappers, monocle3, dplyr, ggplot2, Matrix), Python (numpy, pandas, scipy, anndata, palantir), MATLAB with Statistics and Machine Learning Toolbox.

For new data, check the root cell rule in step 01 and the segment boundaries in `make_ref_profile.m`.

## Notes

Step 04 and step 05 give the same results as my original scripts on simulated data (same gene clusters, correlation difference < 1e-15). While cleaning up, I fixed a few things from the original version:

- a file name mismatch between step 04 and 05
- the 2000 x 2000 result matrix in step 05, which assumed exactly 2000 genes
- the reference profile length, which assumed exactly 3,000 cells
- figures that were not closed in the 2,000-iteration loop

## License

Copyright (c) 2026 Soyeon Chun. All rights reserved.
