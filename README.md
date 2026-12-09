# pseudotime-consensus-modules

**Sampling-robust gene modules along single-cell pseudotime.**

Trajectory inference on a single scRNA-seq dataset can change with which cells happen to be included: the principal graph, the pseudotime ordering and the genes that look "early" or "late" all shift. This pipeline checks how stable those calls are. It repeats the whole analysis on 2,000 stratified subsamples and records, for every gene and every run, which temporal expression pattern the gene follows.

I built it for a vascular smooth muscle cell (VSMC) scRNA-seq dataset. The code is general, but a few settings (root-cell rule, reference segment boundaries) are specific to that data and are marked below.

> Code only. The dataset is unpublished and is not included.

## Pipeline

```mermaid
flowchart LR
    A[Seurat object] --> B["00 Stratified subsampling<br/>2,000 × ~3,000 cells"]
    B --> C["01 Monocle3<br/>graph + pseudotime"]
    C --> D["02 Export<br/>mtx / PCA / metadata"]
    D --> E["03 MAGIC imputation<br/>(Palantir)"]
    E --> F["04 Ward clustering of genes<br/>+ correlation with 5 reference profiles"]
    F --> G["05 Gene × run<br/>assignment matrix"]
```

| Step | Script | Language | What it does |
|---|---|---|---|
| 00 | `R/00_stratified_subsampling.R` | R | Draws 2,000 subsamples of ~3,000 cells, sampling every cluster at the same fraction so cluster proportions are preserved. Seed `123 + i` per iteration. |
| 01 | `R/01_monocle3_pseudotime.R` | R | Monocle3 clustering (resolution `3e-4`), principal graph learning and pseudotime from a rule-based root cell. |
| 02 | `R/02_export_for_python.R` | R | Writes normalized expression, PCA, UMAP, pseudotime and gene names for each subsample. |
| 03 | `python/03_magic_imputation.py` | Python | Diffusion maps + MAGIC imputation with Palantir; saves genes × cells with cells in pseudotime order. |
| 04 | `matlab/step04_cluster_and_match.m` | MATLAB | Z-scores genes, Ward-clusters them into 12 clusters, takes each cluster's median profile and correlates it with five reference profiles. |
| 05 | `python/05_assignment_matrix.py` | Python | Assigns a cluster to its best reference only if Pearson *r* ≥ 0.5812, then builds a genes × runs matrix of reference indices (1–5, or NaN). |

### Reference profiles

`matlab/build_reference_profiles.m` defines five piecewise-constant patterns over four pseudotime segments:

| Profile | seg 1 | seg 2 | seg 3 | seg 4 | Pattern |
|---|:-:|:-:|:-:|:-:|---|
| R1 | 1 | 0 | 0 | 0 | early |
| R2 | 0 | 1 | 0 | 0 | early-intermediate |
| R3 | 0 | 0 | 1 | 0 | late-intermediate |
| R4 | 0 | 0 | 1 | 1 | late, sustained |
| R5 | 0 | 0 | 0 | 1 | terminal |

Segment boundaries come from where cell states change along pseudotime in the original data. They are stored as fractions of the cell count, so subsamples with slightly more or fewer than 3,000 cells still get a profile of the right length.

### Output

`gene_assignment_matrix.csv`: rows are genes, columns are `Run_1` … `Run_2000`, and values are the reference profile (1–5) the gene was assigned to in that run, or empty if its cluster matched no reference well enough. A gene that lands on the same profile in most runs has a temporal pattern that does not depend on which cells were sampled.

## Usage

All scripts read and write under one working directory (`work/` by default).

```bash
# R steps (settings via environment variables)
export PCM_INPUT_RDS=data/seurat_object.rds   # Seurat object with seurat_clusters, PCA and UMAP
export PCM_WORK_DIR=work
Rscript R/00_stratified_subsampling.R
Rscript R/01_monocle3_pseudotime.R
Rscript R/02_export_for_python.R

# Python
python python/03_magic_imputation.py --work-dir work

# MATLAB
matlab -batch "addpath('matlab'); step04_cluster_and_match('work', 2000)"

# Python
python python/05_assignment_matrix.py --work-dir work --min-corr 0.5812
```

For a quick test, set `PCM_N_ITER=10` and pass `--n-iter 10` / `step04_cluster_and_match('work', 10)`.

### Settings

| Variable / argument | Default | Meaning |
|---|---|---|
| `PCM_N_ITER`, `--n-iter` | 2000 | number of subsamples |
| `PCM_N_CELLS` | 3000 | target cells per subsample |
| `PCM_TARGET_CLUSTERS` | (all) | comma-separated clusters to keep before sampling |
| `PCM_MONOCLE_RESOLUTION` | 3e-4 | Monocle3 `cluster_cells` resolution |
| `PCM_ASSAY` | integrated | Seurat assay exported in step 02 |
| `nClusters` (step 04) | 12 | number of gene clusters |
| `--min-corr` | 0.5812 | minimum Pearson *r* to accept a cluster–reference match |

**Data-specific choices to revisit for new data:** the root-cell rule in `select_root_cell()` (step 01: the upper-left tip of the UMAP), and `SEGMENT_FRACTIONS` in `build_reference_profiles.m`.

## Requirements

- **R** ≥ 4.1: Seurat, SeuratWrappers, monocle3, dplyr, ggplot2, Matrix
- **Python** ≥ 3.9: see `requirements.txt` (numpy, pandas, scipy, anndata, palantir)
- **MATLAB** with the Statistics and Machine Learning Toolbox (`linkage`, `cluster`, `corr`, `zscore`)

## Verification

The MATLAB step and step 05 were checked on synthetic data against the original analysis code. They give identical gene clusters and assignment matrices, and correlation values agree to within 1e-15.

## License

Copyright (c) 2026 Soyeon Chun. All rights reserved.
