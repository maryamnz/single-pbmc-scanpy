# Single-Cell RNA-seq Analysis with Scanpy

## Overview

This project implements a reproducible single-cell RNA-seq analysis workflow using Scanpy and a public PBMC3k dataset.

The analysis includes quality control, normalization, highly variable gene selection, dimensionality reduction, neighborhood graph construction, UMAP visualization, Leiden clustering, marker-gene analysis, and cell-type annotation.

The workflow was developed and executed on a Linux HPC environment using Conda.

## Dataset

The analysis uses the public PBMC3k peripheral blood mononuclear cell dataset available through Scanpy.

The starting dataset contains:

- 2,700 cells
- 32,738 genes

After quality-control filtering, 2,689 cells were retained.

## Workflow

The analysis proceeds through the following steps:

1. Quality-control assessment and filtering
2. Total-count normalization and log transformation
3. Selection of 2,000 highly variable genes
4. Scaling and principal component analysis
5. Construction of a nearest-neighbor graph
6. UMAP dimensionality reduction
7. Leiden clustering
8. Cluster-specific marker-gene analysis
9. Cell-type annotation
10. Cell-type abundance summary

## Quality Control

Quality-control metrics included:

- number of detected genes per cell
- total counts per cell
- mitochondrial read percentage

Cells were retained using the following thresholds:

- at least 200 detected genes
- fewer than 2,500 detected genes
- less than 10% mitochondrial counts

A total of 11 cells were removed during QC.

## Cell-Type Annotation

Cell types were assigned based on cluster-specific marker genes and expression patterns across known immune-cell markers.

The final annotated populations were:

| Cell type | Cells | Percent |
|---|---:|---:|
| T cells | 630 | 23.43 |
| CD4 / memory T cells | 506 | 18.82 |
| Classical monocytes | 476 | 17.70 |
| Cytotoxic T cells | 356 | 13.24 |
| B cells | 349 | 12.98 |
| FCGR3A+ monocytes | 175 | 6.51 |
| NK cells | 150 | 5.58 |
| Dendritic cells | 34 | 1.26 |
| Platelets | 13 | 0.48 |

## Repository Structure

```text
.
├── README.md
├── environment.yml
├── .gitignore
├── figures/
├── results/
└── scripts/
    ├── 01_qc.py
    ├── 02_normalization.py
    ├── 03_hvg.py
    ├── 04_pca.py
    ├── 05_neighbors_umap.py
    ├── 06_leiden.py
    ├── 07_marker_genes.py
    ├── 08_marker_dotplot.py
    ├── 09_celltype_annotation.py
    └── 10_celltype_summary.py
