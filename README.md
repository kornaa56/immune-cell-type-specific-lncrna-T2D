# Marker long non-coding RNAs in the immune system in type 2 diabetes (Master's thesis)

## Introduction

Analysis pipeline for identifying cell-type-specific marker lncRNAs in immune cells, generating functional hypotheses for them, and assessing their expression changes in immune cells in type 2 diabetes (T2D).

## Overview

T2D is accompanied by chronic low-grade inflammation. It's known that lncRNAs play a huge role in immune cells functions, some of them changes their expression in T2D. But most studies of lncRNA expression in T2D use total PBMC/leukocyte RNA, which cannot resolve whether a change is cell-type-specific or reflects a shift in cell composition. This project uses single-cell RNA-seq (scRNA-seq) to:

1. **Identify marker lncRNAs** with elevated expression in one or several immune cell types of healthy donors.
2. **Generate functional hypotheses** for these lncRNAs via high-dimensional weighted gene co-expression network analysis (hdWGCNA), linking lncRNA modules to mRNA modules and cell functions. 
3. **Assess their importance for T2D prediction** using an interpretable Random Forest model on pseudobulk samples (donor × cell type).
4. **Test differential expression** of marker lncRNAs between T2D patients and healthy donors, per cell type, to separate systemic from cell-type-specific changes.

## Pipeline

| Step | Scripts | Description |
|------|---------|-------------|
| **Data converion (healthy donors)** | `scripts/01_AIDA_data_analysis/01–02` | Convert healthy donor's scRNA-seq (AIDA dataset) to Seurat |
| **Identification marker lncRNAs using differential expression analysis (healthy donors)** | `scripts/02_T2D_qc_annotation/03–05` | Limma DE at annotation levels 1 and 3, DE result summaries |
| **Marker lncRNAs functional annotation (healthy donors)** | `scripts/01_AIDA_data_analysis/06–08` | Metacell construction, hdWGCNA module construction, module functional annotation using ORA with GO:BP terms |
| **QC & annotation scRNA-seq data (T2D donors)** | `scripts/02_T2D_qc_annotation/01–10` | DoubletFinder, QC within each cell type, platelet QC, integration, SingleR annotation, subclustering, final annotation |
| **Pseudobulk + RF (T2D + healthy donors)**  | `scripts/03_T2D_data_analysis/01–03` | Merge T2D and control donors, donor-level train/test split, Boruta feature selection, RF tuning and evaluation, Gini / permutation / SHAP importance |
| **Differential expression** | `scripts/03_T2D_data_analysis/04_DESeq_T2D.R` | Per-cell-type DESeq2 analysis (T2D vs normal), DEG visualization |

