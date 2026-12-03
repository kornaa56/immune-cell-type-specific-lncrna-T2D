# Marker long non-coding RNAs in the immune system in type 2 diabetes (Master's thesis)

## Introduction

This repository contains an analysis pipeline for identifying cell-type-specific marker lncRNAs in immune cells, generating functional hypotheses for them, and assessing their expression changes in immune cells in type 2 diabetes (T2D).

## Overview

T2D is accompanied by chronic low-grade inflammation. It is known that lncRNAs play a huge role in immune cell functions, some of them change their expression in T2D. However, most studies of lncRNA expression in T2D use total PBMC/leukocyte RNA, which cannot resolve whether a change is cell-type-specific or reflects a shift in cell composition. This project uses single-cell RNA-seq (scRNA-seq) to:

1. **Identify marker lncRNAs** with elevated expression in one or several immune cell types of healthy donors using differential expression analysis.
2. **Generate functional hypotheses** for these lncRNAs via high-dimensional weighted gene co-expression network analysis (hdWGCNA), linking lncRNA modules to mRNA modules and cell functions. 
3. **Assess their importance for T2D prediction** using an interpretable Random Forest model (RF) on pseudobulk samples (donor × cell type).
4. **Test differential expression** of marker lncRNAs between T2D patients and healthy donors within each cell type, to identify which marker lncRNAs change expression in T2D and in which cell context.

## Pipeline

| Step | Scripts | Description |
|------|---------|-------------|
| **Data conversion (healthy donors)** | `scripts/01_AIDA_data_analysis/01–02` | Convert healthy donor scRNA-seq (AIDA dataset) to Seurat |
| **Identification of marker lncRNAs using differential expression analysis (healthy donors)** | `scripts/01_AIDA_data_analysis/03–05` | Limma DE at annotation levels 1 and 3, DE result summaries |
| **Functional annotation of marker lncRNAs (healthy donors)** | `scripts/01_AIDA_data_analysis/06–08` | Metacell construction, hdWGCNA module construction, module functional annotation using over-representation analysis (ORA) with GO:BP terms |
| **QC & annotation of scRNA-seq data (T2D donors)** | `scripts/02_T2D_qc_annotation/01–10` | DoubletFinder, QC within each cell type, platelet QC, integration, SingleR annotation, subclustering, final annotation; QC and annotation followed the [AIDA Phase 1 pipeline](https://github.com/prabhakarlab/AIDA_Phase1) to keep cell-type labels consistent with healthy AIDA donors |
| **Pseudobulk + RF (T2D + healthy donors)**  | `scripts/03_T2D_data_analysis/01–03` | Merge T2D and control donors, donor-level train/test split, Boruta feature selection, RF tuning and evaluation, Gini / permutation / SHAP importance |
| **Differential expression** | `scripts/03_T2D_data_analysis/04_DESeq_T2D.R` | Per-cell-type DESeq2 analysis (T2D vs normal), DEG visualization |

## Environment

| Language | Version | Key packages |
|----------|---------|--------------|
| R | ≥ 4.3 | Seurat, limma, DESeq2, WGCNA, hdWGCNA, DoubletFinder, SingleR, RCA, clusterProfiler, org.Hs.eg.db, tidyverse, ggplot2, pheatmap, patchwork, cowplot |
| Python | ≥ 3.9 | scanpy, anndata, scikit-learn, boruta, shap (0.47.2), numpy, pandas, matplotlib, seaborn |

## Results (summary)

**1. Marker lncRNAs.** In total, 53 cell-type-specific marker lncRNAs were identified for 20 immune cell types in healthy donors (AIDA dataset) (Fig. 1). A lncRNA was considered a marker if it had elevated expression in one or a few cell types compared with other cell types, 
and was detected in ≥50% of cells and >70% of donors of that cell type.
![Common dotplot for all marker lncRNAs](images/common_dotplot_an3_all_mark_lncrna.png)
*Fig. 1. Expression marker lncRNAs across cell types.*

**2. Functional hypotheses of marker lncRNAs.** hdWGCNA modules built on metacells linked marker lncRNAs to mRNA modules in their specific cell types; for lncRNAs with reliable eigengene-based connectivity (kME > 0.4) to their modules, GO enrichment (ORA) of module genes was performed. Additionally, as an independent check, Spearman correlation was computed between each marker lncRNA and all other genes within metacells of the cell types where the lncRNA is a marker; GO enrichment (ORA) was then run on genes with rho > 0.5 (Bonferroni-adjusted p < 0.05) (Table 1).

*Table. 1. Marker lncRNAs functional annotation.*
|lncRNA|Elevated expression in|Module GO (GO:BP)|Correlated genes (GO:BP)|
|-|-|-|-|
|PELATON|CD16+ Monocyte|leukocyte migration, actin filament-based process, adaptive immune response| actin filament-based process, actin cytoskeleton organization, cell-cell adhesion|
|LINC02432|CD16+ Monocyte|leukocyte migration, actin filament-based process, adaptive immune response|tumor necrosis factor superfamily cytokine production, myeloid leukocyte activation, leukocyte-mediated immunity|
|ENSG00000257764|CD14+ Monocyte|defense response to bacterium, inflammatory response, antimicrobial humoral response|n.s. (no significant terms)|
|MIR23AHG|CD14+ Monocyte|inflammatory response, response to lipid, regulation of cell migration| response to lipid, inflammatory response, response to molecule of bacterial origin|
|LINC02812|pDC|protein targeting ER, response to endoplasmic reticulum stress, cytokine production|n.s.|
|LINC00996|pDC|protein targeting ER, response to endoplasmic reticulum stress, cytokine production|n.s.|
|GAS5|CD4+ T naive, CD8+ T naive|cytoplasmic translation, ribosome biogenesis, ribosome assembly| cytoplasmic translation|
|SNHG29|CD4+ T naive, CD8+ T naive|cytoplasmic translation, ribosome biogenesis, ribosome assembly| cytoplasmic translation, ribosome biogenesis, rRNA processing|
|PRKCQ-AS1|CD4+ T cm, CD4+ T naive, CD8+ T naive|cytoplasmic translation, ribosome biogenesis, ribosome assembly|cytoplasmic translation|
|DANCR|Plasma cells|cytoplasmic translation, oxidative phosphorylation, proton motive force-driven ATP synthesis| cytoplasmic translation, oxidative phosphorylation, proton-transmembrane transport|

**3. Importance of marker lncRNAs for T2D prediction.** Boruta (using RF model) selected 18 informative marker lncRNAs from the initial feature set. Random Forest (tuned via GroupKFold by batch) reached test AUC ≈ 0.957. LINC01220 was consistently the top feature by Gini importance, permutation importance, and SHAP (Fig. 2-5).

![Gini imoprtance plot](images/gini_importances.png)
*Fig. 2. Gini importance for RF model features.*

![Permutation imoprtance plot](images/perm_importances.png)
*Fig. 3. Permutation importance for RF model features.*

 LINC01138 was the second most important by SHAP and was notably relevant in naive CD4+/CD8+ T cells (Fig. 4-5).

![SHAP combined plot](images/shap_combined.png)
*Fig. 4. Top 10 most important features ranked by mean absolute SHAP value.*

![SHAP across cell types](images/shap_importance_across_cell_type.png)
*Fig. 5. SHAP values of 10 most important features across cell types.*

Low expression of LINC01220 and LINC01138 shifted predictions toward T2D, while high expression shifted them toward healthy donors.

**4. Differential expression.** Per-cell-type DESeq2 (T2D vs healthy, within each cell 
type) identified marker lncRNAs whose expression changes in T2D in a cell-type-resolved 
manner. DE results are not expected to match the RF ranking: lowly expressed genes were 
filtered out within each cell type, so an RF-informative lncRNA may not pass the 
expression filter in every cell type. LINC01220 was downregulated in T2D in CD14+ and 
CD16+ monocytes, CD16+ NK cells, naive CD4+ T cells, and central memory CD4+ T cells; LINC01138 
was downregulated in all analyzed T and B cell types except gdT GZMKhi, CD4+ T cyt, and 
CD8+ T GZMBhi; and ENSG00000257764 — previously linked to inflammatory and antimicrobial 
responses (Table 1) — was downregulated in CD14+ and CD16+ monocytes. DEGs were defined 
as \|log2FC\| > 0.5 and adjusted p < 0.01 (Fig. 6).

![Volcano plots](images/volcano_plot_all_types.png)
*Fig. 6. Volcano plots with DESeq2 results for each cell type.*

