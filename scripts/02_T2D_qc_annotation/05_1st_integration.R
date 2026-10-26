# Adapted from AIDA Phase 1 (Prabhakar lab)
# https://github.com/prabhakarlab/AIDA_Phase1
# License: not specified (see repo); used for academic research only.
# Publication: Kock et al. (2025). Asian diversity in human immune cells.
#              Cell, 188(8), 2288-2306.e24.
#              https://doi.org/10.1016/j.cell.2025.02.017
# Modifications: rewritten for T2D dataset; Harmony integration was used instead of RPCA


# 1st-round integration for a T2D cell type subset (B cells, T_NK cells, pDC_Myeloid) 
# and 2nd  for 1) CD4+ T cells, dnT  and 2) CD8+ T cells, NK, ILC:
#   1. Load Seurat object (after QC2) for a given cell type
#   2. Filter genes expressed in < 0.1% of cells
#   3. Normalize data
#   4. Integrate batches with Harmony or RPCA
#   5. Cluster and compute UMAP; save diagnostic plots
# Output: integrated RDS + UMAP plots (by batch and split by batch).
# 1. SET UP

# LOAD LIBRARIES
library(tidyverse)
library(Seurat)
library(patchwork)
library(ggplot2)

# SET UP PATHS AND PARAMETERS
dir_plot <- "2D_dataset/05_Platelet_QC/Plots_integration_1"
dir_rds <- "T2D_dataset/05_Platelet_QC/RDS_integrated_1"
rdsdir <- "T2D_dataset/05_Platelet_QC/RDS"

check.labels <- "batch"
batch_varibale <- "batch"
donor_labels <- "orig.ident"
name_cell_type <- "B"
ob_path <- "T2D_dataset/05_Platelet_QC/RDS/Seu_ob_DM2_10_B_after_QC2.rds"

if (!dir.exists(dir_plot)) {
    dir.create(dir_plot, recursive = TRUE)}

if (!dir.exists(dir_rds)) {
    dir.create(dir_rds, recursive = TRUE)}

if (!dir.exists(dir_rds)) {
    dir.create(dir_rds, recursive = TRUE)}

# LOAD FUNCTIONS
source("functions/1st_integration_functions.R")

# LOAD SEURAT OBJECT
seurat_subset <- readRDS(ob_path)

# 2. INTEGRATION
# Filter out genes expressed in less than 0.1% of cells
vec_cells_per_gene <- rowSums(LayerData(seurat_subset, assay = "RNA", layer = "counts") > 0)
vec_genes_to_keep <- names(vec_cells_per_gene)[which(vec_cells_per_gene >= dim(seurat_subset)[2]*0.001)]
seurat_subset <- seurat_subset[vec_genes_to_keep, ]
seurat_subset <- NormalizeData(seurat_subset, normalization.method = "LogNormalize", scale.factor = 10000)

if (name_cell_type %in% c("B", "pDC_Myeloid")){
rds.integrated <- integration.Harmony(seurat_subset, dir_rds, name_cell_type)
rds.integrated <- integration.Harmony.UMAP(rds.integrated, dir_plot, batch_varibale, name_cell_type, nPC.parameter=NULL, res= 0.5)
} else {
    rds.integrated <- integration.RPCA(seurat_subset, batch_varibale, dir_rds, name_cell_type)
    rds.integrated = integration.RPCA.UMAP(rds.integrated, dir_plot, batch_varibale, name_cell_type)
}

