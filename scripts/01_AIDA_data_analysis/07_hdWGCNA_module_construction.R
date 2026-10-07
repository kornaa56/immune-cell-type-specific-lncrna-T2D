# 1. SET UP 

# LOAD LIBRARIES
library(Seurat)
library(ggplot2)
library(stringr)
library(dplyr)
library(tidyverse)
library(WGCNA)
library(hdWGCNA)
library(patchwork)

# CREATE FOLDERS 
if (!dir.exists("images/hdWGCNA")){
    dir.create("images/hdWGCNA", recursive = TRUE)
}

if (!dir.exists("WGCNA_results/Seurat_obj")){
    dir.create("WGCNA_results/Seurat_obj", recursive = TRUE)
}

# 2. CONSTRUCTION OF MODULES FOR T CELLS

if (!dir.exists("images/hdWGCNA/T_cells")){
    dir.create("images/hdWGCNA/T_cells", recursive = TRUE)
}

pbmc_s_T <- readRDS("AIDA_AnnData_v2/AIDA_seurat_obj_T_cells_an1_metacells.rds")

# Specify the gene expression matrix for co-expression network analysis for each cluster
cell_types <- unique(pbmc_s_T@meta.data$Annotation_Level3)
pbmc_s_T <- SetDatExpr(
  pbmc_s_T,
  group_name = cell_types, # the name of the group of interest in the group.by column
  use_metacells = TRUE,
  group.by='Annotation_Level3', # the metadata column containing the cell type info
  layer = 'data' 
)

# Test different soft powers
pbmc_s_T <- TestSoftPowers(
  pbmc_s_T,
  networkType = 'signed' 
)
plot_list <- PlotSoftPowers(pbmc_s_T)

w <- wrap_plots(plot_list, ncol=2)
print(w)

# Construct a co-expression network and group genes into modules 
pbmc_s_T <- ConstructNetwork(
  pbmc_s_T,
  soft_power = 7,
  tom_name = 'all_T_cells_sub', # name of the topoligical overlap matrix written to disk
  overwrite_tom = TRUE, 
  minModuleSize = 30,
 mergeCutHeight = 0.1
)

# Save a dendogram plot
png("images/hdWGCNA/T_cells/dendrogram_plot_T_cells_sub.png", 
    width = 8, height = 6, 
    units = "in", res = 300)
PlotDendrogram(pbmc_s_T)
dev.off()

# Compute module eigengenes for co-expression modules
pbmc_s_T <- ModuleEigengenes(pbmc_s_T, group.by.vars = "donor_id")

# Compute eigengene-based connectivity (kME) based on module eigengenes and the feature expression
exp_mat_dgc <- as(pbmc_s_T[["RNA"]]$data, "dgCMatrix")
pbmc_s_T[["WGCNA_data"]] <- CreateAssayObject(data = exp_mat_dgc)
DefaultAssay(pbmc_s_T) <- "WGCNA_data"

pbmc_s_T <- ModuleConnectivity(
  pbmc_s_T,
  group.by = 'Annotation_Level3', 
  group_name = cell_types,
  harmonized = TRUE)

saveRDS(pbmc_s_T , "WGCNA_results/Seurat_obj/AIDA_seurat_obj_T_all_cells_modules_sub.rds")


# 3. CONSTRUCTION OF MODULES FOR B CELLS

if (!dir.exists("images/hdWGCNA/B_cells")){
    dir.create("images/hdWGCNA/B_cells", recursive = TRUE)
}

pbmc_s_B <- readRDS("AIDA_AnnData_v2/AIDA_seurat_obj_B_cells_an1_metacells_sub.rds")

# Specify the gene expression matrix for co-expression network analysis for each cluster
cell_types <- unique(pbmc_s_B@meta.data$Annotation_Level3)
pbmc_s_B <- SetDatExpr(
  pbmc_s_B,
  group_name = cell_types, # the name of the group of interest in the group.by column
  use_metacells = TRUE,
  group.by='Annotation_Level3', # the metadata column containing the cell type info.
  assay = 'RNA', 
  layer = 'data' 
)

# Test different soft powers
pbmc_s_B <- TestSoftPowers(
  pbmc_s_B,
  networkType = 'signed' 
)
plot_list <- PlotSoftPowers(pbmc_s_B)

w <- wrap_plots(plot_list, ncol=2)
print(w)

# Construct a co-expression network and group genes into modules
pbmc_s_B <- ConstructNetwork(
  pbmc_s_B,
  soft_power = 9,
  tom_name = 'all_B_cells_sub',
  overwrite_tom = TRUE,
  minModuleSize = 30,
  mergeCutHeight = 0.1
)

# Save a dendogram plot
png("images/hdWGCNA/B_cells/dendrogram_plot_B_cells_sub.png", 
    width = 8, height = 6, 
    units = "in", res = 300)
PlotDendrogram(pbmc_s_B)
dev.off()

# Compute module eigengenes for co-expression modules
pbmc_s_B <- ModuleEigengenes(pbmc_s_B, group.by.vars = "donor_id")

# Compute eigengene-based connectivity (kME) based on module eigengenes and the feature expression
exp_mat_dgc <- as(pbmc_s_B[["RNA"]]$data, "dgCMatrix")
pbmc_s_B[["WGCNA_data"]] <- CreateAssayObject(data = exp_mat_dgc)
DefaultAssay(pbmc_s_B) <- "WGCNA_data"

pbmc_s_B <- hdWGCNA::ModuleConnectivity(
  pbmc_s_B,
  group.by = 'Annotation_Level3', 
  group_name = cell_types,
  harmonized = TRUE
)

saveRDS(pbmc_s_B, "WGCNA_results/Seurat_obj/AIDA_seurat_obj_B_all_cells_modules_sub.rds")

# 4. CONSTRUCTION OF MODULES FOR MONOCYTES

if (!dir.exists("images/hdWGCNA/Myeloid_cells")){
    dir.create("images/hdWGCNA/Myeloid_cells", recursive = TRUE)
}

pbmc_s_M <- readRDS("AIDA_AnnData_v2/AIDA_seurat_obj_Mono_cells_an1_metacells_sub.rds")

# Specify the gene expression matrix for co-expression network analysis for each cluster
cell_types <- c("CD14+_Monocyte", "CD16+_Monocyte")
pbmc_s_M <- SetDatExpr(
  pbmc_s_M,
  group_name = cell_types, # the name of the group of interest in the group.by column
  use_metacells = TRUE,
  group.by='Annotation_Level3', # the metadata column containing the cell type info
  assay = 'RNA', 
  layer = 'data' 
)

# Test different soft powers
pbmc_s_M <- TestSoftPowers(
  pbmc_s_M,
  networkType = 'signed' 
)
plot_list <- PlotSoftPowers(pbmc_s_M)

w <- wrap_plots(plot_list, ncol=2)
print(w)

# Construct a co-expression network and group genes into modules
pbmc_s_M <- ConstructNetwork(
  pbmc_s_M,
  soft_power = 7,
  tom_name = 'Monocytes_cells',
  overwrite_tom = TRUE,
  minModuleSize = 30,
  mergeCutHeight = 0.1
)

# Save a dendogram plot
png("images/hdWGCNA/Myeloid_cells/dendrogram_plot_Monocytes_sub.png", 
    width = 8, height = 6, 
    units = "in", res = 300)
PlotDendrogram(pbmc_s_M)
dev.off()

# Compute module eigengenes for co-expression modules
pbmc_s_M <- ModuleEigengenes(
 pbmc_s_M,
 group.by.vars = "donor_id")

# Compute eigengene-based connectivity (kME) based on module eigengenes and the feature expression
exp_mat_dgc <- as(pbmc_s_M[["RNA"]]$data, "dgCMatrix")
pbmc_s_M[["WGCNA_data"]] <- CreateAssayObject(data = exp_mat_dgc)
DefaultAssay(pbmc_s_M) <- "WGCNA_data"

pbmc_s_M <- ModuleConnectivity(
  pbmc_s_M,
  group.by = 'Annotation_Level3', 
  group_name =  cell_types,
  harmonized = TRUE)

saveRDS(pbmc_s_M, "WGCNA_results/Seurat_obj/AIDA_seurat_obj_Monocytes_modules.rds")

# 5. CONSTRUCTION OF MODULES FOR CONVENTIONAL DENDRITIC CELLS

if (!dir.exists("images/hdWGCNA/cDC")){
    dir.create("images/hdWGCNA/cDC", recursive = TRUE)
}

 pbmc_s_cDC <- readRDS("AIDA_AnnData_v2/AIDA_seurat_obj_cDC_cells_an1_metacells_sub.rds")


# Specify the gene expression matrix for co-expression network analysis for each cluster
cell_types <- c("cDC1", "cDC2")
pbmc_s_cDC <- SetDatExpr(
  pbmc_s_cDC,
  group_name = cell_types, # the name of the group of interest in the group.by column
  group.by='Annotation_Level3', # the metadata column containing the cell type info
  use_metacells = TRUE,
  assay = 'RNA', # using RNA assay
  layer = 'data' # using normalized data
)

# Test different soft powers
pbmc_s_cDC <- TestSoftPowers(
  pbmc_s_cDC,
  networkType = 'signed' 
)
plot_list <- PlotSoftPowers(pbmc_s_cDC)

w <- wrap_plots(plot_list, ncol=2)
print(w)

# Construct a co-expression network and group genes into modules
pbmc_s_cDC <- ConstructNetwork(
  pbmc_s_cDC,
  soft_power = 8,
  tom_name = 'cDC_cells',
  overwrite_tom = TRUE,
  minModuleSize = 30,
  mergeCutHeight = 0.1
)

# Save a dendogram plot
png("images/hdWGCNA/cDC/dendrogram_plot_cDC_sub.png", 
    width = 8, height = 6, 
    units = "in", res = 300)
PlotDendrogram(pbmc_s_cDC)
dev.off()

# Compute module eigengenes for co-expression modules
pbmc_s_cDC <- ModuleEigengenes(
 pbmc_s_cDC,
 group.by.vars = "donor_id")

# Compute eigengene-based connectivity (kME) based on module eigengenes and the feature expression
exp_mat_dgc <- as(pbmc_s_cDC[["RNA"]]$data, "dgCMatrix")
pbmc_s_cDC[["WGCNA_data"]] <- CreateAssayObject(data = exp_mat_dgc)
DefaultAssay(pbmc_s_cDC) <- "WGCNA_data"
cell_types <- c("cDC1", "cDC2")

pbmc_s_cDC <- ModuleConnectivity(
  pbmc_s_cDC,
  group.by = 'Annotation_Level3', 
  group_name =  cell_types,
  harmonized = TRUE)
saveRDS(pbmc_s_cDC, "WGCNA_results/Seurat_obj/AIDA_seurat_obj_cDC_modules.rds")

# 6. CONSTRUCTION OF MODULES FOR PLASMACYTOID DENDRITIC CELLS

if (!dir.exists("images/hdWGCNA/pDC")){
    dir.create("images/hdWGCNA/pDC", recursive = TRUE)
}

# Specify the gene expression matrix for co-expression network analysis for each cluster
 pbmc_s_pDC <- readRDS("AIDA_AnnData_v2/AIDA_seurat_obj_pDC_cells_an1_metacells_sub.rds")

cell_types <- c("DC_SIGLEC6hi", "pDC")
pbmc_s_pDC <- SetDatExpr(
  pbmc_s_pDC,
  group_name = cell_types, # the name of the group of interest in the group.by column
  group.by='Annotation_Level3', # the metadata column containing the cell type info
  use_metacells = TRUE,
  assay = 'RNA', # using RNA assay
  layer = 'data' # using normalized data
)

# Test different soft powers
pbmc_s_pDC <- TestSoftPowers(
  pbmc_s_pDC,
  networkType = 'signed' 
)

plot_list <- PlotSoftPowers(pbmc_s_pDC)

w <- wrap_plots(plot_list, ncol=2)
print(w)

# Construct a co-expression network and group genes into modules
pbmc_s_pDC <- ConstructNetwork(
  pbmc_s_pDC,
  soft_power = 8,
  tom_name = 'pDC_cells',
  overwrite_tom = TRUE,
  minModuleSize = 30,
  mergeCutHeight = 0.1
)

# Save a dendogram plot
png("images/hdWGCNA/pDC/dendrogram_plot_pDC_sub.png", 
    width = 8, height = 6, 
    units = "in", res = 300)
PlotDendrogram(pbmc_s_pDC)
dev.off()

# Compute module eigengenes for co-expression modules
pbmc_s_pDC <- ModuleEigengenes(
 pbmc_s_pDC,
 group.by.vars = "donor_id")


# Compute eigengene-based connectivity (kME) based on module eigengenes and the feature expression
exp_mat_dgc <- as(pbmc_s_pDC[["RNA"]]$data, "dgCMatrix")
pbmc_s_pDC[["WGCNA_data"]] <- CreateAssayObject(data = exp_mat_dgc)
DefaultAssay(pbmc_s_pDC) <- "WGCNA_data"
cell_types <- c("DC_SIGLEC6hi", "pDC")

pbmc_s_pDC <- ModuleConnectivity(
  pbmc_s_pDC,
  group.by = 'Annotation_Level3', 
  group_name =  cell_types,
  harmonized = TRUE)
saveRDS(pbmc_s_pDC, "WGCNA_results/Seurat_obj/AIDA_seurat_obj_pDC_modules.rds")

# 7. CONSTRUCTION OF MODULES FOR PLASMA CELLS

if (!dir.exists("images/hdWGCNA/Plasma_cell")){
    dir.create("images/hdWGCNA/Plasma_cell", recursive = TRUE)
}

pbmc_s_plasma <- readRDS("AIDA_AnnData_v2/AIDA_seurat_obj_plasma_cells_an1_metacells_sub.rds")

# Specify the gene expression matrix for co-expression network analysis for each cluster
cell_types <- c("Plasma_Cell")

pbmc_s_plasma <- SetDatExpr(
  pbmc_s_plasma,
  group_name = cell_types, # the name of the group of interest in the group.by column
  group.by='Annotation_Level3', # the metadata column containing the cell type info
  use_metacells = TRUE,
  assay = 'RNA', # using RNA assay
  layer = 'data' # using normalized data
)

# Test different soft powers
pbmc_s_plasma <- TestSoftPowers(
  pbmc_s_plasma,
  networkType = 'signed' 
)
plot_list <- PlotSoftPowers(pbmc_s_plasma)

w <- wrap_plots(plot_list, ncol=2)
print(w)

# Construct a co-expression network and group genes into modules
pbmc_s_plasma <- ConstructNetwork(
  pbmc_s_plasma,
  soft_power = 12,
  tom_name = 'plasma_cells',
  overwrite_tom = TRUE,
  minModuleSize = 30,
  mergeCutHeight = 0.1
)

# Save a dendogram plot
png("images/hdWGCNA/Plasma_cell/dendrogram_plot_plasma_sub.png", 
    width = 8, height = 6, 
    units = "in", res = 300)
PlotDendrogram(pbmc_s_plasma)
dev.off()

# Compute module eigengenes for co-expression modules
pbmc_s_plasma <- ModuleEigengenes(
 pbmc_s_plasma,
 group.by.vars = "donor_id")

# Compute eigengene-based connectivity (kME) based on module eigengenes and the feature expression
exp_mat_dgc <- as(pbmc_s_plasma[["RNA"]]$data, "dgCMatrix")
pbmc_s_plasma[["WGCNA_data"]] <- CreateAssayObject(data = exp_mat_dgc)
DefaultAssay(pbmc_s_plasma) <- "WGCNA_data"
cell_types <- c("Plasma_Cell")

pbmc_s_plasma <- ModuleConnectivity(
  pbmc_s_plasma,
  group.by = 'Annotation_Level3', 
  group_name =  cell_types,
  harmonized = TRUE)
saveRDS(pbmc_s_plasma, "WGCNA_results/Seurat_obj/AIDA_seurat_obj_plasma_modules.rds")

# 8. CONSTRUCTION OF MODULES FOR NK CELLS
if (!dir.exists("images/hdWGCNA/NK")){
    dir.create("images/hdWGCNA/NK", recursive = TRUE)
}

pbmc_s_nk <- readRDS("AIDA_AnnData_v2/AIDA_NK_subset_for_metacells_sub_an3.rds")

# Specify the gene expression matrix for co-expression network analysis for each cluster
cell_types <- c("CD16+_NK", "CD56+_NK")

pbmc_s_nk <- SetDatExpr(
  pbmc_s_nk,
  group_name = cell_types, # the name of the group of interest in the group.by column
  group.by='Annotation_Level3', # the metadata column containing the cell type info. 
  use_metacells = TRUE,
  assay = 'RNA', # using RNA assay
  layer = 'data' # using normalized data
)

# Test different soft powers
pbmc_s_nk <- TestSoftPowers(
  pbmc_s_nk,
  networkType = 'signed' 
)
plot_list <- PlotSoftPowers(pbmc_s_nk)

w <- wrap_plots(plot_list, ncol=2)
print(w)

# Construct a co-expression network and group genes into modules
pbmc_s_nk <- ConstructNetwork(
  pbmc_s_nk,
  soft_power = 7,
  tom_name = 'NK',
  overwrite_tom = TRUE,
  minModuleSize = 30,
  mergeCutHeight = 0.1
)

# Save a dendogram plot
png("images/hdWGCNA/NK/dendrogram_plot_NK_sub.png", 
    width = 8, height = 6, 
    units = "in", res = 300)
PlotDendrogram(pbmc_s_nk)
dev.off()

# Compute module eigengenes for co-expression modules
pbmc_s_nk <- ModuleEigengenes(
 pbmc_s_nk,
 group.by.vars = "donor_id")

# Compute eigengene-based connectivity (kME) based on module eigengenes and the feature expression
exp_mat_dgc <- as(pbmc_s_nk[["RNA"]]$data, "dgCMatrix")
pbmc_s_nk[["WGCNA_data"]] <- CreateAssayObject(data = exp_mat_dgc)
DefaultAssay(pbmc_s_nk) <- "WGCNA_data"
cell_types <- c("CD16+_NK", "CD56+_NK")

pbmc_s_nk <- ModuleConnectivity(
  pbmc_s_nk,
  group.by = 'Annotation_Level3', 
  group_name =  cell_types,
  harmonized = TRUE)
saveRDS(pbmc_s_nk, "WGCNA_results/Seurat_obj/AIDA_seurat_obj_NK_modules.rds")