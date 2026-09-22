# 1. SET UP 

# LOAD LIBRARIES
library(Seurat)
library(ggplot2)
library(stringr)
library(dplyr)
library(tidyverse)
library(WGCNA)
library(hdWGCNA)
library(BPCells)
library(patchwork)

# LOAD DATA AND FUNCTIONS

# Load the seurat object with AIDA data and normalization
pbmc_s <- readRDS("AIDA_AnnData_v2/9deda9ad-6a71-401e-b909-5263919d85f9.rds")
pbmc_s <- NormalizeData(pbmc_s)

donor_n_cells <- pbmc_s@meta.data %>% group_by(donor_id) %>%
                        summarize(n = n())
exclude_donors_vec <- donor_n_cells[donor_n_cells$n < 800, "donor_id"] %>%
                     pull(donor_id)

# Load gene metadata
gene_metadata <- read.csv("AIDA_AnnData_v2/9deda9ad-6a71-401e-b909-5263919d85f9.gene_metadata", 
                          sep = '\t', row.names = 1) 

# Load function for preprocessing
source("functions/hdWGCNA_create_metacells_function.R")

# 2. CONSTRUCT METACELLS FOR T CELLS
pbmc_s_T <- subset(x = pbmc_s, subset = !(donor_id %in% exclude_donors_vec) & 
                   (Annotation_Level3 %in% c("CD4+_T_cm", "CD4+_T_cyt", "CD4+_T_em", 
                   "CD4+_T_naive", "CD8+_T_GZMBhi", "CD8+_T_GZMKhi", "CD8+_T_naive",
                    "MAIT", "Treg", "gdT_GZMBhi", "gdT_GZMKhi")))

pbmc_s_T <- add_harmony_red(pbmc_s_T, var = "donor_id", cell_type_col = "Annotation_Level3", 
                   cell_type = "T")

filtered_genes <- select_detected_genes(pbmc_s_T, cell_type_col = "Annotation_Level3", 
                                        base_threshold = 0.1, small_group_size = 1000,
                                        small_group_threshold = 0.25)
pbmc_s_T  <- SetupForWGCNA(
  pbmc_s_T,
  features = filtered_genes,
  gene_select = "fraction",
  fraction = 0.1,
  group.by = "Annotation_Level3", 
  wgcna_name = "wgcna"
)

pbmc_s_T <- MetacellsByGroups(
  seurat_obj = pbmc_s_T,
  reduction = "harmony",
  mode = "average",
  group.by = "Annotation_Level3",
  k = 75,
  max_shared = 10,
  target_metacells = 1000,
  ident.group = "Annotation_Level3"
)

pbmc_s_T <- NormalizeMetacells(pbmc_s_T)
saveRDS(pbmc_s_T, "AIDA_AnnData_v2/AIDA_seurat_obj_T_cells_an1_metacells_sub.rds")

# 3. CONSTRUCT METACELLS FOR B CELLS
pbmc_s_B <- subset(x = pbmc_s, subset = !(donor_id %in% exclide_donors_vec) & (Annotation_Level3 %in% c("atypical_B", "memory_B_IGHMhi",
                                         "memory_B_IGHMlo", "naive_B")))

pbmc_s_B <- add_harmony_red(pbmc_s_B, var = "donor_id", cell_type_col = "Annotation_Level3", 
                   cell_type = "B")

filtered_genes <- select_detected_genes(pbmc_s_B, cell_type_col = "Annotation_Level3", 
                                        base_threshold = 0.1, small_group_size = 1000,
                                        small_group_threshold = 0.25)
pbmc_s_B  <- SetupForWGCNA(
  pbmc_s_B,
  features = filtered_genes,
  gene_select = "fraction",
  fraction = 0.1,
  group.by = "Annotation_Level3", 
  wgcna_name = "wgcna"
)

pbmc_s_B <- MetacellsByGroups(
  seurat_obj = pbmc_s_B,
  reduction = "harmony",
  mode = "average",
  group.by = "Annotation_Level3",
  k = 50,
  max_shared = 10,
  target_metacells = 800,
  ident.group = "Annotation_Level3"
)

pbmc_s_B <- NormalizeMetacells(pbmc_s_B)
saveRDS(pbmc_s_B, "AIDA_AnnData_v2/AIDA_seurat_obj_B_cells_an1_metacells_sub.rds")

## 4. CONSTRUCT METACELLS FOR MONOCYTES
pbmc_s_M <- subset(x = pbmc_s, subset = !(donor_id %in% exclide_donors_vec) & (Annotation_Level3 %in% c("CD14+_Monocyte","CD16+_Monocyte")))

pbmc_s_M <- add_harmony_red(pbmc_s_M, var = "donor_id", cell_type_col = "Annotation_Level3", 
                   cell_type = "Mono")
filtered_genes <- select_detected_genes(pbmc_s_M, cell_type_col = "Annotation_Level3", 
                                        base_threshold = 0.1, small_group_size = 2000,
                                        small_group_threshold = 0.2)
pbmc_s_M  <- SetupForWGCNA(
  pbmc_s_M,
  features = filtered_genes,
  gene_select = "fraction",
  fraction = 0.1,
  group.by = "Annotation_Level3", 
  wgcna_name = "wgcna"
)

pbmc_s_M <- MetacellsByGroups(
  seurat_obj = pbmc_s_M,
  reduction = "harmony",
  mode = "average",
  group.by = "Annotation_Level3",
  k = 75,
  max_shared = 10,
  target_metacells = 2500,
  ident.group = "Annotation_Level3"
)

pbmc_s_M <- NormalizeMetacells(pbmc_s_M)
saveRDS(pbmc_s_M, "AIDA_AnnData_v2/AIDA_seurat_obj_Mono_cells_an1_metacells_sub.rds")

## 4. CONSTRUCT METACELLS FOR CONVENTIONAL DENDRITIC CELLS
pbmc_s_cDC <- subset(x = pbmc_s, subset = !(donor_id %in% exclide_donors_vec) & (Annotation_Level3 %in% c("cDC1","cDC2")))
pbmc_s_cDC <- add_harmony_red(pbmc_s_cDC, var = "donor_id", cell_type_col = "Annotation_Level3", 
                   cell_type = "cDC")

filtered_genes <- select_detected_genes(pbmc_s_cDC, cell_type_col = "Annotation_Level3", 
                                        base_threshold = 0.1, small_group_size = 2000,
                                        small_group_threshold = 0.2)

pbmc_s_cDC  <- SetupForWGCNA(
  pbmc_s_cDC,
  features = filtered_genes,
  gene_select = "fraction",
  fraction = 0.1,
  group.by = "Annotation_Level3", 
)

pbmc_s_cDC <- MetacellsByGroups(
  seurat_obj = pbmc_s_cDC,
  reduction = "harmony",
  mode = "average",
  group.by = "Annotation_Level3",
  k = 25,
  max_shared = 10,
  ident.group = "Annotation_Level3"
)

pbmc_s_cDC <- NormalizeMetacells(pbmc_s_cDC)
saveRDS(pbmc_s_cDC, "AIDA_AnnData_v2/AIDA_seurat_obj_cDC_cells_an1_metacells_sub.rds")

## 4. CONSTRUCT METACELLS FOR PLASMACYTOID DENDRITIC CELLS
pbmc_s_pDC <- subset(x = pbmc_s, subset = !(donor_id %in% exclide_donors_vec) & (Annotation_Level3 %in% c("DC_SIGLEC6hi","pDC")))

pbmc_s_pDC <- add_harmony_red(pbmc_s_pDC, var = "donor_id", cell_type_col = "Annotation_Level3", 
                   cell_type = "pDC")

filtered_genes <- select_detected_genes(pbmc_s_pDC, cell_type_col = "Annotation_Level3", 
                                        base_threshold = 0.1, small_group_size = 2000,
                                        small_group_threshold = 0.2)
pbmc_s_pDC  <- SetupForWGCNA(
  pbmc_s_pDC,
  features = filtered_genes,
  gene_select = "fraction",
  fraction = 0.1,
  group.by = "Annotation_Level3", 
  wgcna_name = "wgcna"
)

pbmc_s_pDC <- MetacellsByGroups(
  seurat_obj = pbmc_s_pDC,
  reduction = "harmony",
  mode = "average",
  group.by = "Annotation_Level3",
  k = 25,
  max_shared = 10,
  target_metacells = 500,
  ident.group = "Annotation_Level3"
)

pbmc_s_pDC <- NormalizeMetacells(pbmc_s_pDC)
saveRDS(pbmc_s_pDC, "AIDA_AnnData_v2/AIDA_seurat_obj_pDC_cells_an1_metacells_sub.rds")

## 4. CONSTRUCT METACELLS FOR PLASMA CELLS
pbmc_s_plasma <- subset(x = pbmc_s, subset = !(donor_id %in% exclide_donors_vec) & (Annotation_Level1 %in% c("Plasma_Cell")))

pbmc_s_plasma <- add_harmony_red(pbmc_s_plasma, var = "donor_id", cell_type_col = "Annotation_Level3", 
                   cell_type = "plasma")

filtered_genes <- select_detected_genes(pbmc_s_plasma, cell_type_col = "Annotation_Level3", 
                                        base_threshold = 0.1, small_group_size = 2000,
                                        small_group_threshold = 0.2)
pbmc_s_plasma  <- SetupForWGCNA(
  pbmc_s_plasma,
  features = filtered_genes,
  gene_select = "fraction",
  fraction = 0.1,
  group.by = "Annotation_Level3", 
  wgcna_name = "wgcna"
)

pbmc_s_plasma <- MetacellsByGroups(
  seurat_obj = pbmc_s_plasma,
  reduction = "harmony",
  mode = "average",
  group.by = "Annotation_Level3",
  k = 25,
  max_shared = 10,
  target_metacells = 500,
  ident.group = "Annotation_Level3"
)

pbmc_s_plasma <- NormalizeMetacells(pbmc_s_plasma)
saveRDS(pbmc_s_plasma, "AIDA_AnnData_v2/AIDA_seurat_obj_plasma_cells_an1_metacells_sub.rds")

## 5. CONSTRUCT METACELLS FOR NK CELLS
pbmc_s_NK <- subset(x = pbmc_s, subset = !(donor_id %in% exclide_donors_vec) & (Annotation_Level3 %in% c("CD16+_NK", "CD56+_NK")))
pbmc_s_NK <- add_harmony_red(pbmc_s_NK, var = "donor_id", cell_type_col = "Annotation_Level3", 
                   cell_type = "NK")
pbmc_s_NK <- readRDS("AIDA_AnnData_v2/AIDA_NK_subset_for_metacells_sub_an3.rds")
filtered_genes <- select_detected_genes(pbmc_s_NK, cell_type_col = "Annotation_Level3", 
                                        base_threshold = 0.1, small_group_size = 2000,
                                        small_group_threshold = 0.2)
pbmc_s_NK  <- SetupForWGCNA(
  pbmc_s_NK,
  features = filtered_genes,
  gene_select = "fraction",
  fraction = 0.1,
  group.by = "Annotation_Level3",  
  wgcna_name = "wgcna"
)

pbmc_s_NK <- MetacellsByGroups(
  seurat_obj = pbmc_s_NK,
  reduction = "harmony",
  mode = "average",
  group.by = "Annotation_Level3",
  k = 50,
  max_shared = 10,
  target_metacells = 3000,
  ident.group = "Annotation_Level3"
)

pbmc_s_NK <- NormalizeMetacells(pbmc_s_NK)
saveRDS(pbmc_s_NK, "AIDA_AnnData_v2/AIDA_NK_subset_for_metacells_sub_an3.rds")