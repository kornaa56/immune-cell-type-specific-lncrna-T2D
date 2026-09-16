# 1. SET UP 

# LOAD LIBRARIES
library(Seurat)
library(ggplot2)
library(stringr)
library(dplyr)
library(edgeR)
library(tidyverse)

# CREATE FOLDERS 
if (!dir.exists("images")){
    dir.create("images")
}

if (!dir.exists("edgeR")){
    dir.create("edgeR")
}


# LOAD DATA AND FUNCTIONS
pbmc_s <- readRDS("AIDA_AnnData_v2/9deda9ad-6a71-401e-b909-5263919d85f9.rds")
gene_metadata <- read.csv("AIDA_AnnData_v2/9deda9ad-6a71-401e-b909-5263919d85f9.gene_metadata", sep = '\t', row.names = 1) 


# Load function for preprocessing
source("functions/Dif_exp_limma_functions.R")


# Exclude donor with fewer then 800 cells
donor_n_cells <- pbmc_s@meta.data %>%
                group_by(donor_id) %>%
                summarize(n = n())                     
exclude_donors_vec <- donor_n_cells[donor_n_cells$n < 800, "donor_id"] %>%
                      pull(donor_id) 
pbmc_s_filter <- subset(pbmc_s,  
                       subset = !(donor_id %in% exclude_donors_vec))


# 2. DGE ANALYSIS FOR B CELLS

# Сreate subset object with B cells data
pbmc_s_B <- subset(x = pbmc_s_filter, subset = Annotation_Level1 == "B")
saveRDS(pbmc_s_B, "AIDA_AnnData_v2/9deda9ad-6a71-401e-b909-5263919d85f9_an1_B_cells.rds")

# Сreate object with pseudobulk samples
y_B <- Seurat2PB(pbmc_s_B, sample = "donor_id", cluster = "Annotation_Level3")

# Preparation of pseudobulk data for limma::lmFit()
prep_res_B <- prep_dge_limma(y_B, gene_metadata, folder_pictures = "images/DE_res_B_an_3", name_voom_plot = "voom_plot_Bcells",
                     tresh_lib_size = 35000, min_count_other_genes = 10, min_count_lncRNA = 4)

# Differential gene analysis for lncRNA genes and other genes
dge_lists_B <- dge_analysis(prep_res_B, gene_metadata, not_only_lncRNA = TRUE, logFC_tresh = 0.5)


saveRDS(dge_lists_B[["lncRNA"]], file = "edgeR/y_B_limma_res_list3_5.rds")
saveRDS(dge_lists_B[["others"]], file = "edgeR/y_B_limma_res_list_other_genes.rds")


# 3. DGE ANALYSIS FOR T CELLS

# Сreate subset object with T cells data
pbmc_s_T <- subset(x = pbmc_s_filter, subset = Annotation_Level1 == "T")
saveRDS(pbmc_s_T, "AIDA_AnnData_v2/9deda9ad-6a71-401e-b909-5263919d85f9_an1_T_cells.rds")

# Сreate object with pseudobulk samples
y_T <- Seurat2PB(pbmc_s_T, sample="donor_id", cluster="Annotation_Level3")

# Preparation of pseudobulk data for limma::lmFit()
prep_res_T <- prep_dge_limma(y_T, gene_metadata, folder_pictures="images/DE_res_T_an_3", name_voom_plot="voom_plot_Tcells",
                     tresh_lib_size=5e4, min_count_other_genes=10, min_count_lncRNA=8)

# Differential gene analysis for lncRNA genes and other genes
dge_lists_T <- dge_analysis(prep_res_T, gene_metadata, not_only_lncRNA = TRUE, logFC_tresh = 0.5)


saveRDS(dge_lists_T[["lncRNA"]], file = "edgeR/y_T_limma_res_list.rds")
saveRDS(dge_lists_T[["others"]], file = "edgeR/y_T_limma_res_list_other_genes.rds")


# 4. DGE ANALYSIS FOR MYELOID CELLS

# Сreate subset object with Myeloid cells data
pbmc_s_M <- subset(x = pbmc_s_filter, subset = Annotation_Level1 == "Myeloid")
saveRDS(pbmc_s_M, "AIDA_AnnData_v2/9deda9ad-6a71-401e-b909-5263919d85f9_an1_Myeloid_cells.rds")

# Сreate object with pseudobulk samples
y_M <- Seurat2PB(pbmc_s_M, sample="donor_id", cluster="Annotation_Level3")

# Preparation of pseudobulk data for limma::lmFit()
prep_res_M <- prep_dge_limma(y_M, gene_metadata, folder_pictures="images/DE_res_Myeloid_an_3", name_voom_plot="voom_plot_Mcells",
                     tresh_lib_size=5e4, min_count_other_genes=10, min_count_lncRNA=8)

# Differential gene analysis for lncRNA genes and other genes
dge_lists_M <- dge_analysis(prep_res_M, gene_metadata, not_only_lncRNA = TRUE, logFC_tresh = 0.5)


saveRDS(dge_lists_M[["lncRNA"]], file = "edgeR/y_Myeloid_limma_res_list.rds")
saveRDS(dge_lists_M[["others"]], file = "edgeR/y_Myeloid_limma_res_list_other_genes.rds")


# 4. DGE ANALYSIS FOR NK CELLS

# Сreate subset object with NK cells data
pbmc_s_N <- subset(x = pbmc_s_filter, subset = Annotation_Level1 == "NK")
saveRDS(pbmc_s_N , "AIDA_AnnData_v2/9deda9ad-6a71-401e-b909-5263919d85f9_an1_NK_cells.rds")

# Сreate object with pseudobulk samples
y_N <- Seurat2PB(pbmc_s_N, sample="donor_id", cluster="Annotation_Level3")

# Preparation of pseudobulk data for limma::lmFit()
prep_res_N <- prep_dge_limma(y_N, gene_metadata, folder_pictures="images/DE_res_NK_an_3", name_voom_plot="voom_plot_NKcells",
                     tresh_lib_size=43000, min_count_other_genes=10, min_count_lncRNA=7)

# Differential gene analysis for lncRNA genes and other genes
dge_lists_N <- dge_analysis(prep_res_N, gene_metadata, not_only_lncRNA = TRUE, logFC_tresh = 0.5)


saveRDS(dge_lists_N[["lncRNA"]], file = "edgeR/y_NK_limma_res_list.rds")
saveRDS(dge_lists_N[["others"]], file = "edgeR/y_NK_limma_res_list_other_genes.rds")


# 4. DGE ANALYSIS FOR DENDRITIC CELLS

# Сreate subset object with Dendritic cells data
pbmc_s_D <- subset(x = pbmc_s_filter, subset = Annotation_Level1 == "DC")
saveRDS(pbmc_s_D , "AIDA_AnnData_v2/9deda9ad-6a71-401e-b909-5263919d85f9_an1_DC_cells.rds")

# Сreate object with pseudobulk samples
y_D <- Seurat2PB(pbmc_s_D, sample="donor_id", cluster="Annotation_Level3")
# Preparation of pseudobulk data for limma::lmFit()
prep_res_D <- prep_dge_limma(y_D, gene_metadata, folder_pictures="images/DE_res_DC_an_3", name_voom_plot="voom_plot_DC",
                     tresh_lib_size=2e4, min_count_other_genes=10, min_count_lncRNA=4,
                     min_total_count_other_genes=1000, min_total_count_lncRNA=100)

# Differential gene analysis for lncRNA genes and other genes
dge_lists_D <- dge_analysis(prep_res_D, gene_metadata, not_only_lncRNA = TRUE, logFC_tresh = 0.5)


saveRDS(dge_lists_D[["lncRNA"]], file = "edgeR/y_DC_limma_res_list.rds")
saveRDS(dge_lists_D[["others"]], file = "edgeR/y_DC_limma_res_list_other_genes.rds")