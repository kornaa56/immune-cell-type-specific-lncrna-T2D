# 1. SET UP 

# LOAD LIBRARIES
library(Seurat)
library(ggplot2)
library(stringr)
library(dplyr)
library(edgeR)
library(tidyverse)

# CREATE FOLDERS
# CREATE FOLDERS 
if (!dir.exists("images")){
    dir.create("images")
}

if (!dir.exists("edgeR")){
    dir.create("edgeR")
}

# LOAD DATA AND FUNCTIONS

# Load the seurat object with AIDA data
pbmc_s <- readRDS("AIDA_AnnData_v2/9deda9ad-6a71-401e-b909-5263919d85f9.rds")

# Exclude donors that have fewer than 800 cells
donor_n_cells <- pbmc_s@meta.data %>% 
                 group_by(donor_id) %>% 
                 summarize(n = n())
exclude_donors_vec <- donor_n_cells[donor_n_cells$n < 800, "donor_id"] %>%
                      pull(donor_id) 
pbmc_s_filter <- subset(pbmc_s,  
                       subset = !(donor_id %in% exclude_donors_vec))


# Load gene metadata
gene_metadata <- read.csv("AIDA_AnnData_v2/9deda9ad-6a71-401e-b909-5263919d85f9.gene_metadata", sep = '\t', row.names = 1) 

# Load function for preprocessing
source("functions/Dif_exp_limma_functions.R")

# 2. DIFFERENTIAL GENE EXPRESSION ANALYSIS FOR THE 1ST ANNOTATION LEVEL 

# Create object with pseudobulk samples
y <- Seurat2PB(pbmc_s_filter, sample="donor_id", cluster="Annotation_Level1")

# Preparation of pseudobulk data for limma::lmFit()
prep_res <- prep_dge_limma(y, gene_metadata, folder_pictures="images/DE_res_an1",
                         name_voom_plot="voom_plot_an_level1_2",tresh_lib_size=3e4, 
                         min_count_other_genes=10, min_count_lncRNA=8,min_total_count_other_genes=1000, 
                         min_total_count_lncRNA=1000, min_prop=0.7)

#Differential gene analysis for lncRNA genes and other genes
dge_lists <- dge_analysis(prep_res, gene_metadata, not_only_lncRNA = FALSE, logFC_tresh = 0.5)

saveRDS(dge_lists[["lncRNA"]], file = "edgeR/y_an1_limma_res_list_2.rds")
