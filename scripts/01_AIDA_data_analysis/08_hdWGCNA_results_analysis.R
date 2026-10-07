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
library(org.Hs.eg.db)
library(clusterProfiler)

# LOAD FUNCTIONS
source("functions/hdWGCNA_analysis_functions.R")

# LOAD GENE METADATA TABLE
gene_metadata <- read.csv("AIDA_AnnData_v2/9deda9ad-6a71-401e-b909-5263919d85f9.gene_metadata",
                     sep = "\t", row.names = 1)


# 2. ANALYSIS OF hdWGCNA RESULTS FOR MONOCYTES

# 2.1  Load and modify seurat object
pbmc_s_M <- readRDS("WGCNA_results/Seurat_obj/AIDA_seurat_obj_Monocytes_modules.rds")
DefaultAssay(pbmc_s_M) <- "RNA"
pbmc_s_M <- ResetModuleNames(
  pbmc_s_M,
  new_name = "M"
)

# Add gene symbols to wgcna_modules data frame
pbmc_s_M@misc$wgcna$wgcna_modules <- change_kME_table(pbmc_s_M, gene_metadata)

# 2.2  Marker lncRNAs modules analysis

# Build a  module table for marker lncRNAs

mark_lncRNA_M_cells <- readRDS("edgeR/deg_list_up_limma_05cell_Myeloid_an3_marks.rds")[c("CD14+_Monocyte", "CD16+_Monocyte")]
module_lncRNA_all_df <- module_lncRNA_tab(pbmc_s_M, mark_lncRNA_M_cells, "monocytes")

#  Keep lncRNAs with kME > 0.4 to filter out weak module associations
filt_lncRNA_vec <- GetHubGenes(pbmc_s_M, n_hubs = Inf) %>%
                    filter(kME > 0.4 & gene_name %in% module_lncRNA_all_df$gene_name) %>%
                    pull(gene_name)
module_lncRNA_filt_df <- module_lncRNA_all_df %>% filter(gene_name %in% filt_lncRNA_vec)

# Dot plot of module eigengenes (MEs) per cell type
ME_dotplot(pbmc_s_M, modules_lncRNA_vec = module_lncRNA_all_df$module,
           plot_title = "Module eigengenes (MEs) in Monocytes",
           dir_path = "images/hdWGCNA", cell_type = "Monocytes")

# GO over-representation analysis for lncRNAs modules, using only genes with kME >= 0.3
module_vec <- module_lncRNA_filt_df %>% 
             pull(module) %>% 
             unique()
universe_genes_es <- pbmc_s_M@misc$wgcna$wgcna_genes
universe_genes_vec <- gene_metadata[universe_genes_es, "feature_name"]
res <- term_modules_go(pbmc_s_M, module_vec, dir = "WGCNA_results",
                        cell_type = "Monocytes",
                        universe_genes = universe_genes_vec,
                        flag_hub = TRUE, tresh_hub_genes = 0.3)


# 2.3 GO enrichment of genes correlated with lncRNAs in their marker cell type

# 2.3.1 CD14+ monocytes

# Get marker lncRNAs for CD14+ monocytes
mark_lncRNA_df_cd14 <- module_lncRNA_filt_df[grepl('CD14+', module_lncRNA_filt_df$cell_type, fixed = TRUE), ]

# Find genes correlated with each lncRNA in CD14+ monocytes
cor_res_list_cd14 <- find_cor_genes_inside_type(pbmc_s_M, lncRNA_vec = rownames(mark_lncRNA_df_cd14), 
                                                   cell_type =  "CD14+_Monocyte",
                                                    gene_metadata, dir = "WGCNA_results")

# GO enrichment of correlated genes
universe_genes_es <- pbmc_s_M@misc$wgcna$wgcna_genes
universe_genes <- gene_metadata[universe_genes_es, "feature_name"]
enrich_go_gene(cor_res_list_cd14[["pos"]], universe_genes, dir = "WGCNA_results", cell_type = "CD14_Mono", plot_cell_type = "CD14+ Monocytes",
                           cor_type = "pos", treshold = 0.5)

# 2.3.2 CD16+ monocytes

# Get marker lncRNAs for CD16+ monocytes
mark_lncRNA_df_cd16 <- module_lncRNA_filt_df[grepl('CD16+', module_lncRNA_filt_df$cell_type, fixed = TRUE), ]

# Find genes correlated with each lncRNA in CD16+ monocytes
cor_res_list_cd16 <- find_target_genes_inside_type(pbmc_s_M, lncRNA_vec = rownames(mark_lncRNA_df_cd16), 
                                                   cell_type =  "CD16+_Monocyte",
                                                    gene_metadata, dir = "WGCNA_results")

# GO enrichment of correlated genes
universe_genes_es <- pbmc_s_M@misc$wgcna$wgcna_genes
universe_genes <- gene_metadata[universe_genes_es, "feature_name"]
enrich_go_gene(cor_res_list_cd16[["pos"]], universe_genes, dir = "WGCNA_results", 
                cell_type = "CD16_Mono", plot_cell_type = "CD16+ Monocytes",
                 cor_type = "pos", treshold = 0.5)


# 3. ANALYSIS OF hdWGCNA RESULTS FOR PLASMACYTOID DENDRITIC CELLS

# 3.1  Load and modify seurat object
pbmc_s_pdc <- readRDS("WGCNA_results/Seurat_obj/AIDA_seurat_obj_pDC_modules.rds")
DefaultAssay(pbmc_s_pdc) <- "RNA"

pbmc_s_pdc <- ResetModuleNames(
  pbmc_s_pdc,
  new_name = "D"
)

# Add gene symbols to wgcna_modules data frame
pbmc_s_pdc@misc$wgcna$wgcna_modules <- change_kME_table(pbmc_s_pdc, gene_metadata)

# 3.2  Marker lncRNAs modules analysis

# Build a  module table for marker lncRNAs
mark_lncRNA_pdc_cells <- readRDS("edgeR/deg_list_up_limma_05cell_DC_an3_marks.rds")
module_lncRNA_all_df <- module_lncRNA_tab(pbmc_s_pdc, mark_lncRNA_pdc_cells, "pDC")

#  Keep lncRNAs with kME > 0.4 to filter out weak module associations
filt_lncRNA_vec <- GetHubGenes(pbmc_s_pdc, n_hubs = Inf) %>%
                    filter(kME > 0.4 & gene_name %in% module_lncRNA_all_df$gene_name) %>%
                    pull(gene_name)

module_lncRNA_filt_df <- module_lncRNA_all_df %>% filter(gene_name %in% filt_lncRNA_vec)
# 2 lncRNAs (LINC02812, LINC00996) have kME > 0.4

# Dot plot of module eigengenes (MEs) per cell type
ME_dotplot(pbmc_s_pdc, modules_lncRNA_vec = module_lncRNA_all_df$module,
           plot_title = "Module eigengenes (MEs) in pDC",
           dir_path = "images/hdWGCNA", cell_type = "pDC")

# GO over-representation analysis for lncRNAs modules, using only genes with kME >= 0.3
module_vec <- module_lncRNA_filt_df %>% 
             pull(module) %>% 
             unique()
universe_genes_es <- pbmc_s_pdc@misc$wgcna$wgcna_genes
universe_genes_vec <- gene_metadata[universe_genes_es, "feature_name"]
res <- term_modules_go(pbmc_s_pdc, module_vec, dir = "WGCNA_results",
                        cell_type = "pDC",
                        universe_genes = universe_genes_vec,
                        flag_hub = TRUE, tresh_hub_genes = 0.3, width_plot = 8, 
                       high_plot = 7.5)

# 3.3 GO enrichment of genes correlated with lncRNAs in their marker cell types

# 3.3.1 pDC

# Get marker lncRNAs for pDC
mark_lncRNA_df_pDC <- module_lncRNA_filt_df[grepl('pDC', module_lncRNA_filt_df$cell_type, fixed = TRUE), ]

# Find genes correlated with each lncRNA in pDC
cor_res_list_pDC <- find_cor_genes_inside_type(pbmc_s_pdc, 
                                                     lncRNA_vec = rownames(mark_lncRNA_df_pDC), 
                                                     cell_type =  "pDC",
                                                    gene_metadata, dir = "WGCNA_results")

# GO enrichment of correlated genes
universe_genes_es <- pbmc_s_pdc@misc$wgcna$wgcna_genes
universe_genes <- gene_metadata[universe_genes_es, "feature_name"]
enrich_go_gene(cor_res_list_pDC[["pos"]], universe_genes, dir = "WGCNA_results", 
                cell_type = "pDC", plot_cell_type = "Plasmacytoid Dendritic Cells",
                 cor_type = "pos", treshold = 0.5)


# 4. ANALYSIS OF hdWGCNA RESULTS FOR CONVENTIONAL DENDRITIC CELLS

# 4.1  Load and modify seurat object
pbmc_s_cdc <- readRDS("WGCNA_results/Seurat_obj/AIDA_seurat_obj_cDC_modules.rds")

DefaultAssay(pbmc_s_cdc) <- "RNA"
pbmc_s_cdc <- ResetModuleNames(
  pbmc_s_cdc,
  new_name = "C"
)

# Add gene symbols to wgcna_modules data frame
pbmc_s_cdc@misc$wgcna$wgcna_modules <- change_kME_table(pbmc_s_cdc, gene_metadata)

# 4.2  Marker lncRNAs modules analysis

# Build a  module table for marker lncRNAs
mark_lncRNA_cdc_cells <- readRDS("edgeR/deg_list_up_limma_05cell_Myeloid_an3_marks.rds")[c("cDC1", "cDC2")]
module_lncRNA_all_df <- module_lncRNA_tab(pbmc_s_cdc, mark_lncRNA_cdc_cells, "cDC")

#  Keep lncRNAs with kME > 0.4 to filter out weak module associations
filt_lncRNA_vec <- GetHubGenes(pbmc_s_cdc, n_hubs = Inf) %>%
                    filter(kME > 0.4 & gene_name %in% module_lncRNA_all_df$gene_name) %>%
                    pull(gene_name)

# All marker lncRNAs of cDC have kME < 0.4, 
# so hdWGCNA-based annotation is unreliable for them

# 5. ANALYSIS OF hdWGCNA RESULTS FOR B cells

# 5.1  Load and modify seurat object
pbmc_s_B <- readRDS("WGCNA_results/Seurat_obj/AIDA_seurat_obj_B_all_cells_modules_sub.rds")

DefaultAssay(pbmc_s_B) <- "RNA"
pbmc_s_B <- ResetModuleNames(
  pbmc_s_B,
  new_name = "B"
)

# Add gene symbols to wgcna_modules data frame
pbmc_s_B@misc$wgcna$wgcna_modules <- change_kME_table(pbmc_s_B, gene_metadata)

# 5.2  Marker lncRNAs modules analysis

# Build a  module table for marker lncRNAs
mark_lncRNA_B_cells <- readRDS("edgeR/deg_list_up_limma_05cell_B_an3_marks.rds")
module_lncRNA_all_df <- module_lncRNA_tab(pbmc_s_B, mark_lncRNA_B_cells, "B_cells")

#  Keep lncRNAs with kME > 0.4 to filter out weak module associations
filt_lncRNA_vec <- GetHubGenes(pbmc_s_B, n_hubs = Inf) %>%
                    filter(kME > 0.4 & gene_name %in% module_lncRNA_all_df$gene_name) %>%
                    pull(gene_name)

module_lncRNA_filt_df <- module_lncRNA_all_df %>% filter(gene_name %in% filt_lncRNA_vec)
# All marker lncRNAs of B cells have kME < 0.4, 
# so hdWGCNA-based annotation is unreliable for them

# 6. ANALYSIS OF hdWGCNA RESULTS FOR T CELLS

# 6.1  Load and modify seurat object
pbmc_s_T <- readRDS("WGCNA_results/Seurat_obj/AIDA_seurat_obj_T_all_cells_modules_sub.rds")
DefaultAssay(pbmc_s_T) <- "RNA"
pbmc_s_T <- ResetModuleNames(
  pbmc_s_T,
  new_name = "T"
)
# 6.2  Marker lncRNAs modules analysis

# Add gene symbols to wgcna_modules data frame
pbmc_s_T@misc$wgcna$wgcna_modules <- change_kME_table(pbmc_s_T, gene_metadata)

# Build a  module table for marker lncRNAs
mark_lncRNA_T_cells <- readRDS( "edgeR/deg_list_up_limma_05cell_T_an3_marks.rds")
module_lncRNA_all_df <- module_lncRNA_tab(pbmc_s_T, mark_lncRNA_T_cells, "T_cells")

#  Keep lncRNAs with kME > 0.4 to filter out weak module associations
filt_lncRNA_vec <- GetHubGenes(pbmc_s_T, n_hubs = Inf) %>%
                    filter(kME > 0.4 & gene_name %in% module_lncRNA_all_df$gene_name) %>%
                    pull(gene_name)

module_lncRNA_filt_df <- module_lncRNA_all_df %>% filter(gene_name %in% filt_lncRNA_vec)
# 3 lncRNA(SNHG29, GAS5, 	PRKCQ-AS1) have kME > 0.4

# Dot plot of module eigengenes (MEs) per cell type
ME_dotplot(pbmc_s_T, modules_lncRNA_vec = module_lncRNA_all_df$module,
           plot_title = "Module eigengenes (MEs) in T cells",
           dir_path = "images/hdWGCNA", cell_type = "T_cells")

# GO over-representation analysis for lncRNAs modules, using only genes with kME >= 0.3
module_vec <- module_lncRNA_filt_df %>% 
             pull(module) %>% 
             unique()
universe_genes_es <- pbmc_s_T@misc$wgcna$wgcna_genes
universe_genes_vec <- gene_metadata[universe_genes_es, "feature_name"]
res <- term_modules_go(pbmc_s_T, module_vec, dir = "WGCNA_results",
                        cell_type = "T_cells",
                        universe_genes = universe_genes_vec,
                        flag_hub = TRUE, tresh_hub_genes = 0.3, width_plot = 8, 
                       high_plot = 7.5)

# 6.3 GO enrichment of genes correlated with lncRNAs in their marker cell types

# 2.3.1 CD4+ and CD8+ naive T cells

# Get marker lncRNAs for naive T cells
mark_lncRNA_df_t_naive <- module_lncRNA_filt_df[grepl('naive', module_lncRNA_filt_df$cell_type, fixed = TRUE), ]

# Find genes correlated with each lncRNA in naive T cells
cor_res_list_t_naive <- find_cor_genes_inside_type(pbmc_s_T, 
                                                     lncRNA_vec = rownames(mark_lncRNA_df_t_naive), 
                                                     cell_type =  c("CD4+_T_naive","CD8+_T_naive"),
                                                    gene_metadata, dir = "WGCNA_results")

# GO enrichment of correlated genes
universe_genes_es <- pbmc_s_T@misc$wgcna$wgcna_genes
universe_genes <- gene_metadata[universe_genes_es, "feature_name"]
enrich_go_gene(cor_res_list_t_naive[["pos"]], universe_genes, dir = "WGCNA_results", 
                cell_type = "T_naive", plot_cell_type = "CD4+, CD8+ naive T cells",
                 cor_type = "pos", treshold = 0.5)


# 7. ANALYSIS OF hdWGCNA RESULTS FOR PLASMA CELLS

# 7.1  Load and modify seurat object
pbmc_s_plasma <- readRDS("WGCNA_results/Seurat_obj/AIDA_seurat_obj_plasma_modules.rds")
DefaultAssay(pbmc_s_plasma) <- "RNA"
pbmc_s_plasma <- ResetModuleNames(
  pbmc_s_plasma,
  new_name = "P"
)

# 7.2  Marker lncRNAs modules analysis

# Add gene symbols to wgcna_modules data frame
pbmc_s_plasma@misc$wgcna$wgcna_modules <- change_kME_table(pbmc_s_plasma, gene_metadata)

# Build a  module table for marker lncRNAs
mark_lncRNA_plasma_cells <- readRDS("edgeR/deg_list_up_limma_05cell_Plasma_cell_an3_marks.rds")
module_lncRNA_all_df <- module_lncRNA_tab(pbmc_s_plasma, mark_lncRNA_plasma_cells, "Plasma_cells")

#  Keep lncRNAs with kME > 0.4 to filter out weak module associations
filt_lncRNA_vec <- GetHubGenes(pbmc_s_plasma, n_hubs = Inf) %>%
                    filter(kME > 0.4 & gene_name %in% module_lncRNA_all_df$gene_name) %>%
                    pull(gene_name)

module_lncRNA_filt_df <- module_lncRNA_all_df %>% filter(gene_name %in% filt_lncRNA_vec)
# 2 lncRNA(DANCR, IFNG-AS1) have kME > 0.4

# GO over-representation analysis for lncRNAs modules, using only genes with kME >= 0.3
module_vec <- module_lncRNA_filt_df %>% 
             pull(module) %>% 
             unique()
universe_genes_es <- pbmc_s_plasma@misc$wgcna$wgcna_genes
universe_genes_vec <- gene_metadata[universe_genes_es, "feature_name"]
res <- term_modules_go(pbmc_s_plasma, module_vec, dir = "WGCNA_results",
                        cell_type = "Plasma_cells",
                        universe_genes = universe_genes_vec,
                        flag_hub = TRUE, tresh_hub_genes = 0.3, width_plot = 8, 
                       high_plot = 7.5)

# 7.3 GO enrichment of genes correlated with marker lncRNAs in plasma cells


# Find genes correlated with each lncRNA in Plasma cells
cor_res_list_plasma <- find_cor_genes_inside_type(pbmc_s_plasma, 
                                                     lncRNA_vec = rownames(module_lncRNA_filt_df), 
                                                     cell_type =  "Plasma_Cell",
                                                    gene_metadata, dir = "WGCNA_results")

# GO enrichment of correlated genes
universe_genes_es <- pbmc_s_plasma@misc$wgcna$wgcna_genes
universe_genes <- gene_metadata[universe_genes_es, "feature_name"]
enrich_go_gene(cor_res_list_plasma[["pos"]], universe_genes, dir = "WGCNA_results", 
                cell_type = "Plasma_cells", plot_cell_type = "Plasma cells",
                 cor_type = "pos", treshold = 0.5)

# 8. ANALYSIS OF hdWGCNA RESULTS FOR NK CELLS
# 8.1  Load and modify seurat object
pbmc_s_nk <- readRDS("WGCNA_results/Seurat_obj/AIDA_seurat_obj_NK_modules.rds")
DefaultAssay(pbmc_s_nk) <- "RNA"
pbmc_s_nk <- ResetModuleNames(
  pbmc_s_nk,
  new_name = "N"
)

# 8.2  Marker lncRNAs modules analysis

# Add gene symbols to wgcna_modules data frame
pbmc_s_nk@misc$wgcna$wgcna_modules <- change_kME_table(pbmc_s_nk, gene_metadata)

# Build a  module table for marker lncRNAs
mark_lncRNA_cells_nk <- readRDS("edgeR/deg_list_up_limma_05cell_NK_an3_marks.rds")
module_lncRNA_all_df <- module_lncRNA_tab(pbmc_s_nk, mark_lncRNA_cells_nk, "NK_cells")

#  Keep lncRNAs with kME > 0.4 to filter out weak module associations
filt_lncRNA_vec <- GetHubGenes(pbmc_s_nk, n_hubs = Inf) %>%
                    filter(kME > 0.4 & gene_name %in% module_lncRNA_all_df$gene_name) %>%
                    pull(gene_name)

module_lncRNA_filt_df <- module_lncRNA_all_df %>% filter(gene_name %in% filt_lncRNA_vec)
# All marker lncRNAs of B cells have kME < 0.4, 
# so hdWGCNA-based annotation is unreliable for them

