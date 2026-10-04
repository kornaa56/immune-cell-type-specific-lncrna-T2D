# 1. SET UP 

# LOAD LIBRARIES
library(Seurat)
library(ggplot2)
library(stringr)
library(dplyr)
library(pheatmap) 
library(RColorBrewer) 
library(Matrix)
library(tidyr)
library(cowplot)

# LOAD CUSTOM FUNCTIONS
source("functions/Dif_exp_results_analysis_functions.R")

# LOAD DATA
# Load and normalize the seurat object with AIDA data
pbmc_s <- readRDS("AIDA_AnnData_v2/9deda9ad-6a71-401e-b909-5263919d85f9.rds")
pbmc_s <- NormalizeData(pbmc_s) 

# Exclude donors that have fewer than 800 cells
donor_n_cells <- pbmc_s@meta.data %>% 
                 group_by(donor_id) %>% 
                 summarize(n = n())
exclude_donors_vec <- donor_n_cells[donor_n_cells$n < 800, "donor_id"] %>%
                      pull(donor_id) 
pbmc_s_filter <- subset(pbmc_s,  
                       subset = !(donor_id %in% exclude_donors_vec))

# Load gene metadata dataframe 
gene_metadata <- read.csv("AIDA_AnnData_v2/9deda9ad-6a71-401e-b909-5263919d85f9.gene_metadata",
                          sep = '\t', row.names = 1) 

# 2. ANALYZE DIFFERENTIAL EXPRESSION RESULTS FOR ANNOTATION LEVEL 1

# Aggregate cells into pseudobulk samples by donor and cell type (Annotation_Level1)
pseudo_pbmc_s <- AggregateExpression(pbmc_s_filter, assays = "RNA", 
                                       return.seurat = T, 
                                       group.by = c("donor_id", "Annotation_Level1"))
pseudo_pbmc_s@meta.data$Annotation_Level1 <- gsub("-", "_", pseudo_pbmc_s@meta.data$Annotation_Level1)

# Load limma DE results (annotation level 1)
de_res_an1 <- readRDS("edgeR/y_an1_limma_res_list_2.rds") 
# Drop the results of cell types with a small number of cells
de_res_an1 <- de_res_an1[!(names(de_res_an1) %in% c("CD34_HSPC_vs_others", "ILC_vs_others"))]

# Get marker lncRNAs per cell type (annotation level 1)
res_an1 <- get_deg_list(de_res_list = de_res_an1, 
                        seu_ob = pbmc_s_filter, 
                        pseudo_seu_ob = pseudo_pbmc_s,
                        cell_type_col = "Annotation_Level1",
                        marks_an1_vec = NULL, 
                        dir = "edgeR",
                        cell_type = "all_types",
                        cells_threshold = 0, 
                        donors_threshold = 0.7)
deg_list_marks_an1 <- res_an1[["vec_list"]]

# Plot a heatmap of marker lncRNA expression across cell types (annotation level 1)
mat <- FetchData(object = pseudo_pbmc_s, 
          vars = unique(unlist(deg_list_marks_an1)), 
          layer = "data")
mat <- t(as.matrix(mat))

annotation_colors <- list(
  Annotation_Level1 = c("B" = "#FF6B6B", 
               "Myeloid" = "#9E0142", 
               "NK" = "#FFD166",
               "Platelet" = "#06D6A0",
               "T" = "#118AB2",
              "Plasma_Cell" = "#F46D43",
              "DC" = "#708238",
               "ILC" = "#e11616",
              "CD34_HSPC" = "blueviolet"))

ann_df <- pseudo_pbmc_s@meta.data[colnames(mat), "Annotation_Level1" , drop=FALSE]
ann_df$Annotation_Level1 <- factor(ann_df$Annotation_Level1, levels = names(annotation_colors[["Annotation_Level1"]]))
sorted_idx <- order(ann_df$Annotation_Level1)
ann_df <- ann_df[sorted_idx, , drop = FALSE]

mat <- mat[, sorted_idx]

heatmap_an1_order <- pheatmap(mat, 
                    scale = 'row',
         cluster_rows = T, cluster_cols = F, 
         clustering_distance_rows = 'correlation',
         clustering_method = 'ward.D2',
         show_colnames = F, show_rownames = F,
         annotation_col = ann_df,
         annotation_colors = annotation_colors,
         breaks = seq(-2, 2, length.out = 100),
         color = colorRampPalette(c("blue", "white", "red"))(100),
         annotation_names_col = F,
         main = "Heatmap for DEGs for each cell type")
dir <- "edgeR/images"
if (!dir.exists(dir)) {
    dir.create(dir, recursive = TRUE)}
ggsave(paste0(dir,"/heatmap_an1_limma_DEGs_07_donors.png"), plot=heatmap_an1_order$gtable)

# 3. ANALYZE DIFFERENTIAL EXPRESSION RESULTS FOR T CELLS (ANNOTATION LEVEL 3)

# Create a Seurat object with T cells only
pbmc_s_T <- subset(pbmc_s_filter,  
                       subset = (Annotation_Level3 != "dnT") & (Annotation_Level1 == "T"))

# Aggregate cells into pseudobulk samples by donor and cell type (Annotation_Level3)
pseudo_pbmc_s_T <- AggregateExpression(pbmc_s_T, assays = "RNA", 
                                       return.seurat = T, 
                                       group.by = c("donor_id", "Annotation_Level3"))
pseudo_pbmc_s_T@meta.data$Annotation_Level3 <- gsub("-", "_", pseudo_pbmc_s_T@meta.data$Annotation_Level3)

# Load limma DE results for T cells (Annotation_Level3)
de_res_T <- readRDS("edgeR/y_T_limma_res_list.rds")

# Get T-cell marker lncRNAs (Annotation_Level1)
T_marks <- deg_list_marks_an1[["T"]]

# Get T-cell marker lncRNAs per cell type (Annotation_Level3)
res_T <- get_deg_list(de_res_list = de_res_T,
                        seu_ob = pbmc_s_T, 
                        pseudo_seu_ob = pseudo_pbmc_s_T,
                        cell_type_col = "Annotation_Level3",
                        marks_an1_vec = T_marks, 
                        dir = "edgeR",
                        cell_type = "T",
                        cells_threshold = 0.5, 
                        donors_threshold = 0.7)
deg_list_marks_T <- res_T[["vec_list"]]
deg_df_list_marks_T <- res_T[["df_list"]]
deg_stat_T <- res_T[["stat_df"]]

# Dot plot of T-cell marker lncRNA expression across cell types
# at Annotation_Level3 (within T cells)
deg_dotplot(seu_ob = pbmc_s_T,
            deg_list = deg_list_marks_T, 
            gene_metadata = gene_metadata, 
            cell_type_col = "Annotation_Level3", 
            cell_type = "T_cells",
            dir = "edgeR")
# at Annotation_Level1 (across all cell types)
deg_dotplot(seu_ob = pbmc_s_filter,
            deg_list = deg_list_marks_T, 
            gene_metadata = gene_metadata, 
            cell_type_col = "Annotation_Level1", 
            cell_type = "T_cells",
             dir = "edgeR")


# 4. ANALYZE DIFFERENTIAL EXPRESSION RESULTS FOR B CELLS (ANNOTATION LEVEL 3)

# Create a Seurat object with B cells only
pbmc_s_B <- subset(x = pbmc_s_filter, subset = Annotation_Level1 == "B")

# Aggregate cells into pseudobulk samples by donor and cell type (Annotation_Level3)
pseudo_pbmc_s_B <- AggregateExpression(pbmc_s_B, assays = "RNA", 
                                       return.seurat = T, 
                                       group.by = c("donor_id", "Annotation_Level3"))
pseudo_pbmc_s_B@meta.data$Annotation_Level3 <- gsub("-", "_", pseudo_pbmc_s_B@meta.data$Annotation_Level3)

# Load limma DE results for B cells (Annotation_Level3)
de_res_B <- readRDS("edgeR/y_B_limma_res_list.rds") 

# Get B-cell marker lncRNAs (Annotation_Level1)
B_marks <- deg_list_marks_an1[["B"]]

# Get B-cell marker lncRNAs per cell type (Annotation_Level3)
res_B <- get_deg_list(de_res_list = de_res_B,
                        seu_ob = pbmc_s_B, 
                        pseudo_seu_ob = pseudo_pbmc_s_B,
                        cell_type_col = "Annotation_Level3",
                        marks_an1_vec = B_marks, 
                        dir = "edgeR",
                        cell_type = "B",
                        cells_threshold = 0.5, 
                        donors_threshold = 0.7)
deg_list_marks_B <- res_B[["vec_list"]]

# Dot plot of B-cell marker lncRNA expression across cell types
# at Annotation_Level3 (within B cells)
deg_dotplot(seu_ob = pbmc_s_B,
            deg_list = deg_list_marks_B, 
            gene_metadata = gene_metadata, 
            cell_type_col = "Annotation_Level3", 
            cell_type = "B_cells",
            dir = "edgeR")
# at Annotation_Level1 (across all cell types)
deg_dotplot(seu_ob = pbmc_s_filter,
            deg_list = deg_list_marks_B, 
            gene_metadata = gene_metadata, 
            cell_type_col = "Annotation_Level1", 
            cell_type = "B_cells",
             dir = "edgeR")

# 5. ANALYZE DIFFERENTIAL EXPRESSION RESULTS FOR MYELOID CELLS (ANNOTATION LEVEL 3)

# Create a Seurat object with Myeloid cells only
pbmc_s_M <- subset(pbmc_s_filter,  
                       subset = Annotation_Level1 == "Myeloid")

# Aggregate cells into pseudobulk samples by donor and cell type (Annotation_Level3)
pseudo_pbmc_s_M <- AggregateExpression(pbmc_s_M, assays = "RNA", 
                                       return.seurat = T, 
                                       group.by = c("donor_id", "Annotation_Level3"))
pseudo_pbmc_s_M@meta.data$Annotation_Level3 <- gsub("-", "_", pseudo_pbmc_s_M@meta.data$Annotation_Level3)

# Load limma DE results for Myeloid cells (Annotation_Level3)
de_res_M <- readRDS("edgeR/y_Myeloid_limma_res_list.rds") 

# Get Myeloid-cell marker lncRNAs (Annotation_Level1)
M_marks <- deg_list_marks_an1[["Myeloid"]]

# Get Myeloid-cell marker lncRNAs per cell type (Annotation_Level3)
res_M <- get_deg_list(de_res_list = de_res_M,
                        seu_ob = pbmc_s_M, 
                        pseudo_seu_ob = pseudo_pbmc_s_M,
                        cell_type_col = "Annotation_Level3",
                        marks_an1_vec = M_marks, 
                        dir = "edgeR",
                        cell_type = "Myeloid",
                        cells_threshold = 0.5, 
                        donors_threshold = 0.7)
deg_list_marks_M <- res_M[["vec_list"]]

# Dot plot of Myeloid-cell marker lncRNA expression across cell types
# at Annotation_Level3 (within Myeloid cells)
deg_dotplot(seu_ob = pbmc_s_M,
            deg_list = deg_list_marks_M, 
            gene_metadata = gene_metadata, 
            cell_type_col = "Annotation_Level3", 
            cell_type = "Myeloid",
            dir = "edgeR")
# at Annotation_Level1 (across all cell types)
deg_dotplot(seu_ob = pbmc_s_filter,
            deg_list = deg_list_marks_M, 
            gene_metadata = gene_metadata, 
            cell_type_col = "Annotation_Level1", 
            cell_type = "Myeloid",
             dir = "edgeR")


# 6. ANALYZE DIFFERENTIAL EXPRESSION RESULTS FOR NK CELLS (ANNOTATION LEVEL 3)

# Create a Seurat object with NK cells only
pbmc_s_NK <- subset(pbmc_s_filter,  
                       subset = Annotation_Level1 == "NK")

# Aggregate cells into pseudobulk samples by donor and cell type (Annotation_Level3)
pseudo_pbmc_s_NK <- AggregateExpression(pbmc_s_NK, assays = "RNA", return.seurat = T, group.by = c("donor_id", "Annotation_Level3"))
pseudo_pbmc_s_NK@meta.data$Annotation_Level3 <- gsub("-", "_", pseudo_pbmc_s_NK@meta.data$Annotation_Level3)

# Load limma DE results for NK cells (Annotation_Level3)
de_res_NK <- readRDS("edgeR/y_NK_limma_res_list.rds") 

# Get NK-cell marker lncRNAs (Annotation_Level1)
NK_marks <- deg_list_marks_an1[["NK"]]

# Get NK-cell marker lncRNAs per cell type (Annotation_Level3)
res_NK <- get_deg_list(de_res_list = de_res_NK,
                        seu_ob = pbmc_s_NK, 
                        pseudo_seu_ob = pseudo_pbmc_s_NK,
                        cell_type_col = "Annotation_Level3",
                        marks_an1_vec = NK_marks, 
                        dir = "edgeR",
                        cell_type = "NK",
                        cells_threshold = 0.5, 
                        donors_threshold = 0.7)
deg_list_marks_NK <- res_NK[["vec_list"]]

# Dot plot of NK-cell marker lncRNA expression across cell types
# at Annotation_Level3 (within NK cells)
deg_dotplot(seu_ob = pbmc_s_NK,
            deg_list = deg_list_marks_NK, 
            gene_metadata = gene_metadata, 
            cell_type_col = "Annotation_Level3", 
            cell_type = "NK",
            dir = "edgeR")
# at Annotation_Level1 (across all cell types)
deg_dotplot(seu_ob = pbmc_s_filter,
            deg_list = deg_list_marks_NK, 
            gene_metadata = gene_metadata, 
            cell_type_col = "Annotation_Level1", 
            cell_type = "NK",
             dir = "edgeR")

# 7. ANALYZE DIFFERENTIAL EXPRESSION RESULTS FOR DENDRITIC CELLS (ANNOTATION LEVEL 3)

# Create a Seurat object with DC cells only
pbmc_s_DC <- subset(pbmc_s_filter,  
                       subset = Annotation_Level1 == "DC")

# Aggregate cells into pseudobulk samples by donor and cell type (Annotation_Level3)
pseudo_pbmc_s_DC <- AggregateExpression(pbmc_s_DC, assays = "RNA", return.seurat = T, group.by = c("donor_id", "Annotation_Level3"))
pseudo_pbmc_s_DC@meta.data$Annotation_Level3 <- gsub("-", "_", pseudo_pbmc_s_DC@meta.data$Annotation_Level3)

# Load limma DE results for DC cells (Annotation_Level3)
de_res_DC <- readRDS("edgeR/y_DC_limma_res_list.rds") 

# Get DC-cell marker lncRNAs (Annotation_Level1)
DC_marks <- deg_list_marks_an1[["DC"]]

# Get DC-cell marker lncRNAs per cell type (Annotation_Level3)
res_DC <- get_deg_list(de_res_list = de_res_DC,
                        seu_ob = pbmc_s_DC, 
                        pseudo_seu_ob = pseudo_pbmc_s_DC,
                        cell_type_col = "Annotation_Level3",
                        marks_an1_vec = DC_marks, 
                        dir = "edgeR",
                        cell_type = "DC",
                        cells_threshold = 0.5, 
                        donors_threshold = 0.7)
deg_list_marks_DC <- res_DC[["vec_list"]]

# Dot plot of DC-cell marker lncRNA expression across cell types
# at Annotation_Level3 (within DC cells)
deg_dotplot(seu_ob = pbmc_s_DC,
            deg_list = deg_list_marks_DC, 
            gene_metadata = gene_metadata, 
            cell_type_col = "Annotation_Level3", 
            cell_type = "DC",
            dir = "edgeR")
# at Annotation_Level1 (across all cell types)
deg_dotplot(seu_ob = pbmc_s_filter,
            deg_list = deg_list_marks_DC, 
            gene_metadata = gene_metadata, 
            cell_type_col = "Annotation_Level1", 
            cell_type = "DC",
             dir = "edgeR")


# 7. ANALYZE DIFFERENTIAL EXPRESSION RESULTS FOR PLASMA CELLS (ANNOTATION LEVEL 3)


# Load limma DE results for Plasma cells
de_res_plasma <- de_res_an1["Plasma_Cell_vs_others"]

# Get Plasma-cell marker lncRNAs (Annotation_Level1)
Plasma_marks <- deg_list_marks_an1[["Plasma_Cell"]]

# Get Plasma-cell marker lncRNAs per cell type (Annotation_Level3)
res_plasma <- get_deg_list(de_res_list = de_res_plasma,
                        seu_ob = pbmc_s_filter, 
                        pseudo_seu_ob = pseudo_pbmc_s,
                        cell_type_col = "Annotation_Level1",
                        marks_an1_vec = Plasma_marks, 
                        dir = "edgeR",
                        cell_type = "Plasma_cell",
                        cells_threshold = 0.5, 
                        donors_threshold = 0.7)
deg_list_marks_plasma <- res_plasma[["vec_list"]]

# Dot plot of Plasma-cell marker lncRNA expression across cell types
# at Annotation_Level1 (across all cell types)
deg_dotplot(seu_ob = pbmc_s_filter,
            deg_list = deg_list_marks_plasma, 
            gene_metadata = gene_metadata, 
            cell_type_col = "Annotation_Level1", 
            cell_type = "Plasma",
             dir = "edgeR")

saveRDS(de_res_an1[["Plasma_Cell_vs_others"]], file = "edgeR/y_Plasma_limma_res_list.rds")

# 8. COMMON SUMMARY TABLE OF MARKER LNCRNAS ACROSS CELL TYPES

# Create a table for marker lncRNAs containing:
#   - DE results at annotation levels 1 and 3;
#   - fraction of cells expressing each lncRNA (annotation level 3);
#   - fraction of donors in which expression was observed (annotation level 3)

cell_type <- c("NK","T", "B", "Plasma_cell", "Myeloid", "DC")
dir <- "edgeR"
for (i in cell_type){
    mark_i <- readRDS(paste0(dir,"/deg_list_up_limma_05cell_", i,"_an3_marks.rds"))
    lncRNA_vec<- unlist(mark_i)
    names(lncRNA_vec) <- gsub("[0-9]$", "", names(lncRNA_vec))
    lncRNA_vec <- tapply(
      names(lncRNA_vec),
      lncRNA_vec,
      FUN = paste, collapse = ", "
    )
     df <- data.frame(ens_id = names(lncRNA_vec), Annotation_Level3 = unname(lncRNA_vec)) 
    if (i == "Plasma_cell"){
        df$Annotation_Level3 <- "Plasma_Cell"}
    
    if(i == "NK"){
        all_lnc <- df
    }else{
        all_lnc <- rbind(all_lnc, df)
    }
    }
all_lnc$gene_name <- gene_metadata[all_lnc$ens_id, "feature_name"]
all_lnc <- all_lnc %>% relocate(gene_name, .after = ens_id)

df_split_all <- all_lnc %>%
  separate_rows(Annotation_Level3, sep = ", ")
df_split_all$Annotation_Level3 <- gsub("(CD[48]\\+_T_naive)[0-9]$", "\\1", df_split_all$Annotation_Level3)
df_split_all <- df_split_all %>% filter(!(Annotation_Level3 %in% c("CD4+_T", "Myeloid")))
df_split_all <- df_split_all %>%
  mutate(Annotation_Level1 = case_when(
    grepl("T", Annotation_Level3) ~ "T",
    grepl("Monocyte|cDC", Annotation_Level3) ~ "Myeloid",
    grepl("B", Annotation_Level3) ~ "B",
     grepl("NK", Annotation_Level3) ~ "NK",
     grepl("pDC|DC_SIGLEC6hi", Annotation_Level3) ~ "DC",
     Annotation_Level3 == "Plasma_Cell" ~ "Plasma_Cell",
    TRUE ~ "other")
         )

de_res_an1 <- de_res_an1[names(de_res_an1)!= "Platelet_vs_others"]
combined_table_an1 <- combine_df(de_res_an1, "Annotation_Level1")
combined_table_all <- df_split_all %>%
    left_join(combined_table_an1, by = c("ens_id", "Annotation_Level1"))


an1_cell_types <- c("T", "B", "Myeloid", "NK", "DC", "Plasma_Cell")
for (type in an1_cell_types){
    res_list_i <- readRDS(paste0("edgeR/y_", type,"_limma_res_list.rds"))
    combined_table_an3_i <- combine_df(res_list_i, "Annotation_Level3") %>% 
                            filter(ens_id %in% combined_table_all$ens_id)
    if(type == "T"){
        combined_table_an3 <- combined_table_an3_i
    } else {
        combined_table_an3 <- rbind(combined_table_an3, combined_table_an3_i)
    }
}

combined_table_all <- combined_table_all %>%
    left_join(combined_table_an3, by = c("ens_id", "Annotation_Level3"))

combined_table_all$pct_cells <- apply(combined_table_all, 1, function(row) {
  calculate_pct_cells(
    pbmc_s_filter, 
    "Annotation_Level3", 
    unname(row["ens_id"]),  
    unname(row["Annotation_Level3"])
  )
})

pseudo_pbmc_s_an3 <- AggregateExpression(pbmc_s_filter, assays = "RNA", 
                                       return.seurat = T, 
                                       group.by = c("donor_id", "Annotation_Level3"))
pseudo_pbmc_s_an3@meta.data$Annotation_Level3 <- gsub("-", "_", pseudo_pbmc_s_an3@meta.data$Annotation_Level3)


combined_table_all$pct_donors <- apply(combined_table_all, 1, function(row) {
  calculate_pct_cells(
    pseudo_pbmc_s_an3, 
    "Annotation_Level3", 
    unname(row["ens_id"]),  
    unname(row["Annotation_Level3"]))
    })

write.csv(combined_table_all,"edgeR/summary_table_deg_lncrna_all_types.csv")

# 8. COMMON SUMMARY DOT PLOT OF MARKER LNCRNAS ACROSS CELL TYPES

cell_type <- c("NK","T", "B", "Plasma_cell", "Myeloid", "DC")
dir <- "edgeR"
all_marks <- list()
all <- c()
for (i in cell_type){
    mark_list <- readRDS(paste0(dir,"/deg_list_up_limma_05cell_", i,"_an3_marks.rds"))
    for (n in names(mark_list)){
        mark_i <- mark_list[[n]]
        mark_i <- mark_i[!(mark_i %in% all)]
        all <- c(all, mark_i)
        if (length(mark_i)> 0){
        all_marks[[n]] <- mark_i
            }
            }
        }

 all_marks <- move_gene(all_marks, gene = "ENSG00000153113",
                        type_new = "CD14+_Monocyte") 

 all_marks <- move_gene(all_marks, gene = "ENSG00000234961",
                        type_new = "cDC2") 
all_marks <- move_gene(all_marks, gene = "ENSG00000265206",
                        type_new = "DC_SIGLEC6hi")

exclude_types <- c("B", "memory_B", "Myeloid", "T", "Platelet", 
                   "ILC", "CD34_HSPC", "dnT", "CD8+_T", "CD4+_T")
pbmc_s_mark <- subset(pbmc_s_filter, features = unlist(all_marks), 
                subset = !(Annotation_Level3 %in% exclude_types))

pbmc_s_mark$Annotation_Level1 <- gsub("_", " ", pbmc_s_mark$Annotation_Level1)
pbmc_s_mark$Annotation_Level3 <- gsub("_", " ", pbmc_s_mark$Annotation_Level3)
gene_metadata_mark <- gene_metadata[rownames(pbmc_s_mark), ]
rownames(pbmc_s_mark) <- gene_metadata_mark$feature_name

cell_order <- c("CD4+ T naive", "CD4+ T cm", "CD4+ T em", "Treg", "CD4+ T cyt", 
                "CD8+ T naive", "CD8+ T GZMKhi", "CD8+ T GZMBhi", "gdT GZMKhi", "gdT GZMBhi", "MAIT",
               "naive B", "memory B IGHMhi", "memory B IGHMlo", "atypical B", "Plasma Cell",
                "CD14+ Monocyte",  "CD16+ Monocyte", "cDC1", "cDC2",
               "DC SIGLEC6hi", "pDC", "CD16+ NK", "CD56+ NK", "NK")
pbmc_s_mark$Annotation_Level3 <- factor(pbmc_s_mark$Annotation_Level3, levels = cell_order)

genes_with_groups <- data.frame(
  gene = unlist(all_marks),
  group = rep(names(all_marks), times = sapply(all_marks, length)),
  gene_name = gene_metadata[unlist(all_marks), "feature_name"]
)

 dot_data <- DotPlot(pbmc_s_mark, 
                      features = genes_with_groups$gene_name,
                      group.by = "Annotation_Level3")$data
dotplot_data <- dot_data %>%
  left_join(genes_with_groups, by = c("features.plot" = "gene_name"))
dotplot_data$features.plot <- factor(dotplot_data$features.plot, 
                                      levels = genes_with_groups$gene_name)

an3_to_an1 <- unique(pbmc_s_mark@meta.data[, c("Annotation_Level1", "Annotation_Level3")])
dotplot_data$Annotation_Level1 <- an3_to_an1$Annotation_Level1[
    match(dotplot_data$id,  an3_to_an1$Annotation_Level3)
]

cell_type <- c("NK","T", "B", "Plasma_cell", "Myeloid", "DC")
dir <- "edgeR"
all_marks_an1 <- list()
for (i in cell_type){
    mark_list <- unique(unlist(readRDS(paste0(dir,"/deg_list_up_limma_05cell_", i,"_an3_marks.rds"))))
    mark_i <- mark_list
    name_i <- gene_metadata[mark_i, "feature_name"]
        all_marks_an1[[i]] <- name_i
            }

all_marks_an1 <- move_gene(all_marks_an1, gene = "CAST",
                        type_new = "Myeloid") 
all_marks_an1 <- move_gene(all_marks_an1, gene = "ENSG00000234961",
                        type_new = "Myeloid") 
all_marks_an1 <- move_gene(all_marks_an1, gene = "MIR142HG",
                        type_new = "B")

gene_table <- data.frame(
  gene = unlist(all_marks_an1),
  cell_type = rep(names(all_marks_an1), times = sapply(all_marks_an1, length))
)

gene_table_un <- gene_table %>% distinct(gene, .keep_all = TRUE)
dotplot_data <- dotplot_data %>% left_join(gene_table_un, by = c("features.plot" = "gene"))

dotplot_data <- dotplot_data %>%
  mutate(gene_group = case_when(
    cell_type == "T" ~ "T-cell markers",
    cell_type == "NK" ~ "NK markers",
    cell_type == "B" ~ "B-cell markers",
    cell_type == "Myeloid" ~ "Myeloid cell markers",
    cell_type == "Plasma_cell" ~ "Plasma cell markers",
     cell_type == "DC" ~ "Dendritic cell markers",
    TRUE ~ cell_type
  ))
order <- c("NK markers", "Dendritic cell markers", "Myeloid cell markers",
          "Plasma cell markers", "B-cell markers", "T-cell markers")
dotplot_data$gene_group <- factor(dotplot_data$gene_group, levels = order)

p <- dotplot_data %>% 
  ggplot(aes(x=features.plot, y = id, color = avg.exp.scaled, size = pct.exp)) + 
  geom_point() + 
  scale_color_viridis_c(name = "Expression (Z-score)") + 
  scale_size(name = "% of cells expressing", range = c(0, 8)) +
  cowplot::theme_cowplot() + 
  theme(axis.line  = element_blank(),
        axis.text.x = element_text(angle = 45,  hjust=1, size = 13),
       axis.text.y = element_text(size = 13),
       axis.ticks = element_blank(), 
        plot.title = element_text(hjust = 0.5, size = 18),
       axis.title.x = element_text(size = 16),
       axis.title.y = element_text(size = 16),
       strip.text.x = element_text(face = "bold", size = 13,
                        margin = margin(t = 10, r = 10, b = 10, l = 10)
                        ),
      strip.background.x = element_rect(size = 1.5,           
                          margin = margin(7, 0, 7, 0)
                          ),
      strip.placement = "outside",
      strip.switch.pad.grid = unit(0.5, "cm"),
    plot.margin = margin(t = 20, r = 10, b = 10, l = 10)) +
  labs(title = "Marker lncRNA expression in immune cells", 
       x = "LncRNAs", y = "Immune cell types") +
   facet_grid(. ~ gene_group, scales = "free_x", space = "free_x",
             labeller = labeller(gene_group = label_wrap_gen(10)))


ggsave("edgeR/images/common_dotplot_an3_all_mark.png", 
       plot = p, 
       width = 20, height = 10, dpi = 600,  bg = "white")