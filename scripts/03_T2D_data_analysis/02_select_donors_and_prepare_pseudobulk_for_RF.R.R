# Select matched T2D and control donors and prepare pseudobulk input:
#   1. Load merged T2D+control and Korean healthy Seurat objects
#   2. Exclude cell types with too few cells/donors; keep pseudobulk samples with ≥ 50 cells
#   3. Pick 42 control donors aged 40–66 (matching T2D donor count) and subset the object to 76 donors
#   4. Re-filter pseudobulk samples (≥ 20 cells) and genes expressed in ≥ 0.1% of cells
#   5. Aggregate counts into pseudobulk Seurat object and harmonize metadata (disease, batch)
#   6. DESeq2 size-factor normalize counts and export pseudobulk metadata and lncRNA expression table
# Output: `T2D_Healthy_dataset_seu_ob_76_donors.rds`, `pseudo_data_20_metadata.csv`,
#         `pseudo_data_norm_20_filt_lnc.csv`

# 1. SET UP

# LOAD LIBRARIES
library(tidyverse)
library(Seurat)
library(patchwork)
library(ggplot2)
library(Matrix)
library(DESeq2)

# LOAD DATA
# Merged T2D and control dataset 
common_seu <- readRDS("T2D_dataset/Data/T2D_Healthy_dataset_seu_ob.rds")
# Korean healthy donors data
kr_seu <- readRDS("T2D_dataset/KR_subset_seu_ob.rds")

# 2. SUBSET DATA 
# Our aim was to select approximately the same number of control donors(42) and T2D donors(34) for further analysis
# based on number of cells in pseudobulk samples (donor_id + Annotation_Level3)


cell_types_exclude <- c("pDC", "dnT", "cDC1", "atypical_B", "Plasma_Cell", "ILC", "DC_SIGLEC6hi", "Platelet", "CD56+_NK", "Treg") #мало доноров и клеток
types <-setdiff(unique(common_seu$Annotation_Level3), cell_types_exclude)

# Get statistic for pseudobulk samples of T2D donors
cell_counts_t2d <- common_seu@meta.data %>% 
  filter(Annotation_Level3 %in% types & disease == "T2D") %>%  
  group_by(donor_id, Annotation_Level3) %>%
  summarise(n_cells = n(), total_UMI = sum(nCount_RNA),         
    mean_UMI_per_cell = mean(nCount_RNA),    
    .groups = "drop")
cell_counts_t2d$Annotation_Level3 <- gsub("_", "-", cell_counts_t2d$Annotation_Level3)
cell_counts_t2d$pseudo <- paste(cell_counts_t2d$donor_id, cell_counts_t2d$Annotation_Level3, sep="_")

# Get statistic for pseudobulk samples of healthy donors
cell_counts_norm <- common_seu@meta.data %>% 
  filter(Annotation_Level3 %in% types & disease == "normal") %>%  
  group_by(donor_id, Annotation_Level3) %>%
  summarise(n_cells = n(), total_UMI = sum(nCount_RNA),         
    mean_UMI_per_cell = mean(nCount_RNA),    
    .groups = "drop")
cell_counts_norm$Annotation_Level3 <- gsub("_", "-", cell_counts_norm$Annotation_Level3)
cell_counts_norm$pseudo <- paste(cell_counts_norm$donor_id, cell_counts_norm$Annotation_Level3, sep="_")

# Check how many T2D donors have got pseudobulk samples with at least 50 cells across cell types
filtered_counts_t2d <- cell_counts_t2d %>% filter(n_cells >= 50)
pseudo_t2d <- filtered_counts_t2d$pseudo
donor_t2d <- unique(filtered_counts_t2d$donor_id)
print(table(filtered_counts_t2d$Annotation_Level3))

# Choose healthy donors aged 40–66
kr_seu$age <- as.numeric(str_extract(kr_seu$development_stage, "^\\d+"))
target_mean <- 53
target_dif <- 13

age_min <- target_mean -  target_dif
age_max <- target_mean + target_dif

selected_norm_donors <- kr_seu@meta.data %>%
  filter(age >= age_min & age <= age_max)
selected_norm_donors$donor_id <- gsub("_", "-", selected_norm_donors$donor_id)
sel_donors_norm <- unique(selected_norm_donors$donor_id)
cat("Number of donors in the range ", age_min, "-", age_max, ":", n_distinct(selected_norm_donors$donor_id), "\n")

# Filter healthy donors by age (sel_donors_norm) and number of cell types after filtration
sel_donors_norm <- gsub("-", "_", sel_donors_norm)
filtered_counts_norm <- cell_counts_norm %>% filter(n_cells >= 50 & donor_id %in% sel_donors_norm)
donor_summary_norm <- filtered_counts_norm %>%
  group_by(donor_id) %>%
  summarise(
    n_types = n_distinct(Annotation_Level3),
    .groups = "drop"
  ) %>%
  arrange(desc(n_types))
donor_norm <- donor_summary_norm %>% slice_head(n = 42) %>% pull(donor_id)

# Check the distribution parameters for selected control donors
kr_seu$donor_id <- gsub("-", "_", kr_seu$donor_id)
ages <- kr_seu@meta.data %>% filter(donor_id %in% donor_norm) %>% pull(age)
mean_age <- mean(ages, na.rm = TRUE)
sd_age <- sd(ages, na.rm = TRUE)
cat("Mean ± SD:", round(mean_age, 1), "±", round(sd_age, 1), "\n") #  50.8 ± 8.1 

# Create subset Seurat object
common_seu_sub_donors <- subset(common_seu, subset = donor_id %in%c(donor_t2d, donor_norm))
saveRDS(common_seu_sub_donors, "T2D_dataset/Data/T2D_Healthy_dataset_seu_ob_76_donors.rds")

# 3. PREPARE PSEUDOBULK SAMPLES FOR RANDOM FOREST MODEL TRAINING

common_seu_sub <- readRDS("T2D_dataset/Data/T2D_Healthy_dataset_seu_ob_76_donors.rds")
gene_metadata <- read.csv("./T2D_dataset/T2D_Healthy_dataset.gene_metadata.csv",  row.names = 1)

# Add column with names of pseudobulk samples to metadata
common_seu_sub$Annotation_Level3 <- gsub("_", "-", common_seu_sub$Annotation_Level3)
common_seu_sub$donor_id <- gsub("_", "-", common_seu_sub$donor_id)
common_seu_sub$pseudo <- paste(common_seu_sub$donor_id, common_seu_sub$Annotation_Level3, sep="_")

# Get a vector with T2D donors IDs
t2d_donors <- common_seu_sub[[]] %>% filter(disease == "T2D") %>% pull(donor_id) %>% unique()
# Exclude cell types having too few cells or donors 
#and pseudobulk samples (Annotation_Level3 + donor_id) having fewer than 20 cells
cell_types_exclude <- c("pDC", "dnT", "cDC1", "atypical-B", "Plasma-Cell", "ILC", "DC-SIGLEC6hi", "Platelet", "CD56+-NK", "Treg") 
types <-setdiff(unique(common_seu_sub$Annotation_Level3), cell_types_exclude)
cell_counts <- common_seu_sub@meta.data %>% 
  filter(Annotation_Level3 %in% types) %>%  
  group_by(donor_id, Annotation_Level3) %>%
  summarise(n_cells = n(), total_UMI = sum(nCount_RNA),         
    mean_UMI_per_cell = mean(nCount_RNA),    
    .groups = "drop")
cell_counts$Annotation_Level3 <- gsub("_", "-", cell_counts$Annotation_Level3)
cell_counts$donor_id <- gsub("_", "-", cell_counts$donor_id)
cell_counts$pseudo <- paste(cell_counts$donor_id, cell_counts$Annotation_Level3, sep="_")
filtered_cell_counts <- cell_counts %>% filter(n_cells >= 20)
filtered_pseudo <- filtered_cell_counts$pseudo

# Subset data for selected pseudobulk samples
common_seu_sub_filt <- subset(common_seu_sub, subset = pseudo %in% filtered_pseudo)

# Save only genes expressed in at least 0.1% of cells
vec_cells_per_gene <- rowSums(LayerData(common_seu_sub_filt, assay = "RNA", layer = "counts") > 0)
vec_genes_to_keep <- names(vec_cells_per_gene)[which(vec_cells_per_gene >= dim(common_seu_sub_filt)[2]*0.001)]
common_seu_sub_filt <- common_seu_sub_filt[vec_genes_to_keep, ]

# Aggregate pseudobulk samples
pseudo_seu_sub <- AggregateExpression(common_seu_sub_filt, assays = "RNA",  return.seurat = T, group.by = c("donor_id", "Annotation_Level3"))

# Add columns to metadata
donor_to_batch <- unique(common_seu_sub_filt@meta.data[, c("donor_id", "batch")])
pseudo_seu_sub@meta.data$disease <- ifelse(pseudo_seu_sub@meta.data$donor_id %in% t2d_donors,
                                          "T2D", "normal")
pseudo_seu_sub@meta.data$batch <- donor_to_batch$batch[
    match(pseudo_seu_sub$donor_id, donor_to_batch$donor_id)
]
pseudo_seu_sub@meta.data$donor_id <- gsub("-", "_", pseudo_seu_sub@meta.data$donor_id)
pseudo_seu_sub@meta.data$Annotation_Level3	 <- gsub("-", "_", pseudo_seu_sub@meta.data$Annotation_Level3)

# Save metadata into file
write.csv(pseudo_seu_sub@meta.data, "T2D_dataset/Data/Pseudobulk/pseudo_data_20_metadata.csv")

# Get DESeq2 normalised expression data table(columns = genes, rows = samples)
gene_metadata_sub <- gene_metadata[rownames(common_seu_sub_filt), ]
rownames(pseudo_seu_sub) <- gene_metadata_sub$feature_name
pseudo_counts <- as.matrix(GetAssayData(pseudo_seu_sub, assay = "RNA", layer = "counts"))
col_data <- data.frame(
    row.names = colnames(pseudo_seu_sub),
    condition = pseudo_seu_sub@meta.data$disease
)

dds <- DESeqDataSetFromMatrix(
    countData = pseudo_counts,
    colData = col_data,
    design = ~ 1  
)
dds <- estimateSizeFactors(dds)
normalized_counts <- counts(dds, normalized = TRUE)
data_norm <- t(as.data.frame(normalized_counts))

# Subset only marker lncRNA expression data and save it
mark_lnc_df <- read.csv("edgeR/summary_table_deg_lncrna_all_types.csv", row.names = 1)
cell_types_exclude <- gsub("-", "_", cell_types_exclude)
mark_lnc_df_filt <- mark_lnc_df %>% filter(!(Annotation_Level3 %in% cell_types_exclude))
mark_lnc_vec <- unique(gene_metadata[mark_lnc_df_filt$ens_id, "feature_name"])
data_norm_lnc <- data_norm[, mark_lnc_vec]
write.csv(data_norm_lnc, "T2D_dataset/Data/Pseudobulk/pseudo_data_norm_20_filt_lnc.csv")