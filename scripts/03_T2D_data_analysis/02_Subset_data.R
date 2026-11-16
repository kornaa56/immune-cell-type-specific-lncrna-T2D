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
# Our aim was to select aproximately the same number of control donors(42) and T2D donors(34) for further analysis
# based on number of cells in pseudobulk samples(donor_id + Annotation_Level3)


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

# Check how many T2D donors have got pseudobulk samples with fewer 50 cells across cell types
filtered_counts_t2d <- cell_counts_t2d %>% filter(n_cells >= 50)
pseudo_t2d <- filtered_counts_t2d$pseudo
donor_t2d <- unique(filtered_counts_t2d$donor_id)
print(table(filtered_counts_t2d$Annotation_Level3))

# Choose healthy donors with age from 40 to 66 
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

# Filter healthy donors by age(sel_donors_norm) and number of cell type after filtration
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

# Check the distribution parametrs for selected control donors
kr_seu$donor_id <- gsub("-", "_", kr_seu$donor_id)
ages <- kr_seu@meta.data %>% filter(donor_id %in% donor_norm) %>% pull(age)
mean_age <- mean(ages, na.rm = TRUE)
sd_age <- sd(ages, na.rm = TRUE)
cat("Mean ± SD:", round(mean_age, 1), "±", round(sd_age, 1), "\n") #  50.8 ± 8.1 

# Create subset Seurat object
common_seu_sub_donors <- subset(common_seu, subset = donor_id %in%c(donor_t2d, donor_norm))
saveRDS(common_seu_sub_donors, "T2D_dataset/Data/T2D_Healthy_dataset_seu_ob_76_donors.rds")