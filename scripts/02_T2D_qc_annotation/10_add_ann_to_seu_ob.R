
# Attach cell annotations and a low-quality flag to a post-QC T2D PBMC Seurat object:
#   1. Merge per-cell-type annotation tables with metadata by barcode
#   2. Handle platelet-flagged, wrongly clustered, and unannotated cells, flag low-quality cells
#   3. Subset good-quality cells, add Аnnotation_Level1 
#   4. Convert gene symbols to Ensembl IDs 
# Output: annotated Seurat objects (all cells and good-quality cells) with Ensembl IDs

# 1. SET UP

# LOAD LIBRARIES
library(tidyverse)
library(Seurat)
library(patchwork)
library(ggplot2)
library(Matrix)

# LOAD DATA 
# Seurat object with cells after second-round QC
seurat_t2d <- readRDS("T2D_dataset/03_RCA_RDS/Seu_ob_DM2_10_after_QC2.rds")
# Get metadata table
seu_metadata <- seurat_t2d@meta.data

# CREATE FOLDERS
data_dir <- "T2D_dataset/Data"
if (!dir.exists(data_dir)) {
    dir.create(data_dir, recursive = TRUE)}

# 2. ADD ANNOTATION TO METADATA

# Rbind annotation tables for each cell type
cell_types <- c("B_cells", "pDC_Myeloid", "Platelet", "T_NK_CD4", "T_NK_nonCD4")
for (i in cell_types){
    table_i <- read.csv(paste0("T2D_dataset/Annotation_res/", i, "_1.meta_data_annotated.csv"))
    table_i <- table_i %>% select(barcode, Annotation_Level3_SingleR_labels, Annotation_Level3)
    print(paste0(i, " : ", sum(is.na(table_i$Annotation_Level3))))
    if(i =="B_cells"){
        all_metadata_ann <- table_i      
    } else {
        all_metadata_ann <-  rbind(all_metadata_ann, table_i)
    }
}
# Merge with metadata by barcode
all_metadata <- merge(seu_metadata, all_metadata_ann, by = "barcode", all.x = TRUE)

# Merge information about platelet doublets
cell_types <- c("B_cells", "pDC_Myeloid",  "T_NK")
all_plat_barcodes <- c()
for (i in cell_types){
    barcode_i <- readRDS(paste0("T2D_dataset/05_Platelet_QC/Plots/", i, "_Barcode_list_of_platelet_flagged_cells.rds"))
    all_plat_barcodes <- c(all_plat_barcodes, barcode_i)
}
# Change a label for Platelet flagged cells

all_metadata$Annotation_Level3<- ifelse(all_metadata$barcode %in% all_plat_barcodes, 
                                             paste0(all_metadata$Annotation_Level1_RCA,"_platelet_flagged_cell"),
                                             all_metadata$Annotation_Level3)

# Mark cells from other types that were wrongly clustered 
other_type_barcodes_b <- read_tsv("T2D_dataset/06_sub_clustering_1/other_type_barcodes/B_cells_other_types_barcodes.tsv")
other_type_barcodes_m <- read_tsv("T2D_dataset/06_sub_clustering_1/other_type_barcodes/pDC_Myeloid_other_types_barcodes.tsv")
barcode_M <- other_type_barcodes_m %>% filter(!(Annotation_Level3_SingleR_labels %in%
                                c("CD16+_NK", "CD4+_T_cm", "CD4+_T_naive", "ILC"))) %>% 
                        pull(barcode)
barcode_B <- other_type_barcodes_b%>% pull(barcode)
wrong_barcodes <- c(barcode_M, barcode_B)

# Overwrite Annotation_Level3 for barcodes wrongly clustered with other cell types
#Myeloid_unknown
all_metadata$Annotation_Level3<- ifelse(all_metadata$barcode %in% barcode_M, 
                                             "Myeloid_unknown",
                                             all_metadata$Annotation_Level3)

#B_unknown
all_metadata$Annotation_Level3<- ifelse(all_metadata$barcode %in% barcode_B, 
                                             "B_unknown",
                                             all_metadata$Annotation_Level3)
# # Fill NA values in Annotation_Level3 with "NK_T_unknown"
all_metadata$Annotation_Level3 <- ifelse(is.na(all_metadata$Annotation_Level3), 
                                            "NK_T_unknown",
                                             all_metadata$Annotation_Level3)

# Flagged cells with uncertain annotation 
bad_annotation <- c("Myeloid_unknown", "B cells_platelet_flagged_cell", 
                    "Monocytes_platelet_flagged_cell", "T cells_platelet_flagged_cell",
                   "NK_T_unknown", "NK cells_platelet_flagged_cell", "B_unknown", "memory_B",
                    "cDC_platelet_flagged_cell", "pDC_platelet_flagged_cell", "Plasma cells_platelet_flagged_cell")
all_metadata$Low_quality_cells <- all_metadata$Annotation_Level3 %in% bad_annotation

# Select needed columns from metadata
names(all_metadata)[names(all_metadata) == "orig.ident"] <- "donor_id"
all_metadata_short <- all_metadata %>% select(barcode, donor_id,
                                              nCount_RNA, nFeature_RNA, percent.mt, batch, orig.barcode,
                                             Annotation_Level1_RCA, Annotation_Level3_SingleR_labels,
                                             Annotation_Level3, Low_quality_cells)
rownames(all_metadata_short) <- all_metadata_short$barcode

# Create a new Seurat object with cell annotation
matrix <- as.matrix(GetAssayData(seurat_t2d, assay = "RNA", layer = "counts"))
seu_ob_t2d_an_all_cells <- CreateSeuratObject(counts = matrix[, all_metadata_short$barcode],
                                  meta.data = all_metadata_short)
saveRDS(seu_ob_t2d_an_all_cells, paste0(data_dir,"/T2D_DM2_10_seu_ob_all_ann_cells_after_QC2.rds"))

# # Subset cells with Low_quality_cells == FALSE
seu_ob_t2d_good_cells <- subset(seu_ob_t2d_an_all_cells, subset=Low_quality_cells == FALSE)

# Add the 1st Annotation level
Myeloid <- c("CD14+_Monocyte", "CD16+_Monocyte", "cDC1", "cDC2")
B <- c("atypical_B", "memory_B_IGHMhi", "memory_B_IGHMlo", "naive_B")
DC <- c("pDC", "DC_SIGLEC6hi")
NK <- c("CD16+_NK", "CD56+_NK")
T <- c("CD4+_T_cm", "CD4+_T_cyt", "CD4+_T_em", "CD4+_T_naive", "CD8+_T_GZMBhi", 
       "CD8+_T_GZMKhi", "CD8+_T_naive", "dnT", "gdT_GZMBhi", "gdT_GZMKhi", "MAIT", "Treg")

seu_ob_t2d_good_cells@meta.data$Annotation_Level1 <- seu_ob_t2d_good_cells@meta.data$Annotation_Level3
seu_ob_t2d_good_cells@meta.data$Annotation_Level1[seu_ob_t2d_good_cells@meta.data$Annotation_Level3 %in% 
                                                 Myeloid] <- "Myeloid"
seu_ob_t2d_good_cells@meta.data$Annotation_Level1[seu_ob_t2d_good_cells@meta.data$Annotation_Level3 %in% 
                                                 B] <- "B"
seu_ob_t2d_good_cells@meta.data$Annotation_Level1[seu_ob_t2d_good_cells@meta.data$Annotation_Level3 %in% 
                                                 DC] <- "DC"
seu_ob_t2d_good_cells@meta.data$Annotation_Level1[seu_ob_t2d_good_cells@meta.data$Annotation_Level3 %in% 
                                                 NK] <- "NK"
seu_ob_t2d_good_cells@meta.data$Annotation_Level1[seu_ob_t2d_good_cells@meta.data$Annotation_Level3 %in% 
                                                 T] <- "T"
# Change gene names to Ensembl IDs
meta_data <- read.table("GSE268210_RAW/GSM8287980_PBMC_DM_2_GEX_features.tsv.gz", sep="\t", header = FALSE)

rename_vector <- setNames(meta_data$V1, meta_data$V2)
current_genes <- rownames(seu_ob_t2d_good_cells)
g <- !(current_genes %in% names(rename_vector))
current_genes[g] <- gsub("\\.\\d+$", "", current_genes[g])

if (identical(current_genes, meta_data$V2)) {
    rownames(seu_ob_t2d_good_cells) <- meta_data$V1
    rownames(seu_ob_t2d_good_cells[["RNA"]]) <- meta_data$V1
    saveRDS(seu_ob_t2d_good_cells, paste0(data_dir, "/T2D_DM2_10_good_cells_ann.rds"))
}else {
     warning("Gene order in the Seurat object differs from meta_data$V2")
}
