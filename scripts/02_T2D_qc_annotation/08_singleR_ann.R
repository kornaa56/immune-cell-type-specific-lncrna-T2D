
# Transfer cell annotation from AIDA Korean dataset to T2D dataset for each cell type group separatly
# ((B cells, T_NK cells, pDC_Myeloid) and then for 1) CD4+ T cells, dnT  and 2) CD8+ T cells, NK, ILC:):
#   1. Downsamples reference dataset
#   2. Transfer labels using SingleR
#   3. Plot QC metrics
# Output: Dataframe with transfered labels  + QC plots

# 1. SET UP
# LOAD LIBRARIES
library(tidyverse)
library(Seurat)
library(SingleR)
library(SingleCellExperiment)
library(scuttle)
library(ggplot2)
library(pheatmap)

# CREATE  OUTPUT FOLDERS
dir_qc <- "T2D_dataset/06_SingleR/QC_plots"
if (!dir.exists(dir_qc)) {
    dir.create(dir_qc, recursive = TRUE)}

dir_rds <- "T2D_dataset/06_SingleR/predictions_RDS"
if (!dir.exists(dir_rds)) {
    dir.create(dir_rds, recursive = TRUE)}

# 2.  CREATE REFERENCE DATASET
# Load AIDA Korean data
aida_data <- readRDS("T2D_dataset/KR_subset_seu_ob.rds")

# Downsample cells to create reference dataset for SingleR
meta <- aida_data[[]]
meta$barcode <- rownames(meta)
cell_types <- unique(aida_data[[]]$Annotation_Level3)
donors <- unique((aida_data[[]]$donor_id))
n_cells_per_donor <- 5
target_per_type <- 340

cells_to_keep <- c()

for(ct in cell_types) {
    print(ct)
    
    ct_meta <- meta[meta$Annotation_Level3 == ct, ]
    
    if(nrow(ct_meta) < target_per_type) {

        cells_to_keep <- c(cells_to_keep, ct_meta$barcode)
        print(paste("Total for", ct, ":", nrow(ct_meta), "cells (all)"))
    } else {

        donor_cells <- c()
        
        for(donor in donors) {
            donor_meta <- ct_meta[ct_meta$donor_id == donor, ]
            if(nrow(donor_meta) > 0) {
                n_take <- min(n_cells_per_donor, nrow(donor_meta))
                sampled <- sample(donor_meta$barcode, n_take)
                donor_cells <- c(donor_cells, sampled)
            }
        }
        
        cells_to_keep <- c(cells_to_keep, donor_cells)
        print(paste("Total for", ct, ":", length(donor_cells), "cells"))
    }
}

print(paste("Total reference size:", length(cells_to_keep), "cells"))

aida_ref <- subset(aida_data, cells = cells_to_keep)
saveRDS(aida_ref, "T2D_dataset/KR_reference_SingleR_seu_ob.rds")

# Convert reference data into SingleCellExperiment object
counts_matrix <- as.matrix(GetAssayData(aida_ref, assay = "RNA", layer = "counts"))
sce_ref <- SingleCellExperiment(assays = list(counts = counts_matrix))
colData(sce_ref) <- DataFrame(aida_ref[[]])
sce_ref <- logNormCounts(sce_ref)
saveRDS(sce_ref, "T2D_dataset/KR_reference_SingleR_sce.rds")

# The pipeline below was run for each cell type group separately (B cells, T_NK cells, pDC_Myeloid) 
# and for T_NK subgroups (1) CD4+ T cells, dnT  and 2) CD8+ T cells, NK, ILC)

# 3. PREPARE TEST DATASET

# Set cell type group, integration algoritm and load the Seurat object
cell_type <- "B_cells"
integ_type <- "Harmony" # or RPCA
seu_ob <- readRDS(paste0("T2D_dataset/05_Platelet_QC/RDS_integrated_1/",cell_type,"_integrated_",integ_type,".rds"))

meta_data <- read.table("GSE268210_RAW/GSM8287980_PBMC_DM_2_GEX_features.tsv.gz",
                         sep="\t", header = FALSE)

# Transform gene names in counts matrix into gene ids
rename_vector <- setNames(meta_data$V1, meta_data$V2)
current_genes <- rownames(seu_ob)
new_genes <- ifelse(current_genes %in% names(rename_vector),
                    rename_vector[current_genes],
                    current_genes)
rownames(seu_ob) <- new_genes
rownames(seu_ob[["RNA"]]) <- new_genes

# Convert test data into SingleCellExperiment object
counts_matrix <- as.matrix(GetAssayData(seu_ob, assay = "RNA", layer = "counts"))
sce_test <- SingleCellExperiment(assays = list(counts = counts_matrix))
sce_test <- logNormCounts(sce_test)

# 4. TRANSFER LABELS
sce_ref <- readRDS("T2D_dataset/KR_reference_SingleR_sce.rds")
pred <- SingleR(test=sce_test, ref=sce_ref, labels=sce_ref$Annotation_Level3, de.method="wilcox", de.n=20) 

saveRDS(pred, paste0(dir_rds, "/", cell_type, 
                    "_pred.rds"))
to.remove <- is.na(pred$pruned.labels)
print(table(Label=pred$labels, Removed=to.remove))

# 5. QUALITY CONTROL
# Create a heatmap of the SingleR assignment scores across all cell-label combinations.
p <- plotScoreHeatmap(pred, show.labels = TRUE, max.labels = 20) 
ggsave(paste0(dir_qc, "/", cell_type, "_score_heatmap.png"), p, width = 10, height = 8)

cell_counts <- table(pred$pruned.labels)
not_rare_types <- names(cell_counts[cell_counts > 2 ])

# Plot the distribution of deltas (the gap between the assignment score for the assigned label and 
# those of the remaining labels) across cells assigned to each reference label.
p <- plotDeltaDistribution(pred,   labels.use = not_rare_types)
ggsave(paste0(dir_qc, "/", cell_type, "_delta_distrib.png"), p, width = 10, height = 8)
