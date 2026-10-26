# Adapted from AIDA Phase 1 (Prabhakar lab)
# https://github.com/prabhakarlab/AIDA_Phase1
# License: not specified (see repo); used for academic research only.
# Publication: Kock et al. (2025). Asian diversity in human immune cells.
#              Cell, 188(8), 2288-2306.e24.
#              https://doi.org/10.1016/j.cell.2025.02.017
# Modifications: rewritten for T2D dataset.

# Platelet QC for T2D PBMC data: split by cell type groups, filter genes,
# flag platelet-like cells by marker expression, and remove them.

# 1. SET UP

# LOAD LIBRARIES
library(tidyverse)
library(Seurat)
library(patchwork)
library(ggplot2)
library(readr)

# SPLIT SEURAT OBJECT BY CELL TYPES
seurat_all <- readRDS("T2D_dataset/03_RCA_RDS/Seu_ob_DM2_10_after_QC2.rds")
# B cells
seurat_B <- subset(seurat_all, subset = Annotation_Level1_RCA %in% c("B cells", "Plasma cells"))
saveRDS(seurat_B, "T2D_dataset/05_Platelet_QC/RDS/Seu_ob_DM2_10_B_after_QC2.rds")

#T_NK cells
seurat_T_NK <- subset(seurat_all, subset = Annotation_Level1_RCA %in% c('NK cells', 'T cells'))
saveRDS(seurat_T_NK, "T2D_dataset/05_Platelet_QC/RDS/Seu_ob_DM2_10_T_NK_after_QC2.rds")

# pDC_Myeloid
seurat_pDC_Myeloid <- subset(seurat_all, subset = Annotation_Level1_RCA %in% c('Monocytes', 'cDC', 'pDC'))
saveRDS(seurat_pDC_Myeloid, "T2D_dataset/05_Platelet_QC/RDS/Seu_ob_DM2_10_pDC_Myeloid_after_QC2.rds")

# Platelet
seurat_Platelet <- subset(seurat_t2d, subset = Annotation_Level1_RCA %in% c('Platelet'))
saveRDS(seurat_Platelet, "T2D_dataset/05_Platelet_QC/RDS/Seu_ob_DM2_10_Platelet_after_QC2.rds")


# SET UP PATHS AND PARAMETERS
marker_genes = c("ITGA2B","PF4","TUBB1","PPBP")
threshold = 0.3
plotdir <- "T2D_dataset/05_Platelet_QC/Plots"
check.labels <- "batch"
rdsdir <- "T2D_dataset/05_Platelet_QC/RDS"

# The pipeline below was run for each cell type group separately (B cells, T_NK cells, pDC_Myeloid)

# LOAD DATA
seurat_ob <-  readRDS("T2D_dataset/05_Platelet_QC/RDS/Seu_ob_DM2_10_T_NK_after_QC2.rds")
name_cell_type <- "T_NK"

#2. FILTER GENES

# Filter out genes expressed in less than 0.1% of cells
vec_cells_per_gene <- rowSums(LayerData(seurat_ob, assay = "RNA", layer = "counts") > 0)
vec_genes_to_keep <- names(vec_cells_per_gene)[which(vec_cells_per_gene >= dim(seurat_ob)[2]*0.001)]
seurat_subset <- seurat_ob[vec_genes_to_keep, ]
# Compare the number of genes before and after filtering
gene_cell_number <- rbind(dim(seurat_ob), dim(seurat_subset))
#gene_cell_number

DefaultAssay(seurat_subset)<-'RNA'
seurat_subset <- NormalizeData(seurat_subset, normalization.method = "LogNormalize", scale.factor = 10000)


# PLATELET QC
PBMC_r <-seurat_subset
PBMC_r <-FindVariableFeatures(PBMC_r, selection.method = "vst", nfeatures = 2000) 
PBMC_r <-ScaleData(PBMC_r) %>% RunPCA() %>% RunUMAP(reduction = "pca", dims = 1:30) 
DefaultAssay(PBMC_r) <- 'RNA'
png(file = file.path(plotdir,paste0(name_cell_type,"_UMAP_of_seurat_marker_genes_QC.png")),width=600, height=600, type = "cairo")
FeaturePlot(PBMC_r, slot = 'data', features = unlist(marker_genes), ncol = 2) 
dev.off()

# Compute the number of cells expressing platelet markers and their average expression
marker.df <- data.frame()
exp_m <- LayerData(PBMC_r, assay = "RNA", layer = "data")
for (i in (1:length(marker_genes))){
  gene_ij <- marker_genes[i]
    if (gene_ij %in% rownames(exp_m)) {
        marker.ij <- exp_m[marker_genes[i],]
        number.ij <- sum(marker.ij>0)
        exp_per.ij <- round(sum(marker.ij>0)*100/length(marker.ij),4)
        exp_mean.ij.all<- round(mean(marker.ij),4)
        exp_mean.ij<- round(sum(marker.ij)/sum(marker.ij>0),4)
        cut.off.val <- min(head(sort(marker.ij,decreasing=TRUE),n=round(threshold*number.ij,0)))
      }else {
        exp_per.ij  = 0
        exp_mean.ij = 0
        exp_mean.ij.all = 0
        cut.off.val=0}
      marker.df.tmp <- data.frame(gene=gene_ij, 
                                  num_expressed_cells = number.ij, 
                                  percentage_expressed_cells=exp_per.ij, 
                                  mean_expression_expressed_only = exp_mean.ij, 
                                  mean_expression_all = exp_mean.ij.all,
                                  cut_off_expression = cut.off.val)
      marker.df <- rbind(marker.df,marker.df.tmp)
}
marker.df$percentage_expressed_cells <- paste0(round(marker.df$percentage_expressed_cells,2),"%")
write.csv(marker.df,file.path(plotdir,paste0(name_cell_type,"_Expression_percentage_mean_QC.csv")))
rm(gene_ij,exp_per.ij, exp_mean.ij.all, exp_mean.ij, marker.df.tmp, marker.ij)

# Flag platelet-like cells by total expression of platelet marker genes
exp.df = LayerData(PBMC_r, assay = "RNA", layer = "data")[marker_genes,]
sum.per.cell = apply(exp.df,2, FUN=sum)
number.of.exp.cells = sum(sum.per.cell>0)
number.cells = round(threshold*number.of.exp.cells,0)
cut.off = min(head(sort(sum.per.cell,decreasing=TRUE),n=number.cells))
barcodes.removed.sum <- names(head(sort(sum.per.cell,decreasing=TRUE),n=number.cells))
saveRDS(barcodes.removed.sum,file.path(plotdir,paste0(name_cell_type,"_Barcode_list_of_platelet_flagged_cells.rds")))

subset.flagged = subset(seurat_subset, cells = barcodes.removed.sum)
write.csv(data.frame(table(subset.flagged[[check.labels]])), paste0(plotdir, "/", name_cell_type,"_",check.labels,"_removed_flagged_cells.csv"))

#  Save UMAP with the flagged platelet-like cells
png(paste0(plotdir, "/",name_cell_type,"_UMAP_flagged_platelet.png"), type = "cairo",height=500, width= 500)
DimPlot(PBMC_r,group.by = "batch", pt.size = 0.5, cells.highlight = barcodes.removed.sum,
        cols.highlight = "#DE2D26") + NoLegend() + labs(title = paste0(name_cell_type,"_platelet_flagged_cells"))
dev.off()

# Remove the flagged cells
seurat_subset <- subset(seurat_subset, cells = barcodes.removed.sum, invert = TRUE)
saveRDS(seurat_subset,paste0(rdsdir, "/", name_cell_type,"_seurat_object_filtered_normalized_Platelet_QC.rds"))