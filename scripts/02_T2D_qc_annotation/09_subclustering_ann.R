


# 1. SET UP

# LOAD LIBRARIES
library(tidyverse)
library(Seurat)
library(patchwork)
library(ggplot2)
library(SingleR)
library(readr)

# CREATE FOLDERS
umap_dir <- "T2D_dataset/06_sub_clustering_1/UMAP"
if (!dir.exists(umap_dir)) {
    dir.create(umap_dir, recursive = TRUE)}

plot_dir <- "T2D_dataset/06_sub_clustering_1/Plots"
if (!dir.exists(plot_dir)) {
    dir.create(plot_dir, recursive = TRUE)}

rds_dir <- "T2D_dataset/06_sub_clustering_1/RDS"
if (!dir.exists(rds_dir)) {
    dir.create(rds_dir, recursive = TRUE)}

deg_dir <- "T2D_dataset/06_sub_clustering_1/DEG"
if (!dir.exists(deg_dir)) {
    dir.create(deg_dir, recursive = TRUE)}

an_dir <- "T2D_dataset/Annotation_res"
if (!dir.exists(an_dir)) {
    dir.create(an_dir, recursive = TRUE)}

# SET UP PARAMETRS
cell_type = "T_NK_CD4"
cell_type_title = "T_NK_CD4"
integ_type <=  "RPCA" # or Harmony
res_parameter = 2
title_change = paste0("Subclustering RPCA ",cell_type_title, ", resolution = ",  res_parameter)

# LOAD DATA 
# Seurat object after integratiom
seu_ob <-readRDS(paste0("T2D_dataset/05_Platelet_QC/RDS_integrated_1/",cell_type,"_integrated_",integ_type,".rds"))

# SingleR output data frame
pred <- readRDS(paste0("T2D_dataset/06_SingleR/predictions_RDS/", cell_type, 
                    "_pred.rds"))

# 2. ADD TRANSFERED ANNOTATION TO SEURAT OBJECT
# Set a name foe missing labels
unassigned <- "NK_T_unknown"
seu_ob$Annotation_Level3_SingleR_labels <- ifelse(is.na(pred$pruned.labels), 
                                     unassigned, 
                                     pred$pruned.labels)
seu_ob$singleR_delta <- pred$delta.next

# All cells whose labels are not belong to this cell group, are labeled as uknown
vec_types <- c("CD16+_NK", "CD4+_T", "CD56+_NK", "CD8+_T", "dnT", "gdT", "ILC", "NK", "T", "CD4+_T_cm",
              "CD4+_T_cyt", "CD4+_T_em", "CD4+_T_naive", "CD8+_T_GZMBhi", "CD8+_T_GZMKhi", "CD8+_T_naive", "dnT",
              "gdT_GZMBhi", "gdT_GZMKhi", "ILC", "MAIT", "NK_T_unknown")
seu_ob$Annotation_Level3_SingleR_labels <- ifelse(seu_ob$Annotation_Level3_SingleR_labels %in% vec_types, 
                                     seu_ob$Annotation_Level3_SingleR_labels, 
                                     unassigned)

# 3. CLUSTERING
if (integ_type == "RPCA"){
    DefaultAssay(seu_ob) <- 'integrated'
    vec_features <- rownames(seu_ob)
    seu_ob <- ScaleData(seu_ob, features = vec_features)
    seu_ob<- RunPCA(seu_ob)
    ElbowPlot(seu_ob,ndims =30)

    seu_ob <- FindNeighbors(seu_ob, dims = 1:30)
    seu_ob<- FindClusters(seu_ob, resolution = res_parameter)
    seu_ob <- RunUMAP(seu_ob, reduction = "pca", dims = 1:30)
    DefaultAssay(seu_ob) <- "RNA"
    seu_ob <- JoinLayers(seu_ob)
    } else {
        seu_ob <- FindNeighbors(seu_ob, reduction = "harmony", dims = 1:30)
        seu_ob <- FindClusters(seu_ob, resolution = res_parameter)  
        seu_ob <- RunUMAP(seu_ob, reduction = "harmony", dims = 1:30)
    }

# Save UMAPs
png(paste0(umap_dir, "/", cell_type,"_3.UMAP_seurat_cluster.png"), type = "cairo", height=800, width= 800)
DimPlot(seu_ob,pt.size = 0.5, label = TRUE) + labs(title = title_change)
dev.off()

png(paste0(umap_dir,"/", cell_type,"_3.UMAP_seurat_cluster_batch.png"), type = "cairo", height=800, width= 800)
DimPlot(seu_ob,pt.size = 0.5, group.by = "batch") + labs(title = title_change)
dev.off()

png(paste0(umap_dir, "/", cell_type,"_3.UMAP_seurat_cluster_singleR_labels.png"), type = "cairo", height=800, width= 800)
DimPlot(seu_ob,pt.size = 0.5, group.by = "Annotation_Level3_SingleR_labels",  label = TRUE, label.size = 6) + labs(title = title_change)
dev.off()

tab <- table(cluster=seu_ob$seurat_clusters, label=seu_ob$Annotation_Level3_SingleR_labels) 
pheatmap::pheatmap(log10(tab+10), 
                   color=colorRampPalette(c("white", "blue"))(101),
                   filename = paste0(plot_dir, "/", cell_type, "_ano_heatmap.png"),  
                   width = 8,                 
                   height = 6,               
                   main = paste0(cell_type_title, ", SingleR annotation, resolution = ", res_parameter)) 

saveRDS(seu_ob, paste0(rds_dir, "/", cell_type, "_1.subclustering_reintegrated.rds"))

seu_ob <- readRDS(paste0(rds_dir, "/", cell_type, "_1.subclustering_reintegrated.rds"))

# Add information about TCR to metadata
if (cell_type %in% c("T_NK", "T_NK_CD4", "T_NK_nonCD4")){
    tcr_table <- read.csv("T2D_dataset/GSE268210_meta_data/TCR_DM2_10.csv")
    seu_ob$TCR <- ifelse(seu_ob$orig.barcode %in% tcr_barcode,
                    "TCR+",
                     "TCR-")
    png(paste0(umap_dir, cell_type,"_3.UMAP_seurat_cluster_TCR.png"), type = "cairo", height=800, width= 800)
    DimPlot(seu_ob,pt.size = 0.5, group.by = "TCR") + labs(title = title_change)
    dev.off()
}

# 4. MARKER GENES PLOTS
load(file='scripts/02_T2D_qc_annotation/marker_list.rda')

# Plot basic markers
png(file = file.path(plot_dir,paste0(cell_type,"4.basic_marker_dot_plot.png")),width=2000, height=900, type = "cairo")
DotPlot(seu_ob, features = basic.marker , assay = 'RNA') +
  geom_point(aes(size=pct.exp), shape = 21, colour="black", stroke=0.5) +
  guides(size=guide_legend(override.aes=list(shape=21, colour="black", fill="white"))) +
  RotatedAxis() + labs(title = paste0(title_change,"_basic_marker"))
dev.off()

# Plot marker genes for each cell type
seurat_obj <- seu_ob
if(cell_type == "B_cells"){
  
  ##overall
  png(file = file.path(plot_dir,paste0(cell_type,"3.feature_plot_marker_genes.png")),width=1000, height=1200, type = "cairo")
  print(FeaturePlot(seurat_obj, slot = 'data', features = unlist(marker_genes_B_plasma), ncol = 4))
  dev.off()
  png(file = file.path(plot_dir,paste0(cell_type,"4.dot_plot_overall_marker.png")),width=500, height=700, type = "cairo")
  print(DotPlot(seurat_obj, features = markers.basic , assay = 'RNA') +
          geom_point(aes(size=pct.exp), shape = 21, colour="black", stroke=0.5) +
          guides(size=guide_legend(override.aes=list(shape=21, colour="black", fill="white"))) +
          RotatedAxis() + labs(title = paste0(title_change,"_basic_gene")))
  dev.off()
  png(file = file.path(plot_dir,paste0(cell_type,"4.dot_plot_overall_marker_splitted.png")),width=800, height=700, type = "cairo")
  print(DotPlot(seurat_obj, features = marker_genes_B_plasma , assay = 'RNA') +
          geom_point(aes(size=pct.exp), shape = 21, colour="black", stroke=0.5) +
          guides(size=guide_legend(override.aes=list(shape=21, colour="black", fill="white"))) +
          RotatedAxis() + labs(title = paste0(title_change,"_overall_gene")))
  dev.off()
  png(file = file.path(plot_dir,paste0(cell_type,"4.violin_plot_all.png")),width=1500, height=1000, type = "cairo")
  print(VlnPlot(seurat_obj,features =unlist(marker_genes_B_plasma) , pt.size = 0, ncol = 4))
  dev.off()
  
  ##naive
  png(file = file.path(plot_dir,paste0(cell_type,"4.dot_plot_naive_transional.png")),width=600, height=700, type = "cairo")
  print(DotPlot(seurat_obj, features = markers.naive, assay = 'RNA') +
          geom_point(aes(size=pct.exp), shape = 21, colour="black", stroke=0.5) +
          guides(size=guide_legend(override.aes=list(shape=21, colour="black", fill="white"))) +
          RotatedAxis() + labs(title = paste0(title_change,"_naiveB_gene")))
  dev.off()
  png(file = file.path(plot_dir,paste0(cell_type,"4.violin_plot_naive_transional.png")),width=1700, height=900, type = "cairo")
  print(VlnPlot(seurat_obj,features =markers.naive , pt.size = 0, ncol = 4))
  dev.off()
  
  ##memory
  png(file = file.path(plot_dir,paste0(cell_type,"4.dot_plot_memory.png")),width=600, height=700, type = "cairo")
  print(DotPlot(seurat_obj, features = markers.memory, assay = 'RNA') +
          geom_point(aes(size=pct.exp), shape = 21, colour="black", stroke=0.5) +
          guides(size=guide_legend(override.aes=list(shape=21, colour="black", fill="white"))) +
          RotatedAxis() + labs(title = paste0(title_change,"_memoryB_gene")))
  dev.off()
  png(file = file.path(plot_dir,paste0(cell_type,"4.violin_plot_memory.png")),width=2000, height=600, type = "cairo")
  print(VlnPlot(seurat_obj,features =markers.memory , pt.size = 0, ncol = 6))
  dev.off()
  
  ##atypical
  png(file = file.path(plot_dir,paste0(cell_type,"4.dot_plot_atypical.png")),width=600, height=700, type = "cairo")
  print(DotPlot(seurat_obj, features = markers.atypical, assay = 'RNA') +
          geom_point(aes(size=pct.exp), shape = 21, colour="black", stroke=0.5) +
          guides(size=guide_legend(override.aes=list(shape=21, colour="black", fill="white"))) +
          RotatedAxis() + labs(title = paste0(title_change,"_atypicalB_gene")))
  dev.off()
  png(file = file.path(plot_dir,paste0(cell_type,"4.violin_plot_atypical.png")),width=1600, height=900, type = "cairo")
  print(VlnPlot(seurat_obj,features =markers.atypical , pt.size = 0, ncol = 4))
  dev.off()
  
  ##plasma -- checking if there is plasma cells' contamination
  png(file = file.path(plot_dir,paste0(cell_type,"4.dot_plot_plasma.png")),width=400, height=700, type = "cairo")
  print(DotPlot(seurat_obj, features = markers.plasma, assay = 'RNA') +
          geom_point(aes(size=pct.exp), shape = 21, colour="black", stroke=0.5) +
          guides(size=guide_legend(override.aes=list(shape=21, colour="black", fill="white"))) +
          RotatedAxis() + labs(title = paste0(title_change,"_plasma_gene")))
  dev.off()
  png(file = file.path(plot_dir,paste0(cell_type,"4.violin_plot_plasma.png")),width=1300, height=900, type = "cairo")
  print(VlnPlot(seurat_obj,features =markers.plasma , pt.size = 0, ncol = 3))
  dev.off()
  
}else if (cell_type == "pDC_Myeloid") {
  
  ##overall
  png(file = file.path(plot_dir,paste0(cell_type,"3.feature_plot_marker_genes.png")),width=2100, height=1200, type = "cairo")
  print(FeaturePlot(seurat_obj, slot = 'data', features = unlist(marker_genes_pDC_M), ncol = 7))
  dev.off()
  png(file = file.path(plot_dir,paste0(cell_type,"4.all_dot_plot.png")),width=1200, height=800, type = "cairo")
  print(DotPlot(seurat_obj, features = marker_genes_pDC_M , assay = 'RNA') +
          geom_point(aes(size=pct.exp), shape = 21, colour="black", stroke=0.5) +
          guides(size=guide_legend(override.aes=list(shape=21, colour="black", fill="white"))) +
          RotatedAxis()+ labs(title = paste0(title_change,"_overall_gene")))
  dev.off()
  png(file = file.path(plot_dir,paste0(cell_type,"4.violin_plot_all.png")),width=2300, height=700, type = "cairo")
  print(VlnPlot(seurat_obj, slot = 'data', features = unlist(marker_genes_pDC_M), ncol = 6, pt.size = 0))
  dev.off()
  ## DC
  png(file = file.path(plot_dir,paste0(cell_type,"4.dot_plot_DC.png")),width=1200, height=900, type = "cairo")
  print(DotPlot(seurat_obj, features = markers.DC, assay = 'RNA') +
          geom_point(aes(size=pct.exp), shape = 21, colour="black", stroke=0.5) +
          guides(size=guide_legend(override.aes=list(shape=21, colour="black", fill="white"))) +
          RotatedAxis() + labs(title = paste0(title_change,"_DC_gene")))
  dev.off()
  png(file = file.path(plot_dir,paste0(cell_type,"4.violin_plot_DC.png")),width=3000, height=2000, type = "cairo")
  print(VlnPlot(seurat_obj, slot = 'data', features = unlist(markers.DC), ncol = 6, pt.size = 0))
  dev.off()
  ##monocytes
  png(file = file.path(plot_dir,paste0(cell_type,"4.dot_plot_monocytes.png")),width=900, height=900, type = "cairo")
  print(DotPlot(seurat_obj, features = markers.mono, assay = 'RNA') +
          geom_point(aes(size=pct.exp), shape = 21, colour="black", stroke=0.5) +
          guides(size=guide_legend(override.aes=list(shape=21, colour="black", fill="white"))) +
          RotatedAxis()+ labs(title = paste0(title_change,"_monocytes_gene")))
  dev.off()
  png(file = file.path(plot_dir,paste0(cell_type,"4.violin_plot_monocytes.png")),width=2200, height=1200, type = "cairo")
  print(VlnPlot(seurat_obj, slot = 'data', features = unlist(markers.mono), ncol = 5, pt.size = 0))
  dev.off()
  
}else if (cell_type %in% c("T_NK","T_NK_nonCD4","T_NK_CD4")) {
  if (cell_type == "T_NK_nonCD4") {
      features_overall <- marker_genes_T_NK_nonCD4
  }
   if (cell_type == "T_NK_CD4") {
      features_overall <- marker_genes_T_NK_CD4
  } 
  ##overall
  png(file = file.path(plot_dir,paste0(cell_type,"3.feature_plot_marker_genes.png")),width=2500, height=1500, type = "cairo")
  # print(FeaturePlot(seurat_obj, slot = 'data', features = unlist(marker_genes_T_NK), ncol = 10))
  print(FeaturePlot(seurat_obj, slot = 'data', features = unlist(marker_genes_T_NK_CD4), ncol = 10))
  dev.off()
  png(file = file.path(plot_dir,paste0(cell_type,"4.all_dot_plot.png")),width=1500, height=1200, type = "cairo")
  print(DotPlot(seurat_obj, features = features_overall , assay = 'RNA') +
          geom_point(aes(size=pct.exp), shape = 21, colour="black", stroke=0.5) +
          guides(size=guide_legend(override.aes=list(shape=21, colour="black", fill="white"))) +
          RotatedAxis() + labs(title = paste0(title_change,"_overall_gene")))
  dev.off()
  png(file = file.path(plot_dir,paste0(cell_type,"4.violin_plot_basic_marker.png")),width=1500, height=600, type = "cairo")
  print(VlnPlot(seurat_obj, slot = 'data', features = c("CD3D","CD3E","CD3G","CD8A","CD8B","CD4"), ncol = 3, pt.size = 0))
  dev.off()
  png(file = file.path(plot_dir,paste0(cell_type,"4.violin_plot_all.png")),width=4500, height=1200, type = "cairo")
  print(VlnPlot(seurat_obj, slot = 'data', features = unlist(marker_genes_T_NK), ncol = 11, pt.size = 0))
  dev.off()
  
  ## Tregs
  png(file = file.path(plot_dir,paste0(cell_type,"4.dot_plot_Tregs.png")),width=1000, height=1200, type = "cairo")
  print(DotPlot(seurat_obj, features = markers.Tregs, assay = 'RNA') +
          geom_point(aes(size=pct.exp), shape = 21, colour="black", stroke=0.5) +
          guides(size=guide_legend(override.aes=list(shape=21, colour="black", fill="white"))) +
          RotatedAxis() + labs(title = paste0(title_change,"_Tregs_gene")))
  dev.off()
  png(file = file.path(plot_dir,paste0(cell_type,"4.violin_plot_Tregs.png")),width=2700, height=800, type = "cairo")
  print(VlnPlot(seurat_obj, slot = 'data', features = markers.Tregs, ncol = 6, pt.size = 0))
  dev.off()
  
  ## CD8
  png(file = file.path(plot_dir,paste0(cell_type,"4.dot_plot_CD8T.png")),width=1000, height=1200, type = "cairo")
  print(DotPlot(seurat_obj, features = markers.CD8, assay = 'RNA') +
          geom_point(aes(size=pct.exp), shape = 21, colour="black", stroke=0.5) +
          guides(size=guide_legend(override.aes=list(shape=21, colour="black", fill="white"))) +
          RotatedAxis() + labs(title = paste0(title_change,"_CD8+T_gene")))
  dev.off()
  png(file = file.path(plot_dir,paste0(cell_type,"4.violin_plot_CD8T.png")),width=2700, height=1200, type = "cairo")
  print(VlnPlot(seurat_obj, slot = 'data', features = markers.CD8, ncol = 6, pt.size = 0))
  dev.off()
  
  ##CD4
  png(file = file.path(plot_dir,paste0(cell_type,"4.dot_plot_CD4.png")),width=1000, height=1200, type = "cairo")
  print(DotPlot(seurat_obj, features = markers.CD4, assay = 'RNA') +
          geom_point(aes(size=pct.exp), shape = 21, colour="black", stroke=0.5) +
          guides(size=guide_legend(override.aes=list(shape=21, colour="black", fill="white"))) +
          RotatedAxis() + labs(title = paste0(title_change,"_CD4+T_gene")))
  dev.off()
  png(file = file.path(plot_dir,paste0(cell_type,"4.violin_plot_CD4.png")),width=3000, height=1500, type = "cairo")
  print(VlnPlot(seurat_obj, slot = 'data', features = markers.CD4, ncol = 7, pt.size = 0))
  dev.off()
  
  ##NK + ILC
  png(file = file.path(plot_dir,paste0(cell_type,"4.dot_plot_NK.png")),width=1000, height=1200, type = "cairo")
  print(DotPlot(seurat_obj, features = markers.NK, assay = 'RNA') +
          geom_point(aes(size=pct.exp), shape = 21, colour="black", stroke=0.5) +
          guides(size=guide_legend(override.aes=list(shape=21, colour="black", fill="white"))) +
          RotatedAxis() + labs(title = paste0(title_change,"_NK_gene")))
  dev.off()
  png(file = file.path(plot_dir,paste0(cell_type,"4.violin_plot_NK.png")),width=2700, height=800, type = "cairo")
  print(VlnPlot(seurat_obj, slot = 'data', features = unlist(markers.NK), ncol = 6, pt.size = 0))
  dev.off()
  png(file = file.path(plot_dir,paste0(cell_type,"4.dot_plot_ILC.png")),width=1000, height=1200, type = "cairo")
  print(DotPlot(seurat_obj, features = markers.ILC, assay = 'RNA') +
          geom_point(aes(size=pct.exp), shape = 21, colour="black", stroke=0.5) +
          guides(size=guide_legend(override.aes=list(shape=21, colour="black", fill="white"))) +
          RotatedAxis() + labs(title = paste0(title_change,"_ILC_gene")))
  dev.off()
  png(file = file.path(plot_dir,paste0(cell_type,"4.violin_plot_ILC.png")),width=2700, height=800, type = "cairo")
  print(VlnPlot(seurat_obj, slot = 'data', features = unlist(markers.ILC), ncol = 6, pt.size = 0))
  dev.off()
}



# Сheck the NODG and number of cells of each cluster
plotdir <- "T2D_dataset/06_sub_clustering_1/Plots"
infodir <- "T2D_dataset/06_sub_clustering_1/DEG/"
seurat_obj <- seu_ob
metadata.df <- seurat_obj[[]]

info.cluster = data.frame(table(seurat_obj$seurat_clusters))
for(i in 1:nrow(info.cluster)){
  metadata.temp = filter(metadata.df,seurat_clusters == (i-1))
  info.cluster$Mean_NODG[i]= round(mean(metadata.temp$nFeature_RNA),0)
  info.cluster$Mean_count[i]= round(mean(metadata.temp$nCount_RNA),0)
  info.cluster$Median_NODG[i]= round(median(metadata.temp$nFeature_RNA),0)
  info.cluster$Median_count[i]= round(median(metadata.temp$nCount_RNA),0)
}
colnames(info.cluster) = c("Cluster","Num_cells","Mean_NODG","Mean_count","Median_NODG","Median_count")
write.csv(info.cluster,paste0(infodir, cell_type,"5.Number_of_cell_NOGD_percluster.csv"))
png(file = file.path(plotdir,paste0(cell_type,"5.Violin_plot_NODG_percluster.png")),width=1000, height=500, type = "cairo")
VlnPlot(seurat_obj, features = "nFeature_RNA", pt.size = 0) + NoLegend()
dev.off()
png(file = file.path(plotdir,paste0(cell_type,"5.Violin_plot_count_percluster.png")),width=1000, height=500, type = "cairo")
VlnPlot(seurat_obj, features = "nCount_RNA", pt.size = 0) + NoLegend() 
dev.off()

# 5. DEG ANALYSIS

plotdir <- deg_dir
DefaultAssay(seurat_obj) <- 'RNA'
pbmc.markers <- FindAllMarkers(seurat_obj,min.pct = 0.25, logfc.threshold = 0.25)
write.csv(pbmc.markers,file.path(plotdir,paste0(cell_type,"2.DEG_result_min.pct0.25_threshold0.25.csv")))
pbmc.markers.filtered = data.frame(pbmc.markers %>% group_by(cluster) %>% slice_max(n = 20, order_by = avg_log2FC))
write.csv(pbmc.markers.filtered,file.path(plotdir,paste0(cell_type,"2.DEG_result_filtered_top20_min.pct0.25_threshold0.25.csv")))
print("DEG is done")
gene.features = unique(data.frame(pbmc.markers %>% group_by(cluster) %>% slice_max(n = 5, order_by = avg_log2FC))[,7])
png(file = file.path(plotdir,paste0(cell_type,"2.dot_plot_DEG_top5.png")),width=1800, height=600, type = "cairo")
DotPlot(seurat_obj, features = gene.features, assay = 'RNA') +
  geom_point(aes(size=pct.exp), shape = 21, colour="black", stroke=0.5) +
  guides(size=guide_legend(override.aes=list(shape=21, colour="black", fill="white"))) +
  RotatedAxis() + labs(title = paste0(title_change,"_top5DEG"))
dev.off()
print("DEG is done")

plotdir <- "T2D_dataset/06_sub_clustering_1/DEG"

# Checking expression of selected marker genes (percentage, mean)
#marker gene
if(cell_type == "B_cells"){
  marker_gene = marker.per.mean.B
}else if (cell_type == "pDC_Myeloid"){
  marker_gene = marker.per.mean.pDC.M
}else if (cell_type == "T_NK"){
  marker_gene = marker.per.mean.TNK
}else if (cell_type == "T_NK_CD4"){
  marker_gene = marker.per.mean.TNK.CD4
}else if (cell_type == "T_NK_nonCD4"){
  marker_gene = marker.per.mean.TNK.nonCD4
}
  
##check the mean expression
data <- data.frame()
num = grep("TRUE",rownames(seurat_obj) %in% marker_gene)
for(i in as.numeric(levels(seurat_obj))){
  barcode = WhichCells(seurat_obj,idents = i)
  ncell = length(barcode)
  exp.df = as.matrix(GetAssayData(object = seurat_obj, assay = "RNA", layer = "data"))[marker_gene,barcode]
  #exp.df = exp.df[num,]
  exp.mean = apply(exp.df,1, FUN=mean)
  data.temp = round(c(i, ncell, exp.mean),4)
  if(i ==0){data = data.temp}else{data = rbind(data,data.temp)}
}
colnames(data) = c("cluster","num.cell",names(exp.mean))
rownames(data) = NULL
write.csv(data,file.path(plotdir,paste0(cell_type,"9.mean_expression_marker_Genes_percluster.csv")))

##check the mean expression - non 0
check_mean_exp <- function(vector){
  return(mean(vector[vector>0]))
}
data <- data.frame()
num = grep("TRUE",rownames(seurat_obj) %in% marker_gene)
for(i in as.numeric(levels(seurat_obj))){
  barcode = WhichCells(seurat_obj,idents = i)
  ncell = length(barcode)
  exp.df = as.matrix(GetAssayData(object = seurat_obj, assay = "RNA", layer = "data"))[marker_gene,barcode]
  exp.mean = apply(exp.df,1, FUN=check_mean_exp)
  data.temp = round(c(i, ncell, exp.mean),4)
  if(i ==0){data = data.temp}else{data = rbind(data,data.temp)}
}
colnames(data) = c("cluster","num.cell",names(exp.mean))
rownames(data) = NULL
write.csv(data,file.path(plotdir,paste0(cell_type,"9.mean_expression_non0_marker_Genes_percluster.csv")))

## check the percentage
check_exp <- function(vector){
  return(sum(vector>0))
}
data <- data.frame()
num = grep("TRUE",rownames(seurat_obj) %in% marker_gene)
for(i in as.numeric(levels(seurat_obj))){
  barcode = WhichCells(seurat_obj,idents = i)
  ncell = length(barcode)
  exp.df = as.matrix(GetAssayData(object = seurat_obj, assay = "RNA", layer = "data"))[marker_gene,barcode]
  num.cell = apply(exp.df,1, FUN=check_exp)
  data.temp = round(c(i, ncell, round(num.cell/ncell,2)),4)
  if(i ==0){data = data.temp}else{data = rbind(data,data.temp)}
}
colnames(data) = c("cluster","num.cell",names(num.cell))
rownames(data) = NULL
write.csv(data,file.path(plotdir,paste0(cell_type,"9.percentage_marker_Genes_percluster.csv")))

# Check the NODG and number of cells of each cluster 
infodir <- paste0(deg_dir, "/")
metadata.df <- seurat_obj[[]]

info.cluster = data.frame(table(seurat_obj$seurat_clusters))
for(i in 1:nrow(info.cluster)){
  metadata.temp = filter(metadata.df,seurat_clusters == (i-1))
  info.cluster$Mean_NODG[i]= round(mean(metadata.temp$nFeature_RNA),0)
  info.cluster$Mean_count[i]= round(mean(metadata.temp$nCount_RNA),0)
  info.cluster$Median_NODG[i]= round(median(metadata.temp$nFeature_RNA),0)
  info.cluster$Median_count[i]= round(median(metadata.temp$nCount_RNA),0)
}
colnames(info.cluster) = c("Cluster","Num_cells","Mean_NODG","Mean_count","Median_NODG","Median_count")
write.csv(info.cluster,paste0(infodir, cell_type,"5.Number_of_cell_NOGD_percluster.csv"))
png(file = file.path(plot_dir,paste0(cell_type,"5.Violin_plot_NODG_percluster.png")),width=1000, height=500, type = "cairo")
VlnPlot(seurat_obj, features = "nFeature_RNA", pt.size = 0) + NoLegend()
dev.off()
png(file = file.path(plot_dir,paste0(cell_type,"5.Violin_plot_count_percluster.png")),width=1000, height=500, type = "cairo")
VlnPlot(seurat_obj, features = "nCount_RNA", pt.size = 0) + NoLegend() 
dev.off()

# 6. ANNOTATION
# Load DEG analysis results and marker gene expression data
top_20_deg <- read.csv(file.path(deg_dir,paste0(cell_type,"2.DEG_result_filtered_top20_min.pct0.25_threshold0.25.csv")))
percent_mark_genes <- read.csv(file.path(deg_dir,paste0(cell_type,"9.percentage_marker_Genes_percluster.csv")))
mean_exp <- read.csv(file.path(deg_dir,paste0(cell_type,"9.mean_expression_marker_Genes_percluster.csv")))
mean_exp_non_zero <- read.csv(file.path(deg_dir,paste0(cell_type,"9.mean_expression_non0_marker_Genes_percluster.csv")))

# Create data frame with number of annotated cells for each cluster
df <- seu_ob@meta.data %>% 
        group_by(seurat_clusters, Annotation_Level3_SingleR_labels) %>%
        summarise(n=n(), .groups = "drop_last") %>% 
        mutate(percent_cells = n/sum(n) * 100) %>%
        arrange(desc(n))

# Create data frame with number of cells with TCR for each cluster
if (cell_type %in% c("T_NK", "T_NK_CD4", "T_NK_nonCD4")){
    df_tcr <- seu_ob@meta.data %>% 
            group_by(seurat_clusters, TCR) %>% 
            summarise(n_TCR=n(), .groups = "drop_last") %>% 
             mutate(percent_TCR = n_TCR/sum(n_TCR) * 100) %>%
             arrange(desc(n_TCR))
    }

# Annotate each cluster using:
# 1) SingleR transfered labels;
# 2) TCR information;
# 3) marker gene expression tables and plots;
# 4) DEG analysis results

cluster_i <- 33

print(df[df$seurat_clusters == cluster_i, ])
if (cell_type %in% c("T_NK", "T_NK_CD4", "T_NK_nonCD4")){
print(df_tcr[df_tcr$seurat_clusters == cluster_i, ])}
print(percent_mark_genes %>% filter(cluster == cluster_i) %>% select(1:15))
print(percent_mark_genes %>% filter(cluster == cluster_i) %>% select(16:21))
print(mean_exp %>% filter(cluster == cluster_i) %>% select(16:21))
print(mean_exp_non_zero %>% filter(cluster == cluster_i))
print(top_20_deg %>% filter(cluster == cluster_i))

seu_ob$Annotation_Level3 <- NA
seu_ob$Annotation_Level3[seu_ob$seurat_clusters == 0] <- "CD4+_T_naive"
seu_ob$Annotation_Level3[seu_ob$seurat_clusters == 1] <- "CD4+_T_naive"
seu_ob$Annotation_Level3[seu_ob$seurat_clusters == 2] <- "CD4+_T_cm"
seu_ob$Annotation_Level3[seu_ob$seurat_clusters == 3] <- "CD4+_T_naive"
seu_ob$Annotation_Level3[seu_ob$seurat_clusters == 4] <- "CD4+_T_cm"
seu_ob$Annotation_Level3[seu_ob$seurat_clusters == 5] <- "CD4+_T_naive"
seu_ob$Annotation_Level3[seu_ob$seurat_clusters == 6] <- "CD4+_T_em"
seu_ob$Annotation_Level3[(seu_ob$seurat_clusters == 6) & #
                           (seu_ob$Annotation_Level3_SingleR_labels == "CD4+_T_cm")]  <- "CD4+_T_cm"
seu_ob$Annotation_Level3[seu_ob$seurat_clusters == 7] <- "CD4+_T_cm"
seu_ob$Annotation_Level3[seu_ob$seurat_clusters == 8] <- "CD4+_T_naive"
seu_ob$Annotation_Level3[seu_ob$seurat_clusters == 9] <- "CD4+_T_cm"
seu_ob$Annotation_Level3[seu_ob$seurat_clusters == 10] <- "CD4+_T_cyt"
seu_ob$Annotation_Level3[seu_ob$seurat_clusters == 11] <- "CD4+_T_naive"
seu_ob$Annotation_Level3[seu_ob$seurat_clusters == 12] <- "CD4+_T_naive"
seu_ob$Annotation_Level3[seu_ob$seurat_clusters == 13] <- "CD4+_T_cm"
seu_ob$Annotation_Level3[seu_ob$seurat_clusters == 14] <- "CD4+_T_cm"
seu_ob$Annotation_Level3[seu_ob$seurat_clusters == 15] <- "NK_T_unknown" #high level of platelet genes
seu_ob$Annotation_Level3[seu_ob$seurat_clusters == 16] <- "Treg"
seu_ob$Annotation_Level3[seu_ob$seurat_clusters == 17] <- "CD4+_T_cm"
seu_ob$Annotation_Level3[seu_ob$seurat_clusters == 18] <- "NK_T_unknown"
seu_ob$Annotation_Level3[seu_ob$seurat_clusters == 19] <- "CD4+_T_em"
seu_ob$Annotation_Level3[seu_ob$seurat_clusters == 20] <- "CD8+_T_GZMBhi" #
seu_ob$Annotation_Level3[seu_ob$seurat_clusters == 21] <- "CD8+_T_naive"
seu_ob$Annotation_Level3[seu_ob$seurat_clusters == 22] <- "CD4+_T_cm"
seu_ob$Annotation_Level3[seu_ob$seurat_clusters == 23] <- "CD4+_T_em"
seu_ob$Annotation_Level3[seu_ob$seurat_clusters == 24] <- "CD4+_T_cm"
seu_ob$Annotation_Level3[seu_ob$seurat_clusters == 25] <- "CD4+_T_naive"
seu_ob$Annotation_Level3[(seu_ob$seurat_clusters == 25) & #
                           (seu_ob$Annotation_Level3_SingleR_labels == "CD4+_T_cm")]  <- "CD4+_T_cm"
seu_ob$Annotation_Level3[seu_ob$seurat_clusters == 26] <- "CD4+_T_cm"
seu_ob$Annotation_Level3[seu_ob$seurat_clusters == 27] <- "NK_T_unknown"
seu_ob$Annotation_Level3[seu_ob$seurat_clusters == 28] <- "CD4+_T_cyt"
seu_ob$Annotation_Level3[seu_ob$seurat_clusters == 29] <- "Treg"
seu_ob$Annotation_Level3[seu_ob$seurat_clusters == 30] <- "CD4+_T_cyt"
seu_ob$Annotation_Level3[seu_ob$seurat_clusters == 31] <- "dnT"
seu_ob$Annotation_Level3[seu_ob$seurat_clusters == 32] <- "CD4+_T_naive"
seu_ob$Annotation_Level3[seu_ob$seurat_clusters == 33] <- "NK_T_unknown"

# UMAP with cell labels
png(paste0(umap_dir, cell_type,"_3.UMAP_seurat_cluster_ann_l3.png"), type = "cairo", height=800, width= 800)
DimPlot(seu_ob,pt.size = 0.5, group.by="Annotation_Level3", label = TRUE) + labs(title = title_change)
dev.off()

# Save seurat object and metadata table
saveRDS(seu_ob, paste0(rds_dir, "/", cell_type, "_1.subclustering_annotated.rds"))

write.csv(seu_ob@meta.data, paste0(an_dir, "/", cell_type, "_1.meta_data_annotated.csv"))