# Adapted from AIDA Phase 1 (Prabhakar lab)
# https://github.com/prabhakarlab/AIDA_Phase1
# License: not specified (see repo); used for academic research only.
# Publication: Kock et al. (2025). Asian diversity in human immune cells.
#              Cell, 188(8), 2288-2306.e24.
#              https://doi.org/10.1016/j.cell.2025.02.017
# Modifications: rewritten for T2D dataset.

# QC pipeline for T2D PBMC data (per batch):
#   1. Filter cells by nFeature_RNA >= 300
#   2. Preliminary annotation (RCA + clustering + marker genes)
#   3. Run DoubletFinder and remove doublets
# Output: Seurat object with singlets + RCA object after doublet removal.

# scRNA-seq data source:
# https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE268210

# 1. SET UP

# LOAD LIBRARIES
library(RCAv2)
library(gridExtra)
library(ggplot2)
library(dplyr)
library(RColorBrewer)
library(Seurat)
library(glue)
library(DoubletFinder)
library(patchwork)
library(readr)

# CREATE FOLDERS FOR OUTPUT FILES
output_folder_qc <- "T2D_dataset/01_QC_Doublet_Finder/QC1"
if (!dir.exists(output_folder_qc)) {
    dir.create(output_folder_qc, recursive = TRUE)}

output_folder_d <- "T2D_dataset/01_QC_Doublet_Finder/Doublet_Finder"
if (!dir.exists(output_folder_d)) {
    dir.create(output_folder_d, recursive = TRUE)}

output_folder_rds <- "T2D_dataset/01_QC_Doublet_Finder/RDS"
if (!dir.exists(output_folder_rds)) {
    dir.create(output_folder_rds, recursive = TRUE)}



# Change metadata tables for each batch
number_1_list <- c("GSM8287977", "GSM8287980", "GSM8287983","GSM8287986",
                  "GSM8287989", "GSM8287992", "GSM8287995", "GSM8287998",
                  "GSM8288001", "GSM8288004")
number_2_list <- c(1:10)
dir <- "T2D_dataset/GSE268210_meta_data"
for(i in seq_along(number_2_list)){
    number_1 <- number_1_list[i]
    number_2 <- number_2_list[i]
    meta_data <- read.table(paste0("GSE268210_RAW/", number_1, "_PBMC_DM_",number_2, "_meta_data.csv.gz"),
                       sep = ",", header = TRUE)
    batch <- unique(meta_data$batch)
    batch_pref  <- paste0(batch, "_")
    colnames(meta_data)[1] <- "cell_id"
    meta_data$barcode <- gsub(batch_pref, "", meta_data$cell_id)
     if (!dir.exists(dir)) {
    dir.create(dir, recursive = TRUE)}
    write_tsv(meta_data, file = paste0(dir,"/PBMC_DM_", number_2, "_meta_data.tsv"))
    
}

# The pipeline below was run for each batch separately (DM2 to DM10)

# 2. READ DATA
# Set number_1 and number_2 to select the desired batch

number_1 <- "GSM8287998"
number_2 <- 8
cts <- ReadMtx(mtx = paste0("GSE268210_RAW/", number_1, "_PBMC_DM_", number_2, "_GEX_matrix.mtx.gz"),
        features = paste0("GSE268210_RAW/", number_1, "_PBMC_DM_", number_2, "_GEX_features.tsv.gz"),
        cells = paste0("GSE268210_RAW/", number_1, "_PBMC_DM_",number_2, "_GEX_barcodes.tsv.gz"),
         feature.column = 2 )

pbmc.seurat.pre_filtered <- CreateSeuratObject(counts = cts)

# Read selected batch meta data 
dir <- "T2D_dataset/GSE268210_meta_data"
meta_data <- read.table(paste0(dir,"/PBMC_DM_", number_2, "_meta_data.tsv"),
                       sep = "\t", header = TRUE)
batch <- unique(meta_data$batch)

# 3. FILTER CELLS AND CREATE RCA OBJECT
# Exclude cells with NODG < 300
meta_data_filt <- meta_data %>% filter(nFeature_RNA >= 300)
raw_counts <- pbmc.seurat.pre_filtered[["RNA"]]$counts
filtered_counts <- raw_counts[, meta_data_filt$barcode]
PBMC_r <- RCAv2::createRCAObject(filtered_counts)

# Count matrix
PBMC_data <- PBMC_r$raw.data 
# Number of expressed genes for each cell
nGeneVec <- Matrix::colSums(PBMC_data > 0) 
# Number of UMI for each cell
nUMIVec <- Matrix::colSums (PBMC_data) 
# Get names of mito genes
mito.genes <- grep(pattern = "^MT-", x = rownames(PBMC_data), value = T)
# Percentage of mitochondrial reads for each cell
pMitoVec <- Matrix::colSums(PBMC_data[mito.genes, , drop = FALSE])/nUMIVec

all_ngenes <-data.frame(nGene = nGeneVec,
                       nUMI = nUMIVec,
                       pMito = pMitoVec)

p <- ggplot(all_ngenes, aes(x=nGene, y=pMito))+
    geom_point(size = .1, color = "gray")+
    geom_density_2d()+
    theme_bw(11) + xlim(0, 6000) + ylim(0, 0.2)+
    ggtitle(paste0(batch, ", number of cells = ", ncol(PBMC_data))) +
    geom_vline(xintercept = 300, color = "red", linetype = "dashed")+
    theme(plot.title = element_text(hjust = 0.5))
ggsave(paste0(output_folder_qc, "/", batch, ".png"), plot=p)

# 4. CELL ANNOTATION BASED ON RCA EXPRESSION PROFILE PANELS

# filter genes
gene.row <- rownames(PBMC_r$raw.data)
gene.row.good <- gene.row[grep(pattern = "^MT-|^ERCC|^RPS|^RPL|^HSP", x = gene.row, invert = TRUE)]

# keep the raw data
raw.data.old <- PBMC_r$raw.data
PBMC_r$raw.data <- PBMC_r$raw.data[gene.row.good, ]

PBMC_r <- dataLogNormalise(PBMC_r)

PBMC_r <- dataProject(PBMC_r, method = "GlobalPanel",
                     corMeth = "pearson", scale = TRUE)
global.proj <- as.data.frame(PBMC_r$projection.data)
global.proj.immune <- read.table("T2D_dataset/rownames_of_global_proj_immune_cells.txt", header = FALSE)
global.proj <- global.proj[global.proj.immune$V1, ]

PBMC_r <- dataProjectMultiPanel(PBMC_r, method = list("NovershternPanel", 
                                                 "MonacoPanel"), scale = TRUE, corMeth = "pearson")
two.proj <- as.data.frame(PBMC_r$projection.data)

proj.all <- rbind(global.proj, two.proj)
proj.all <- as.matrix(proj.all)
proj.all <- as(proj.all, "dgCMatrix")

PBMC_r$projection.data <- proj.all
# Return the likeliest cell type of a cell with respect to a confidence threshold
PBMC_r <-estimateCellTypeFromProjection(PBMC_r, confidence = NULL) 

PBMC_s <- CreateSeuratObject(counts = PBMC_r$raw.data,
                             project = "T2D",
                             min.cells = 0,
                             min.features = 0) 

#  add RCA project annotation
RCA.cell.df <-data.frame(barcode = colnames(PBMC_r$projection.data),
                         cell = unlist(PBMC_r$cell.Type.Estimate.per.cell))
rownames(RCA.cell.df) <- RCA.cell.df$barcode
PBMC_s$RCA.proj.cell <- RCA.cell.df[colnames(PBMC_s), "cell"]

# 5. CELL ANNOTATION BASED ON CLUSTERING AND RCA LEBELS

PBMC_s <-NormalizeData(PBMC_s, normalization.method = "LogNormalize", scale.factor = 10000)
PBMC_s <- FindVariableFeatures(PBMC_s, selection.method = "vst", nfeatures = 2000)
all.genes <- rownames(PBMC_s)
PBMC_s <- ScaleData(PBMC_s, features = all.genes)
PBMC_s <- RunPCA(PBMC_s, features = VariableFeatures(object=PBMC_s))
ElbowPlot(PBMC_s, ndims = 30)
PBMC_s <- RunUMAP(PBMC_s, dims = 1:20)
PBMC_s <-FindNeighbors(PBMC_s, dims=1:20)
PBMC_s <- FindClusters(PBMC_s, resolution = 1)
pdf(file.path(output_folder_d, paste0(batch, ".UMAP_of_seurat_for_DoubletFinder_without_annotation.pdf")))
DimPlot(PBMC_s, reduction = "umap", label = TRUE) + NoLegend()
dev.off()

RCA.results <- FetchData(PBMC_s, vars = c("seurat_clusters", "RCA.proj.cell"))

RCA.results$count <- 1
RCA.results <- aggregate(count ~ ., RCA.results, FUN = sum)
RCA.results <- RCA.results %>% group_by(seurat_clusters) %>% top_n(n = 5, wt = count)
RCA.results <- RCA.results[order(RCA.results$seurat_clusters), ]
umap.df.cluster <- FetchData(PBMC_s, vars = c("umap_1", "umap_2", "seurat_clusters"))

# UMAP with marker genes
genes <- c("CD14", "FCGR3A","CD8A", "CD4", "CD3D", "NCAM1", "MS4A1","JCHAIN", "PF4", "CD1C", "IL3RA")
plots <- list()
for (i in 1:length(genes)) {
  plots[[i]] <- FeaturePlot(PBMC_s, features = genes[i]) + 
    ggtitle(genes[i]) +
    theme(plot.title = element_text(size = 12, face = "bold"),
          legend.position = "right")
}
pdf(file.path(output_folder_d, paste0(batch, ".UMAP_marker_genes_combined.pdf")), 
    width = 16, height = 12)


wrap_plots(plots, ncol = 3)

dev.off()

# Annotate clusters by the majority cell type from RCA annotation and marker genes expression
umap.df.cluster$cells <- NA
umap.df.cluster[which(umap.df.cluster$seurat_clusters==0), "cells"] <- "CD4 T"
umap.df.cluster[which(umap.df.cluster$seurat_clusters==1), "cells"] <- "CD14 Mono" 
umap.df.cluster[which(umap.df.cluster$seurat_clusters==2), "cells"] <- "NK"
umap.df.cluster[which(umap.df.cluster$seurat_clusters==3), "cells"] <-  "CD4 T"
umap.df.cluster[which(umap.df.cluster$seurat_clusters==4), "cells"] <- "CD8 T"
umap.df.cluster[which(umap.df.cluster$seurat_clusters==5), "cells"] <- "NK"
umap.df.cluster[which(umap.df.cluster$seurat_clusters==6), "cells"] <- "CD16 Mono"
umap.df.cluster[which(umap.df.cluster$seurat_clusters==7), "cells"] <- "CD8 T"
umap.df.cluster[which(umap.df.cluster$seurat_clusters==8), "cells"] <- "CD8 T"
umap.df.cluster[which(umap.df.cluster$seurat_clusters==9), "cells"] <- "B"
umap.df.cluster[which(umap.df.cluster$seurat_clusters==10), "cells"] <- "CD4 T"
umap.df.cluster[which(umap.df.cluster$seurat_clusters==11), "cells"] <- "CD4 T"
umap.df.cluster[which(umap.df.cluster$seurat_clusters==12), "cells"] <- "B"
umap.df.cluster[which(umap.df.cluster$seurat_clusters==13), "cells"] <- "Platelet" 
umap.df.cluster[which(umap.df.cluster$seurat_clusters==14), "cells"] <- "cDC"
umap.df.cluster[which(umap.df.cluster$seurat_clusters==15), "cells"] <- "CD8 T"
umap.df.cluster[which(umap.df.cluster$seurat_clusters==16), "cells"] <-  "CD8 T"
umap.df.cluster[which(umap.df.cluster$seurat_clusters==17), "cells"] <- "NK"
umap.df.cluster[which(umap.df.cluster$seurat_clusters==18), "cells"] <- "pDC"
umap.df.cluster[which(umap.df.cluster$seurat_clusters==19), "cells"] <- "NK"
umap.df.cluster[which(umap.df.cluster$seurat_clusters==20), "cells"] <- "Plasma cell"
PBMC_s$RCA.annotation <- umap.df.cluster[colnames(PBMC_s), "cells"]

pdf(file.path(output_folder_d, 
    paste0(batch, ".UMAP_of_seurat_for_DoubletFinder_with_annotation_from_RCA.pdf")))
DimPlot(PBMC_s, reduction = "umap", group.by = "RCA.annotation", label = TRUE, label.size = 5) + NoLegend()
dev.off()

# 5. RUN DOUBLET FINDER
sweep.res <- DoubletFinder::paramSweep(PBMC_s, PCs = 1:20, sct = FALSE, num.cores = 1)

# pK Indentification (no ground-truth)
saveRDS(sweep.res, file.path(output_folder_d, paste0(batch,".DoubletFinder.sweep.res.rds")))

sweep.stats <- summarizeSweep(sweep.res, GT = FALSE)

pdf(file.path(output_folder_d, paste0(batch,".bcmvn_DoubletFinder.pdf")))
bcmvn <- find.pK(sweep.stats)
dev.off()

# select the pK that corresponds to max bcmvn to optimize doublet detection
pK <- bcmvn %>% 
  filter(BCmetric == max(BCmetric)) %>%
  select(pK) 
pK_par <- as.numeric(as.character(pK[[1]]))

# Homotypic Doublet Proportion Estimate

# Expected doublet rate taken from
# "CG000331_ChromiumNextGEMSingleCell5-v2_UserGuide_RevF.pdf"
doublet_rate <- 0.095
annotations <- PBMC_s$RCA.annotation
homotypic.prop <- modelHomotypic(annotations)
nExp_poi <- round(doublet_rate*length(colnames(PBMC_s))) 
# adjusted heterotypic prop
nExp_poi.adj <- round(nExp_poi*(1-homotypic.prop)) 

PBMC_s <- doubletFinder(PBMC_s, PCs = 1:20, pN = 0.25, 
                       pK = pK_par, nExp = nExp_poi,
                        reuse.pANN = NULL, sct = FALSE)

PBMC_s <- doubletFinder(PBMC_s, PCs = 1:20, pN = 0.25, 
                       pK = pK_par, nExp = nExp_poi.adj,
                        reuse.pANN = 'pANN_0.25_0.005_1895', sct = FALSE) #уточняем дуплеты

df_clas_name <- 'DF.classifications_0.25_0.005_1473' 


doublet.df <- FetchData(PBMC_s, vars = c("umap_1", "umap_2", df_clas_name))
pdf(file.path(output_folder_d, paste0(batch,".UMAP_doublet_from_DF_only.pdf")))
ggplot()+
geom_point(data = doublet.df[which(doublet.df[df_clas_name] == "Singlet"),],
                 mapping = aes(x=umap_1, y = umap_2), size = .5, stroke = 0, color = "blue") + 
geom_point(data = doublet.df[which(doublet.df[df_clas_name] == "Doublet"),],
                 mapping = aes(x=umap_1, y = umap_2), size = .5, stroke = 0, color = "red")
dev.off()

# final singlet after removing doublet finder
final.singlet.barcode <- rownames(doublet.df[which(doublet.df[df_clas_name] == "Singlet"),])
pdf(file.path(output_folder_d, paste0(batch,".density_plot_of_pANN_between_all_and_singlet_only.pdf")))
plot(density(PBMC_s$pANN_0.25_0.005_1895), ylim=c(0,30), main ="") 
lines(density(PBMC_s$pANN_0.25_0.005_1895[final.singlet.barcode]), col = "red") 
dev.off()

# QC plot for doublets
doublet.df$barcode <- rownames(doublet.df)
all_ngene.df <- all_ngenes[doublet.df[which(doublet.df[df_clas_name] == "Doublet"), "barcode"], ]
pdf(file.path(output_folder_d, paste0(batch,".distribution_of_NODG_for_doublet_indentified_by_DF_zoom_in.pdf")),
   width = 6, height = 5)
ggplot(all_ngene.df, aes(x = nGene, y = pMito)) + geom_point(size = .1)+
geom_density_2d() + theme_bw(11) + xlim(0,7000) + ylim(0,0.2)
dev.off()

# QC plot for doublets and singlets
all_ngene.new <- all_ngenes
all_ngene.new$type <- "Doublet"
all_ngene.new[final.singlet.barcode, "type"] <- "Singlet"

pdf(file.path(output_folder_d, paste0(batch,".distribution_of_NODG_for_doublet_and_singlet_zoom_in.pdf")),
   width = 6, height = 5)
ggplot(all_ngene.new, aes(x = nGene, y = pMito)) + geom_point(size = .2, stroke=0)+
geom_density_2d() + theme_bw(11) + xlim(0,7000) + ylim(0,0.2)
dev.off()


saveRDS(PBMC_s, paste0(output_folder_rds, "/", batch, ".Seurat_obj_after_DoubletFinder.rds"))

raw.data.old <- raw.data.old[,final.singlet.barcode]
PBMC_r.new <- createRCAObject(rawData = raw.data.old)
saveRDS(PBMC_r.new,  paste0(output_folder_rds, "/", batch, ".RCA_PBMC_after_doublet_removal.rds"))
