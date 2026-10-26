# Adapted from AIDA Phase 1 (Prabhakar lab)
# https://github.com/prabhakarlab/AIDA_Phase1
# License: not specified (see repo); used for academic research only.
# Publication: Kock et al. (2025). Asian diversity in human immune cells.
#              Cell, 188(8), 2288-2306.e24.
#              https://doi.org/10.1016/j.cell.2025.02.017
# Modifications: rewritten for T2D dataset.


# Second-round QC within each cell type across batches DM2–DM10:
#   1. Merge per-batch RCA objects
#   2. Project cells onto reference panels
#   3. Cluster cells
#   4. Annotate clusters by RCA cell types and marker genes
#   5. Per-cell-type QC (NODG + mitochondrial ratio) to filter outliers
#   6. Assemble common metadata tables across all batches
#   7. Assemble a common TCR table across all batches

# LOAD LIBRARIES
library(RCAv2)
library(gridExtra)
library(ggplot2)
library(dplyr)
library(RColorBrewer)
library(Seurat)
library(glue)
library(DoubletFinder)
library(irlba)
library(randomcoloR)
library(WGCNA)
library(readr)

# CREATE FOLDERS 
output_folder <- "T2D_dataset/03_RCA"
if (!dir.exists(output_folder)) {
    dir.create(output_folder, recursive = TRUE)}

output_folder_rds <- "T2D_dataset/03_RCA_RDS"
if (!dir.exists(output_folder_rds)) {
    dir.create(output_folder_rds, recursive = TRUE)}

# Create common RCA object across batches DM2-DM10
celltype.all <- c()

for (i in c(2:10)){
        batch_name <- paste0("DM_", i)
        PBMC_r <- readRDS(paste0("T2D_dataset/02_GetSinglets_RDS/DM_", i, "_RCA_ann.singlets.RDS"))
        meta_data <- read.table(paste0("T2D_dataset/GSE268210_meta_data/PBMC_DM_", i, "_meta_data.tsv"), header = TRUE)
        rownames(meta_data) <- meta_data$barcode
        raw.i <- PBMC_r$raw.data
        print(paste0("Number of singlets ", batch_name, ": ", ncol(raw.i)))
        norm.i <- PBMC_r$data
        colnames(raw.i) <- meta_data[colnames(raw.i), "cell_id"]
        colnames(norm.i) <- meta_data[colnames(norm.i), "cell_id"]

        estimate.cell.i <- unlist(PBMC_r$cell.Type.Estimate.per.cell)
        names(estimate.cell.i) <- paste0("DM_", i, "_",colnames(PBMC_r$projection.data))
        if (i ==2) {
            raw.data.all <- raw.i
            norm.data.all <- norm.i
            } else {
            raw.data.all <- Seurat::RowMergeSparseMatrices(raw.data.all, raw.i)
            norm.data.all <- Seurat::RowMergeSparseMatrices(norm.data.all, norm.i)
            }

        celltype.all <- c(celltype.all, estimate.cell.i)
    }

RCA.all <- createRCAObject(rawData = raw.data.all, normData = norm.data.all )
RCA.all$cell.Type.Estimate.per.cell <- as.list(celltype.all)

saveRDS(RCA.all, paste0(output_folder_rds,"/QC1_RCA.combined.all_lib.rds"))

# # Project cells onto three reference panels
gene.row <- rownames(RCA.all$raw.data)
gene.row.good <- gene.row[grep(pattern = "^MT-|^ERCC|^RPS|^RPL|^HSP", x = gene.row, invert = TRUE)]

RCA.all$data <- RCA.all$data[gene.row.good, ]
RCA.all <- dataProject(RCA.all, method = "GlobalPanel", 
                     corMeth = "pearson", scale = TRUE)
global.proj <- as.data.frame(as.matrix(RCA.all$projection.data))
global.proj.immune <- read.table("./tutor_data/rownames_of_global_proj_immune_cells.txt", header = FALSE)
global.proj <- global.proj[global.proj.immune$V1, ]

RCA.all <- dataProjectMultiPanel(RCA.all, method = list("NovershternPanel", 
                                                 "MonacoPanel", "CITESeqPanel"), 
                                scale = TRUE, corMeth = "pearson")
three.proj <- as.data.frame(as.matrix(RCA.all$projection.data))
proj.all <- rbind(global.proj, three.proj)
proj.all <- as.matrix(proj.all)
proj.all <- as(proj.all, "dgCMatrix")

RCA.all$projection.data <- proj.all

# Cluster cells on RCA projection
pdf(paste0(output_folder, "/elbow_plot_proj.pdf"), width = 8, height = 6)
RCAv2::elbowPlot(RCA.all, nPCs = 50, approx = TRUE)
dev.off()

tempS <- CreateSeuratObject(RCA.all$raw.data)
nPCS <- 17 #from ElbowPlot
res <- 2
npcs <- min(nPCS, nrow(RCA.all$projection.data)-1)
pca.results <- irlba(A = t(RCA.all$projection.data), nv = npcs)
feature.loadings <- pca.results$v
sdev <- pca.results$d/sqrt(max(1,ncol(RCA.all$projection.data)-1))
projection <- pca.results$u %*% diag(pca.results$d)

rownames(x = feature.loadings) <- rownames(x = RCA.all$projection.data)
colnames(x = feature.loadings) <- paste0("PC_", 1:npcs)
rownames(x = projection) <- colnames(x = RCA.all$projection.data)
colnames(x = projection) <- colnames(x = feature.loadings)
total.varience <- sum(apply(X=RCA.all$projection.data, MARGIN = 2, FUN = var)) 
tempS@reductions[["pca"]] <- Seurat::CreateDimReducObject(
    embeddings  = projection, 
    loadings = feature.loadings,
    assay = "RNA",
    stdev = sdev,
    key = "PC_",
    misc = list(total.varience = total.varience))
tempS <-FindNeighbors(object = tempS)
tempS <- FindClusters(tempS, resolution = res)

# Convert labels to colours for each tree cut
if (length(unique(tempS$seurat_clusters)) <41){
    dynamicColorsList<-list(WGCNA::labels2colors(tempS$seurat_clusters))} else {
    if (require(randomcoloR) & require(plotrix)){
        clusterColors <- randomcoloR::distinctColorPalette(length(unique(tempS$seurat_clusters)))
        clusterColors <- sapply(clusterColors, plotrix::color.id)
        clusterColors <- sapply(clusterColors, function(x) return (x[1]))
        names(clusterColors) <- unique(tempS$seurat_clusters)
        dynamicColorsList<-list(Colors= clusterColors[as.character(tempS$seurat_clusters)])
    } else {
        dynamicColorsList <- list(WGCNA::labels2colors(tempS$seurat_clusters))
    }
}

names(dynamicColorsList) <- c("Clusters")
RCA.all$clustering.out <- list(
    "cellTree" = tempS$seurat_clusters,
    "dynamicColorsList" = dynamicColorsList
    )

saveRDS(RCA.all, paste0(output_folder, "/Simpl_RCA_all_lib.new.combined.part1.rds"))

# Annotate each cluster and count the number of cells of each type
color.cluster <- data.frame(cell=unlist(RCA.all$cell.Type.Estimate.per.cell),
                            color = RCA.all$clustering.out$dynamicColorsList[[1]])
color.cluster$count <- 1
color.cluster <- aggregate(count ~ ., color.cluster, FUN = sum)
cluster.final <- color.cluster %>% group_by(color)%>% top_n(n = 5, wt = count)
write.table(cluster.final, paste0(output_folder, "/Simpl.RCA_all_lib_cluster.new.final.part1.txt"), sep = "\t", col.names = T, row.names = F, quote = F)

umap.df <- data.frame(barcode = colnames(RCA.all$raw.data), 
                     cluster = RCA.all$clustering.out$dynamicColorsList[[1]])


marker_genes <- c("CD3D", "CD3E", "CD8A", "CD4", "NKG7", "NCAM1", "FCGR3A", "GZMA","GZMB",
                 "CD14", "MS4A1", "ITGA2B", "HBB",
                 "CXCR2", "CD27", "CD38", "TNFRSF17", "JCHAIN","ITGAM", "LILRA4", "FCER1A", "IL3RA", "CD1C", 
                 "CD74", "HLA-DQB1", "HLA-DRA")
unique.cluster <- names(table(cluster.final$color))

# Measure expression levels and percentages of marker genes across all clusters
marker.df <- data.frame()
for (i in seq_along(marker_genes)){
    gene_i <- marker_genes[i]
    if (gene_i %in% rownames(RCA.all$data)){
        marker.i <- RCA.all$data[gene_i,,drop = FALSE]
        exp_per.i <- c()
        exp_mean.i <- c()
        for (j in seq_along(unique.cluster)){
            cluster.j <- unique.cluster[j]
            barcode.j <- umap.df[which(umap.df$cluster== cluster.j), "barcode"] #barcodes for the current cluster
            marker.i.j <- marker.i[,barcode.j] #counts for the current barcode and the current marker gene
            exp_per.i.j <- sum(marker.i.j >0)*100/length(marker.i.j) #percentage of cells within cluster j that express the i gene
            exp_mean.i.j <- mean(marker.i.j)
            exp_per.i <- c(exp_per.i, exp_per.i.j)
            exp_mean.i <- c(exp_mean.i,exp_mean.i.j) #mean expression for all clusters
        }
        names(exp_per.i) <- unique.cluster
        exp_mean.i <- as.vector(scale( exp_mean.i, center = TRUE, scale = TRUE))
        names(exp_mean.i) <- unique.cluster
        marker.df.tmp <- data.frame(gene=rep(i, length(exp_mean.i)),
                                   cluster = seq(1, length(exp_mean.i),1) ,
                                   exp_per = exp_per.i,
                                                exp_mean = exp_mean.i)
        marker.df <- rbind(marker.df, marker.df.tmp)   
    }
}

colnames(marker.df) <- c("gene", "cluster", "expression_per", "scaled_expression")

pdf(file.path(output_folder, "Marker_genes_across_different_clusters_all_lib.pdf"), width = 12, height = 6)
ggplot()+geom_point(data = marker.df,
                  mapping = aes(x= cluster, y = gene,
                                size = expression_per, color = scaled_expression))+
scale_color_gradient(low = "white", high = "red")+
scale_x_continuous(breaks=seq(1, length(unique.cluster), 1), labels = unique.cluster) +
scale_y_continuous(breaks=seq(1, length(marker_genes), 1), labels = marker_genes) +
theme(axis.text.x = element_text(angle=90, vjust= 0.5),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.background = element_blank(),
      axis.line = element_line(colour = "black"))
dev.off()

# Annotate clusters by the majority cell type from RCA annotation and marker genes expression
clusters <- names(table(cluster.final$color))

#Get top 5 cell types for each cluster
# cluster.final[cluster.final$color ==  clusters[1],  ]

umap.df$cell <- NA
umap.df[which(umap.df$cluster== "aquamarine2"), "cell"] <- "Monocytes"
umap.df[which(umap.df$cluster== "cadetblue"), "cell"] <- "NK cells"
umap.df[which(umap.df$cluster== "cornflowerblue"), "cell"] <- "NK cells"
umap.df[which(umap.df$cluster== "darkolivegreen1"), "cell"] <- "T cells"
umap.df[which(umap.df$cluster== "darkolivegreen3"), "cell"] <- "B cells"
umap.df[which(umap.df$cluster== "darkseagreen2"), "cell"] <- "T cells"
umap.df[which(umap.df$cluster== "darkslategray3"), "cell"] <- "T cells"
umap.df[which(umap.df$cluster== "goldenrod2"), "cell"] <- "NK cells"
umap.df[which(umap.df$cluster== "gray63"), "cell"] <- "Monocytes"
umap.df[which(umap.df$cluster== "gray64"), "cell"] <- "NK cells"
umap.df[which(umap.df$cluster== "gray88"), "cell"] <- "Monocytes"
umap.df[which(umap.df$cluster== "honeydew2"), "cell"] <- "Monocytes"
umap.df[which(umap.df$cluster== "hotpink3"), "cell"] <- "T cells"
umap.df[which(umap.df$cluster== "lightcoral"), "cell"] <- "NK cells"
umap.df[which(umap.df$cluster== "lightgoldenrod3"), "cell"] <- "Monocytes"
umap.df[which(umap.df$cluster== "lightpink2"), "cell"] <- "T cells"
umap.df[which(umap.df$cluster== "lightsalmon3"), "cell"] <- "cDC"
umap.df[which(umap.df$cluster== "lightsteelblue2"), "cell"] <- "NK cells"
umap.df[which(umap.df$cluster== "lightsteelblue3"), "cell"] <- "B cells"
umap.df[which(umap.df$cluster== "maroon2"), "cell"] <- "T cells"
umap.df[which(umap.df$cluster== "mediumorchid2"), "cell"] <- "Monocytes"
umap.df[which(umap.df$cluster== "mediumorchid3"), "cell"] <-  "Platelet"
umap.df[which(umap.df$cluster== "mediumpurple2"), "cell"] <- "T cells"
umap.df[which(umap.df$cluster== "navajowhite2"), "cell"] <- "Plasma cells"
umap.df[which(umap.df$cluster== "olivedrab2"), "cell"] <- "pDC"
umap.df[which(umap.df$cluster== "orchid2"), "cell"] <- "T cells"
umap.df[which(umap.df$cluster== "palegoldenrod"), "cell"] <- "T cells"
umap.df[which(umap.df$cluster== "palegreen3"), "cell"] <- "Monocytes"
umap.df[which(umap.df$cluster== "palevioletred2"), "cell"] <-  "T cells"
umap.df[which(umap.df$cluster== "peachpuff2"), "cell"] <- "Platelet"
umap.df[which(umap.df$cluster== "plum"), "cell"] <- "Monocytes"
umap.df[which(umap.df$cluster== "powderblue"), "cell"] <- "T cells"
umap.df[which(umap.df$cluster== "purple2"), "cell"] <- "Monocytes"
umap.df[which(umap.df$cluster== "salmon4"), "cell"] <- "B cells"
umap.df[which(umap.df$cluster== "seagreen1"), "cell"] <- "NK cells"
umap.df[which(umap.df$cluster== "skyblue"), "cell"] <- "Monocytes"
umap.df[which(umap.df$cluster== "slateblue"), "cell"] <- "Monocytes"
umap.df[which(umap.df$cluster== "slateblue2"), "cell"] <- "Monocytes"
umap.df[which(umap.df$cluster== "steelblue2"), "cell"] <- "T cells"
umap.df[which(umap.df$cluster== "tan2"), "cell"] <- "T cells"
umap.df[which(umap.df$cluster== "thistle2"), "cell"] <- "NK cells"
umap.df[which(umap.df$cluster== "tomato2"), "cell"] <- "T cells"
umap.df[which(umap.df$cluster== "violet"), "cell"] <- "T cells"
umap.df[which(umap.df$cluster== "violetred3"), "cell"] <- "NK cells"

umap.df$type <- "part1"
write.table(umap.df, paste0(output_folder, "/1.all_lib.cell_annotation_for_part1.txt"),
           col.names = TRUE, row.names = FALSE, sep = "\t", quote = FALSE)



rawdata <- RCA.all$raw.data
nGeneVec <- Matrix::colSums(rawdata>0)
mito.genes <- grep(pattern = "^MT-", x = rownames(rawdata), value = T)
#Calculate percentage of mitochondrial reads and NODG for each cell
pMitoVec <- Matrix::colSums(rawdata[mito.genes, , drop = FALSE])/Matrix::colSums(rawdata)
pMitoVec <- pMitoVec[names(nGeneVec)]
qc_matrix <- data.frame(barcode = names(pMitoVec),
                        NODG = nGeneVec,
                        pMt = pMitoVec,
                        type = "part1")
write.table(qc_matrix, paste0(output_folder, "/2.all_lib.QC_metrics_for_part1.txt"),
           col.names = TRUE, row.names = FALSE, sep = "\t", quote = FALSE)

qc_matrix <-read.table("T2D_dataset/03_RCA/2.all_lib.QC_metrics_for_part1.txt", 
                        header = TRUE, sep = "\t")

cell.anno <- read.table("T2D_dataset/03_RCA/1.all_lib.cell_annotation_for_part1.txt",
                         header = TRUE, sep = "\t",)

unique_celltype <- unique(cell.anno$cell)
for (i in seq_along(unique_celltype)){
    cell.i <- unique_celltype[i]
    barcode.i <- cell.anno[which(cell.anno$cell == cell.i), "barcode"]
    qc.i <- qc_matrix[(qc_matrix$barcode %in% barcode.i), ]
    ggplot(qc.i, aes(x = NODG, y = pMt)) +
    geom_point(size = 0.1, stroke = 0) +
    theme_bw() + ggtitle(paste0(cell.i, " n=", length(barcode.i))) +
    stat_density_2d()

    filename <- file.path(output_folder, 
                     paste0("2.all_lib.QC_plot_of_each_cell_type_", 
                            gsub(" ", "_", cell.i), ".png"))

    ggsave(filename,
          width = 8, height = 8, device = "png")
}

#  Filter out outliers within each cell type based on NODG and mitochondrial gene ratio

unique_celltype <- c("Monocytes",
                     "B cells",
                     "T cells",
                     "NK cells",
                     "pDC",
                     "cDC",
                     "Plasma cells",
                     "Platelet")
nodg.low <- c(490, 500, 500,500,800,1300,1000, 300)
nodg.up <- c(4000, 3000, 2700, 2500, 3500,4500, 5000, 2000)
pmt.low <- c(0.0000,0.0000,0.0000, 0.0000,0.0000,0.0000,0.0000,0.0000)
pmt.up <- c(0.075, 0.075, 0.075, 0.075, 0.05,0.075,0.075,0.1)

good.barcode <- c()
for (i in seq_along(unique_celltype)){
    cell.i <- unique_celltype[i]
    print(cell.i)
    barcode.i <- cell.anno[which(cell.anno$cell == cell.i), "barcode"]
    print(length(barcode.i))
    qc.i <- qc_matrix[(qc_matrix$barcode %in% barcode.i), ]
    print(dim(qc.i))
    rownames(qc.i) <- qc.i$barcode
    nodg.low.i <- nodg.low[i]
    nodg.up.i <- nodg.up[i]
    pmt.low.i <- pmt.low[i]
    pmt.up.i <- pmt.up[i]
    qc.good.i <-qc.i[which(qc.i$NODG >= nodg.low.i & qc.i$NODG <= nodg.up.i &
                          qc.i$pMt >= pmt.low.i & qc.i$pMt <= pmt.up.i),]
    good.barcode <- c(good.barcode, rownames(qc.good.i))
    print(dim(qc.good.i))
    qc.i$quality <- "bad"
    qc.i[rownames(qc.good.i), "quality"] <- "good"
    qc.i$quality <- factor(qc.i$quality, levels = c("good", "bad"))
    ggplot()+
    geom_point(data = qc.i, aes(x = NODG, y = pMt, color = quality),
              size = .1, stroke = 0) + theme_bw()+
    ggtitle(paste0(cell.i, " n=", length(barcode.i))) +
    stat_density_2d(data = qc.i, mapping=aes(x = NODG, y = pMt)) +
    scale_color_manual(values = c("black", "red"))
     filename <- file.path(output_folder, 
                     paste0("3.all_lib.QC_plot_of_each_cell_type_", gsub("", "_", cell.i), "highlighting_good.png"))

    ggsave(filename,
          width = 4, height = 3, device = "png")
    
}

cell.anno.good <- cell.anno[(cell.anno$barcode %in% good.barcode),]
for (i in seq_along(unique_celltype)){
    cell.i <- unique_celltype[i]
    print(cell.i)
    barcode.i <- cell.anno.good[which(cell.anno.good$cell == cell.i), "barcode"]
    qc.i <- qc_matrix[(qc_matrix$barcode %in% barcode.i),]
    print(dim(qc.i))
    
  ggplot2::ggplot(data = qc.i, ggplot2::aes(x = NODG, y = pMt)) +
    ggplot2::geom_point(size = 0.2, stroke=0) + 
    ggplot2::theme_bw() + ggplot2::ggtitle(paste0(cell.i," n=",length(barcode.i)))+
    ggplot2::stat_density_2d()

    filename <- file.path(output_folder, 
                     paste0("4.all_lib.Simpl.QC_plot_of_each_cell_type_", gsub("", "_", cell.i), "after_QC.png"))

    ggsave(filename,
          width = 3, height = 3, device = "png")

    cell.anno.good$type <- "part1"

    write.table(cell.anno.good, "T2D_dataset/03_RCA/3.all_lib.Simpl.cell_annotation_for_good_cells_after_QC.txt",
           col.names = TRUE, row.names = FALSE, sep = "\t", quote = FALSE)
    
}

# Create metadata table after cell-type QC

for (i in (2:10)){
    table_i <- read.table(paste0("T2D_dataset/GSE268210_meta_data/PBMC_DM_", i, "_meta_data.tsv"), header = TRUE)
    if(i == 2){
        all_metadata <- table_i      
    } else {
        all_metadata <-  rbind(all_metadata, table_i)
    }
}
names(all_metadata)[names(all_metadata) == "barcode"] <- "orig.barcode"
names(all_metadata)[names(all_metadata) == "cell_id"] <- "barcode"
all_metadata <- all_metadata %>% filter(barcode %in% cell.anno.good$barcode)
all_metadata <- merge(all_metadata, cell.anno.good, by = "barcode")
names(all_metadata)[names(all_metadata) == "cell"] <- "Annotation_Level1_RCA"
write_tsv(all_metadata, file = paste0("T2D_dataset/GSE268210_meta_data/PBMC_DM_2_10_after_QC2.tsv"))


# Create a table with TCR information

for (i in (2:10)){
    table_i <- read.table(paste0("T2D_dataset/GSE268210_meta_data/PBMC_DM_", i, "_meta_data.tsv"), header = TRUE)
    if(i ==2){
        all_metadata <- table_i      
    } else {
        all_metadata <-  rbind(all_metadata, table_i)
    }
}

number_1_list <- c("GSM8287981", "GSM8287984","GSM8287987",
                  "GSM8287990", "GSM8287993", "GSM8287996", "GSM8287999",
                  "GSM8288002", "GSM8288005")
number_2_list <- c(2:10)
for(i in seq_along(number_2_list)){
    number_1 <- number_1_list[i]
    number_2 <- number_2_list[i]
    tcr_data <- read.table(paste0("GSE268210_RAW/", number_1, "_PBMC_DM_",number_2, "_TCR_filtered_contig_annotations.csv.gz"),
                       sep = ",", header = TRUE)
     if(number_2 ==2){
        all_tcr <- tcr_data 
     } else {
        all_tcr <-  rbind(all_tcr, tcr_data)
    }
}

write.csv(all_tcr, "T2D_dataset/GSE268210_meta_data/TCR_DM2_10.csv")
