# Prepare a merged T2D + control (AIDA) Seurat object for downstream analysis:
#   1. Load T2D and control Seurat objects, keep common genes, drop poorly annotated control cells
#   2. Harmonize metadata across datasets and add a `disease` label ("T2D" / "normal")
#   3. Merge objects 
#   4. Remove cells with high erythrocyte gene expression (HBA1 + HBB >= 10)
#   5. Filter out cells with extreme sequencing depth (nCount_RNA / nFeature_RNA) and plot violin distributions
#   6. Save the final Seurat object and matching gene metadata
# Output: merged T2D + control Seurat object (`T2D_Healthy_dataset_seu_ob.rds`) and gene metadata CSV

# 1. SET UP

# LOAD LIBRARIES
library(tidyverse)
library(Seurat)
library(patchwork)
library(ggplot2)
library(Matrix)

# # CREATE FOLDERS
dir_image <- "T2D_dataset/Preparation_T2D/images"
if (!dir.exists(dir_image)) {
    dir.create(dir_image, recursive = TRUE)}

# LOAD SEURAT OBJECTS
# donors with T2D
seu_ob_t2d_good_cells <- readRDS("T2D_dataset/Data/T2D_DM2_10_good_cells_ann.rds")
# control donors (without T2D)
aida_data <- readRDS("T2D_dataset/KR_subset_seu_ob.rds")


# 2. CREATE COMMON SEURAT OBJECT
# Find common genes
common_genes <- intersect(rownames(aida_data), rownames(seu_ob_t2d_good_cells))

# Delete cells with uncertain annotation from  a control donor dataset
# and genes that are out of common_genes
bad_an <- c("B_unknown", "memory_B_unknown", "CD34_HSPC", 
            "Myeloid_unknown", "CD8+_T_unknown", "NK_unknown", "T_unknown", "CD4+_T_unknown")
aida_data <- subset(aida_data, subset = !(author_cell_type %in% bad_an), features = common_genes)

# Change metadata table of control donor dataset, and add information about T2D
aida_data$barcode <- rownames(aida_data@meta.data)
aida_data@meta.data <- aida_data@meta.data %>% select('orig.ident', "nCount_RNA", 
                                                      "nFeature_RNA","barcode", "library_uuid","donor_id", 
                                                      "Annotation_Level1", "Annotation_Level3")
names(aida_data@meta.data)[names(aida_data@meta.data) == "library_uuid"] <- "batch"                                                     
aida_data$disease <- "normal"


# Change metadata table of T2D donor dataset
seu_ob_t2d_good_cells@meta.data <- seu_ob_t2d_good_cells@meta.data %>% select('orig.ident', "nCount_RNA", 
                                                      "nFeature_RNA","barcode", "batch","donor_id", 
                                                      "Annotation_Level1", "Annotation_Level3")
seu_ob_t2d_good_cells$disease <- "T2D"
# Select genes included in common_genes
t2d_subset <- seu_ob_t2d_good_cells[common_genes, ]

common_seu <- merge(
  x = t2d_subset,
  y = aida_data,
  add.cell.ids = c("T2D", "AIDA"),
  merge.data = FALSE
)

common_seu[["RNA"]] <- JoinLayers(common_seu[["RNA"]])
common_seu@meta.data$library_uuid <-common_seu@meta.data$batch
common_seu@meta.data[common_seu@meta.data$disease == "T2D", 
                     "batch"] <- common_seu@meta.data[common_seu@meta.data$disease == "T2D", "library_uuid"]
common_seu@meta.data[common_seu@meta.data$disease == "normal", 
                     "batch"] <-  str_extract(rownames(common_seu@meta.data[common_seu@meta.data$disease == "normal", ]), "B[0-9]+")

# 4. DELETE CELLS WITH HIGH EXPRESSION OF ERYTHROCYTE GENES (HBA1, HBB)
mat <- as.matrix(LayerData(common_seu, assay = "RNA", layer = "counts"))
gene1 <- mat["ENSG00000244734", , drop = TRUE]
gene2 <- mat["ENSG00000206172", , drop = TRUE]

common_seu <- AddMetaData(common_seu, 
                    metadata = (gene1 + gene2),
                    col.name = "HBA1_HBB_sum")

common_seu <- subset(common_seu, subset = HBA1_HBB_sum < 10)

# 5. FILTER OUT CELLS WITH EXTREME SEQUENCING DEPTH
common_seu$nCount_RNA <- colSums(LayerData(common_seu, assay = "RNA", layer = "counts"))
common_seu$nFeature_RNA <- colSums(LayerData(common_seu, assay = "RNA", layer = "counts") > 0)

p <- VlnPlot(
    common_seu,
    features = c("nFeature_RNA", "nCount_RNA"),
    group.by = "disease",
    pt.size = 0.05,
    alpha = 0.3,
    cols = c("blue", "red")
)
ggsave(paste0(dir_image, "/vln_plot_feat_count_T2D.png"), 
           plot = p)

common_seu <- subset(common_seu,
                         subset = nCount_RNA > 800 &     
                                  nCount_RNA < 30000 &    
                                  nFeature_RNA > 500 &     
                                  nFeature_RNA < 4500)  
saveRDS(common_seu, "T2D_dataset/Data/T2D_Healthy_dataset_seu_ob.rds")
# 6. SAVE GENE METADATA
aida_gene_metadata <- read.csv("./T2D_dataset/KR_subset_AIDA_freeze_v2.gene_metadata.csv",row.names = 1) 
subset_gene <- aida_gene_metadata[rownames(common_seu), ]
write.csv(subset_gene, "./T2D_dataset/T2D_Healthy_dataset.gene_metadata.csv")