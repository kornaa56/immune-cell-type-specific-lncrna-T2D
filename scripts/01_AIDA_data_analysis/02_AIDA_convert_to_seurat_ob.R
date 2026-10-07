# 1. LOAD LIBRARIES 

library(Seurat)
library(BPCells)

# 2. LOAD DATA
data <- open_matrix_anndata_hdf5("AIDA_AnnData_v2/9deda9ad-6a71-401e-b909-5263919d85f9_raw.h5ad")

write_matrix_dir(
   mat = data,
   dir = "AIDA_AnnData_v2/9deda9ad-6a71-401e-b909-5263919d85f9_raw"
 )

mat <- open_matrix_dir(dir = "AIDA_AnnData_v2/9deda9ad-6a71-401e-b909-5263919d85f9_raw")
metadata <- read.csv("AIDA_AnnData_v2/9deda9ad-6a71-401e-b909-5263919d85f9.cell_metadata", sep = '\t', row.names = 1) 
UMAP_coordinates_mat <- read.csv("AIDA_AnnData_v2/9deda9ad-6a71-401e-b909-5263919d85f9.umap", sep = '\t', header = T)

# 3. CREATE SEURAT OBJECT
merged.object <- CreateSeuratObject(counts = mat, meta.data = metadata)
UMAP_coordinates_mat <- as.matrix(UMAP_coordinates_mat[, c("UMAP1", "UMAP2")])
rownames(UMAP_coordinates_mat) <- rownames(metadata)
merged.object[['UMAP']] <- CreateDimReducObject(embeddings = UMAP_coordinates_mat, 
                                                key = "UMAP_", global = T, assay = "RNA")

saveRDS(merged.object, "AIDA_AnnData_v2/9deda9ad-6a71-401e-b909-5263919d85f9.rds")