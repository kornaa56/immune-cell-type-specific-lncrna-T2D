# 1. LOAD LIBRARIES 

library(Seurat)
library(BPCells)

# 2. LOAD DATA
data <- open_matrix_anndata_hdf5("T2D_dataset/KR_subset_AIDA_freeze_v2.h5ad")

write_matrix_dir(
   mat = data,
   dir = "T2D_dataset/KR_subset_AIDA_freeze_v2_raw"
 )

mat <- open_matrix_dir(dir = "T2D_dataset/KR_subset_AIDA_freeze_v2_raw")
metadata <- read.csv("T2D_dataset/KR_subset_AIDA_freeze_v2.cell_metadata", sep = '\t', row.names = 1) 

# 3. CREATE SEURAT OBJECT
merged.object <- CreateSeuratObject(counts = mat, meta.data = metadata)

saveRDS(merged.object, "T2D_dataset/KR_subset_seu_ob.rds")

