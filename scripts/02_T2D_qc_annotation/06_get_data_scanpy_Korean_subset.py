# LOAD LIBRARIES 
import scanpy as sc
import pandas as pd
from anndata import AnnData

# Read data
adata = sc.read("AIDA_freeze_v2.h5ad")
gene_names = adata.var_names
pd.Series(gene_names).to_csv('T2D_dataset/gene_names_AIDA.csv', index=False, header=False)

# Subset data for donors with Korean ethnicity 
adata_subset_kor = adata[adata.obs['self_reported_ethnicity'] == 'Korean']
adata_subset_kor = adata_subset_kor.raw.to_adata()
adata_subset_kor.obs.to_csv("T2D_dataset/KR_subset_AIDA_freeze_v2.cell_metadata", sep = '\t')
adata_subset_kor.var.to_csv("T2D_dataset/KR_subset_AIDA_freeze_v2.gene_metadata.csv", sep = ',')
adata_subset_kor.write("T2D_dataset/KR_subset_AIDA_freeze_v2.h5ad")

