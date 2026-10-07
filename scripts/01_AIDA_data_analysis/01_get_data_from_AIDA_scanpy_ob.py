# 1. LOAD LIBRARIES 

import scanpy as sc
import pandas as pd
from anndata import AnnData

# 2. LOAD AIDA PHASE 1 DATA FREEZE V2 

# Data source: https://cellxgene.cziscience.com/collections/ced320a1-29f3-47c1-a735-513c7084d508
adata = sc.read("AIDA_AnnData_v2/9deda9ad-6a71-401e-b909-5263919d85f9.h5ad")

# 3. SAVING COUNTS, UMAP EMBEDDINGS, METADATA
adata_raw = adata.raw.to_adata()
adata_raw.write("AIDA_AnnData_v2/9deda9ad-6a71-401e-b909-5263919d85f9_raw.h5ad")

umap_arr = adata_raw.obsm["X_umap"]
umap_df = pd.DataFrame(
        umap_arr,
        index=adata_raw.obs_names,
        columns=['UMAP1', 'UMAP2'])

adata_raw.obs.to_csv("AIDA_AnnData_v2/9deda9ad-6a71-401e-b909-5263919d85f9.cell_metadata", sep = '\t')
adata_raw.var.to_csv("AIDA_AnnData_v2/9deda9ad-6a71-401e-b909-5263919d85f9.gene_metadata", sep = '\t')
umap_df.to_csv("AIDA_AnnData_v2/9deda9ad-6a71-401e-b909-5263919d85f9.umap", sep = '\t')

