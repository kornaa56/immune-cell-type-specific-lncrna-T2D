
#' Integrate Seurat object with Harmony and save result as an RDS file.
#'
#' @param obj A Seurat object.
#' @param dir.to.save Directory to save the integrated RDS file.
#' @param cell.name Character; cell type label used in the output file name.
#'
#' @return The integrated Seurat object with a "harmony" reduction.
#'
integration.Harmony <- function(obj, dir.to.save, cell.name){
    obj[["RNA"]] <- split(obj[["RNA"]], f = obj$batch)
    obj <- NormalizeData(obj)
    obj <- FindVariableFeatures(obj)
    obj <- ScaleData(obj)
    obj <- RunPCA(obj)
    obj <- IntegrateLayers(
      object = obj, method = HarmonyIntegration,
      orig.reduction = "pca", new.reduction = "harmony",
      verbose = FALSE
    )
    obj <- JoinLayers(obj)
  saveRDS(obj, file.path(dir.to.save,paste0(cell.name,"_integrated_Harmony.rds")))
  return(obj)
}

#' Cluster and visualize Harmony-integrated Seurat object
#'
#' Runs FindNeighbors and FindClusters on the Harmony
#' reduction, computes UMAP, and saves two plots: cells grouped by batch
#' and cells split by batch. Returns the updated Seurat object.
#'
#' @param obj A Seurat object with a "harmony" reduction.
#' @param dir.to.save Directory to save the PNG plots.
#' @param batch.labels Character; metadata column with batch labels.
#' @param cell.name Character; cell type label used in output file names.
#' @param nPC.parameter Integer; number of PCs for neighbors and UMAP
#'   (default 30).
#' @param res Numeric; clustering resolution for FindClusters
#'   (default 0.5).
#'
#' @return The Seurat object with UMAP and clusters added.
#'
integration.Harmony.UMAP <- function(obj, dir.to.save, batch.labels, cell.name, nPC.parameter=NULL, res= 0.5){
  if(is.null(nPC.parameter)){nPC.parameter = 30} else {nPC.parameter = nPC.parameter}
  obj <- FindNeighbors(obj, reduction = "harmony", dims = 1:nPC.parameter)
  obj <- FindClusters(obj, resolution = res)  
  obj <- RunUMAP(obj, reduction = "harmony", dims = 1:nPC.parameter)

  number_unique = nrow(unique(obj[[batch.labels]]))
  png(file.path(dir.to.save, paste0(cell.name,"_integrated_Harmony_group_by_",batch.labels,".png")), type = "cairo", height=500, width= 600)
  print(DimPlot(obj, group.by = batch.labels, reduction = 'umap')+ labs(title = paste0(cell.name,"_integrated_Harmony_group_by_",batch.labels)))
  dev.off()
  png(file.path(dir.to.save, paste0(cell.name,"_integrated_Harmony_split_by_",batch.labels,".png")), type = "cairo", height=500, width= 500*number_unique)
  print(DimPlot(obj, group.by = batch.labels, split.by = batch.labels, reduction = 'umap')+ labs(title = paste0(cell.name,"_integrated_Harmony_split_by_",batch.labels)))
  dev.off()

  return(obj)
    }
    

#' Integrate Seurat objects with RPCA and save the result as an RDS file
#'
#' @param file.to.integrate A Seurat object to integrate.
#' @param batch.labels Character; metadata column with batch labels.
#' @param dir.to.save Directory to save the integrated RDS file.
#' @param cell.name Character; cell type label used in the output file name.
#' @param K.parameter Integer; number of neighbors used for weighting in
#'   \code{IntegrateData} (default 100).
#' @param nPC.parameter Integer; number of PCs used for anchor finding and
#'   integration (default 30).
#'
#' @return The integrated Seurat object with an "integrated" assay.

integration.RPCA <- function(file.to.integrate, batch.labels, dir.to.save, cell.name, K.parameter=NULL, nPC.parameter=NULL){
  if(is.null(K.parameter)){K.param = 100} else {K.param = K.parameter}
  print(paste0("K.parameter is ",K.param))
  finalSample <- file.to.integrate
  finalSample@active.assay <- "RNA" 
  
  Seurat.List <- lapply(X = SplitObject(finalSample, split.by = batch.labels), FUN = function(x) {
    x <- NormalizeData(x)
    x <- FindVariableFeatures(x, selection.method = "vst", nfeatures = 2000)
  })
  features <- SelectIntegrationFeatures(object.list = Seurat.List)
  Seurat.List <- lapply(X = Seurat.List, FUN = function(x) {
    x <- ScaleData(x, features = features, verbose = FALSE)
    x <- RunPCA(x, features = features, verbose = FALSE,npcs = 50)
  })
  x <- table(finalSample[[batch.labels]])
  reference_dataset <- which(names(Seurat.List) == names(which(x == max(x))))
  
  if(is.null(nPC.parameter)){nPC.parameter = 30} else {nPC.parameter = nPC.parameter}
  anchors <- FindIntegrationAnchors(object.list =Seurat.List, anchor.features = features, 
                                    reduction = "rpca", reference = reference_dataset, dims = 1:nPC.parameter)
  
  Combined <- IntegrateData(anchorset = anchors, k.weight = K.param, dims = 1:nPC.parameter)
  saveRDS(Combined, file.path(dir.to.save,paste0(cell.name,"_integrated_RPCA.rds")))
  
  return(Combined)
} 

#' Cluster and visualize RPCA-integrated Seurat object
#'
#' Runs ScaleData and PCA on the "integrated" assay, computes UMAP, and saves
#' three plots: cells grouped by batch, cells split by batch, and cells grouped
#' by donor. Returns the updated Seurat object.
#'
#' @param file.to.integrate A Seurat object with an "integrated" assay.
#' @param dir.to.save Directory to save the PNG plots.
#' @param batch.labels Character; metadata column with batch labels.
#' @param cell.name Character; cell type label used in output file names.
#' @param nPC.parameter Integer; number of PCs for UMAP (default 30).
#'
#' @return The Seurat object with PCA, UMAP, and donor-level metadata added.
#' 
integration.RPCA.UMAP <- function(file.to.integrate, dir.to.save, batch.labels, cell.name, nPC.parameter=NULL){
  if(is.null(nPC.parameter)){nPC.parameter = 30} else {nPC.parameter = nPC.parameter}
  finalSample <- file.to.integrate
  finalSample@active.assay <- 'integrated'
  finalSample <- finalSample %>% ScaleData()  %>% RunPCA() 
  ElbowPlot(finalSample, ndims = 30)
  finalSample <- finalSample %>% RunUMAP(reduction = "pca", dims = 1:nPC.parameter)
  number_unique = nrow(unique(finalSample[[batch.labels]]))
  png(file.path(dir.to.save, paste0(cell.name,"_integrated_RPCA_group_by_",batch.labels,".png")), type = "cairo", height=500, width= 600)
  print(DimPlot(finalSample, group.by = batch.labels, reduction = 'umap')+ labs(title = paste0(cell.name,"_integrated_RPCA_group_by_",batch.labels)))
  dev.off()
  png(file.path(dir.to.save, paste0(cell.name,"_integrated_RPCA_split_by_",batch.labels,".png")), type = "cairo", height=500, width= 500*number_unique)
  print(DimPlot(finalSample, group.by = batch.labels, split.by = batch.labels, reduction = 'umap')+ labs(title = paste0(cell.name,"_integrated_RPCA_split_by_",batch.labels)))
  dev.off()
  png(file.path(dir.to.save, paste0(cell.name,"_integrated_RPCA_group_by_",donor_labels,".png")), type = "cairo", height=500, width= 600)
  print(DimPlot(finalSample, group.by = donor_labels, reduction = 'umap')+ labs(title = paste0(cell.name,"_integrated_RPCA_group_by_",donor_labels)))
  dev.off()
  
  return(finalSample)
}