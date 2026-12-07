#' Add Harmony reduction and save diagnostic plots for a Seurat object
#'
#' Runs standard Seurat preprocessing  and then adds a Harmony reduction. Saves four
#' diagnostic visualizations (PCA and Harmony, colored by
#' cell type and by variable used for Harmony) as PNG files and writes the updated
#' Seurat object to an RDS file.
#'
#' @param seu_ob A Seurat object with data layer.
#' @param var Character; name of the metadata column to use as the batch
#'   variable for RunHarmony().
#' @param cell_type_col Character; name of the metadata column containing
#'   cell type annotations (used for coloring PCA/Harmony plots).
#' @param cell_type Character; cell type label used in output file names.
#' @param dir_pic Character; directory to save diagnostic plots.
#'   (Default "images/hdWGCNA"). Created if it does not exist.
#' @param dir_save Character; directory to save the processed Seurat object.
#'   Default "AIDA_AnnData_v2". Created if it does not exist.
#'
#' @return The Seurat object with an additional "harmony"
#'   reduction and scaled data, returned after saving to disk.
#'

add_harmony_red <- function(seu_ob, var, cell_type_col, cell_type, dir_pic = "images/hdWGCNA", dir_save = "AIDA_AnnData_v2"){
    if (!dir.exists(dir_save)) {
        dir.create(dir_save, recursive = TRUE)
    }
    if (!dir.exists(dir_pic)) {
        dir.create(dir_pic, recursive = TRUE)
    }
    seu_ob <- FindVariableFeatures(seu_ob)
    seu_ob <- ScaleData(seu_ob)
    seu_ob <- RunPCA(seu_ob)
    seu_ob <- RunHarmony(seu_ob, group.by.vars = var,
                      theta = 1,
                      lambda = 2)
    message("Harmony reduction added to the Seurat object")
    
    p <- DimPlot(seu_ob, reduction = "pca", group.by = cell_type_col, label=TRUE)
    png(paste0(dir_pic,"/plot_pbmc_s_",cell_type,"_cell_type_pca.png"), width = 4200, height = 3000, res = 300)
    print(p)  
    dev.off()

    p <- DimPlot(seu_ob, reduction = "pca", group.by = var, label=FALSE) +  theme(legend.position = "none")
    png(paste0(dir_pic,"/plot_pbmc_s_",cell_type,"_",var,"_pca.png"), width = 4200, height = 3000, res = 300)
    print(p)  
    dev.off()
    
    p <- DimPlot(seu_ob, reduction = "harmony", group.by = cell_type_col, label=TRUE)
    png(paste0(dir_pic,"/plot_pbmc_s_",cell_type,"_cell_type_harmony.png"), width = 4200, height = 3000, res = 300)
    print(p)  
    dev.off()

     p <- DimPlot(seu_ob, reduction = "harmony", group.by = var, label=FALSE) +  theme(legend.position = "none")
    png(paste0(dir_pic,"/plot_pbmc_s_",cell_type,"_",var,"_harmony.png"), width = 4200, height = 3000, res = 300)
    print(p)  
    dev.off()
    message("PCA and harmony plots saved in ", dir_pic)
    file_name <- file.path(dir_save, paste0("AIDA_", cell_type,
                                       "_subset_for_metacells_sub_an3.rds"))
    saveRDS(seu_ob, file_name)
    message("Seurat object saved in ", file_name)
    return(seu_ob)
}

#' Select genes detected in a sufficient fraction of cells per cell type
#'
#' For each cell type, computes the fraction of cells with non-zero counts
#' for every gene and keeps genes expressed above a detection threshold.
#' A stricter threshold is applied to cell types with fewer than
#' \code{small_group_size} cells. Returns the union of selected genes
#' across all cell types.
#'
#' @param seu_ob A Seurat object with a "counts" layer.
#' @param cell_type_col Character; metadata column with cell type labels.
#' @param base_threshold Numeric; minimum fraction of cells with non-zero
#'   counts required to keep a gene (default 0.1).
#' @param small_group_size Integer; cell types with fewer cells than this
#'   value are considered "small" (default 2000).
#' @param small_group_threshold Numeric; detection threshold applied to small
#'   cell types instead of \code{base_threshold} (default 0.2).
#'
#' @return Character vector of unique gene names passing the detection
#'   threshold in at least one cell type.

select_detected_genes <- function(seu_ob, cell_type_col, base_threshold = 0.1, small_group_size = 2000, small_group_threshold = 0.2){
    meta_data <- seu_ob[[]]
    clusters <- unique(meta_data[[cell_type_col]])
    mat <- GetAssayData(seu_ob, layer = "counts")
    
    filtered_genes <- c()
    for (clust in clusters){
        threshold <- base_threshold
        clust_cells <- rownames(meta_data)[meta_data[[cell_type_col]] == clust]
        mat_clust <- mat[, clust_cells, drop = FALSE]
        len <- length(clust_cells)
        pct_exp <- rowSums(mat_clust > 0) / len
    if (len < small_group_size) {
        threshold <- small_group_threshold
    }
    filtered_genes_clust <- names(pct_exp[pct_exp >= threshold])
    filtered_genes <- c(filtered_genes, filtered_genes_clust)
    }
    return(unique(filtered_genes))
    }
