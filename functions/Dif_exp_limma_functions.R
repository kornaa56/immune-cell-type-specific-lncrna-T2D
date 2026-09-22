#' Prepare object with pseudobulk samples for limma::lmFit() function
#'
#' @param gene_metadata_df Data frame containing feature IDs and feature types.
#' @param folder_pictures Path to the folder where the voom plot will be saved.
#' @param name_voom_plot Voom plot name.
#' @param tresh_lib_size Threshold for sample library size.
#' @param min_count_other_genes Parameter `min.count` of the edgeR function 
#' `filterByExpr()` for genes that don't encode lncRNA.
#' @param min_count_lncRNA Parameter `min.count` of the edgeR function 
#' `filterByExpr()` for lncRNA genes.
#' @param min_total_count_other_genes Parameter `min.total.count` of the edgeR 
#' function `filterByExpr()` for genes that don't encode lncRNA (default 1000).
#' @param min_total_count_lncRNA Parameter `min.total.count` of the edgeR 
#' function `filterByExpr()` for lncRNA genes (default 1000).
#' @param min_prop Parameter `min.prop` of the edgeR function `filterByExpr()` 
#' for all gene types (default 0.7).
#' @tresh_cluster_size Threshold for number of pseudobulk samples per cluster after sample filtering.
#'
#' @return A list containing the preprocessed pseudobulk sample object, 
#'   the design matrix, and the output of the `voom()` function.
#'
#' @examples
#' prep_res<- prep_dge_limma(pseudo_ob, gene_metadata, folder_pictures="images", name_voom_plot="voom_plot",
#'                    tresh_lib_size=35000, min_count_other_genes=10, min_count_lncRNA=4,
#'                    min_total_count_other_genes=1500, min_total_count_lncRNA=1000, min_prop=0.7, tresh_cluster_size=20)

prep_dge_limma <- function(y, gene_metadata_df, folder_pictures, name_voom_plot,
                     tresh_lib_size, min_count_other_genes, min_count_lncRNA,
                     min_total_count_other_genes=1000, min_total_count_lncRNA=1000, min_prop=0.7, tresh_cluster_size=10){

    exclude_group <- y$samples %>%
        filter(lib.size > tresh_lib_size) %>%
        group_by(cluster) %>% 
        summarise(n=n()) %>% 
        filter(n <= tresh_cluster_size) %>% 
        pull(cluster)
    if (length(exclude_group) > 0){
            delete.samples <- y$samples$cluster %in% exclude_group
            y <- y[, !delete.samples, keep.lib.sizes = FALSE]
            message(paste0(exclude_group, " were excluded"))
    }else
        message("No cell type was excluded")
            
    message(paste0("Number of samples before filtering: ", ncol(y$counts)))
    keep.samples <- y$samples$lib.size > tresh_lib_size
    y <- y[, keep.samples, keep.lib.sizes = FALSE]
    message(paste0("Number of samples after filtering: ", ncol(y$counts)))
    
    
    lncRNA_gene_list <- rownames(subset(gene_metadata, feature_type == "lncRNA"))
    other_gene_list <- rownames(subset(gene_metadata, feature_type != "lncRNA"))
    other_genes_idx <- rownames(y$counts) %in% other_gene_list 
    lncRNA_idx <- rownames(y$counts) %in% lncRNA_gene_list
    
    message(paste0("Number of genes before filtering: ", nrow(y$counts)))    
    y_other <- y[other_genes_idx, ,keep=FALSE]
    y_lncRNA <- y[lncRNA_idx, ,keep=FALSE]
    keep.other.genes <- filterByExpr(y_other, group=y_other$samples$cluster, min.count = min_count_other_genes, min.total.count = min_total_count_other_genes, min.prop = min_prop)
    keep.lncRNA <- filterByExpr(y_lncRNA, group=y_lncRNA$samples$cluster, min.count = min_count_lncRNA, min.total.count = min_total_count_lncRNA, min.prop = min_prop)
    
    keep.genes <- logical(nrow(y))
    keep.genes[other_genes_idx] <- keep.other.genes
    keep.genes[lncRNA_idx] <- keep.lncRNA
     y <- y[keep.genes, , keep.lib.sizes=FALSE]
    message(paste0("Number of genes after filtering: ", nrow(y$counts)))
    y <- normLibSizes(y, method ="TMMwsp")
    sum <- summary(y$samples$norm.factors)
    message(sprintf("Normalization factors distribution:\n Min=%.4f, Median=%.4f, Mean=%.4f, Max=%.4f",
                    sum[1], sum[3], sum[4], sum[6]))
    
    cluster <- as.factor(y$samples$cluster)
    donor <- factor(y$samples$sample)
    design <- model.matrix(~ cluster + donor)
    colnames(design) <- gsub("donor", "", colnames(design))
    colnames(design) <- gsub("cluster", "", colnames(design))
    colnames(design)[1] <- "Int"
    message(sprintf("Design matrix size:\n %d × %d", 
                    nrow(design), ncol(design)))
    
    pdf(paste0(folder_pictures, "/", name_voom_plot, ".pdf"), width=8, height=6)
    v <- voom(y, design, plot=TRUE)
    dev.off()
    message("Saving of voom plot complete")
    
    res_list <- list()
    res_list[["ob"]] <- y
    res_list[["design_mat"]] <- design
    res_list[["voom_res"]] <- v
    return(res_list)
                     }



#' Differential gene expression analysis for lncRNA genes and other genes
#'
#' Fits a linear model with limma::lmFit() function on a voom-transformed
#' pseudobulk object, builds a "one vs rest" contrast matrix per cluster,
#' and extracts differentially expressed genes.
#'
#' @param prep_res_list List from prep_dge_limma() function 
#' @param gene_metadata Data frame with rownames = feature IDs and columns
#' feature_type and feature_name (gene symbol).
#' @param not_only_lncRNA Logical; if TRUE (default), also return
#'   DGE results for non-lncRNA genes.
#' @param logFC_tresh Numeric; log2 fold-change threshold (default 0.5)
#'

dge_analysis <- function(prep_res_list, gene_metadata, not_only_lncRNA = TRUE, logFC_tresh = 0.5){
    y <- prep_res_list$ob
    design <- prep_res_list$design_mat
    v <- prep_res_list$voom_res
    fit <- lmFit(v, design, robust = TRUE)
    message("Fitting a linear model is completed")
    
    cluster <- as.factor(y$samples$cluster)
    ncls <- nlevels(cluster)
    if (ncls < 2) {
        stop("At least 2 clusters are required, but found: ", ncls)
    }
    contr <- rbind( matrix(1/(1-ncls), ncls, ncls),
                   matrix(0, ncol(design)-ncls, ncls) )
    diag(contr) <- 1
    contr[1,] <- 0
    rownames(contr) <- colnames(design)
    colnames(contr) <-  levels(cluster)
    message("Contrast matrix created")

    lncRNA_gene_list <- rownames(subset(gene_metadata, feature_type == "lncRNA"))
    res_lncRNA <- list()
    res_other <- list()
    for(i in 1:ncls){
        contr_i <- contrasts.fit(fit, contr[, i, drop = FALSE])
        res_i <- eBayes(contr_i)

        table_i<- topTable(res_i, sort.by = "logFC", n = Inf) %>%
                        filter(adj.P.Val < 0.05)
        gene_name_i <- gene_metadata[table_i$gene, 'feature_name']
        table_i <- table_i %>% 
                       mutate(gene_name = gene_name_i) %>%
                       relocate(gene_name, .after = gene)
            
        name_i <- paste0(levels(cluster)[i], "_vs_others")    
        table_rna_i <- table_i %>% 
                    filter((gene %in% lncRNA_gene_list) & logFC > logFC_tresh)
            
        res_lncRNA[[name_i]] <- table_rna_i
        if (not_only_lncRNA){
            table_other_i <- table_i %>% 
                        filter(!(gene %in% lncRNA_gene_list) & (abs(logFC) > logFC_tresh))
                
            res_other[[name_i]] <- table_other_i 
            }
    }

    return(list(lncRNA = res_lncRNA, others = res_other))
}
