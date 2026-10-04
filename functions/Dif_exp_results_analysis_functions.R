#' Calculate the fraction of cells expressing each gene in a cell type
#'
#' For a given cell type, computes the fraction of cells with non-zero counts for
#' each gene in genes. 
#'
#' @param seu_obj A Seurat object with raw counts in the "RNA" assay
#'   and cell type annotations in meta.data.
#' @param cell_type_column Character; name of the metadata column defining
#'   cell types.
#' @param genes Character vector of gene IDs feature names to test.
#' @param target_cell_type Character; value in cell_type_column that
#'   defines the cell type of interest.
#'
#' @return Named numeric vector one value per gene with
#'   the fraction of cells expressing each gene (0 to 1). Names are gene IDs.
#'
calculate_pct_cells <- function(seu_obj, cell_type_column, genes, target_cell_type) {
  cells <- colnames(seu_obj)[seu_obj[[cell_type_column]] == target_cell_type]
  expr <- seu_obj[["RNA"]]$counts[genes, cells, drop = FALSE]
  return(rowSums(expr > 0) / length(cells))
}

#' Get marker lncRNAs per cell type from limma DE results
#'
#' For each cell type in de_res_list, computes the fraction of
#' expressing cells and donors,
#' filters DEG by cells_threshold and donors_threshold,
#' and optionally restricts to a set of marker genes
#' (marks_an1_vec). Returns a list of data frames, a vector of
#' gene IDs per cell type, and a summary table. Results are saved as RDS
#' (gene lists) and CSV (summary table).
#'
#' @param de_res_list Named list of data frames with limma DE results (one
#'   per cell type). Names must end with "_vs_others"; each data
#'   frame must contain a gene column with feature IDs.
#' @param seu_ob A Seurat object with single-cell data. Used to compute the
#'   fraction of expressing cells.
#' @param pseudo_seu_ob A Seurat object with pseudobulk data. Used to
#'   compute the fraction of expressing donors.
#' @param cell_type_col Character; name of the metadata column defining
#'   cell types.
#' @param dir Character; base directory for output. Created if it does not
#'   exist.
#' @param cell_type Character; cell type label used in output file names.
#' @param marks_an1_vec Character vector of marker gene IDs to restrict to.
#'   If NULL (default), no marker filter is applied.
#' @param cells_threshold Numeric; minimum fraction of expressing cells
#'   (default 0.5).
#' @param donors_threshold Numeric; minimum fraction of expressing donors
#'   (default 0.5).
#'
#' @return A named list with three elements:
#'        df_list: Named list of filtered data frames (one per cell
#'       type), with added columns pct_cells and \pct_donors.
#'       vec_list: Named list of character vectors with marker gene IDs
#'       per cell type.
#'      stat_df: Summary data frame with the number of upregulated
#'       lncRNAs and marker lncRNAs per cell type.
#'   }
#'   Saves <dir>/deg_list_up_limma_05cell_<cell_type>_<an>_marks.rds
#'   and <dir>/number_deg_lncrna_<cell_type>_<an>.csv
#'
get_deg_list <- function(de_res_list, seu_ob, pseudo_seu_ob, cell_type_col, dir, cell_type, marks_an1_vec = NULL, cells_threshold = 0.5, donors_threshold = 0.5){
    deg_list_up_marks <- list()
    deg_list_up_marks_df <- list()
    for(name in names(de_res_list)){
        type_i <- gsub("_vs_others$", "", name)
        genes_i <- de_res_list[[name]]$gene
        pct_cells_i <- calculate_pct_cells(seu_ob, cell_type_col, genes_i, type_i)
        pct_donors_i <- calculate_pct_cells(pseudo_seu_ob, cell_type_col, genes_i, type_i)
        res_i <- de_res_list[[name]]
        res_i$pct_cells  <- pct_cells_i
        res_i$pct_donors <- pct_donors_i
        deg_list_up_marks_df[[type_i]] <- res_i %>% 
                                        filter(pct_cells >= cells_threshold & pct_donors > donors_threshold)
        if (!is.null(marks_an1_vec)){
            deg_list_up_marks_df[[type_i]] <- deg_list_up_marks_df[[type_i]] %>% filter(gene %in% marks_an1_vec)
            an <- "an3"
        } else { an <- "an1"}
        deg_list_up_marks[[type_i]] <-  deg_list_up_marks_df[[type_i]] %>%
                                        pull(gene)

}
    if (!dir.exists(dir)) {
    dir.create(dir, recursive = TRUE)}
   saveRDS(deg_list_up_marks, paste0(dir,"/deg_list_up_limma_05cell_", cell_type,"_", an,"_marks.rds"))
    stat_table <- data.frame(Annotation_level3 = names(deg_list_up_marks), 
                             Number_of_upregulated_lncRNA = sapply(de_res_list, nrow),
                            Number_of_marker_lncRNA = sapply(deg_list_up_marks, length))
    write.csv(stat_table, paste0(dir, "/number_deg_lncrna_",cell_type,"_", an, ".csv"))
   list(df_list = deg_list_up_marks_df, vec_list = deg_list_up_marks, stat_df = stat_table)
}

#' Plot a dot plot of marker lncRNA expression across cell types
#'
#' Builds a Seurat DotPlot() of marker lncRNAs grouped by a chosen annotation column.
#' X-axis labels are replaced with gene symbols gene_metadata, and the
#' plot is saved as a PNG file. The annotation level is inferred from
#' cell_type_col for the file name (an3 for
#' "Annotation_Level3", an1 otherwise).
#'
#' @param seu_ob A Seurat object to plot. Must contain the metadata column
#'   specified in cell_type_col.
#' @param deg_list Named list of character vectors with marker lncRNA
#'   feature IDs per cell type.
#' @param gene_metadata Data frame with rownames = feature IDs and a
#' feature_name column with gene symbols.
#' @param cell_type_col Character; name of the metadata column used for
#'   grouping.
#' @param cell_type Character; cell type label used in the plot title and
#'   output file name. Underscores are replaced with spaces in the title.
#' @param dir Character; base directory for output. A subdirectory
#'   "images" is created inside if it does not exist.
#'
#' @return NULL. Saves a PNG file (<dir>/images/dotplot_<cell_type>_<an_type>_mark_deg.png).
#'
deg_dotplot <- function(seu_ob,deg_list, gene_metadata, cell_type_col, cell_type, dir){
    genes_dotplot <- unique(unlist(deg_list))
    gene_names <- gene_metadata[genes_dotplot , 'feature_name']
    gene_map <- setNames(gene_names, genes_dotplot)
    dot_plot <- DotPlot(seu_ob, 
        features = genes_dotplot,
        group.by = cell_type_col) +
     scale_x_discrete(labels = gene_map) +
    labs(
        title = paste0("Expression of cell-type marker lncRNAs of ",gsub("_", " ", cell_type)," (", gsub("_", " ", cell_type_col), ")"),
         x = "LncRNAs",
         y = "Cell types"
      )+
      theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 14, colour = "black"),
             axis.text.y = element_text(size = 14, colour = "black"),
             axis.title.x = element_text(size = 16),
             axis.title.y = element_text(size = 16),
            plot.title = element_text(size = 18, face = "bold",
                                  hjust = 0.5),
            legend.text  = element_text(size = 12),        
        legend.title = element_text(size = 14, face = "bold"), 
        panel.background = element_rect(fill = "white", colour = "white"),
        plot.background  = element_rect(fill = "white", colour = "white"))
    an_type <- ifelse(cell_type_col == "Annotation_Level3", "an3", "an1")
    dir_image <- paste0(dir,"/images")
    if (!dir.exists(dir_image)) {
    dir.create(dir_image, recursive = TRUE)}
    ggsave(paste0(dir_image, "/dotplot_", cell_type,"_",an_type,"_mark_deg.png"), 
           plot = dot_plot, 
           width = 15, height = 8, dpi = 300)
}

#' Combine a list of DE result data frames into one table
#'
#' @param list_df Named list of DE result data frames (names end with
#'   "_vs_others".
#' @param cell_type_col Character; name of the metadata column defining cell
#'   types.
#'
#' @return A data frame with columns ens_id, <сell_type_col>,
#'   logFC, adj.P.Val.
#'

combine_df <- function(list_df, cell_type_col){
  list_of_tables <- lapply(names(list_df), function(name) {
      df <- list_df[[name]]
      df[[cell_type_col]] <- gsub("_vs_others$", "", name) 
      return(df)
  }
                          )
    an <- "an3"
    if (cell_type_col == "Annotation_Level1"){
        an <- "an1"
    }
    combined_table <- bind_rows(list_of_tables)
    colnames(combined_table)[colnames(combined_table) == "gene"] <- "ens_id"
    colnames(combined_table)[colnames(combined_table) == "logFC"] <- paste0("logFC_", an)
    colnames(combined_table)[colnames(combined_table) == "adj.P.Val"] <- paste0("adj.P.Val_", an)
    combined_table <- combined_table %>% select("ens_id", cell_type_col, paste0("logFC_", an),paste0("adj.P.Val_", an))
    combined_table
}

#' Move a gene to a specified cell type in the marker list
#'
#' @param all_marks Named list of character vectors (marker genes per cell type).
#' @param gene Character; gene name to move.
#' @param type_new Character; name of the list element to add gene to.
#'
#' @return The updated all_marks list.
#'

move_gene <- function(all_marks, gene, type_new) {
    all_marks <- lapply(all_marks, function(x) x[x != gene])
    all_marks[[type_new]] <- unique(c(all_marks[[type_new]], gene))
    all_marks
}