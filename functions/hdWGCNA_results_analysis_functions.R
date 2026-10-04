
#' Replace gene IDs with gene symbols in the hdWGCNA kME table
#'
#' Takes the wgcna_modules} data frame stored in
#' seu_ob@misc$wgcna and replaces entries in the gene_name
#' column that match feature IDs in gene_metadata_df with the
#' corresponding gene symbols from the feature_name column. Entries
#' that are not found in the metadata are left unchanged.
#'
#' @param seu_ob A Seurat object previously processed with hdWGCNA and
#'   containing seu_ob@misc$wgcna$wgcna_modules.
#' @param gene_metadata_df Data frame with gene annotations. Rownames must
#'   be feature IDs matching seu_ob@misc$wgcna$wgcna_genes; must
#'   contain a feature_name column with gene symbols.
#'
#' @return wgcna_modules data frame with the gene_name column updated.
#'
change_kME_table <- function(seu_ob, gene_metadata_df){
    genes_id <- seu_ob@misc$wgcna$wgcna_genes
    gene_metadata <- gene_metadata_df
    gene_names <- gene_metadata[genes_id, 'feature_name']
    gene_map <- setNames(gene_names, genes_id)
    
    kME_table <- seu_ob@misc$wgcna$wgcna_modules
    kME_table$gene_name <- ifelse(
      kME_table$gene_name %in% names(gene_map),
      gene_map[kME_table$gene_name],
      kME_table$gene_name
    )
    kME_table
}


#' Build a module table for lncRNAs and annotate them with cell types
#'
#' Extracts hdWGCNA modules for a given set of lncRNAs  and annotates each gene with the cell types in which
#' it was identified as a marker. The resulting table is filtered to exclude the
#' grey" module, rows are sorted by module, and the table is written to
#' csv file.
#'
#' @param seu_ob A Seurat object processed with hdWGCNA and containing
#'   module assignments accessible via GetModules().
#' @param mark_lncRNA_list Named list of character vectors with marker gene
#'   IDs per comparison.
#' @param cell_type Character; cell type label used in the output file name.
#'
#' @return A data frame with hdWGCNA module assignments for the requested
#'   genes, including a cell_type column that lists the cell types
#'   in which each gene is a marker. Rows are sorted by module.
#'
module_lncRNA_tab <- function(seu_ob, mark_lncRNA_list, cell_type){

    lncRNA_vec<- unlist(mark_lncRNA_list)
    names(lncRNA_vec) <- gsub("[0-9]+$", "", names(lncRNA_vec))
    lncRNA_vec <- tapply(
      names(lncRNA_vec),
      lncRNA_vec,
      FUN = paste, collapse = ", "
    )
    
    modules <- GetModules(seu_ob)
    module_lncRNA <- modules %>% filter(rownames(modules) %in% unlist(unique(mark_lncRNA_list))) %>%
                    filter(color != "grey")
    module_lncRNA$cell_type <- ifelse(rownames(module_lncRNA) %in% names(lncRNA_vec), lncRNA_vec[rownames(module_lncRNA)],rownames(module_lncRNA))
    module_lncRNA <- module_lncRNA %>% relocate(cell_type, .after = gene_name)  %>% arrange(module)
    if(all( module_lncRNA$cell_type == 'NA')){
         module_lncRNA$cell_type <- cell_type
    }
    if (!dir.exists("WGCNA_results/tables")) {
               dir.create("WGCNA_results/tables", recursive = TRUE)
           }
    write.csv(module_lncRNA, paste0("WGCNA_results/tables/modules_", cell_type, ".csv"))
    module_lncRNA
}

#' Plot module eigengenes (MEs) as a dot plot per cell type
#'
#' Adds module eigengenes to the Seurat object metadata,
#' and visualizes them with DotPlot() grouped by cell types.
#' Modules listed in modules_lncRNA_vec are highlighted in red on the x-axis.
#' The plot is saved as a PNG file.
#'
#' @param seu_ob A Seurat object processed with hdWGCNA. Must have an
#'   Annotation_Level3 column in meta.data.
#' @param modules_lncRNA_vec Character vector of module names to
#'   highlight in red on the x-axis.
#' @param plot_title Character; plot title.
#' @param dir_path Character; directory to save the PNG plot. Created if it
#'   does not exist.
#' @param cell_type Character; cell type label used in the output file name.
#' @param scaled Logical; passed to DotPlot(scale = ...). If
#'   TRUE, expression values are scaled across cell types; if
#'   FALSE (default), raw average expression is shown.
#'
#' @return NULL. Saves a PNG file <dir_path>/dotplot_<cell_type>_modules.png
#'

ME_dotplot <- function(seu_ob, modules_lncRNA_vec, plot_title, dir_path, cell_type, scaled = FALSE){

seu_ob$Annotation_Level3 <- gsub("_", " ", seu_ob$Annotation_Level3)
MEs <- GetMEs(seu_ob, harmonized=TRUE)
modules <- GetModules(seu_ob)
mods <- levels(modules$module)
mods <- mods[mods != 'grey']
mods_colors <- ifelse(mods %in% modules_lncRNA_vec, "red", "black")
seu_ob@meta.data <- cbind(seu_ob@meta.data, MEs)

p <- DotPlot(seu_ob, features=mods, group.by = 'Annotation_Level3', scale = scaled)+
  theme(axis.text.x = element_text(color = mods_colors)) +
labs(
    title = plot_title,
    x = "Co-expression modules ",
    y = "Cell types") +
  guides(
    size = guide_legend(title = "% cells expressing"),
    colour = guide_colorbar(title = "Average expression")
  ) +
 theme(plot.title = element_text(hjust = 0.5, size = 14),
      )

if (!dir.exists(dir_path)) {
               dir.create(dir_path, recursive = TRUE)
           }
ggsave(paste0(dir_path, "/dotplot_", cell_type, "_modules.png"), 
       plot = p, 
       width = 8.5, height = 5, dpi = 300, bg = "white")
    }

#' Run GO over-representation analysis for hdWGCNA modules
#'
#' For each module in module_vec, performs GO enrichment with
#' clusterProfiler::enrichGO() on the module's genes. If
#' flag_hub = TRUE, only hub genes with module membership
#' kME >= tresh_hub_genes are used; otherwise, all genes assigned to
#' the module are used. Significant terms are simplified with
#' clusterProfiler::simplify() to remove redundant GO terms. Results
#' are saved as RDS files and visualized as bar plots (PNG).
#'
#' @param seu_ob A Seurat object processed with hdWGCNA and containing
#'   module assignments accessible via GetModules().
#' @param module_vec Character vector of module names to analyze.
#' @param dir Character; base directory for output. Two subdirectories are
#'   created inside: GO_results_* and GO_plots_*.
#' @param cell_type Character; cell type label used in output file names.
#' @param universe_genes Character vector of background genes (universe) for
#' enrichGO().
#' @param flag_hub Logical; if TRUE, restrict the analysis to hub
#'   genes with kME >= tresh_hub_genes.
#'   If FALSE(default), use all genes assigned to each module.
#' @param tresh_hub_genes Numeric; kME threshold for hub gene selection
#'   (only used when flag_hub = TRUE). 
#' @param key_type Character; key type for gene IDs (default "SYMBOL").
#'   Passed to enrichGO().
#' @param ont_type Character; GO ontology: "BP", "MF", or
#'  "CC" (default "BP").
#' @param show Integer; number of top GO terms to display in the bar plot
#'   (default 10).
#' @param width_plot Numeric; plot width in inches (default 8).
#' @param high_plot Numeric; plot height in inches (default 7).
#'
#' @return A named list of enrichResult objects for each module.
#'   Modules without significant terms are skipped (with a message) and not
#'   included in the result.
#'

term_modules_go <- function(seu_ob, module_vec, dir, cell_type, universe_genes, 
                            flag_hub=FALSE, tresh_hub_genes = "",  key_type = "SYMBOL", 
                            ont_type = "BP", show= 10, width_plot = 8, high_plot = 7){
    res_list <- list()
    for (module_i in module_vec){
        if (flag_hub) {
         genes_i <- GetHubGenes(seu_ob, n_hubs = Inf ) %>%
            filter(module == module_i & kME >= tresh_hub_genes)%>%
            pull(gene_name)
           res_path <- paste0(dir, "/GO_results_hub_genes")
           if (!dir.exists(res_path)) {
               dir.create(res_path, recursive = TRUE)
           }

         plot_path <- paste0(dir, "/GO_plots_hub_genes")
         if (!dir.exists(plot_path)) {
               dir.create(plot_path, recursive = TRUE)
           }
        } 
    else {
        genes_i <- GetModules(seu_ob) %>% 
        filter(module == module_i)%>% 
        pull(gene_name)
        res_path <- paste0(dir, "/enrichGO_results_all_mod_genes")
        if (!dir.exists(res_path)) {
               dir.create(res_path, recursive = TRUE)
           }
        plot_path <- paste0(dir, "/enrichGO_plots_all_mod_genes")
        if (!dir.exists(res_path)) {
               dir.create(res_path, recursive = TRUE)
           }
    }

    ego_BP_i <- enrichGO(gene      = genes_i,
                         OrgDb         = org.Hs.eg.db,
                         universe      = universe_genes,
                         keyType       = key_type,
                         ont           = ont_type,
                         pAdjustMethod = "BH",
                         pvalueCutoff = 0.05,
                         qvalueCutoff = 0.1,
                         readable = TRUE)
    if (!is.null(ego_BP_i) && nrow(as.data.frame(ego_BP_i)) > 0){
    ego_simple <- clusterProfiler::simplify(ego_BP_i, 
                       cutoff = 0.7,        
                       by = "p.adjust",    
                       select_fun = min) 
    res_list[[module_i]] <- ego_simple
    saveRDS(ego_simple, paste0(res_path, "/", cell_type, "_res_", module_i, "_", tresh_hub_genes, "_GO", ont_type, ".rds"))
    
    b <-  barplot(ego_simple, showCategory = show) +
           labs(title = paste0("GO:", ont_type," terms for module ", module_i)) +
           theme(panel.border = element_blank(),
            panel.grid.major = element_blank(),
            panel.grid.minor = element_blank(), 
            text = element_text(size = 6), 
            axis.text.x = element_text(size = 14),
            axis.text.y = element_text(size = 16),
            plot.title = element_text(size = 16, face="bold", hjust = 0.5),
            axis.title = element_text(size = 6),
            axis.title.x = element_text(size = 12),
            legend.text = element_text(size = 14),
            legend.title = element_text(size = 14, face = "bold", margin = margin(b = 7)),
            legend.key.size = unit(0.8, "cm"),
            legend.key.height = unit(1, "cm"),      
            legend.key.width = unit(0.6, "cm"),
            plot.title = element_text(size = 16, face = "bold", hjust = 0.5)) +
         scale_fill_gradientn(colours=c('#FD7446', '#F5C4C4', '#709AE1'))
    
    ggsave(paste0(plot_path, "/",cell_type, "_enrich_GO_plot_", module_i, "_", tresh_hub_genes, "_", ont_type, ".png"), b, dpi = 300, bg = "white",
           width =  width_plot, height = high_plot)}
            else {
      message(paste("No significant GO terms found for", module_i, "- skipping saving"))}
        }
        return(res_list)
    }

#' Find genes correlated with lncRNAs within a cell type
#'
#' Extracts the hdWGCNA metacell expression matrix for a given cell type, 
#' computes Spearman correlations between each lncRNA in lncRNA_vec and every other
#' gene, adjusts p-values for multiple testing, and filters results
#' by p_adj_threshold and cor_threshold. Results are saved as an RDS file.
#'
#' @param ob A Seurat object processed with hdWGCNA. 
#' @param lncRNA_vec Character vector of lncRNA feature IDs to test.
#' @param cell_type Character; cell type label used to subset the metacell.
#' @param gene_metadata Data frame with rownames = feature IDs and columns
#'   feature_name (gene symbol) and feature_type.
#' @param dir Character; directory for output. A subdirectory
#'   spearman_cor_res_lncRNA is created inside.
#' @param p_adj_threshold Numeric; adjusted p-value cutoff (default 0.05).
#' @param cor_threshold Numeric; absolute Spearman rho cutoff (default 0.5).
#' @param p_adj_method Character; p-value adjustment method passed to
#'   p.adjust() (default "bonferroni").
#'
#' @return A named list with two elements, "pos" and "neg", each a
#'   named list of data frames (one per lncRNA). Each data frame contains
#'   columns genes, corrs, pvalues, p_adj, gene_name, gene_type, and module
#'   Also saved as <dir>/spearman_cor_res_lncRNA/cor_res_list_<cell_type>.rds.
#'

find_cor_genes_inside_type <- function(ob, lncRNA_vec, cell_type, gene_metadata, dir,
                                          p_adj_threshold = 0.05, cor_threshold = 0.5, p_adj_method = "bonferroni"){
    seu_ob <- ob@misc$wgcna$wgcna_metacell_obj
    seu_ob <- subset(seu_ob,
                     subset = Annotation_Level3 %in% cell_type)
    exp_mat <- seu_ob@assays$RNA@layers$data
    colnames(exp_mat) <- colnames(seu_ob)
    rownames(exp_mat) <- rownames(seu_ob)
    exp_mat <- t(exp_mat)
    
    genes <- ob@misc$wgcna$wgcna_genes
    genes_mat <- as.matrix(exp_mat[,genes])
    cor_res_list_up <- list()
    cor_res_list_down <- list()
        
    genes <- c()
    corrs <- c()
    pvalues <- c() 
    for (lncRNA in lncRNA_vec){
        lncRNA_name <- as.character(gene_metadata[lncRNA, 'feature_name'])
        x <- as.matrix(exp_mat[,lncRNA])
        y <- as.matrix(genes_mat[, colnames(genes_mat) != lncRNA])
        for (i in 1:dim(y)[2]){
            genes <- c(genes, colnames(y)[i])
            corr <- cor.test(x, y[,i], method = "spearman", exact = FALSE)
            corrs <- c(corrs, corr$estimate["rho"])
            pvalues <- c(pvalues, corr$p.value)
        }
        
        res <- data.frame(genes, corrs, pvalues)
        res <- res[!is.na(res$corrs),]
        res<- res %>% mutate(p_adj = p.adjust(res$pvalues, method = p_adj_method),
                               gene_name = gene_metadata[res$genes, 'feature_name'],
                                gene_type = gene_metadata[res$genes, 'feature_type'],
                            module = GetModules(ob)[res$genes, "module"]) %>%
                                filter(p_adj < p_adj_threshold & abs(corrs) > cor_threshold) %>% arrange(desc(abs(corrs)))
    
        cor_res_list_up[[lncRNA_name]] <- res %>% filter(corrs > 0)
        cor_res_list_down[[lncRNA_name]] <- res %>% filter(corrs < 0)
        genes <- c()
        corrs <- c()
        pvalues <- c() 
        }
      cor_res_list <- list(pos = cor_res_list_up, neg = cor_res_list_down)
        dir_path <-  paste0(dir, "/spearman_cor_res_lncRNA")
       if (!dir.exists(dir_path)) {
               dir.create(dir_path, recursive = TRUE)
           }
      if (length(cell_type) > 1) {
          cell_type <- paste(cell_type, collapse = "_")
      }
      saveRDS(cor_res_list, paste0(dir_path, "/cor_res_list_", cell_type,".rds"))
      cor_res_list
}

#' Run GO enrichment for genes correlated with lncRNAs
#'
#' For each lncRNA in cor_df_list, performs GO:BP enrichment
#' with enrichGO() and saves results as RDS and bar
#' plots as PNG. Only significant results are saved; lncRNAs without
#' significant terms are skipped with a message.
#'
#' @param cor_df_list Named list of data frames with correlated genes, as
#'   returned by find_cor_genes_inside_type()[[cor_type]]. 
#' @param universe_genes Character vector of background genes (universe) passed to enrichGO().
#' @param dir Character; directory for output. A subdirectory
#'   spearman_cor_res_lncRNA is created inside.
#' @param cell_type Character; cell type label used in output file names.
#' @param plot_cell_type Character; cell type label used in plot titles.
#' @param cor_type Character; "pos" (default) or "neg" — which
#'   correlation direction is being analyzed. Used for file names and titles.
#' @param treshold Numeric; absolute Spearman rho cutoff (default 0.5).
#' @param show_cat Integer; number of top GO terms to display in the bar
#'   plot (default 10).
#' @param width_plot Numeric; plot width in inches (default 9).
#' @param high_plot Numeric; plot height in inches (default 7.5).
#'
#' @return NULL. Saves RDS files (enrichGO_res_<cell_type>_<lncRNA>_<cor_type>_<treshold>.rds)
#'   and PNG plots (enrichGO_plot_<cell_type>_<lncRNA>_<cor_type>_<treshold>.png)
#'   in <dir>/spearman_cor_res_lncRNA/.
#'

enrich_go_gene <- function(cor_df_list, universe_genes, dir, cell_type, plot_cell_type,
                           cor_type = "pos", treshold = 0.5, show_cat = 10,
                          width_plot = 9, high_plot = 7.5){
      plot_cor_type <- paste0("rho < ", treshold)
    if (cor_type == "pos"){
        plot_cor_type <- paste0(" rho > ", treshold)
    }
    for (lncRNA in names(cor_df_list)){
    cor_df <- cor_df_list[[lncRNA]] %>% filter(abs(corrs) >  abs(treshold))
    genes_i <- cor_df$gene_name
    ego_BP_i <- enrichGO(gene          = genes_i,
                         OrgDb         = org.Hs.eg.db,
                         universe      = universe_genes,
                         keyType       = "SYMBOL",
                         ont           = "BP",
                         pAdjustMethod = "BH",
                         pvalueCutoff = 0.05,
                         qvalueCutoff = 0.1,
                         readable = TRUE)
    if (!is.null(ego_BP_i) & nrow(as.data.frame(ego_BP_i)) > 0){
    ego_simple <- clusterProfiler::simplify(ego_BP_i, 
                       cutoff = 0.7,        
                       by = "p.adjust",    
                       select_fun = min) 
     dir_path <-  paste0(dir, "/spearman_cor_res_lncRNA")
       if (!dir.exists(dir_path)) {
               dir.create(dir_path, recursive = TRUE)
           }
    saveRDS(ego_simple, paste0(dir_path, "/enrichGO_res_", cell_type, "_", lncRNA, "_",  cor_type, "_", treshold, ".rds"))
     b <-  barplot(ego_simple, showCategory = show_cat) +
           labs(title = paste0("GO:BP for genes \n correlated with ",  lncRNA , " in ",  plot_cell_type, "\n", plot_cor_type)) +
            theme(panel.border = element_blank(),
            panel.grid.major = element_blank(),
            panel.grid.minor = element_blank(), 
            text = element_text(size = 6), 
            axis.text.x = element_text(size = 14),
            axis.text.y = element_text(size = 12),
            plot.title = element_text(size = 16, face="bold", hjust = 0.5),
            axis.title = element_text(size = 6),
            axis.title.x = element_text(size = 14),
            legend.text = element_text(size = 14),
            legend.title = element_text(size = 14, face = "bold", margin = margin(b = 7)),
            legend.key.size = unit(0.8, "cm"),
            legend.key.height = unit(1, "cm"),      
            legend.key.width = unit(0.6, "cm"),
            plot.title = element_text(size = 12, face = "bold", hjust = 0.5)) +
         scale_fill_gradientn(colours=c('#FD7446', '#F5C4C4', '#709AE1'))
        
    ggsave(paste0(dir_path,"/enrichGO_plot_", cell_type, "_", lncRNA, "_",  cor_type,  "_", treshold, ".png"),
           dpi = 300, bg = "white", width = 9, height = 7.5)
            }
        else {
             message(paste("No significant GO terms found for", lncRNA, "- skipping saving"))
        }
        
    }
}