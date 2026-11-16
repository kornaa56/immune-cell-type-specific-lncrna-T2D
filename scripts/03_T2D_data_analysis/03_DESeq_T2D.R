# Pseudobulk DE analysis of T2D vs control across immune cell types:
#   1. Exclude ILC/Platelet and cell types with < 6 donors having ≥ 50 cells per group
#   2. Keep pseudobulk samples (donor × cell type) with ≥ 50 cells; aggregate counts
#   3. Per cell type: pre-filter genes, run DESeq2 (T2D vs normal), save dispersion/PCA/MA/volcano plots
#   4. Flag DEGs (|log2FC| > 0.5, padj < 0.01) and run GO:BP ORA for up/down genes
# Output: DESeq2 results, per-cell-type plots, ORA results, combined volcano plot


# 1. SET UP

# LOAD LIBRARIES
library(tidyverse)
library(Seurat)
library(patchwork)
library(ggplot2)
library(Matrix)
library(DESeq2)
library(patchwork)
library(ggrepel)
library(clusterProfiler)
library(org.Hs.eg.db)

# LOAD DATA
#gene metadata
gene_metadata <- read.csv("./T2D_dataset/T2D_Healthy_dataset.gene_metadata.csv",  row.names = 1)
# T2D dataset contained samples of 76 donors (34 with T2D and 42 controls)
common_seu_sub <- readRDS("T2D_dataset/Data/T2D_Healthy_dataset_seu_ob_76_donors.rds")

# 2. PSEUDOBULK FILTRATION
# Exclude uninterested cell types
all_types <- unique(common_seu_sub$Annotation_Level3)
bad_types <- c("ILC", "Platelet") 
types <- setdiff(all_types,bad_types)
common_seu_sub <- subset(common_seu_sub, subset=Annotation_Level3 %in% types)

# Select cell types that have fewer than 6 biological replicates with at least 50 cells in either group
# T2D group 
t2d_donor_cell <- common_seu_sub@meta.data %>% filter(disease == "T2D") %>% group_by(Annotation_Level3, donor_id) %>% summarise(n=n()) %>%
mutate( n_donors = n_distinct(donor_id), mean_donor = mean(n), max_donor = max(n), min_donor = min(n), median_donor = median(n), more_than_50_cells = sum(n>= 50)) %>%  ungroup() %>%
  select(Annotation_Level3, n_donors, mean_donor, max_donor, min_donor, median_donor, more_than_50_cells) %>% distinct()
low_counts_types_t2d <- t2d_donor_cell %>% filter( more_than_50_cells < 6) %>% pull(Annotation_Level3)
#control group
norm_donor_cell <- common_seu_sub@meta.data %>% filter(disease == "normal") %>% group_by(Annotation_Level3, donor_id) %>% summarise(n=n()) %>%
mutate( n_donors = n_distinct(donor_id), mean_donor = mean(n), max_donor = max(n), min_donor = min(n), median_donor = median(n), more_than_50_cells = sum(n>= 50)) %>%  ungroup() %>%
  select(Annotation_Level3, n_donors, mean_donor, max_donor, min_donor, median_donor, more_than_50_cells) %>% distinct()
low_counts_types_norm <- norm_donor_cell %>% filter( more_than_50_cells < 6) %>% pull(Annotation_Level3)

bad_types <- c(low_counts_types_norm, low_counts_types_t2d)

# Select pseudobulk samples (donor_id + Annotation_Level3) with at least 50 cells and not in bad_types
bad_types <- gsub("_", "-", bad_types)
common_seu_sub$Annotation_Level3 <- gsub("_", "-", common_seu_sub$Annotation_Level3)
types <-setdiff(unique(common_seu_sub$Annotation_Level3), bad_types)
common_seu_sub$donor_id <- gsub("_", "-", common_seu_sub$donor_id)
common_seu_sub$pseudo <- paste(common_seu_sub$donor_id, common_seu_sub$Annotation_Level3, sep="_")
cell_counts <- common_seu_sub@meta.data %>% 
  filter(Annotation_Level3 %in% types ) %>%  
  group_by(donor_id, Annotation_Level3) %>%
  summarise(n_cells = n(), total_UMI = sum(nCount_RNA),        
    mean_UMI_per_cell = mean(nCount_RNA),    
    .groups = "drop")
cell_counts$pseudo <- paste(cell_counts$donor_id, cell_counts$Annotation_Level3, sep="_")
pseudo_good <- cell_counts %>% filter(n_cells >= 50) %>% pull(pseudo)
common_seu_sub_before_pseudo <- subset(common_seu_sub, subset=pseudo %in% pseudo_good)

# 3. AGGREGATION INTO PSEUDOBULK SAMPLES
# Create Seurat object with pseudobulk samples
pseudo_seu_sub <- AggregateExpression(common_seu_sub_before_pseudo, assays = "RNA",  return.seurat = T, 
                                        group.by = c("donor_id", "Annotation_Level3"))
# Add columns to metadata
donor_t2d <- common_seu_sub_before_pseudo@meta.data %>% filter(disease == "T2D") %>% pull(donor_id)
donor_to_batch <- unique(common_seu_sub_before_pseudo@meta.data[, c("donor_id", "batch")])
pseudo_seu_sub@meta.data$disease <- ifelse(pseudo_seu_sub@meta.data$donor_id %in% donor_t2d,
                                          "T2D", "normal")

pseudo_seu_sub@meta.data$batch <- donor_to_batch$batch[
    match(pseudo_seu_sub$donor_id, donor_to_batch$donor_id)
]
an1_to_cell_type <- unique(common_seu_sub_before_pseudo@meta.data[, c("Annotation_Level1", "Annotation_Level3")])
pseudo_seu_sub@meta.data$an1 <- an1_to_cell_type$Annotation_Level1[
    match(pseudo_seu_sub$Annotation_Level3, an1_to_cell_type$Annotation_Level3)
]
pseudo_seu_sub@meta.data$Annotation_Level3	 <- gsub("-", "_", pseudo_seu_sub@meta.data$Annotation_Level3)

# Get counts matrix
rownames(pseudo_seu_sub) <- gene_metadata[rownames(pseudo_seu_sub ), "feature_name"]
pseudo_counts <- as.matrix(GetAssayData(pseudo_seu_sub, assay = "RNA", layer = "counts"))

# Get cell-type-specific lncRNA vector
mark_lnc_df <- read.csv("AIDA_lncRNA/edgeR/summary_table_deg_lncrna_all_types.csv", row.names = 1)
mark_lnc_filt <- unique(gene_metadata[mark_lnc_df$ens_id, "feature_name"])

# Convert it to a more convenient form for visualisation
mark_lnc_vis <- unique(mark_lnc_filt)
mark_lnc_vis <- gsub("\\.[0-9]+$", "", mark_lnc_vis) 
mark_lnc_vis <- sub("_.*", "", mark_lnc_vis)

# Create common metadata table for DESeq2
col_data <- data.frame(
    row.names = pseudo_seu_sub@meta.data$orig.ident,
    disease = pseudo_seu_sub@meta.data$disease,
    batch = pseudo_seu_sub@meta.data$batch,
    cell_type = pseudo_seu_sub@meta.data$Annotation_Level3,
    an1 = pseudo_seu_sub@meta.data$an1
)

col_data$disease <- factor(col_data$disease)
col_data$batch <- factor(col_data$batch)
col_data$cell_type <- factor(col_data$cell_type)
col_data$an1 <- factor(col_data$an1)

# For each cell type:
# 1. Filter out low-expressed genes and conduct DE analysis
# 2. Get PCA plot, dispersion plot, MA plot and volcano plot
# 3. Add information about significance (|logFC|> 0.5, adj. p-value < 0.01)
# 4. Conduct ORA for up-regulated and down-regulated genes

cell_data <- unique(col_data$cell_type)
cell_types_names <- c( "CD14+ monocytes", "CD16+ monocytes", 
                      "CD16+ NK cells", "Central memory CD4+ T cells", "Cytotoxic CD4+ T cells",
                     "Effector Memory CD4+ T cells", "Naive CD4+ T cells","CD8+ GZMBhigh T cells", "CD8+ GZMKhigh T cells",
                     "Naive CD8+ T cells", "Memory IGHMlow B cells", "Naive B cells", "γδ GZMKhigh T cells", "MAIT")
names(cell_types_names) <- cell_data
deseq_results <- list()
volcano_plots <- list()
for (c in cell_data) {
    cell_name <- cell_types_names[[c]]
    message(paste0("DEA for ", cell_name))
    metadata.tp <- col_data %>% filter(cell_type == c)
    metadata.tp_gr <- metadata.tp %>% group_by(disease) %>% summarise(n = n())
    mtx <- pseudo_counts[, rownames(metadata.tp)] 
    smallestGroupSize <- min(metadata.tp_gr$n)
    exp_genes <- sum(rowSums(mtx) > 0)
    keep <- rowSums(mtx >= 10) >= round(smallestGroupSize * 0.75)
    mtx <- mtx[keep, ]
    
    dds.tp <- DESeqDataSetFromMatrix(
      countData = mtx,
      colData = metadata.tp,
      design= ~ disease)
    dds.tp$disease <- relevel(dds.tp$disease, ref = "normal")
    
    dds.tp <- estimateSizeFactors(dds.tp, type = "poscounts")
    dds.tp <- estimateDispersions(dds.tp)
  
    pdf(paste0("T2D_dataset/DE/plots_cell_types/dispersion_plot_", c, ".pdf"), width = 8, height = 6)
    plotDispEsts(dds.tp, main = paste("Dispersion estimates -", c))
    dev.off()
    

    dds.tp <- DESeq(dds.tp)
    
    vsd <- vst(dds.tp, blind = FALSE)
  
  # PCA plot
  pca_data <- plotPCA(vsd, intgroup = c("disease", "batch"), returnData = TRUE)
  percent_var <- round(100 * attr(pca_data, "percentVar"))

    pca_plot <- ggplot(pca_data, aes(x = PC1, y = PC2, color = disease)) +
        geom_point(size = 4, alpha = 0.8) +
        stat_ellipse(aes(fill = disease), geom = "polygon", alpha = 0.2, show.legend = FALSE) +
        labs(
          title = paste("PCA -", c),
          x = paste0("PC1: ", percent_var[1], "% variance"),
          y = paste0("PC2: ", percent_var[2], "% variance"),
          color = "Disease"
        ) +
        theme_minimal() +
        theme(
          plot.title = element_text(hjust = 0.5, face = "bold"),
          legend.position = "right"
        )
      

      ggsave(paste0("T2D_dataset/DE/plots_cell_types/pca_plot_", c, ".png"), pca_plot, width = 8, height = 6)

    res.tp <- results(dds.tp, name = "disease_T2D_vs_normal")
    res.tp_df <- res.tp %>% 
      as.data.frame() %>% 
       mutate(gene = rownames(.)) %>% 
      mutate(cell_type = c)
    # MA plot
    png(paste0("T2D_dataset/DE/plots_cell_types/MA_plot_",c,".png"), width = 800, height = 600, res = 120)
    plotMA(res.tp, main=paste("MA-plot", c))
    dev.off()
    
    res.tp_df <- res.tp_df %>% 
       drop_na(padj) 
    res.tp_df$significance <- ifelse(res.tp_df$log2FoldChange > 0.5 & res.tp_df$padj < 0.01, "Up",
                                     ifelse(res.tp_df$log2FoldChange < -0.5 & res.tp_df$padj < 0.01, "Down", "Not significant"))
    
    
    deseq_results[[c]] <- res.tp_df
    print(paste0("Number of expressed genes before pre-filtering for ", cell_name, " : " , exp_genes))
    print(paste0("Number of genes after pre-filtering for ", cell_name, " : " , sum(keep)))
    print(paste0(" Number of  upregulated DEGs for ", cell_name, " : " , sum(res.tp_df$significance == "Up")))
    print(paste0(" Number of  downregulated DEGs for ", cell_name, " : " , sum(res.tp_df$significance == "Down")))

    # Volcano plot
    res.tp_df$gene <- gsub("\\.[0-9]+$", "", res.tp_df$gene) 
    res.tp_df$gene <- sub("_.*", "", res.tp_df$gene)
    mark_df <-  res.tp_df %>% filter(gene %in% mark_lnc_vis) %>% 
                    filter(significance != "Not significant") %>%
              mutate(
        nudge_x = ifelse(log2FoldChange > 0, 0.8, -0.8),
        hjust = ifelse(log2FoldChange > 0, 0, 1)
    )
     plot <- ggplot(res.tp_df, 
                aes(x = log2FoldChange, y = -log10(padj), color = significance)) +
    geom_point(alpha = 0.6, size = 1) +
    geom_text_repel(data = mark_df, 
                    aes(label = gene), 
                    nudge_x = mark_df$nudge_x,
                    hjust = mark_df$hjust,
                    size = 5, 
                    fontface = "bold",
                    max.overlaps = 30,
                    box.padding = 0.25,
                    point.padding = 0.5,
                    force = 5,
                    force_pull = 1,
                    bg.color = "white",         
                        bg.r = 0.15,                    
                    segment.color = "grey50",       
                        segment.size = 0.3, 
                   color = "black") +
    geom_hline(yintercept = -log10(0.01), linetype = "dashed", color = "grey30") +
    geom_vline(xintercept = 0.5, linetype = "dashed", color = "grey30") +
    geom_vline(xintercept = -0.5, linetype = "dashed", color = "grey30")+
    theme_bw() +
    scale_color_manual(values = c("Up" = "red", "Down" = "blue",   "Not significant" = "gray30")) +
    labs(title = paste0(cell_name, ": ", "T2D vs Healthy"),
         x = "log2 Fold Change",
         y = "-log10(adjusted p-value)") +
    theme (legend.position = "none", 
  plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
  axis.title.x = element_text(size = 16), 
  axis.title.y = element_text(size = 16),  
  axis.text.x = element_text(size = 14),   
  axis.text.y = element_text(size = 14)  
)
  volcano_plots[[c]] <- plot
    
    #ORA
    universe_genes <- rownames(gene_metadata[gene_metadata$feature_name %in% rownames(mtx),])
    for (d in c("Up", "Down")){
        df <- res.tp_df %>% filter(significance == d)
        genes_i <- rownames(gene_metadata[gene_metadata$feature_name %in% rownames(df), ])
        ego_BP_i <- enrichGO(gene      = genes_i,
                     OrgDb         = org.Hs.eg.db,
                     universe      = universe_genes,
                     keyType       = "ENSEMBL",
                     ont           = "BP",
                     pAdjustMethod = "BH",
                     pvalueCutoff = 0.05,
                     qvalueCutoff = 0.1,
                     readable = TRUE)
        if (is.null(ego_BP_i) && nrow(as.data.frame(ego_BP_i)) == 0){
            message(paste("No significant ", d, "regulated GO terms found for",cell_type))
        }
        if (!is.null(ego_BP_i) && nrow(as.data.frame(ego_BP_i)) > 0){
        saveRDS(ego_BP_i, paste0("T2D_dataset/DE/ORA_res/results/enrichGO_res_deg_", c, "_",  d, ".rds"))
        b <-  barplot(ego_BP_i, showCategory = 10) +
        labs(title = paste0( cell_name, ": ", d, "regulated GO:BP terms \n (T2D vs healthy)")) +
        theme(panel.border = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        text = element_text(size = 6), 
        legend.text = element_text(size = 8),
        legend.title = element_text(size = 10),
        axis.text.x = element_text(size = 12),
        axis.title.x = element_text(size = 12),
        axis.text.y = element_text(size = 12),
        plot.title = element_text(size = 14, face="bold", hjust = 0.5),
        axis.title = element_text(size = 6),
        plot.tag = element_text(size = 8, face="plain"))+
         scale_fill_gradientn(colours=c('#FD7446', '#F5C4C4', '#709AE1'))
        ggsave(paste0("T2D_dataset/DE/ORA_res/plots/enrichGO_plot_deg_", c, "_", d, ".png"), plot = b, width = 7,  
       height = 7,   
       dpi = 300)
        }  else {
         message(paste0("No significant ", d, "regulated GO terms found for ", cell_name, " - skipping saving"))}
        }
    }

saveRDS(deseq_results, "T2D_dataset/DE/deseq_res_sep_cells.rds")
# Create common table across all cell types
common_df <- list_rbind(deseq_results)
rownames(common_df) <- NULL
write.csv(common_df, "T2D_dataset/DE/deseq_res_sep_df.csv")

# Plot all volcano plots together
all_plot <- volcano_plots[["CD4+_T_naive"]] + volcano_plots[["CD4+_T_cm"]] + 
                        volcano_plots[["CD4+_T_em"]] +  volcano_plots[["CD4+_T_cyt"]] +
              volcano_plots[["CD8+_T_naive"]] + volcano_plots[["CD8+_T_GZMBhi"]] + 
                        volcano_plots[["CD8+_T_GZMKhi"]] + volcano_plots[["gdT_GZMKhi"]] +
             volcano_plots[["MAIT"]] + volcano_plots[["CD14+_Monocyte"]] + volcano_plots[["CD16+_Monocyte"]] + 
                        volcano_plots[["CD16+_NK"]] +  volcano_plots[["naive_B"]] + volcano_plots[["memory_B_IGHMlo"]]+
                          plot_layout(nrow = 5)

ggsave("T2D_dataset/DE/images/volcano_plots/volcano_all_types.png", 
       plot = all_plot, 
       width = 18,   
       height = 24, 
       dpi = 300, 
       bg = "white")

