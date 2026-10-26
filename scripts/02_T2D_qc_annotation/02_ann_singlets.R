# Adapted from AIDA Phase 1 (Prabhakar lab)
# https://github.com/prabhakarlab/AIDA_Phase1
# License: not specified (see repo); used for academic research only.
# Publication: Kock et al. (2025). Asian diversity in human immune cells.
#              Cell, 188(8), 2288-2306.e24.
#              https://doi.org/10.1016/j.cell.2025.02.017
# Modifications: rewritten for T2D dataset.

# RCA annotation of singlets (after DoubletFinder removal) for  batches DM2–DM10:
#   1. Load RCA object per batch (singlets only)
#   2. Normalize, project on GlobalPanel + Novershtern/Monaco/CITESeq panels
#   3. Estimate cell types and save RCA objects
# Output: RCA objects per batch and table of singlet counts (tsv file).

# LOAD LIBRARIES
library(RCAv2)
library(ggplot2)
library(dplyr)
library(Seurat)
library(glue)

# CREATE FOLDERS
output_folder <- "T2D_dataset/02_GetSinglets_RDS"
if (!dir.exists(output_folder)) {
    dir.create(output_folder, recursive = TRUE)}

cell.df <- data.frame()

for (i in c(2:10)){
    PBMC_r <- readRDS(paste0("T2D_dataset/01_QC_Doublet_Finder/RDS/DM_", i,".RCA_PBMC_after_doublet_removal.rds"))
    PBMC_r <- dataLogNormalise(PBMC_r)

    PBMC_r <- dataProject(PBMC_r, method = "GlobalPanel",
                        corMeth = "pearson", scale = TRUE)
    global.proj <- PBMC_r$projection.data
    global.proj.immune <- read.table("T2D_dataset/rownames_of_global_proj_immune_cells.txt", header = FALSE)
    global.proj <- as.data.frame(as.matrix(global.proj[global.proj.immune$V1, ]))

    PBMC_r <- dataProjectMultiPanel(PBMC_r, method = list("NovershternPanel", 
                                                    "MonacoPanel", "CITESeqPanel"), 
                                    scale = TRUE, corMeth = "pearson")
    three.proj <- as.data.frame(as.matrix(PBMC_r$projection.data))

    proj.all <- rbind(global.proj, three.proj)
    proj.all <- as.matrix(proj.all)
    proj.all <- as(proj.all, "dgCMatrix")

    PBMC_r$projection.data <- proj.all
    PBMC_r <-estimateCellTypeFromProjection(PBMC_r) 
    saveRDS(PBMC_r, paste0(output_folder, "/DM_", i, "_RCA_ann.singlets.RDS"))

    new.add <- data.frame(lib = paste0("DM_", i), singlets = ncol(PBMC_r$raw.data))
    cell.df <- rbind(cell.df,
                    new.add)
    }


write_tsv(cell.df, file = "T2D_dataset/singlets_number_after_DF.tsv")


