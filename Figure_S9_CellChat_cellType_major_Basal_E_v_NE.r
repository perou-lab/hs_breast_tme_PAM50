set.seed(1)

library(CellChat)
library(Seurat)
library(patchwork)

combined_CCA <- readRDS("all_combined_samples_cca_curated.rds", refhook = NULL)
combined_CCA <- JoinLayers(combined_CCA, assay = "RNA")
combined_CCA$samples <- combined_CCA$sample
combined_CCA <- SetIdent(combined_CCA, value = 'cellType_major')

scRNAseq_metadata <- read.table("S_Table_scRNAseq_metadata_bySample.txt", header = T, sep = "\t", check.names = F, row.names = 1)
expander <- c("BIOKEY_10", "BIOKEY_16", "BIOKEY_28", "BIOKEY_15", "BIOKEY_5", "BIOKEY_12", "BIOKEY_31", "BIOKEY_18", "BIOKEY_11", "BIOKEY_33", "BIOKEY_35", "BIOKEY_36")
nonexpander <- c("BIOKEY_14", "BIOKEY_19", "BIOKEY_23", "BIOKEY_26", "BIOKEY_3", "BIOKEY_8", "BIOKEY_30", "BIOKEY_20", "BIOKEY_22", "BIOKEY_25", "BIOKEY_21",
                 "BIOKEY_29", "BIOKEY_4", "BIOKEY_9", "BIOKEY_7", "BIOKEY_2", "BIOKEY_6", "BIOKEY_17", "BIOKEY_27", "BIOKEY_24", "BIOKEY_38", "BIOKEY_41",
                 "BIOKEY_32", "BIOKEY_40", "BIOKEY_37", "BIOKEY_34", "BIOKEY_39", "BIOKEY_42")

### Basal T cell expanders
combined_CCA_working <- subset(combined_CCA, sample %in% scRNAseq_metadata$Sample[scRNAseq_metadata$PAM50_wCLOW == "Basal-like" &
                                                                                    scRNAseq_metadata$n73_filtered == T &
                                                                                    scRNAseq_metadata$Sample %in% expander])
combined_CCA_working <- NormalizeData(combined_CCA_working, assay = "RNA")

cellchat <- createCellChat(object = combined_CCA_working, group.by = "cellType_major", assay = "RNA")
CellChatDB <- CellChatDB.human

cellchat@DB <- CellChatDB
cellchat <- subsetData(cellchat)
future::plan("multisession", workers = 4)
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)

options(future.globals.maxSize=4000000000)
print("computeCommunProb")
cellchat <- computeCommunProb(cellchat, type = "triMean")
cellchat <- filterCommunication(cellchat, min.cells = 10)

df.net <- subsetCommunication(cellchat)
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)
groupSize <- as.numeric(table(cellchat@idents))

write.table(df.net, "Basal_E_cellType_major.txt", sep = "\t", quote = F, col.names = NA)
saveRDS(cellchat, "Basal_E_cellType_major.rds", refhook = NULL)

rm(combined_CCA_working)
gc()

### Basal T cell non-expanders
combined_CCA_working <- subset(combined_CCA, sample %in% scRNAseq_metadata$Sample[scRNAseq_metadata$PAM50_wCLOW == "Basal-like" &
                                                                                    scRNAseq_metadata$n73_filtered == T &
                                                                                    scRNAseq_metadata$Sample %in% nonexpander])
combined_CCA_working <- NormalizeData(combined_CCA_working, assay = "RNA")

cellchat <- createCellChat(object = combined_CCA_working, group.by = "cellType_major", assay = "RNA")
CellChatDB <- CellChatDB.human

cellchat@DB <- CellChatDB
cellchat <- subsetData(cellchat)
future::plan("multisession", workers = 4)
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)

options(future.globals.maxSize=4000000000)
print("computeCommunProb")
cellchat <- computeCommunProb(cellchat, type = "triMean")
cellchat <- filterCommunication(cellchat, min.cells = 10)

df.net <- subsetCommunication(cellchat)
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)
groupSize <- as.numeric(table(cellchat@idents))

write.table(df.net, "Basal_NE_cellType_major.txt", sep = "\t", quote = F, col.names = NA)
saveRDS(cellchat, "Basal_NE_cellType_major.rds", refhook = NULL)

### Major cell type interactions
cellchat_basal_E_major <- readRDS("Basal_E_cellType_major.rds", refhook = NULL)
cellchat_basal_E_major <- netAnalysis_computeCentrality(cellchat_basal_E_major)

cellchat_basal_NE_major <- readRDS("Basal_NE_cellType_major.rds", refhook = NULL)
cellchat_basal_NE_major <- netAnalysis_computeCentrality(cellchat_basal_NE_major)

# Basal E v NE
x <- list(basal_NE = cellchat_basal_NE_major, basal_E = cellchat_basal_E_major)
cellchat_basal_E_NE_comparison <- mergeCellChat(x, add.names = names(x))

gg1 <- rankNet(cellchat_basal_E_NE_comparison, mode = "comparison", measure = "weight", sources.use = "Tumor_inferCNVpos", targets.use = NULL, stacked = T, do.stat = TRUE, color.use = c("#1CBDC2", "#f3766e"))
gg2 <- rankNet(cellchat_basal_E_NE_comparison, mode = "comparison", measure = "weight", sources.use = "Tumor_inferCNVpos", targets.use = NULL, stacked = F, do.stat = TRUE, color.use = c("#1CBDC2", "#f3766e"))
gg1 + gg2
