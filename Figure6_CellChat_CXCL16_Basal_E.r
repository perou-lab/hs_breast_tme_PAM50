set.seed(1)

library(CellChat)
library(Seurat)

combined_CCA <- readRDS("all_combined_samples_cca_curated.rds", refhook = NULL)
combined_CCA <- JoinLayers(combined_CCA, assay = "RNA")
combined_CCA$samples <- combined_CCA$sample

scRNAseq_metadata <- read.table("S_Table_scRNAseq_metadata_bySample.txt", header = T, sep = "\t", check.names = F)
expander <- c("BIOKEY_10", "BIOKEY_16", "BIOKEY_28", "BIOKEY_15", "BIOKEY_5", "BIOKEY_12",
              "BIOKEY_31", "BIOKEY_18", "BIOKEY_11", "BIOKEY_33", "BIOKEY_35", "BIOKEY_36")

### Basal T cell expanders
combined_CCA_working <- subset(combined_CCA, sample %in% scRNAseq_metadata$Sample[scRNAseq_metadata$PAM50_wCLOW == "Basal-like" &
                                                                                    scRNAseq_metadata$n73_filtered == T &
                                                                                    scRNAseq_metadata$Sample %in% expander])
combined_CCA_working <- NormalizeData(combined_CCA_working, assay = "RNA")

cellchat <- createCellChat(object = combined_CCA_working, group.by = "cellType_minor", assay = "RNA")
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

write.table(df.net, "Basal_E_cellType_minor.txt", sep = "\t", quote = F, col.names = NA)
saveRDS(cellchat, "Basal_E_cellType_minor.rds", refhook = NULL)

### Panel Figure 6, panel D - CellChat interaction tumor CXCL16
cellchat_basal_E_minor <- readRDS("Basal_E_cellType_minor.rds", refhook = NULL)
cellchat_basal_E_minor <- netAnalysis_computeCentrality(cellchat_basal_E_minor)

cellType_remove <- c("Macrophage_notClassified", "T_cells_notClassified", "B_cells_notClassified",
                     "Endothelial_notClassified", "PVL_notClassified", "Fibroblast_notClassified", "Epithelial_notClassified")
cellTypes_minor <- unique(cellchat_basal_E_minor@meta$cellType_minor)
cellTypes_minor <- cellTypes_minor[cellTypes_minor %!in% cellType_remove]
cellTypes_minor_immune <- cellTypes_minor[!grepl("PVL", cellTypes_minor) &
                                            !grepl("Fibroblast", cellTypes_minor) &
                                            !grepl("CAF", cellTypes_minor) &
                                            !grepl("Endothelial", cellTypes_minor) &
                                            !grepl("Luminal", cellTypes_minor, ignore.case = T) &
                                            !grepl("Epithelial", cellTypes_minor, ignore.case = T)]

cellTypes_minor_Tcell_tumor <- cellTypes_minor[grepl("T_cell", cellTypes_minor) | grepl("NK_cell", cellTypes_minor) | grepl("Tumor", cellTypes_minor)]
cellchat_subset <- subsetCellChat(cellchat_basal_E_minor, idents.use = cellTypes_minor_Tcell_tumor)
pairLR <- extractEnrichedLR(cellchat_subset, signaling = "CXCL", geneLR.return = FALSE)

netVisual_individual(cellchat_subset, signaling = "CXCL", layout = "circle", pairLR.use = pairLR[2,])
