set.seed(1)

library(Seurat)
library(ggplot2)
library(ggpubr)
library(dplyr)

combined_CCA <- readRDS("all_combined_samples_cca_curated.rds", refhook = NULL)
combined_CCA$cellType_minor[combined_CCA@meta.data$cellType_minor == "DCs_conventional"] <- "DCs_conventional_1"
combined_CCA$cellType_minor[combined_CCA@meta.data$cellType_minor == "Macrophage_CLEC10A"] <- "DCs_conventional_2"

combined_CCA$cellType_major <- factor(combined_CCA$cellType_major, levels = c("Tumor_inferCNVpos", "Epithelial_inferCNVneg",
                                                                              "Endothelial", "PVL", "Fibroblasts",
                                                                              "Myeloid", "Plasmablasts", "B-cells", "T-cells"))

scRNAseq_metadata <- read.table("S_Table_scRNAseq_metadata_bySample.txt", header = T, sep = "\t", check.names = F)

### Figure S2
### Panel A - cellType_major marker genes
DotPlot(combined_CCA, group.by = "cellType_major", assay = "RNA",
        features = c("EPCAM", "VWF", "PDGFRB", "COL1A1",
                     "PTPRC", "HLA-DRA", "CD68", "IGHG1", "MS4A1", "CD3D"),
        cols = c("grey95", "red")) + theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1))

### Panel B - pseudobulk of tumor cells, PCA all genes
pseudo_tumorCells <- read.table("pseudo_combined_tumorCells_UQN_log2_dwdadj.txt", sep = "\t", header = T, check.names = F, row.names = 1)
pseudo_tumorCells <- scale(pseudo_tumorCells)
colnames(pseudo_tumorCells) <- gsub("\\.", "_", colnames(pseudo_tumorCells))
colnames(pseudo_tumorCells) <- gsub("g", "", colnames(pseudo_tumorCells))
dim(pseudo_tumorCells)
table(colnames(pseudo_tumorCells) %in% scRNAseq_metadata$Sample)

# add nTumorCells to metadata
cellType_minor_prop <- read.table("human_scrnaseq_132_cca_dataset_cellType_minor_by_sample.txt", header = T, sep = "\t", row.names = 1, check.names = F)
n_tumorCells_PAMK <- data.frame(t(cellType_minor_prop["Tumor_inferCNVpos",]))
n_tumorCells_PAMK$Sample <- rownames(n_tumorCells_PAMK)
n_tumorCells_PAMK <- n_tumorCells_PAMK[n_tumorCells_PAMK$Tumor_inferCNVpos > 0,]
table(n_tumorCells_PAMK$Sample %in% scRNAseq_metadata$Sample)

scRNAseq_metadata <- merge(scRNAseq_metadata, n_tumorCells_PAMK, by = "Sample")

# PCA tumor cells - all genes
scRNAseq_metadata <- scRNAseq_metadata[match(colnames(pseudo_tumorCells), scRNAseq_metadata$Sample),]
pc <- prcomp(t(pseudo_tumorCells))
pca <- as.data.frame(pc$x)
pca1 <- pca[,1:2]

ggplot(pca1, aes(PC1, PC2)) +
  geom_point(aes(color = cut(scRNAseq_metadata$Tumor_inferCNVpos, c(0,50,100,150,200,Inf)))) +
  theme_classic2() + labs(colour = "nTumorCells")

### Figure S3
### Panel A - lymphoid markers only
combined_CCA_lymphoid <- subset(combined_CCA, cellType_major == "B-cells" | cellType_major == "Plasmablasts" | cellType_major == "T-cells")
combined_CCA_lymphoid <- SetIdent(combined_CCA_lymphoid, value = "cellType_minor")
combined_CCA_lymphoid$cellType_minor <- factor(combined_CCA_lymphoid$cellType_minor,
                                               levels = c("Plasma_cells_IgG", "Plasma_cells_IgA", "Plasma_cells_IgM", "B_cells_naive", "B_cells_memory", "B_cells_cycling",
                                                          "T_cells_CD8_memory", "T_cells_CD8_cytotoxic", "T_cells_CD4_memory", "T_cells_CD4_Tfh",
                                                          "T_cells_CD4_Treg", "T_cells_cycling", "T_cells_innate", "NK_cells"))
DotPlot(combined_CCA_lymphoid, group.by = "cellType_minor", assay = "RNA",
        idents = c("Plasma_cells_IgG", "Plasma_cells_IgA", "Plasma_cells_IgM", "B_cells_naive", "B_cells_memory", "B_cells_cycling",
                   "T_cells_CD8_memory", "T_cells_CD8_cytotoxic", "T_cells_CD4_memory", "T_cells_CD4_Tfh",
                   "T_cells_CD4_Treg", "T_cells_cycling", "T_cells_innate", "NK_cells"),
        features = c("IGHG1", "IGHA1", "IGHM", "MS4A1", "IGHD",
                     "CD3D", "CD8A", "CD4", "NKG7", "CXCL13", "IL7R", "FOXP3",
                     "FGFBP2", "KLRB1", "KLRC1", "AREG", "MKI67"),
        cols = c("grey95", "red")) + theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1))

### Panel B - myeloid cell subset markers
combined_CCA_myeloid <- subset(combined_CCA, cellType_major == "Myeloid")
combined_CCA_myeloid <- SetIdent(combined_CCA_myeloid, value = "cellType_minor")
combined_CCA_myeloid$cellType_minor <- factor(combined_CCA_myeloid$cellType_minor,
                                              levels = c("Macrophage_APOE", "Macrophage_IFN", "Macrophage_CCR7", "Macrophage_SPP1", "Macrophage_TREM2",
                                                         "Macrophage_cycling", "Macrophage_FOLR2", "Macrophage_FABP5",
                                                         "Macrophage_Metallothionein", "Macrophage_Mono_derived", "Monocytes", "Macrophage_notClassified",
                                                         "Mast_cells", "DCs_conventional_1", "DCs_conventional_2", "DCs_plasmacytoid"))

DotPlot(combined_CCA_myeloid, group.by = "cellType_minor", assay = "RNA",
        idents = c("Macrophage_APOE", "Macrophage_IFN", "Macrophage_CCR7", "Macrophage_SPP1", "Macrophage_TREM2",
                   "Macrophage_CLEC10A", "Macrophage_cycling", "Macrophage_FOLR2", "Macrophage_FABP5",
                   "Macrophage_Metallothionein", "Macrophage_Mono_derived", "Monocytes",
                   "Mast_cells", "DCs_conventional_1", "DCs_conventional_2", "DCs_plasmacytoid"),
        features = c("HLA-DRA", "CD68", "APOE", "ISG15", "CCR7", "SPP1", "TREM2", "MKI67", "FOLR2", "FABP5",
                     "MT1X", "S100A8", "TPSAB1", "CLEC9A", "CLEC10A", "IL3RA"),
        cols = c("grey95", "red")) + theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1))

### Panel C - all stromal cells
combined_CCA_stromal <- subset(combined_CCA, cellType_major == "PVL" | cellType_major == "Endothelial" | cellType_major == "Fibroblasts")
combined_CCA_stromal <- SetIdent(combined_CCA_stromal, value = "cellType_minor")
combined_CCA_stromal$cellType_minor <- factor(combined_CCA_stromal$cellType_minor,
                                              levels = c("CAF_myofibroblast", "CAF_interferon", "CAF_intermediate", "CAF_inflammatory", "Fibroblast_normal", "Epithelial_EMT",
                                                         "PVL_immature", "PVL_intermediate", "PVL_differentiated", "PVL_cycling", "PVL_HMOX1",
                                                         "Endothelial_stalk", "Endothelial_tip", "Endothelial_lymphatic", "Endothelial_HMOX1"))
DotPlot(combined_CCA_stromal, group.by = "cellType_minor", assay = "RNA",
        idents = c("CAF_myofibroblast", "CAF_interferon", "CAF_inflammatory", "CAF_intermediate", "Fibroblast_normal", "Epithelial_EMT",
                   "PVL_HMOX1", "PVL_immature", "PVL_intermediate", "PVL_differentiated", "PVL_cycling",
                   "Endothelial_HMOX1", "Endothelial_stalk", "Endothelial_tip", "Endothelial_lymphatic",
                   "Mature_luminal", "Luminal_progenitor", "Basal_myoepithelial"),
        features = c("COL10A1", "POSTN", "ISG15", "TWIST1", "CXCL12", "CXCL1", "EPCAM",
                     "RGS5", "MYH11", "MKI67",
                     "ACKR1", "PNP", "LYVE1", "HMOX1"),
        cols = c("grey95", "red")) + theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1))
