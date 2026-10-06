set.seed(1)
library(Seurat)
library(ggplot2)
library(ggpubr)

combined_CCA <- readRDS("all_combined_samples_cca_curated.rds", refhook = NULL)

# rename cellType_major labels
combined_CCA$cellType_major <- as.character(combined_CCA$cellType_major)
combined_CCA$cellType_major[combined_CCA@meta.data$cellType_major == "Tumor_inferCNVpos"] <- "Tumor_cells"
combined_CCA$cellType_major[combined_CCA@meta.data$cellType_major == "Epithelial_inferCNVneg"] <- "Normal_epithelial"

# Figure 2D through G - HLA expression by subtype in tumor and normal epithelial by PAM50
combined_CCA_epithelial <- subset(combined_CCA, cellType_major == "Tumor_cells" | cellType_major == "Normal_epithelial")
combined_CCA_epithelial$cellType_epithelial <- ""
combined_CCA_epithelial$cellType_epithelial[combined_CCA_epithelial@meta.data$cellType_major == "Tumor_cells"] <- as.character(combined_CCA_epithelial$PAM50_pseudobulk[combined_CCA_epithelial@meta.data$cellType_major == "Tumor_cells"])
combined_CCA_epithelial$cellType_epithelial[combined_CCA_epithelial@meta.data$cellType_major == "Normal_epithelial"] <- as.character(combined_CCA_epithelial$cellType_minor[combined_CCA_epithelial@meta.data$cellType_major == "Normal_epithelial"])
combined_CCA_epithelial$cellType_epithelial <- factor(combined_CCA_epithelial$cellType_epithelial,
                                                      levels = c("LumA", "LumB", "Her2", "Basal",
                                                                 "Luminal_progenitor", "Mature_luminal", "Basal_myoepithelial"))

scRNAseq_metadata <- read.table("S_Table_scRNAseq_metadata_bySample.txt", header = T, sep = "\t", check.names = F)

combined_CCA_epithelial_toPlot <- subset(combined_CCA_epithelial,
                                         sample %in% scRNAseq_metadata$Sample[which(scRNAseq_metadata$n73_filtered == T)] &
                                           is.na(combined_CCA_epithelial$cellType_epithelial) == F)

VlnPlot(combined_CCA_epithelial_toPlot, "HLA-A", group.by = "cellType_epithelial", assay = "RNA", pt.size = 0,
        cols = c("darkblue", "lightblue", "pink", "red", "black", "black", "black")) + NoLegend() +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 1)) +
  labs(x = "PAM50 subtype", y = "HLA-A expression level", title = "Tumor/normal epithelial HLA-A expression") +
  stat_compare_means(comparisons = list(c("LumA", "Basal")), method = "wilcox.test", label = "p.signif") + ylim(0,6)

VlnPlot(combined_CCA_epithelial_toPlot, "HLA-B", group.by = "cellType_epithelial", assay = "RNA", pt.size = 0,
        cols = c("darkblue", "lightblue", "pink", "red", "black", "black", "black")) + NoLegend() +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 1)) +
  labs(x = "PAM50 subtype", y = "HLA-B expression level", title = "Tumor/normal epithelial HLA-B expression") +
  stat_compare_means(comparisons = list(c("LumA", "Basal")), method = "wilcox.test", label = "p.signif") + ylim(0,6.5)

VlnPlot(combined_CCA_epithelial_toPlot, "HLA-C", group.by = "cellType_epithelial", assay = "RNA", pt.size = 0,
        cols = c("darkblue", "lightblue", "pink", "red", "black", "black", "black")) + NoLegend() +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 1)) +
  labs(x = "PAM50 subtype", y = "HLA-C expression level", title = "Tumor/normal epithelial HLA-C expression") +
  stat_compare_means(comparisons = list(c("LumA", "Basal")), method = "wilcox.test", label = "p.signif") + ylim(0,6.5)

VlnPlot(combined_CCA_epithelial_toPlot, "B2M", group.by = "cellType_epithelial", assay = "RNA", pt.size = 0,
        cols = c("darkblue", "lightblue", "pink", "red", "black", "black", "black")) + NoLegend() +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 1)) +
  labs(x = "PAM50 subtype", y = "B2M expression level", title = "Tumor/normal epithelial B2M expression") +
  stat_compare_means(comparisons = list(c("LumA", "Basal")), method = "wilcox.test", label = "p.signif") + ylim(0,7)

rm(combined_CCA_epithelial)
gc()

DE_Basal_LumA_MHCI <- FindMarkers(combined_CCA_epithelial_toPlot, ident.1 = "Basal", ident.2 = "LumA", latent.vars = "dataset", assay = "RNA",
                                  group.by = "cellType_epithelial", test.use = "MAST", features = c("HLA-A", "HLA-B", "HLA-C", "B2M"))
DE_Basal_LumA_MHCI$fc <- 2^DE_Basal_LumA_MHCI$avg_log2FC
