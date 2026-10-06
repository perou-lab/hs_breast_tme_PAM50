set.seed(1)

library(dplyr)
library(ggpubr)
library(ggrepel)
library(speckle)
library(Seurat)
library(ComplexHeatmap)
library(ctc)
library(circlize)

`%!in%` = Negate(`%in%`)

scRNAseq_metadata <- read.table("S_Table_scRNAseq_metadata_bySample.txt", header = T, sep = "\t", check.names = F)
expander <- c("BIOKEY_10", "BIOKEY_16", "BIOKEY_28", "BIOKEY_15", "BIOKEY_5", "BIOKEY_12",
              "BIOKEY_31", "BIOKEY_18", "BIOKEY_11", "BIOKEY_33", "BIOKEY_35", "BIOKEY_36")

nonexpander <- c("BIOKEY_14", "BIOKEY_19", "BIOKEY_23", "BIOKEY_26", "BIOKEY_3", "BIOKEY_8", "BIOKEY_30", "BIOKEY_20", "BIOKEY_22", "BIOKEY_25", "BIOKEY_21",
                 "BIOKEY_29", "BIOKEY_4", "BIOKEY_9", "BIOKEY_7", "BIOKEY_2", "BIOKEY_6", "BIOKEY_17", "BIOKEY_27", "BIOKEY_24", "BIOKEY_38", "BIOKEY_41",
                 "BIOKEY_32", "BIOKEY_40", "BIOKEY_37", "BIOKEY_34", "BIOKEY_39", "BIOKEY_42")

scRNAseq_metadata$Bassez_E_NE_status <- NA
scRNAseq_metadata$Bassez_E_NE_status[scRNAseq_metadata$Sample %in% expander] <- "E"
scRNAseq_metadata$Bassez_E_NE_status[scRNAseq_metadata$Sample %in% nonexpander] <- "NE"
df <- data.frame(table(scRNAseq_metadata$Bassez_E_NE_status[is.na(scRNAseq_metadata$n73_filtered) == F],
                       scRNAseq_metadata$PAM50_wCLOW[is.na(scRNAseq_metadata$n73_filtered) == F]))
colnames(df) <- c("T cell expansion status", "PAM50", "Count")
df$PAM50 <- factor(df$PAM50, levels = c("LumA", "LumB", "HER2-E", "Basal-like"))

# Panel A
ggplot(df, aes(x = `T cell expansion status`, y = Count, fill = PAM50)) +
  geom_bar(stat = "identity") + theme_classic2() + coord_flip() +
  scale_fill_manual(values = c("darkblue", "lightblue", "pink", "red")) +
  theme(text = element_text(size = 10)) + labs(x = "T cell expansion\nstatus", y = "Sample count")

# Panel B
cellType_proportions_minor <- data.frame(t(read.table("human_scrnaseq_132_cca_dataset_cellType_minor_by_sample.txt", header = T, sep = "\t", check.names = F, row.names = 1)))
cellType_proportions_minor_pct <- cellType_proportions_minor/rowSums(cellType_proportions_minor)

cellType_proportions_minor_pct <- cbind(rownames(cellType_proportions_minor_pct), cellType_proportions_minor_pct)
colnames(cellType_proportions_minor_pct)[1] <- "Sample"
cellType_proportions_minor_pct <- merge(scRNAseq_metadata, cellType_proportions_minor_pct, by = "Sample")

cellType_proportions_minor_pct$PAM50_wCLOW <- factor(cellType_proportions_minor_pct$PAM50_wCLOW,
                                                     levels = c("LumA", "LumB", "HER2-E", "Basal-like", "CLOW", "Normal", "Normal breast"))
cellType_proportions_minor_pct$`Clinical Subtype` <- factor(cellType_proportions_minor_pct$`Clinical Subtype`,
                                                            levels = c("HR+/HER2-", "HER2+", "TNBC", "True normal"))

cellType_proportions_minor_pct_Bassez_basal <- cellType_proportions_minor_pct[cellType_proportions_minor_pct$PAM50_wCLOW == "Basal-like" &
                                                                                is.na(cellType_proportions_minor_pct$Bassez_E_NE_status) == F &
                                                                                is.na(cellType_proportions_minor_pct$n73_filtered) == F,]

### calculate statistics using speckle
combined_CCA <- readRDS("all_combined_samples_cca_curated.rds", refhook = NULL)
combined_CCA$cellType_minor[combined_CCA@meta.data$cellType_minor == "DCs_conventional"] <- "DCs_conventional_1"
combined_CCA$cellType_minor[combined_CCA@meta.data$cellType_minor == "Macrophage_CLEC10A"] <- "DCs_conventional_2"

combined_CCA_n73_Bassez_basal <- subset(combined_CCA, sample %in% cellType_proportions_minor_pct_Bassez_basal$Sample)

combined_CCA_n73_Bassez_basal$Bassez_E_NE <- ""
combined_CCA_n73_Bassez_basal$Bassez_E_NE[combined_CCA_n73_Bassez_basal@meta.data$sample %in% expander] <- "E"
combined_CCA_n73_Bassez_basal$Bassez_E_NE[combined_CCA_n73_Bassez_basal@meta.data$sample %in% nonexpander] <- "NE"

propeller_asin <- propeller(clusters = combined_CCA_n73_Bassez_basal$cellType_minor,
                            sample = combined_CCA_n73_Bassez_basal$sample,
                            group = combined_CCA_n73_Bassez_basal$Bassez_E_NE, transform = "asin")

# Panel B - boxplots with propeller statistics
for (i in 9:length(colnames(cellType_proportions_minor_pct_Bassez_basal))) {
  plot <- ggplot(cellType_proportions_minor_pct_Bassez_basal,
                 aes(x = Bassez_E_NE_status, y = cellType_proportions_minor_pct_Bassez_basal[,colnames(cellType_proportions_minor_pct_Bassez_basal)[i]], fill = Bassez_E_NE_status)) +
    geom_boxplot(outlier.shape = NA) + geom_jitter(width = 0.1) + theme_classic() + theme(legend.position = "none") +
    labs(x = "T cell expansion status", y = colnames(cellType_proportions_minor_pct_Bassez_basal)[i]) +
    annotate("text", x = "NE", y = Inf, hjust = 0.5, vjust = 1,
             label = paste0("p = ", signif(propeller_asin[colnames(cellType_proportions_minor_pct_Bassez_basal[i]), "FDR"], digits = 3)))
}

# Panel C
Bassez_E_v_NE_markers_basal <- FindMarkers(subset(combined_CCA_n73_Bassez_basal, cellType_major == "Tumor_inferCNVpos"),
                                           ident.1 = "E", ident.2 = "NE", group.by = "Bassez_E_NE",
                                           assay = "RNA", min.pct = 0.4, min.diff.pct = 0.1)
Bassez_E_v_NE_markers_basal$Gene <- rownames(Bassez_E_v_NE_markers_basal)

Bassez_E_v_NE_markers_basal$p_val_adj[Bassez_E_v_NE_markers_basal$p_val_adj == 0] <- 5e-300
selected_genes <- intersect(c(Bassez_E_v_NE_markers_basal$Gene[grep("HLA-", Bassez_E_v_NE_markers_basal$Gene)],
                              Bassez_E_v_NE_markers_basal$Gene[grep("KRT[0-9]", Bassez_E_v_NE_markers_basal$Gene)],
                              Bassez_E_v_NE_markers_basal$Gene[grep("CLDN", Bassez_E_v_NE_markers_basal$Gene)],
                              Bassez_E_v_NE_markers_basal$Gene[grep("CDH", Bassez_E_v_NE_markers_basal$Gene)],
                              "TAP1", "TAP2", "CD74", "IL32", "CXCL16",
                              Bassez_E_v_NE_markers_basal$Gene[Bassez_E_v_NE_markers_basal$avg_log2FC < -2]),
                            Bassez_E_v_NE_markers_basal$Gene[Bassez_E_v_NE_markers_basal$avg_log2FC > 1 | Bassez_E_v_NE_markers_basal$avg_log2FC < -1])
Bassez_E_v_NE_markers_basal$label <- ifelse(Bassez_E_v_NE_markers_basal$Gene %in% selected_genes, Bassez_E_v_NE_markers_basal$Gene, NA)
Bassez_E_v_NE_markers_basal$color[is.na(Bassez_E_v_NE_markers_basal$label) == F & Bassez_E_v_NE_markers_basal$avg_log2FC < 0] <- "down"
Bassez_E_v_NE_markers_basal$color[is.na(Bassez_E_v_NE_markers_basal$label) == F & Bassez_E_v_NE_markers_basal$avg_log2FC > 0] <- "up"

ggplot(Bassez_E_v_NE_markers_basal %>% arrange(label), aes(x = avg_log2FC, y = -log10(p_val_adj), label = label, colour = color)) +
  geom_point(data = Bassez_E_v_NE_markers_basal %>% filter(is.na(label) == T), colour = "black", alpha = 0.3, size = 1) +
  geom_point(data = Bassez_E_v_NE_markers_basal %>% filter(is.na(label) == F), size = 2) +
  scale_color_manual(values = c("#1CBDC2", "#f3766e")) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "grey") +
  geom_vline(xintercept = c(1, -1), linetype = "dashed", colour = "grey") +
  theme_classic2() + geom_text_repel(fontface = "bold") +
  theme(legend.position = "none") +
  labs(x = "Log2 Fold Change (E vs NE)", y = "-log10(p_val_adjusted)")

### Supplemental Figure 7 - cluster by sample, Bassez basal-like only
expander <- c("BIOKEY_10", "BIOKEY_16", "BIOKEY_28", "BIOKEY_15", "BIOKEY_5", "BIOKEY_12",
              "BIOKEY_31", "BIOKEY_18", "BIOKEY_11", "BIOKEY_33", "BIOKEY_35", "BIOKEY_36")

nonexpander <- c("BIOKEY_14", "BIOKEY_19", "BIOKEY_23", "BIOKEY_26", "BIOKEY_3", "BIOKEY_8", "BIOKEY_30", "BIOKEY_20", "BIOKEY_22", "BIOKEY_25", "BIOKEY_21",
                 "BIOKEY_29", "BIOKEY_4", "BIOKEY_9", "BIOKEY_7", "BIOKEY_2", "BIOKEY_6", "BIOKEY_17", "BIOKEY_27", "BIOKEY_24", "BIOKEY_38", "BIOKEY_41",
                 "BIOKEY_32", "BIOKEY_40", "BIOKEY_37", "BIOKEY_34", "BIOKEY_39", "BIOKEY_42")
cellType_proportions_minor_pct_n73$Bassez_E_NE_status <- NA
cellType_proportions_minor_pct_n73$Bassez_E_NE_status[cellType_proportions_minor_pct_n73$Sample %in% expander] <- "E"
cellType_proportions_minor_pct_n73$Bassez_E_NE_status[cellType_proportions_minor_pct_n73$Sample %in% nonexpander] <- "NE"

cellType_proportions_minor_pct_n73_Bassez_basal <- cellType_proportions_minor_pct_n73[is.na(cellType_proportions_minor_pct_n73$Bassez_E_NE_status) == F &
                                                                                        cellType_proportions_minor_pct_n73$PAM50_wCLOW == "Basal-like",]
cellType_proportions_minor_pct_n73_Bassez_basal <- cellType_proportions_minor_pct_n73_Bassez_basal[order(cellType_proportions_minor_pct_n73_Bassez_basal$Bassez_E_NE_status),]
cellType_proportions_minor_pct_n73_c_Bassez_basal <- cellType_proportions_minor_pct_n73_c[,cellType_proportions_minor_pct_n73_Bassez_basal$Sample]
write.table(cellType_proportions_minor_pct_n73_c_Bassez_basal[rownames(cellType_proportions_minor_pct_n73_c_Bassez_basal) %!in% cellType_remove,], "human_scrnaseq_132_cca_dataset_n73_Bassez_basal_cellType_minor_proportions_rm11.txt", sep = "\t", quote = F, col.names = NA)

column_ha <- HeatmapAnnotation("PAM50" = cellType_proportions_minor_pct_n73_Bassez_basal$PAM50_wCLOW,
                               "Clinical subtype" = cellType_proportions_minor_pct_n73_Bassez_basal$`Clinical Subtype`,
                               "aPD1 T cell expansion" = cellType_proportions_minor_pct_n73_Bassez_basal$Bassez_E_NE_status,
                               "Tumor_pct" = cellType_proportions_minor_pct_n73_Bassez_basal$Tumor_inferCNVpos,
                               col = list("PAM50" = c("Basal-like" = "red"),
                                          "Clinical subtype" = c("HER2+" = "hotpink", "TNBC" = "darkred"),
                                          "Study" = c("Swarbrick" = '#7fc97f', "Visvader" = '#beaed4', "Bassez" = '#fdc086', "Regner" = '#ffff99'),
                                          "Tumor_pct" = colorRamp2(breaks = c(0, 1), c("grey95", "black")),
                                          "aPD1 T cell expansion" = c("E" = "#f3766e", "NE" = "#1CBDC2")),
                               annotation_name_side = "left")

cellType_grouping <- data.frame("minor" = rownames(cellType_proportions_minor_pct_n73_c_Bassez_basal[rownames(cellType_proportions_minor_pct_n73_c_Bassez_basal) %!in% cellType_remove,]),
                                "major" = c(rep("B/Plasma cells", 3), rep("Fibroblasts", 4), rep("Myeloid", 3), rep("Endothelial", 4),
                                            rep("Fibroblasts", 2), rep("Myeloid", 11), "Myeloid", "T cells", rep("B/Plasma cells", 3), rep("PVL", 5), rep("T cells", 7)))
cellType_grouping$major <- factor(cellType_grouping$major, levels = c("B/Plasma cells", "T cells", "Myeloid", "Fibroblasts", "Endothelial", "PVL"))

row_ha <- rowAnnotation("Major cell type" = cellType_grouping$major,
                        col = list("Major cell type" = c("T cells" = "#8dd3c7", "B/Plasma cells" = '#bebada', "Myeloid" = '#b3de69',
                                                         "Fibroblasts" = '#fb8072', "Endothelial" = '#fdb462', "PVL" = '#ffffb3')),
                        annotation_name_side = "top")


library(ctc)
my_cluster_columns <- xcluster2r(file = "human_scrnaseq_132_cca_dataset_n73_Bassez_basal_cellType_minor_proportions_rm11.atr", distance = "pearson", labels = FALSE, fast = FALSE, clean = TRUE, dec='.')
my_cluster_rows <- xcluster2r(file = "human_scrnaseq_132_cca_dataset_n73_Bassez_basal_cellType_minor_proportions_rm11.gtr", distance = "pearson", labels = FALSE, fast = FALSE, clean = TRUE, dec='.')

hm <- Heatmap(cellType_proportions_minor_pct_n73_c_Bassez_basal[rownames(cellType_proportions_minor_pct_n73_c_Bassez_basal) %!in% cellType_remove,],
              name = "cellType_proportion",
              top_annotation = column_ha,
              right_annotation = row_ha,
              show_column_names = F,
              row_names_gp = gpar(fontsize = 8, fontface = "bold"),
              column_names_gp = gpar(fontsize = 8, fontface = "bold"),
              column_title_side = "top",
              row_names_side = "right", column_names_side = "top",
              cluster_rows = my_cluster_rows, cluster_columns = F,
              col = colorRamp2(breaks = c(0, 0.05, 0.15), c("grey95", "red", "darkred")),
              use_raster = F,
              row_dend_reorder = T, column_dend_reorder = T
)

draw(hm)
