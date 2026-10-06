set.seed(1)
library(ComplexHeatmap)
library(circlize)
library(RColorBrewer)
library(ggplot2)
library(ggpubr)
library(Seurat)
library(speckle)

`%!in%` = Negate(`%in%`)

PAM50 <- c("darkblue", "lightblue", "pink", "red")

### Write table for minor cell type proportions
combined_CCA <- readRDS("all_combined_samples_cca_curated.rds", refhook = NULL)
combined_CCA$cellType_minor[combined_CCA@meta.data$cellType_minor == "DCs_conventional"] <- "DCs_conventional_1"
combined_CCA$cellType_minor[combined_CCA@meta.data$cellType_minor == "Macrophage_CLEC10A"] <- "DCs_conventional_2"
write.table(table(combined_CCA$cellType_minor, combined_CCA$sample), "human_scrnaseq_132_cca_dataset_cellType_minor_by_sample.txt", sep = "\t", quote = F, col.names = NA)

scRNAseq_metadata <- read.table("S_Table_scRNAseq_metadata_bySample.txt", header = T, sep = "\t", check.names = F)

cellType_proportions_minor <- data.frame(t(read.table("human_scrnaseq_132_cca_dataset_cellType_minor_by_sample.txt", header = T, sep = "\t", check.names = F, row.names = 1)))
cellType_proportions_minor_pct <- cellType_proportions_minor/rowSums(cellType_proportions_minor)

cellType_proportions_minor_pct <- cbind(rownames(cellType_proportions_minor_pct), cellType_proportions_minor_pct)
colnames(cellType_proportions_minor_pct)[1] <- "Sample"
cellType_proportions_minor_pct <- merge(scRNAseq_metadata, cellType_proportions_minor_pct, by = "Sample")

cellType_proportions_minor_pct$PAM50_wCLOW <- factor(cellType_proportions_minor_pct$PAM50_wCLOW,
                                                                  levels = c("LumA", "LumB", "HER2-E", "Basal-like", "CLOW", "Normal-like", "Normal breast"))
cellType_proportions_minor_pct$`Clinical Subtype` <- factor(cellType_proportions_minor_pct$`Clinical Subtype`,
                                                            levels = c("HR+/HER2-", "HER2+", "TNBC", "True normal"))

### FIGURE 2A
### Matrix of median celltype proportion values by subtype(n=73)
cellType_proportions_minor_pct_n73 <- cellType_proportions_minor_pct[which(cellType_proportions_minor_pct$n73_filtered == T),]

cellType_proportions_minor_pct_median <- data.frame(aggregate(cellType_proportions_minor_pct_n73[8:ncol(cellType_proportions_minor_pct_n73)], by = list(cellType_proportions_minor_pct_n73$PAM50_wCLOW), FUN = "median"))
rownames(cellType_proportions_minor_pct_median) <- cellType_proportions_minor_pct_median$Group.1
cellType_proportions_minor_pct_median$Group.1 <- NULL
cellType_proportions_minor_pct_median <- t(cellType_proportions_minor_pct_median)

cellType_remove <- c("Tumor_inferCNVpos", "Macrophage_notClassified", "T_cells_notClassified", "B_cells_notClassified",
                     "Endothelial_notClassified", "PVL_notClassified", "Fibroblast_notClassified", "Epithelial_notClassified")

cellType_proportions_minor_pct_median <- cellType_proportions_minor_pct_median[rownames(cellType_proportions_minor_pct_median) %!in% cellType_remove,]

cellType_grouping <- data.frame("minor" = rownames(cellType_proportions_minor_pct_median),
                                "major" = c(rep("B/Plasma cells", 3), "Epithelial", rep("Fibroblasts", 4), rep("Myeloid", 3), rep("Endothelial", 4),
                                            rep("Fibroblasts", 2), "Epithelial", rep("Myeloid", 11), "Epithelial", "Myeloid", "T cells", rep("B/Plasma cells", 3), rep("PVL", 5), rep("T cells", 7)))
cellType_grouping$major <- factor(cellType_grouping$major, levels = c("B/Plasma cells", "T cells", "Myeloid", "Fibroblasts", "Endothelial", "PVL", "Epithelial"))
cellType_grouping <- cellType_grouping[order(cellType_grouping$major),]

### calculate statistics using propeller (speckle)
table(scRNAseq_metadata$Sample[which(scRNAseq_metadata$n73_filtered == "TRUE")] %in% combined_CCA$sample)
combined_CCA_n73 <- subset(combined_CCA, sample %in% scRNAseq_metadata$Sample[which(scRNAseq_metadata$n73_filtered == "TRUE")])

propeller_asin <- propeller(clusters = combined_CCA_n73$cellType_minor,
                            sample = combined_CCA_n73$sample,
                            group = combined_CCA_n73$PAM50_pseudobulk, transform = "asin")

cellType_grouping$propeller_asin_fdr[cellType_grouping$minor %in% rownames(propeller_asin)[propeller_asin$FDR <= 0.05]] <- "*"

cellType_proportions_minor_pct_median <- cellType_proportions_minor_pct_median[cellType_grouping$minor,]

annotation <- t(apply(cellType_proportions_minor_pct_median, 1, function(x) ifelse(x == max(x), "*", "")))
NS <- cellType_grouping$minor[is.na(cellType_grouping$propeller_asin_fdr) == T]
annotation[NS,] <- c("", "", "", "")

row_ha <- rowAnnotation("Major cell type" = cellType_grouping$major,
                        col = list("Major cell type" = c("T cells" = "#8dd3c7", "B/Plasma cells" = '#bebada', "Myeloid" = '#b3de69',
                                                         "Fibroblasts" = '#fb8072', "Endothelial" = '#fdb462', "PVL" = '#ffffb3', "Epithelial" = '#d9d9d9')),
                        annotation_name_side = "top")

hm <- Heatmap(cellType_proportions_minor_pct_median, name = "Median\nfrequency",
              row_title = "Minor cell type",
              row_names_gp = gpar(fontsize = 8, fontface = "bold"),
              column_names_gp = gpar(fontsize = 8, fontface = "bold"),
              column_title_side = "top",
              row_names_side = "right", column_names_side = "top", column_names_rot = 45,
              cluster_rows = F, cluster_columns = F,
              right_annotation = row_ha,
              col = colorRamp2(breaks = c(0, 0.05), c("grey95", "red")), #sets the colors for your heatmap
              use_raster = F, #for forcing plot to be made in higher resolution
              rect_gp = gpar(col = "white", lwd = 2),
              cell_fun = function(j, i, x, y, width, height, fill) {
                grid.text(sprintf("%.1s", annotation[i, j]), x, y, gp = gpar(fontsize = 10))}
)

draw(hm)

### Figure 2B-G - boxplots of cell type frequency by PAM50
for (var in 8:ncol(cellType_proportions_minor_pct_n73)) {
  plot <- ggplot(cellType_proportions_minor_pct_n73, aes(x = PAM50_wCLOW, y = cellType_proportions_minor_pct_n73[,var], fill = PAM50_wCLOW)) +
    geom_boxplot(outlier.shape = NA) + geom_jitter(width = 0.1) + theme_classic2() + NoLegend() +
    scale_fill_manual(values = PAM50) +
    labs(x = NULL, y = colnames(cellType_proportions_minor_pct_n73[var])) +
    theme(plot.title = element_text(size = 12)) +
    annotate("text", x = "HER2-E", y = Inf, hjust = 0, vjust = 1,
             label = paste0("p = ", signif(propeller_asin[colnames(cellType_proportions_minor_pct_n73[var]), "FDR"], digits = 3))) +
    scale_x_discrete(labels = c("LumA", "LumB", "HER2-E", "Basal-like"))
}

### Supplemental Figure 4 - hierarchical cluster of cell type of frequencies per sample
cellType_proportions_minor_pct_n73_c <- cellType_proportions_minor_pct_n73
rownames(cellType_proportions_minor_pct_n73_c) <- cellType_proportions_minor_pct_n73_c$Sample
cellType_proportions_minor_pct_n73_c <- t(cellType_proportions_minor_pct_n73_c[,8:ncol(cellType_proportions_minor_pct_n73_c)])
cellType_remove <- c("Tumor_inferCNVpos", "Macrophage_notClassified", "T_cells_notClassified", "B_cells_notClassified",
                     "Endothelial_notClassified", "PVL_notClassified", "Fibroblast_notClassified", "Epithelial_notClassified",
                     "Basal_myoepithelial", "Mature_luminal", "Luminal_progenitor")
write.table(cellType_proportions_minor_pct_n73_c[rownames(cellType_proportions_minor_pct_n73_c) %!in% cellType_remove,], "human_scrnaseq_132_cca_dataset_n73_cellType_minor_proportions_rm11.txt", sep = "\t", quote = F, col.names = NA)

table(colnames(cellType_proportions_minor_pct_n73_c) == cellType_proportions_minor_pct_n73$Sample)
cellType_proportions_minor_pct_n73$Study[cellType_proportions_minor_pct_n73$Study == "Swarbrick"] <- "Wu"
cellType_proportions_minor_pct_n73$Study[cellType_proportions_minor_pct_n73$Study == "Visvader"] <- "Pal"

column_ha <- HeatmapAnnotation("PAM50" = cellType_proportions_minor_pct_n73$PAM50_wCLOW,
                               "Clinical subtype" = cellType_proportions_minor_pct_n73$`Clinical Subtype`,
                               "Study"= cellType_proportions_minor_pct_n73$Study,
                               "Tumor_pct" = cellType_proportions_minor_pct_n73$Tumor_inferCNVpos,
                               col = list("PAM50" = c("LumA" = "darkblue", "LumB" = "lightblue", "HER2-E" = "pink", "Basal-like" = "red"),
                                          "Clinical subtype" = c("HR+/HER2-" = "blue", "HER2+" = "hotpink", "TNBC" = "darkred"),
                                          "Study" = c("Wu" = '#7fc97f', "Pal" = '#beaed4', "Bassez" = '#fdc086', "Regner" = '#ffff99'),
                                          "Tumor_pct" = colorRamp2(breaks = c(0, 1), c("grey95", "black"))),
                               annotation_name_side = "left")

cellType_grouping <- data.frame("minor" = rownames(cellType_proportions_minor_pct_n73_c[rownames(cellType_proportions_minor_pct_n73_c) %!in% cellType_remove,]),
                                "major" = c(rep("B/Plasma cells", 3), rep("Fibroblasts", 4), rep("Myeloid", 3), rep("Endothelial", 4),
                                            rep("Fibroblasts", 2), rep("Myeloid", 11), "Myeloid", "T cells", rep("B/Plasma cells", 3), rep("PVL", 5), rep("T cells", 7)))
cellType_grouping$major <- factor(cellType_grouping$major, levels = c("B/Plasma cells", "T cells", "Myeloid", "Fibroblasts", "Endothelial", "PVL"))

row_ha <- rowAnnotation("Major cell type" = cellType_grouping$major,
                        col = list("Major cell type" = c("T cells" = "#8dd3c7", "B/Plasma cells" = '#bebada', "Myeloid" = '#b3de69',
                                                         "Fibroblasts" = '#fb8072', "Endothelial" = '#fdb462', "PVL" = '#ffffb3')),
                        annotation_name_side = "top")


library(ctc)
my_cluster_columns <- xcluster2r(file = "human_scrnaseq_132_cca_dataset_n73_cellType_minor_proportions_rm11.atr", distance = "pearson", labels = FALSE, fast = FALSE, clean = TRUE, dec='.')
my_cluster_rows <- xcluster2r(file = "human_scrnaseq_132_cca_dataset_n73_cellType_minor_proportions_rm11.gtr", distance = "pearson", labels = FALSE, fast = FALSE, clean = TRUE, dec='.')

hm <- Heatmap(cellType_proportions_minor_pct_n73_c[rownames(cellType_proportions_minor_pct_n73_c) %!in% cellType_remove,],
              name = "cellType_proportion",
              top_annotation = column_ha,
              right_annotation = row_ha,
              show_column_names = F,
              row_names_gp = gpar(fontsize = 8, fontface = "bold"),
              column_names_gp = gpar(fontsize = 8, fontface = "bold"),
              column_title_side = "top",
              row_names_side = "right", column_names_side = "top",
              cluster_rows = my_cluster_rows, cluster_columns = my_cluster_columns,
              col = colorRamp2(breaks = c(0, 0.05, 0.15), c("grey95", "red", "darkred")),
              row_dend_reorder = T, column_dend_reorder = T,
              use_raster = F)

draw(hm)
