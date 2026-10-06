set.seed(1)

library(ComplexHeatmap)
library(circlize)
library(RColorBrewer)
library(ggplot2)
library(ggpubr)
library(Seurat)
library(speckle)

`%!in%` = Negate(`%in%`)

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

### Matrix of median cell type proportion values by subtype (n=73)
cellType_proportions_minor_pct_n73 <- cellType_proportions_minor_pct[which(cellType_proportions_minor_pct$n73_filtered == T),]

cellType_proportions_minor_pct_median <- data.frame(aggregate(cellType_proportions_minor_pct_n73[8:ncol(cellType_proportions_minor_pct_n73)], by = list(cellType_proportions_minor_pct_n73$`Clinical Subtype`), FUN = "median"))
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
combined_CCA <- readRDS("all_combined_samples_cca_curated.rds", refhook = NULL)

table(scRNAseq_metadata$Sample[which(scRNAseq_metadata$n73_filtered == "TRUE")] %in% combined_CCA$sample)
combined_CCA_n73 <- subset(combined_CCA, sample %in% scRNAseq_metadata$Sample[which(scRNAseq_metadata$n73_filtered == "TRUE")])

propeller_asin <- propeller(clusters = combined_CCA_n73$cellType_minor,
                            sample = combined_CCA_n73$sample,
                            group = combined_CCA_n73$clinical_subtype, transform = "asin")
cellType_grouping$propeller_asin_fdr[cellType_grouping$minor %in% rownames(propeller_asin)[propeller_asin$FDR <= 0.05]] <- "*"

cellType_proportions_minor_pct_median <- cellType_proportions_minor_pct_median[cellType_grouping$minor,]

annotation <- t(apply(cellType_proportions_minor_pct_median, 1, function(x) ifelse(x == max(x), "*", "")))
NS <- cellType_grouping$minor[is.na(cellType_grouping$propeller_asin_fdr) == T]
annotation[NS,] <- c("", "", "")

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
              col = colorRamp2(breaks = c(0, 0.05), c("grey95", "red")),
              use_raster = F,
              rect_gp = gpar(col = "white", lwd = 2),
              cell_fun = function(j, i, x, y, width, height, fill) {
                grid.text(sprintf("%.1s", annotation[i, j]), x, y, gp = gpar(fontsize = 10))}
)

draw(hm)
