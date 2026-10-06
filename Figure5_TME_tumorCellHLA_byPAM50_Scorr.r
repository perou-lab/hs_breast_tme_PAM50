set.seed(1)

library(ggplot2)
library(ggpubr)
library(Seurat)
library(robustbase)
library(ComplexHeatmap)
library(circlize)

`%!in%` = Negate(`%in%`)

### Minor cell type proportions
scRNAseq_metadata <- read.table("S_Table_scRNAseq_metadata_bySample.txt", header = T, sep = "\t", check.names = F)

scRNAseq_metadata$PAM50_wCLOW <- factor(scRNAseq_metadata$PAM50_wCLOW, levels = c("LumA", "LumB", "HER2-E", "Basal-like", "CLOW", "Normal-like"))
scRNAseq_metadata$`Clinical Subtype` <- factor(scRNAseq_metadata$`Clinical Subtype`, levels = c("HR+/HER2-", "HER2+", "TNBC"))

cellType_proportions_minor <- data.frame(t(read.table("human_scrnaseq_132_cca_dataset_cellType_minor_by_sample.txt", header = T, sep = "\t", check.names = F, row.names = 1)))
cellType_proportions_minor_pct <- cellType_proportions_minor/rowSums(cellType_proportions_minor)

table(rownames(cellType_proportions_minor_pct) == scRNAseq_metadata$Sample)
cellType_proportions_minor_pct <- cbind(scRNAseq_metadata, cellType_proportions_minor_pct)

cellType_proportions_minor_pct_n73 <- cellType_proportions_minor_pct[which(cellType_proportions_minor_pct$n73_filtered == T),]

### use tumor cell pseudobulk to calculate tumor cell HLA-A median bins
pseudo_132_processed_tumorCells <- read.table("pseudo_combined_tumorCells_UQN_log2_dwdadj.txt", header = T, sep = "\t", row.names = 1, check.names = F)
colnames(pseudo_132_processed_tumorCells) <- sub("g", "", colnames(pseudo_132_processed_tumorCells))
colnames(pseudo_132_processed_tumorCells) <- gsub("\\.", "_", colnames(pseudo_132_processed_tumorCells))
pseudo_132_processed_tumorCells <- scale(pseudo_132_processed_tumorCells)
length(intersect(colnames(pseudo_132_processed_tumorCells), scRNAseq_metadata$Sample))
pseudo_132_processed_tumorCells <- as.matrix(pseudo_132_processed_tumorCells)
pseudo_132_processed_tumorCells_n73 <- pseudo_132_processed_tumorCells[,colnames(pseudo_132_processed_tumorCells) %in%
                                                                         scRNAseq_metadata$Sample[scRNAseq_metadata$n73_filtered == "TRUE"]]

HLA_A_transcript_tumorCells <- data.frame("Sample" = colnames(pseudo_132_processed_tumorCells_n73),
                                          "HLA_A_pseudobulk_tumorCells" = pseudo_132_processed_tumorCells_n73["HLA-A",])

cellType_proportions_minor_pct_n73 <- merge(cellType_proportions_minor_pct_n73, HLA_A_transcript_tumorCells, by = "Sample")

corr_out_LumA <- data.frame("cellType_major" = rep("", 55), "spearman_corr" = "", "spearman_pval" = "")
for (i in 8:62) {
  corr_out <- cor.test(as.numeric(cellType_proportions_minor_pct_n73[cellType_proportions_minor_pct_n73$PAM50_wCLOW == "LumA", "HLA_A_pseudobulk_tumorCells"]),
                       as.numeric(cellType_proportions_minor_pct_n73[cellType_proportions_minor_pct_n73$PAM50_wCLOW == "LumA", i]),
                       method = "spearman")
  corr_out_LumA$cellType_major[i-7] <- colnames(cellType_proportions_minor_pct_n73)[i]
  corr_out_LumA$spearman_corr[i-7] <- as.numeric(corr_out$estimate)
  corr_out_LumA$spearman_pval[i-7] <- as.numeric(corr_out$p.value)
  corr_out_LumA$fdr <- p.adjust(corr_out_LumA$spearman_pval, method = "fdr")
}

corr_out_LumB <- data.frame("cellType_major" = rep("", 55), "spearman_corr" = "", "spearman_pval" = "")
for (i in 8:62) {
  corr_out <- cor.test(as.numeric(cellType_proportions_minor_pct_n73[cellType_proportions_minor_pct_n73$PAM50_wCLOW == "LumB", "HLA_A_pseudobulk_tumorCells"]),
                       as.numeric(cellType_proportions_minor_pct_n73[cellType_proportions_minor_pct_n73$PAM50_wCLOW == "LumB", i]),
                       method = "spearman")
  corr_out_LumB$cellType_major[i-7] <- colnames(cellType_proportions_minor_pct_n73)[i]
  corr_out_LumB$spearman_corr[i-7] <- as.numeric(corr_out$estimate)
  corr_out_LumB$spearman_pval[i-7] <- as.numeric(corr_out$p.value)
  corr_out_LumB$fdr <- p.adjust(corr_out_LumB$spearman_pval, method = "fdr")
}

corr_out_Her2 <- data.frame("cellType_major" = rep("", 55), "spearman_corr" = "", "spearman_pval" = "")
for (i in 8:62) {
  corr_out <- cor.test(as.numeric(cellType_proportions_minor_pct_n73[cellType_proportions_minor_pct_n73$PAM50_wCLOW == "HER2-E", "HLA_A_pseudobulk_tumorCells"]),
                       as.numeric(cellType_proportions_minor_pct_n73[cellType_proportions_minor_pct_n73$PAM50_wCLOW == "HER2-E", i]),
                       method = "spearman")
  corr_out_Her2$cellType_major[i-7] <- colnames(cellType_proportions_minor_pct_n73)[i]
  corr_out_Her2$spearman_corr[i-7] <- as.numeric(corr_out$estimate)
  corr_out_Her2$spearman_pval[i-7] <- as.numeric(corr_out$p.value)
  corr_out_Her2$fdr <- p.adjust(corr_out_Her2$spearman_pval, method = "fdr")
}

corr_out_basal <- data.frame("cellType_major" = rep("", 55), "spearman_corr" = "", "spearman_pval" = "")
for (i in 8:62) {
  corr_out <- cor.test(as.numeric(cellType_proportions_minor_pct_n73[cellType_proportions_minor_pct_n73$PAM50_wCLOW == "Basal-like", "HLA_A_pseudobulk_tumorCells"]),
                       as.numeric(cellType_proportions_minor_pct_n73[cellType_proportions_minor_pct_n73$PAM50_wCLOW == "Basal-like", i]),
                       method = "spearman")
  corr_out_basal$cellType_major[i-7] <- colnames(cellType_proportions_minor_pct_n73)[i]
  corr_out_basal$spearman_corr[i-7] <- as.numeric(corr_out$estimate)
  corr_out_basal$spearman_pval[i-7] <- as.numeric(corr_out$p.value)
  corr_out_basal$fdr <- p.adjust(corr_out_basal$spearman_pval, method = "fdr")
}

corr_out_all <- data.frame("cellType_major" = rep("", 55), "spearman_corr" = "", "spearman_pval" = "")
for (i in 8:62) {
  corr_out <- cor.test(as.numeric(cellType_proportions_minor_pct_n73[, "HLA_A_pseudobulk_tumorCells"]),
                       as.numeric(cellType_proportions_minor_pct_n73[, i]),
                       method = "spearman")
  corr_out_all$cellType_major[i-7] <- colnames(cellType_proportions_minor_pct_n73)[i]
  corr_out_all$spearman_corr[i-7] <- as.numeric(corr_out$estimate)
  corr_out_all$spearman_pval[i-7] <- as.numeric(corr_out$p.value)
  corr_out_all$fdr <- p.adjust(corr_out_all$spearman_pval, method = "fdr")
}

corr_heatmap <- data.frame(cbind(corr_out_LumA$spearman_corr, corr_out_LumB$spearman_corr, corr_out_Her2$spearman_corr, corr_out_basal$spearman_corr, corr_out_all$spearman_corr))
colnames(corr_heatmap) <- c("LumA", "LumB", "HER2-E", "Basal", "All")
rownames(corr_heatmap) <- corr_out_LumA$cellType_major
corr_heatmap$LumA <- as.numeric(corr_heatmap$LumA)
corr_heatmap$LumB <- as.numeric(corr_heatmap$LumB)
corr_heatmap$`HER2-E` <- as.numeric(corr_heatmap$`HER2-E`)
corr_heatmap$Basal <- as.numeric(corr_heatmap$Basal)
corr_heatmap$All <- as.numeric(corr_heatmap$All)

corr_pvals <- data.frame(cbind(corr_out_LumA$spearman_pval, corr_out_LumB$spearman_pval, corr_out_Her2$spearman_pval, corr_out_basal$spearman_pval, corr_out_all$spearman_pval))
colnames(corr_pvals) <- c("LumA", "LumB", "HER2-E", "Basal", "All")
rownames(corr_pvals) <- corr_out_LumA$cellType_major
corr_pvals$LumA <- as.numeric(corr_pvals$LumA)
corr_pvals$LumB <- as.numeric(corr_pvals$LumB)
corr_pvals$`HER2-E` <- as.numeric(corr_pvals$`HER2-E`)
corr_pvals$Basal <- as.numeric(corr_pvals$Basal)
corr_pvals$All <- as.numeric(corr_pvals$All)
corr_pvals[corr_pvals < 0.05] <- "*"
corr_pvals[corr_pvals >= 0.05] <- ""

cellType_remove <- c("Tumor_inferCNVpos", "Macrophage_notClassified", "T_cells_notClassified", "B_cells_notClassified",
                     "Endothelial_notClassified", "PVL_notClassified", "Fibroblast_notClassified", "Epithelial_notClassified")
corr_heatmap <- corr_heatmap[rownames(corr_heatmap) %!in% cellType_remove,]

cellType_grouping <- data.frame("minor" = rownames(corr_heatmap),
                                "major" = c(rep("B/Plasma cells", 3), "Epithelial", rep("Fibroblasts", 4), rep("Myeloid", 3), rep("Endothelial", 4),
                                            rep("Fibroblasts", 2), "Epithelial", rep("Myeloid", 11), "Epithelial", "Myeloid", "T cells", rep("B/Plasma cells", 3), rep("PVL", 5), rep("T cells", 7)))

cellType_grouping$major <- factor(cellType_grouping$major, levels = c("B/Plasma cells", "T cells", "Myeloid", "Fibroblasts", "Endothelial", "PVL", "Epithelial"))
cellType_grouping <- cellType_grouping[order(cellType_grouping$major),]

corr_heatmap <- corr_heatmap[cellType_grouping$minor,]

corr_pvals <- corr_pvals[rownames(corr_heatmap),]

row_ha <- rowAnnotation("Major cell types" = cellType_grouping$major,
                        col = list("Major cell types" = c("T cells" = "#8dd3c7", "B/Plasma cells" = '#bebada', "Myeloid" = '#b3de69',
                                                        "Fibroblasts" = '#fb8072', "Endothelial" = '#fdb462', "PVL" = '#ffffb3', "Epithelial" = '#d9d9d9')),
                        annotation_name_side = "top")

hm <- Heatmap(corr_heatmap, name = "Spearman correlation",
              row_title = "Minor cell types",
              column_names_side = "top",
              right_annotation = row_ha,
              row_names_gp = gpar(fontsize = 8, fontface = "bold"),
              column_names_gp = gpar(fontsize = 8, fontface = "bold"),
              row_names_side = "right",
              cluster_rows = F, cluster_columns = F,
              col = colorRamp2(breaks = c(-1,0,1), c("orchid","white", "orange")),
              use_raster = F,
              rect_gp = gpar(col = "white", lwd = 2),
              cell_fun = function(j, i, x, y, width, height, fill) {
                grid.text(sprintf("%.1s", corr_pvals[i, j]), x, y, gp = gpar(fontsize = 8))
              }
)

draw(hm)
