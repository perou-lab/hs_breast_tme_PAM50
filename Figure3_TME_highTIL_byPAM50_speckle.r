set.seed(1)
library(ggplot2)
library(ggpubr)
library(Seurat)
library(robustbase)
library(ComplexHeatmap)
library(circlize)
library(speckle)

`%!in%` = Negate(`%in%`)

scRNAseq_metadata <- read.table("S_Table_scRNAseq_metadata_bySample.txt", header = T, sep = "\t", check.names = F)

scRNAseq_metadata$PAM50_wCLOW <- factor(scRNAseq_metadata$PAM50_wCLOW, levels = c("LumA", "LumB", "HER2-E", "Basal-like", "CLOW", "Normal-like"))
scRNAseq_metadata$`Clinical Subtype` <- factor(scRNAseq_metadata$`Clinical Subtype`, levels = c("HR+/HER2-", "HER2+", "TNBC"))

### Apply TIL histology signature to pseudobulk data
human_scrnaseq_132_pseudo <- read.table("pseudo_combined_UQN_log2_0to1_sharedgenes_dwdadj_colstd.txt", header = T, sep = "\t", check.names = F, row.names = 1)
colnames(human_scrnaseq_132_pseudo) <- gsub("\\.", "_", colnames(human_scrnaseq_132_pseudo))
colnames(human_scrnaseq_132_pseudo) <- gsub("g", "", colnames(human_scrnaseq_132_pseudo))

length(intersect(colnames(human_scrnaseq_132_pseudo), scRNAseq_metadata$Sample))

sig_list <- read.table("YJC_TILs_TLS_manuscript_10histoSigs.txt", sep = "\t", header = T, stringsAsFactors =  FALSE)
# this is S_Table 3 from publication PMID 39956271

x_sig <- as.matrix(colMedians(as.matrix(human_scrnaseq_132_pseudo[rownames(human_scrnaseq_132_pseudo) %in% sig_list$TIL,]), na.rm = T))
colnames(x_sig)[1] <- "TIL"
names <- rownames(x_sig)
x_sig <- cbind(x_sig, names)
rownames(x_sig) <- NULL
colnames(x_sig)[ncol(x_sig)] <- 'Sample'
scRNAseq_metadata <- merge(scRNAseq_metadata, x_sig, by = 'Sample', all.x = T, all.y = F)
scRNAseq_metadata$TIL <- as.numeric(scRNAseq_metadata$TIL)

table(rownames(cellType_proportions_minor_pct) == scRNAseq_metadata$Sample)
cellType_proportions_minor_pct <- cbind(scRNAseq_metadata, cellType_proportions_minor_pct)

### Assign highTIL/Lymphocyte cutoffs by median (n=73 filtered set)
cellType_proportions_pct_n73 <- cellType_proportions_minor_pct[which(cellType_proportions_minor_pct$n73_filtered == T),]

cellType_proportions_pct_n73$highTIL_median <- "lowTIL"
cellType_proportions_pct_n73$highTIL_median[cellType_proportions_pct_n73$TIL > quantile(cellType_proportions_pct_n73$TIL, 0.5)] <- "highTIL"
table(cellType_proportions_pct_n73$highTIL_median)

# Figure 3A - TIL signature by PAM50
ggplot(cellType_proportions_pct_n73, aes(x = PAM50_wCLOW, y = TIL, fill = PAM50_wCLOW)) +
  geom_boxplot(outlier.shape = NA) + geom_jitter(width = 0.1) + theme_classic2() + NoLegend() +
  scale_fill_manual(values = c("darkblue", "lightblue", "pink", "red")) +
  geom_hline(yintercept = quantile(cellType_proportions_pct_n73$TIL, 0.5), linetype = "dashed") +
  labs(x = NULL, y = "TIL_signature_PMID.39956271") +
  stat_compare_means(method = "anova", label.x.npc = 0, label.y.npc = 0.95, label = "p.format")

# MINOR CELL TYPE PROPORTIONS
cellType_proportions_minor <- data.frame(t(read.table("Tables/human_scrnaseq_132_cca_dataset_cellType_minor_by_sample.txt", header = T, sep = "\t", check.names = F, row.names = 1)))
cellType_proportions_minor_pct <- cellType_proportions_minor/rowSums(cellType_proportions_minor)
cellType_proportions_minor_pct <- cbind(rownames(cellType_proportions_minor_pct), cellType_proportions_minor_pct)
colnames(cellType_proportions_minor_pct)[1] <- "Sample"
cellType_proportions_minor_pct <- merge(scRNAseq_metadata, cellType_proportions_minor_pct, by = "Sample")
cellType_proportions_minor_pct$PAM50_wCLOW <- factor(cellType_proportions_minor_pct$PAM50_wCLOW,
                                                                  levels = c("LumA", "LumB", "HER2-E", "Basal-like", "CLOW", "Normal-like", "Normal breast"))
cellType_proportions_minor_pct$`Clinical Subtype` <- factor(cellType_proportions_minor_pct$`Clinical Subtype`,
                                                            levels = c("HR+/HER2-", "HER2+", "TNBC", "True normal"))

cellType_proportions_minor_pct_n73 <- cellType_proportions_minor_pct[which(cellType_proportions_minor_pct$n73_filtered == T),]

cellType_proportions_minor_pct_n73$highTIL_median <- "lowTIL"
cellType_proportions_minor_pct_n73$highTIL_median[cellType_proportions_minor_pct_n73$TIL > quantile(cellType_proportions_minor_pct_n73$TIL, 0.5)] <- "highTIL"
table(cellType_proportions_minor_pct_n73$highTIL_median)

cellType_proportions_minor_pct_n73_highTIL <- cellType_proportions_minor_pct_n73[cellType_proportions_minor_pct_n73$highTIL_median == "highTIL",]

### Matrix of median values by PAM50 (highTIL from n=73 set)
cellType_proportions_minor_pct_n73_highTIL_median <- data.frame(aggregate(cellType_proportions_minor_pct_n73_highTIL[,9:63], by = list(cellType_proportions_minor_pct_n73_highTIL$PAM50_wCLOW), FUN = "median"))
rownames(cellType_proportions_minor_pct_n73_highTIL_median) <- cellType_proportions_minor_pct_n73_highTIL_median$Group.1
cellType_proportions_minor_pct_n73_highTIL_median$Group.1 <- NULL
cellType_proportions_minor_pct_n73_highTIL_median <- data.frame(t(cellType_proportions_minor_pct_n73_highTIL_median))
cellType_proportions_minor_pct_n73_highTIL_median$All <- colMedians(as.matrix(cellType_proportions_minor_pct_n73_highTIL[,9:63]))

cellType_remove <- c("Tumor_inferCNVpos", "Macrophage_notClassified", "T_cells_notClassified", "B_cells_notClassified",
                     "Endothelial_notClassified", "PVL_notClassified", "Fibroblast_notClassified", "Epithelial_notClassified")

cellType_proportions_minor_pct_n73_highTIL_median <- cellType_proportions_minor_pct_n73_highTIL_median[rownames(cellType_proportions_minor_pct_n73_highTIL_median) %!in% cellType_remove,]

cellType_grouping <- data.frame("minor" = rownames(cellType_proportions_minor_pct_n73_highTIL_median),
                                "major" = c(rep("B/Plasma cells", 3), "Epithelial", rep("Fibroblasts", 4), rep("Myeloid", 3), rep("Endothelial", 4),
                                            rep("Fibroblasts", 2), "Epithelial", rep("Myeloid", 11), "Epithelial", "Myeloid", "T cells", rep("B/Plasma cells", 3), rep("PVL", 5), rep("T cells", 7)))
cellType_grouping$major <- factor(cellType_grouping$major, levels = c("B/Plasma cells", "T cells", "Myeloid", "Fibroblasts", "Endothelial", "PVL", "Epithelial"))
cellType_grouping <- cellType_grouping[order(cellType_grouping$major),]

### calculate statistics using propeller (speckle)
combined_CCA <- readRDS("all_combined_samples_cca_curated.rds", refhook = NULL)
combined_CCA$cellType_minor[combined_CCA@meta.data$cellType_minor == "DCs_conventional"] <- "DCs_conventional_1"
combined_CCA$cellType_minor[combined_CCA@meta.data$cellType_minor == "Macrophage_CLEC10A"] <- "DCs_conventional_2"

table(scRNAseq_metadata$Sample[which(scRNAseq_metadata$n73_filtered == "TRUE")] %in% combined_CCA$sample)
combined_CCA_n73_highTIL <- subset(combined_CCA, sample %in% cellType_proportions_minor_pct_n73_highTIL$Sample)

propeller_asin <- propeller(clusters = combined_CCA_n73_highTIL$cellType_minor,
                            sample = combined_CCA_n73_highTIL$sample,
                            group = combined_CCA_n73_highTIL$PAM50_pseudobulk, transform = "asin")

cellType_grouping$propeller_asin_fdr[cellType_grouping$minor %in% rownames(propeller_asin)[propeller_asin$FDR <= 0.05]] <- "*"

cellType_proportions_minor_pct_n73_highTIL_median <- cellType_proportions_minor_pct_n73_highTIL_median[cellType_grouping$minor,]

annotation <- t(apply(cellType_proportions_minor_pct_n73_highTIL_median, 1, function(x) ifelse(x == max(x), "*", "")))
NS <- cellType_grouping$minor[is.na(cellType_grouping$propeller_asin_fdr) == T]
annotation[NS,] <- c("", "", "", "", "")

row_ha <- rowAnnotation("Major cell type" = cellType_grouping$major,
                        col = list("Major cell type" = c("T cells" = "#8dd3c7", "B/Plasma cells" = '#bebada', "Myeloid" = '#b3de69',
                                                         "Fibroblasts" = '#fb8072', "Endothelial" = '#fdb462', "PVL" = '#ffffb3', "Epithelial" = '#d9d9d9')),
                        annotation_name_side = "top")

# FIGURE 3B - heatmap of minor cell type frequencies by PAM50 in highTIL tumors
hm <- Heatmap(as.matrix(cellType_proportions_minor_pct_n73_highTIL_median), name = "Median\nfrequency",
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

# FIGURE 3C-H: Boxplots of cell type frequencies per sample by PAM50 (highTIL only)
for (var in 9:63) {
  plot <- ggplot(cellType_proportions_minor_pct_n73_highTIL, aes(x = PAM50_wCLOW, y = cellType_proportions_minor_pct_n73_highTIL[,var], fill = PAM50_wCLOW)) +
    geom_boxplot(outlier.shape = NA) + geom_jitter(width = 0.1) + theme_classic2() + NoLegend() +
    scale_fill_manual(values = c("darkblue", "lightblue", "pink", "red")) +
    annotate("text", x = "HER2-E", y = Inf, hjust = 0, vjust = 1,
             label = paste0("p = ", signif(propeller_asin[colnames(cellType_proportions_minor_pct_n73_highTIL[var]), "FDR"], digits = 3))) +
    labs(x = NULL, y = colnames(cellType_proportions_minor_pct_n73_highTIL)[var]) +
    scale_x_discrete(labels = c("LumA", "LumB", "HER2-E", "Basal-like"))
}
