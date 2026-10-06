set.seed(1)

library(Seurat)
library(ggplot2)
library(ggpubr)

SeuratObject <- "human_scrnaseq_132_cca_dataset"
colorBrewer_9 <- c('#a6cee3','#1f78b4','#b2df8a','#33a02c','#fb9a99','#e31a1c','#fdbf6f','#ff7f00','#cab2d6')
PAM50 <- c("darkblue", "lightblue", "pink", "red", "gold", "green", "black")

combined_CCA <- readRDS("all_combined_samples_cca_dataset.rds", refhook = NULL)

### Add/format metadata (inferCNV, subtypes, SingleR, etc...)
PAM50_metadata <- read.table("all_scRNAseq_samples_annotations_updated_w_CLOW.txt", header = T, sep = "\t", check.names = F, row.names = 1)
PAM50_metadata$Sample <- gsub("-", "_", PAM50_metadata$Sample)
PAM50_metadata$PAM50_Call_w_Clow_250210 <- PAM50_metadata$PAM50_updated
PAM50_metadata$PAM50_Call_w_Clow_250210[PAM50_metadata$PAM50_Call_w_Clow == "CLOW"] <- "CLOW"

# PAM50
combined_CCA$PAM50_pseudobulk <- ""
for (var in 1:nrow(PAM50_metadata)) {
  ptID <- PAM50_metadata$Sample[var]
  combined_CCA@meta.data[combined_CCA@meta.data$sample == ptID, "PAM50_pseudobulk"] <- PAM50_metadata$PAM50_Call_w_Clow_250210[var]
}
combined_CCA$PAM50_pseudobulk <- factor(combined_CCA$PAM50_pseudobulk, levels = c("LumA", "LumB", "Her2",
                                                                                  "Basal", "CLOW", "Normal", "True Normal"))

# Zhao clinical group
combined_CCA$Zhao_clinical_group <- ""
for (var in 1:nrow(PAM50_metadata)) {
  ptID <- PAM50_metadata$Sample[var]
  combined_CCA@meta.data[combined_CCA@meta.data$sample == ptID, "Zhao_clinical_group"] <- PAM50_metadata$`Zhao Subtype`[var]
}
combined_CCA$Zhao_clinical_group <- factor(combined_CCA$Zhao_clinical_group,
                                              levels = c("ERpos_HER2neg", "HER2pos_ERpos", "HER2pos_ERneg",
                                                         "TNBC", "True normal"))

# Clinical subtype
combined_CCA$clinical_subtype <- ""
for (var in 1:nrow(PAM50_metadata)) {
  ptID <- PAM50_metadata$Sample[var]
  combined_CCA@meta.data[combined_CCA@meta.data$sample == ptID, "clinical_subtype"] <- PAM50_metadata$`Clinical Subtype`[var]
}
combined_CCA$clinical_subtype <- factor(combined_CCA$clinical_subtype, levels = c("HR+/HER2-", "HER2+",
                                                                                        "TNBC", "True normal"))

# InferCNV
inferCNV_pos_Wu <- readRDS("wu_inferCNV_pos_merged.rds", refhook = NULL)
inferCNV_pos_Wu_cellIDs <- colnames(inferCNV_pos_Wu)
inferCNV_pos_Wu_cellIDs <- paste0(inferCNV_pos_Wu_cellIDs, "_2")

inferCNV_pos_Visvader <- readRDS("vis_inferCNV_pos_merged.rds", refhook = NULL)
inferCNV_pos_Visvader_cellIDs <- colnames(inferCNV_pos_Visvader)
inferCNV_pos_Visvader_cellIDs <- paste0(inferCNV_pos_Visvader_cellIDs, "_3")

inferCNV_pos_Bassez <- readRDS("bassez_inferCNV_pos_merged.rds", refhook = NULL)
inferCNV_pos_Bassez_cellIDs <- colnames(inferCNV_pos_Bassez)
inferCNV_pos_Bassez_cellIDs <- paste0(inferCNV_pos_Bassez_cellIDs, "_4")

inferCNV_pos_Regner <- readRDS("regner_inferCNV_pos_merged.rds", refhook = NULL)
inferCNV_pos_Regner_cellIDs <- colnames(inferCNV_pos_Regner)
inferCNV_pos_Regner_cellIDs <- paste0(inferCNV_pos_Regner_cellIDs, "_1")

length(intersect(inferCNV_pos_Wu_cellIDs, colnames(subset(combined_CCA, dataset == "Wu")))) == length(inferCNV_pos_Wu_cellIDs)
length(intersect(inferCNV_pos_Visvader_cellIDs, colnames(subset(combined_CCA, dataset == "Visvader")))) == length(inferCNV_pos_Visvader_cellIDs)
length(intersect(inferCNV_pos_Bassez_cellIDs, colnames(subset(combined_CCA, dataset == "Bassez")))) == length(inferCNV_pos_Bassez_cellIDs)
length(intersect(inferCNV_pos_Regner_cellIDs, colnames(subset(combined_CCA, dataset == "Regner")))) == length(inferCNV_pos_Regner_cellIDs)

inferCNV_pos_cellIDs <- c(inferCNV_pos_Wu_cellIDs, inferCNV_pos_Visvader_cellIDs,
                          inferCNV_pos_Bassez_cellIDs, inferCNV_pos_Regner_cellIDs)

inferCNV_call <- data.frame(cellIDs = colnames(combined_CCA), inferCNV = "Negative")
inferCNV_call[inferCNV_call$cellIDs %in% inferCNV_pos_cellIDs, "inferCNV"] <- "Positive"
inferCNV_call <- inferCNV_call[match(colnames(combined_CCA), inferCNV_call$cellIDs),]
table(inferCNV_call$cellIDs == colnames(combined_CCA))
combined_CCA$inferCNV <- inferCNV_call$inferCNV

rm(inferCNV_pos_Wu, inferCNV_pos_Visvader, inferCNV_pos_Bassez, inferCNV_pos_Regner)
rm(inferCNV_pos_Wu_cellIDs, inferCNV_pos_Visvader_cellIDs, inferCNV_pos_Bassez_cellIDs, inferCNV_pos_Regner_cellIDs)
rm(var, ptID)

# SingleR
combined_CCA$singleR <- combined_CCA$celltypeLabel
combined_CCA$celltypeLabel <- NULL

# Percent mitochondria
combined_CCA <- JoinLayers(combined_CCA, assay = "RNA")
combined_CCA[["percent.mt"]] <- PercentageFeatureSet(combined_CCA, pattern = "^MT-", assay = "RNA")

#UMAP by clusters res = 0.3
DimPlot(object = combined_CCA, reduction = "umap", label = T, pt.size = 1, repel = T, group.by = "integrated_snn_res.0.3") + NoLegend() +
  ggtitle(paste0(SeuratObject, ", res = 0.3"))

#UMAP by clusters res = 0.1
DimPlot(object = combined_CCA, reduction = "umap", label = T, pt.size = 1, repel = T, group.by = "integrated_snn_res.0.1") + NoLegend() +
  ggtitle(paste0(SeuratObject, ", res = 0.1"))

#UMAP by patient ID
DimPlot(object = combined_CCA, reduction = "umap", label = F, pt.size = 1, group.by = "sample") + NoLegend() +
  ggtitle(paste0(SeuratObject, ", patient ID"))

#UMAP by inferCNV
DimPlot(object = combined_CCA, reduction = "umap", label = F, pt.size = 1, group.by = "inferCNV") +
  ggtitle(paste0(SeuratObject, ", inferCNV"))

#UMAP by SingleR
DimPlot(object = combined_CCA, reduction = "umap", label = F, pt.size = 1, repel = T, label.size = 6, group.by = "singleR") +
  ggtitle(paste0(SeuratObject, ", SingleR"))

#UMAP by clinical subtype
DimPlot(object = combined_CCA, reduction = "umap", label = F, pt.size = 1, repel = T, label.size = 6,
        group.by = "clinical_subtype", cols = c("blue", "hotpink", "red", "black")) +
  ggtitle(paste0(SeuratObject, ", clinical subtype"))

#UMAP by PAM50
DimPlot(object = combined_CCA, reduction = "umap", label = F, pt.size = 1, repel = T, label.size = 6, group.by = "PAM50_pseudobulk", cols = PAM50) +
  ggtitle(paste0(SeuratObject, ", PAM50 pseudobulk"))

#UMAP by dataset
DimPlot(object = combined_CCA, reduction = "umap", label = F, pt.size = 1, group.by = "dataset") +
  ggtitle(paste0(SeuratObject, ", dataset"))

### Feature plots of major cell type markers
epithelial_markers_ft_plot <- FeaturePlot(object = combined_CCA, order = TRUE,
                                          features = c("KRT5", "KRT8", "KRT14", "KRT17", "KRT18",
                                                       "EPCAM", "CDH1", "CLDN3", "CLDN4", "CLDN7"),
                                          pt.size = 1, ncol = 5, raster = T)

stromal_markers_ft_plot <- FeaturePlot(object = combined_CCA, order = TRUE,
                                       features = c("PDGFRA", "PDGFRB", "ACTA2", "COL1A1",
                                                    "MCAM", "PECAM1", "CD34", "VWF"),
                                       pt.size = 1, ncol = 4, raster = T)

immune_markers_ft_plot <- FeaturePlot(object = combined_CCA, order = TRUE,
                                      features = c("PTPRC", "CD3D", "CD8A", "CD4", "FOXP3",
                                                   "CD19","MS4A1", "HLA-DRA", "CD68", "ITGAM"),
                                      pt.size = 1, ncol = 5, raster = T)
rm(epithelial_markers_ft_plot, immune_markers_ft_plot, stromal_markers_ft_plot)


### Assign inferCNVpos_tumor cells
combined_CCA_inferCNVpos <- subset(combined_CCA, inferCNV == "Positive" & clinical_subtype != "True normal")

combined_CCA_inferCNVpos <- FindVariableFeatures(combined_CCA_inferCNVpos, selection.method = "vst")
combined_CCA_inferCNVpos <- ScaleData(combined_CCA_inferCNVpos, verbose = FALSE)
combined_CCA_inferCNVpos <- RunPCA(combined_CCA_inferCNVpos, npcs = 50, verbose = FALSE)
combined_CCA_inferCNVpos <- FindNeighbors(combined_CCA_inferCNVpos, reduction = "pca", dims = 1:50)
combined_CCA_inferCNVpos <- FindClusters(combined_CCA_inferCNVpos, resolution = 0.3)
combined_CCA_inferCNVpos <- FindClusters(combined_CCA_inferCNVpos, resolution = 0.5)
combined_CCA_inferCNVpos <- RunUMAP(combined_CCA_inferCNVpos, dims = 1:50)

#UMAP by clusters res = 0.3
DimPlot(object = combined_CCA_inferCNVpos, reduction = "umap", label = T, pt.size = 1, repel = T, group.by = "integrated_snn_res.0.3") + NoLegend() +
  ggtitle(paste0(SeuratObject, "\ninferCNV+, res = 0.3"))

#UMAP by clusters res = 0.5
DimPlot(object = combined_CCA_inferCNVpos, reduction = "umap", label = T, pt.size = 1, repel = T, group.by = "integrated_snn_res.0.5") + NoLegend() +
  ggtitle(paste0(SeuratObject, "\ninferCNV+, res = 0.5"))

#UMAP by SingleR
DimPlot(object = combined_CCA_inferCNVpos, reduction = "umap", label = F, pt.size = 1, repel = T, label.size = 6, group.by = "singleR") +
  ggtitle(paste0(SeuratObject, "\ninferCNV+, SingleR"))

#UMAP by patient ID
DimPlot(object = combined_CCA_inferCNVpos, reduction = "umap", label = F, pt.size = 1, group.by = "sample") + NoLegend() +
  ggtitle(paste0(SeuratObject, "\ninferCNV+, patient ID"))

#UMAP by PAM50
DimPlot(object = combined_CCA_inferCNVpos, reduction = "umap", label = F, pt.size = 1, group.by = "PAM50_pseudobulk", cols = PAM50) +
  ggtitle(paste0(SeuratObject, "\ninferCNV+, PAM50_pseudobulk"))

#Tables by cluster
write.table(table(combined_CCA_inferCNVpos$integrated_snn_res.0.3, combined_CCA_inferCNVpos$singleR),
            paste0(SeuratObject, "_inferCNVpos", "_singleR_v_cluster_res0.3.txt"), col.names = NA, sep = "\t", quote = F)

write.table(table(combined_CCA_inferCNVpos$integrated_snn_res.0.5, combined_CCA_inferCNVpos$singleR),
            paste0(SeuratObject, "_inferCNVpos", "_singleR_v_cluster_res0.5.txt"), col.names = NA, sep = "\t", quote = F)

write.table(table(combined_CCA_inferCNVpos$integrated_snn_res.0.3, combined_CCA_inferCNVpos$sample),
            paste0(SeuratObject, "_inferCNVpos", "_ptID_v_cluster_res0.3.txt"), col.names = NA, sep = "\t", quote = F)

write.table(table(combined_CCA_inferCNVpos$integrated_snn_res.0.5, combined_CCA_inferCNVpos$sample),
            paste0(SeuratObject, "_inferCNVpos", "_ptID_v_cluster_res0.5.txt"), col.names = NA, sep = "\t", quote = F)

### Feature plots of major cell type markers
epithelial_markers_ft_plot <- FeaturePlot(object = combined_CCA_inferCNVpos, order = TRUE,
                                          features = c("KRT5", "KRT8", "KRT14", "KRT17", "KRT18",
                                                       "EPCAM", "CDH1", "CLDN3", "CLDN4", "CLDN7"),
                                          pt.size = 1, ncol = 5, raster = T)

stromal_markers_ft_plot <- FeaturePlot(object = combined_CCA_inferCNVpos, order = TRUE,
                                       features = c("PDGFRA", "PDGFRB", "ACTA2", "COL1A1",
                                                    "MCAM", "PECAM1", "CD34", "VWF"),
                                       pt.size = 1, ncol = 4, raster = T)

immune_markers_ft_plot <- FeaturePlot(object = combined_CCA_inferCNVpos, order = TRUE,
                                      features = c("PTPRC", "CD3D", "CD8A", "CD4", "FOXP3",
                                                   "CD19","MS4A1", "HLA-DRA", "CD68", "ITGAM"),
                                      pt.size = 1, ncol = 5, raster = T)
rm(epithelial_markers_ft_plot, immune_markers_ft_plot, stromal_markers_ft_plot)

### Tumor cells only Seurat object
non_tumor_clusters <- c("0", "1", "2", "3", "5", "13",
                        "17", "30", "40", "45", "48", "50")

`%!in%` = Negate(`%in%`)
combined_CCA_tumorCells <- subset(combined_CCA_inferCNVpos, seurat_clusters %!in% non_tumor_clusters)

combined_CCA_tumorCells <- FindVariableFeatures(combined_CCA_tumorCells, selection.method = "vst")
combined_CCA_tumorCells <- ScaleData(combined_CCA_tumorCells, verbose = FALSE)
combined_CCA_tumorCells <- RunPCA(combined_CCA_tumorCells, npcs = 50, verbose = FALSE)
combined_CCA_tumorCells <- FindNeighbors(combined_CCA_tumorCells, reduction = "pca", dims = 1:50)
combined_CCA_tumorCells <- FindClusters(combined_CCA_tumorCells, resolution = 0.3)
combined_CCA_tumorCells <- RunUMAP(combined_CCA_tumorCells, dims = 1:50)

#UMAP by clusters res = 0.3
DimPlot(object = combined_CCA_tumorCells, reduction = "umap", label = T, pt.size = 1, repel = T) + NoLegend() +
  ggtitle(paste0(SeuratObject, "\ninferCNV+ tumor cells, res = 0.3"))

#UMAP by patient ID
DimPlot(object = combined_CCA_tumorCells, reduction = "umap", label = F, pt.size = 1, group.by = "sample") + NoLegend() +
  ggtitle(paste0(SeuratObject, "\ninferCNV+ tumor cells, patient ID"))

#UMAP by singleR
DimPlot(object = combined_CCA_tumorCells, reduction = "umap", label = F, pt.size = 1, repel = T, label.size = 6, group.by = "singleR") +
  ggtitle(paste0(SeuratObject, "\ninferCNV+ tumor cells, SingleR"))

#UMAP by clinical subtype
DimPlot(object = combined_CCA_tumorCells, reduction = "umap", label = F, pt.size = 1, repel = T, label.size = 6,
        group.by = "clinical_subtype", cols = c("blue", "hotpink", "red", "black")) +
  ggtitle(paste0(SeuratObject, "\ninferCNV+ tumor cells, clinical subtype"))

#UMAP by PAM50
DimPlot(object = combined_CCA_tumorCells, reduction = "umap", label = F, pt.size = 1, repel = T, label.size = 6, group.by = "PAM50_pseudobulk", cols = PAM50) +
  ggtitle(paste0(SeuratObject, "\ninferCNV+ tumor cells, PAM50 pseudobulk"))

#UMAP by dataset
DimPlot(object = combined_CCA_tumorCells, reduction = "umap", label = F, pt.size = 1, group.by = "dataset") +
  ggtitle(paste0(SeuratObject, "\ninferCNV+ tumor cells, dataset"))

### Feature plots of major cell type markers
epithelial_markers_ft_plot <- FeaturePlot(object = combined_CCA_tumorCells, order = TRUE,
                                          features = c("KRT5", "KRT8", "KRT14", "KRT17", "KRT18",
                                                       "EPCAM", "CDH1", "CLDN3", "CLDN4", "CLDN7"),
                                          pt.size = 1, ncol = 5, raster = T)

stromal_markers_ft_plot <- FeaturePlot(object = combined_CCA_tumorCells, order = TRUE,
                                       features = c("PDGFRA", "PDGFRB", "ACTA2", "COL1A1",
                                                    "MCAM", "PECAM1", "CD34", "VWF"),
                                       pt.size = 1, ncol = 4, raster = T)

immune_markers_ft_plot <- FeaturePlot(object = combined_CCA_tumorCells, order = TRUE,
                                      features = c("PTPRC", "CD3D", "CD8A", "CD4", "FOXP3",
                                                   "CD19","MS4A1", "HLA-DRA", "CD68", "ITGAM"),
                                      pt.size = 1, ncol = 5, raster = T)
rm(epithelial_markers_ft_plot, immune_markers_ft_plot, stromal_markers_ft_plot)

### Add cell identity by cluster
combined_CCA$cellType_major <- ""
combined_CCA@meta.data$cellType_major[combined_CCA@meta.data$integrated_snn_res.0.1 == "0"] <- "T-cells"
combined_CCA@meta.data$cellType_major[combined_CCA@meta.data$integrated_snn_res.0.1 == "1"] <- "Epithelial"
combined_CCA@meta.data$cellType_major[combined_CCA@meta.data$integrated_snn_res.0.1 == "2"] <- "Fibroblasts"
combined_CCA@meta.data$cellType_major[combined_CCA@meta.data$integrated_snn_res.0.1 == "3"] <- "Myeloid"
combined_CCA@meta.data$cellType_major[combined_CCA@meta.data$integrated_snn_res.0.1 == "4"] <- "Endothelial"
combined_CCA@meta.data$cellType_major[combined_CCA@meta.data$integrated_snn_res.0.1 == "5"] <- "Epithelial"
combined_CCA@meta.data$cellType_major[combined_CCA@meta.data$integrated_snn_res.0.1 == "6"] <- "PVL"
combined_CCA@meta.data$cellType_major[combined_CCA@meta.data$integrated_snn_res.0.1 == "7"] <- "Epithelial"
combined_CCA@meta.data$cellType_major[combined_CCA@meta.data$integrated_snn_res.0.1 == "8"] <- "Epithelial"
combined_CCA@meta.data$cellType_major[combined_CCA@meta.data$integrated_snn_res.0.1 == "9"] <- "Epithelial"
combined_CCA@meta.data$cellType_major[combined_CCA@meta.data$integrated_snn_res.0.1 == "10"] <- "Epithelial"
combined_CCA@meta.data$cellType_major[combined_CCA@meta.data$integrated_snn_res.0.1 == "11"] <- "B-cells"
combined_CCA@meta.data$cellType_major[combined_CCA@meta.data$integrated_snn_res.0.1 == "12"] <- "Plasmablasts"
combined_CCA@meta.data$cellType_major[combined_CCA@meta.data$integrated_snn_res.0.1 == "13"] <- "Epithelial"
combined_CCA@meta.data$cellType_major[combined_CCA@meta.data$integrated_snn_res.0.1 == "14"] <- "Epithelial"
combined_CCA@meta.data$cellType_major[combined_CCA@meta.data$integrated_snn_res.0.1 == "15"] <- "Epithelial"
combined_CCA@meta.data$cellType_major[combined_CCA@meta.data$integrated_snn_res.0.1 == "16"] <- "Epithelial"
combined_CCA@meta.data$cellType_major[combined_CCA@meta.data$integrated_snn_res.0.1 == "17"] <- "Epithelial"
combined_CCA@meta.data$cellType_major[combined_CCA@meta.data$integrated_snn_res.0.1 == "18"] <- "T-cells"
combined_CCA@meta.data$cellType_major[combined_CCA@meta.data$integrated_snn_res.0.1 == "19"] <- "Epithelial"
combined_CCA@meta.data$cellType_major[combined_CCA@meta.data$integrated_snn_res.0.1 == "20"] <- "Myeloid"
combined_CCA@meta.data$cellType_major[combined_CCA@meta.data$integrated_snn_res.0.1 == "21"] <- "Epithelial"

combined_CCA@meta.data$cellType_major[combined_CCA@meta.data$integrated_snn_res.0.3 == "32"] <- "Myeloid"

### Add tumor cell identity to combined_CCA
combined_CCA@meta.data$cellType_major[colnames(combined_CCA) %in% colnames(combined_CCA_tumorCells)] <- "Tumor_inferCNVpos"
combined_CCA@meta.data$cellType_major[combined_CCA@meta.data$cellType_major == "Epithelial"] <- "Epithelial_inferCNVneg"

combined_CCA$integrated_snn_res.0.1 <- factor(combined_CCA$integrated_snn_res.0.1, levels = c(as.character(0:21)))
combined_CCA$integrated_snn_res.0.3 <- factor(combined_CCA$integrated_snn_res.0.3, levels = c(as.character(0:32)))

combined_CCA$cellType_major <- factor(combined_CCA$cellType_major, levels = c("T-cells", "B-cells", "Plasmablasts", "Myeloid",
                                                                              "Fibroblasts", "PVL", "Endothelial",
                                                                              "Epithelial_inferCNVneg", "Tumor_inferCNVpos"))

cellType_major_freq <- data.frame(table(combined_CCA$integrated_snn_res.0.1, combined_CCA$cellType_major))
colnames(cellType_major_freq) <- c("Cluster", "cellType_major", "Frequency")
ggplot(cellType_major_freq, aes(x = Cluster, y = Frequency, fill = cellType_major)) +
  geom_bar(position = "fill", stat = "identity") + theme_classic2() + labs(x = "Cluster res = 0.1") +
  scale_fill_manual(values = colorBrewer_9)

# UMAP by cellType_major
DimPlot(object = combined_CCA, reduction = "umap", label = F, pt.size = 1, repel = T, label.size = 6, group.by = "cellType_major", cols = colorBrewer_9) +
  ggtitle(paste0(SeuratObject, ", cellType_major"))

# Write table of cell types by patient ID
write.table(table(combined_CCA$cellType_major, combined_CCA$sample),
            paste0(SeuratObject, "_cellType_major_by_ptID.txt"), col.names = NA, sep = "\t", quote = F)

### Add minor cell type assignments - determined in 4c_minor_cellType_assignment_part2.r
Tcell_minorLabels <- read.table("human_scrnaseq_132_dataset_cca_Tcells_CCA_cellType_minor_labels.txt", header = T, sep = "\t", check.names = F, row.names = 1)
Myeloid_minorLabels <- read.table("human_scrnaseq_132_dataset_cca_Myeloid_CCA_cellType_minor_labels.txt", header = T, sep = "\t", check.names = F, row.names = 1)
Bcell_minorLabels <- read.table("human_scrnaseq_132_dataset_cca_Bcells_Plasmablasts_CCA_cellType_minor_labels.txt", header = T, sep = "\t", check.names = F, row.names = 1)
Epithelial_minorLabels <- read.table("human_scrnaseq_132_dataset_cca_Epithelial_CCA_cellType_minor_labels.txt", header = T, sep = "\t", check.names = F, row.names = 1)
Fibroblasts_minorLabels <- read.table("human_scrnaseq_132_dataset_cca_Fibroblast_CCA_cellType_minor_labels.txt", header = T, sep = "\t", check.names = F, row.names = 1)
Mac_Mono_minorLabels <- read.table("human_scrnaseq_132_dataset_cca_Mac_Mono_CCA_cellType_minor_labels.txt", header = T, sep = "\t", check.names = F, row.names = 1)
PVL_minorLabels <- read.table("human_scrnaseq_132_dataset_cca_PVL_CCA_cellType_minor_labels.txt", header = T, sep = "\t", check.names = F, row.names = 1)
Endothelial_minorLabels <- read.table("human_scrnaseq_132_dataset_cca_Endothelial_CCA_cellType_minor_labels.txt", header = T, sep = "\t", check.names = F, row.names = 1)

cellType_minor <- data.frame("barcodes" = colnames(combined_CCA), "cellType_minor" = combined_CCA$cellType_major)
cellType_minor$cellType_minor <- as.character(cellType_minor$cellType_minor)
cellType_minor$cellType_minor[cellType_minor$barcodes %in% Tcell_minorLabels$barcode] <- Tcell_minorLabels$cellType_minor
cellType_minor$cellType_minor[cellType_minor$barcodes %in% Myeloid_minorLabels$barcode] <- Myeloid_minorLabels$cellType_minor
cellType_minor$cellType_minor[cellType_minor$barcodes %in% Bcell_minorLabels$barcode] <- Bcell_minorLabels$cellType_minor
cellType_minor$cellType_minor[cellType_minor$barcodes %in% Epithelial_minorLabels$barcode] <- Epithelial_minorLabels$cellType_minor
cellType_minor$cellType_minor[cellType_minor$barcodes %in% Fibroblasts_minorLabels$barcode] <- Fibroblasts_minorLabels$cellType_minor
cellType_minor$cellType_minor[cellType_minor$barcodes %in% Mac_Mono_minorLabels$barcode] <- Mac_Mono_minorLabels$cellType_minor
cellType_minor$cellType_minor[cellType_minor$barcodes %in% PVL_minorLabels$barcode] <- PVL_minorLabels$cellType_minor
cellType_minor$cellType_minor[cellType_minor$barcodes %in% Endothelial_minorLabels$barcode] <- Endothelial_minorLabels$cellType_minor

table(colnames(combined_CCA) == cellType_minor$barcodes)
combined_CCA$cellType_minor <- cellType_minor$cellType_minor

DimPlot(combined_CCA, reduction = "umap", group.by = "cellType_minor")

### Save RDS file
saveRDS(combined_CCA, "all_combined_samples_cca_curated.rds", refhook = NULL)
