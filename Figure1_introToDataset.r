set.seed(1)
library(Seurat)
library(ggpubr)
library(ComplexHeatmap)
library(ctc)
library(circlize)

# functions
# Median centering gene expression matrix
medianCtr<-function(x){
  annAll <- dimnames(x)
  medians <- apply(x,1,median,na.rm=T)
  x <- t(scale(t(x),center=medians,scale=F))
  dimnames(x) <- annAll
  return(x)
}

SeuratObject <- "human_scrnaseq_132_cca_dataset"
colorBrewer_5 <- c('#e41a1c','#377eb8','#4daf4a','#984ea3', 'grey')
colorBrewer_6 <- c('#e41a1c','#377eb8','#4daf4a','#984ea3','#ff7f00', 'grey')
colorBrewer_7 <- c('#a6cee3','#1f78b4','#b2df8a','#33a02c','#fb9a99','#e31a1c', 'grey')
colorBrewer_9 <- c('#a6cee3','#1f78b4','#b2df8a','#33a02c','#fb9a99','#e31a1c','#fdbf6f','#ff7f00', 'grey')
colorBrewer_15 <- c('#a6cee3','#1f78b4','#b2df8a','#33a02c','#fb9a99','#e31a1c','#fdbf6f','#ff7f00','#cab2d6','#6a3d9a','#ffff99','grey', '#b15928', "gold", "navy", "darkgreen")

combined_CCA <- readRDS("all_combined_samples_cca_curated.rds", refhook = NULL)

cols_cellType_major <- c('#fb8072', '#ffffb3', '#fdb462', '#8dd3c7', '#bebada', '#80b1d3', '#b3de69', '#d9d9d9', '#fccde5')

# rename cellType_major labels
combined_CCA$cellType_major <- as.character(combined_CCA$cellType_major)
combined_CCA$cellType_major[combined_CCA@meta.data$cellType_major == "Tumor_inferCNVpos"] <- "Tumor_cells"
combined_CCA$cellType_major[combined_CCA@meta.data$cellType_major == "Epithelial_inferCNVneg"] <- "Normal_epithelial"

combined_CCA$cellType_major <- factor(combined_CCA$cellType_major, levels = c("Fibroblasts", "PVL", "Endothelial",
                                                                              "T-cells", "B-cells", "Plasmablasts", "Myeloid",
                                                                              "Normal_epithelial", "Tumor_cells"))

# Figure 1B - UMAP of all cells, major cell group annotations
DimPlot(object = combined_CCA, reduction = "umap", label = F, pt.size = 1, group.by = "cellType_major", cols = cols_cellType_major, shuffle = T) + ggtitle(NULL)

### Cell type annotations in 6 major cell groups
# all cell type identities were determined from analysis in 4b_minor_cellType_assignment_part1.r and 4c_minor_cellType_assignment_part2.r

# T cells
combined_Seurat_Tcells_CCA <- readRDS("human_scrnaseq_132_dataset_cca_Tcells_CCA.rds", refhook = NULL)
Tcell_minorLabels <- read.table("human_scrnaseq_132_dataset_cca_Tcells_CCA_cellType_minor_labels.txt", header = T, sep = "\t", check.names = F, row.names = 1)

cellType_minor <- data.frame("barcodes" = colnames(combined_Seurat_Tcells_CCA), "cellType_minor" = combined_Seurat_Tcells_CCA$cellType_major)
cellType_minor$cellType_minor <- as.character(cellType_minor$cellType_minor)
cellType_minor$cellType_minor[cellType_minor$barcodes %in% Tcell_minorLabels$barcode] <- Tcell_minorLabels$cellType_minor

table(colnames(combined_Seurat_Tcells_CCA) == cellType_minor$barcodes)
combined_Seurat_Tcells_CCA$cellType_minor <- cellType_minor$cellType_minor

combined_Seurat_Tcells_CCA$cellType_minor <- factor(combined_Seurat_Tcells_CCA$cellType_minor,
                                                    levels = c("T_cells_CD8_memory", "T_cells_CD8_cytotoxic", "T_cells_CD4_memory", "T_cells_CD4_Tfh", "T_cells_CD4_Treg",
                                                               "T_cells_cycling", "T_cells_innate", "NK_cells", "T_cells_notClassified"))

UMAP_T_NK_cells <- DimPlot(combined_Seurat_Tcells_CCA, reduction = "umap", group.by = "cellType_minor", raster = F, shuffle = T, cols = colorBrewer_9) + ggtitle("T and NK cells")

# B/Plasma cells
combined_Seurat_Bcells_CCA <- readRDS("human_scrnaseq_132_dataset_cca_Bcells_Plasmablasts_CCA.rds", refhook = NULL)
Bcell_minorLabels <- read.table("human_scrnaseq_132_dataset_cca_Bcells_Plasmablasts_CCA_cellType_minor_labels.txt", header = T, sep = "\t", check.names = F, row.names = 1)

cellType_minor <- data.frame("barcodes" = colnames(combined_Seurat_Bcells_CCA), "cellType_minor" = combined_Seurat_Bcells_CCA$cellType_major)
cellType_minor$cellType_minor <- as.character(cellType_minor$cellType_minor)
cellType_minor$cellType_minor[cellType_minor$barcodes %in% Bcell_minorLabels$barcode] <- Bcell_minorLabels$cellType_minor

table(colnames(combined_Seurat_Bcells_CCA) == cellType_minor$barcodes)
combined_Seurat_Bcells_CCA$cellType_minor <- cellType_minor$cellType_minor

combined_Seurat_Bcells_CCA$cellType_minor <- factor(combined_Seurat_Bcells_CCA$cellType_minor,
                                                    levels = c("Plasma_cells_IgG", "Plasma_cells_IgA", "Plasma_cells_IgM",
                                                               "B_cells_naive", "B_cells_memory", "B_cells_cycling", "B_cells_notClassified"))

UMAP_B_Plasma <- DimPlot(combined_Seurat_Bcells_CCA, group.by = "cellType_minor", cols = colorBrewer_7, shuffle = T) + ggtitle("B and Plasma cells")

# Fibroblasts
combined_Seurat_Fibroblasts_CCA <- readRDS("human_scrnaseq_132_dataset_cca_Fibroblasts_CCA.rds", refhook = NULL)
Fibroblast_minorLabels <- read.table("human_scrnaseq_132_dataset_cca_Fibroblast_CCA_cellType_minor_labels.txt", header = T, sep = "\t", check.names = F, row.names = 1)

cellType_minor <- data.frame("barcodes" = colnames(combined_Seurat_Fibroblasts_CCA), "cellType_minor" = combined_Seurat_Fibroblasts_CCA$cellType_major)
cellType_minor$cellType_minor <- as.character(cellType_minor$cellType_minor)
cellType_minor$cellType_minor[cellType_minor$barcodes %in% Fibroblast_minorLabels$barcode] <- Fibroblast_minorLabels$cellType_minor

table(colnames(combined_Seurat_Fibroblasts_CCA) == cellType_minor$barcodes)
combined_Seurat_Fibroblasts_CCA$cellType_minor <- cellType_minor$cellType_minor

UMAP_Fibroblasts <- DimPlot(combined_Seurat_Fibroblasts_CCA, reduction = "umap", group.by = "cellType_minor", shuffle = T, cols = colorBrewer_7) + ggtitle("Fibroblasts")

# Endothelial cells
combined_Seurat_Endothelial_CCA <- readRDS("human_scrnaseq_132_dataset_cca_Endothelial_CCA.rds", refhook = NULL)
Endothelial_minorLabels <- read.table("human_scrnaseq_132_dataset_cca_Endothelial_CCA_cellType_minor_labels.txt", header = T, sep = "\t", check.names = F, row.names = 1)

cellType_minor <- data.frame("barcodes" = colnames(combined_Seurat_Endothelial_CCA), "cellType_minor" = combined_Seurat_Endothelial_CCA$cellType_major)
cellType_minor$cellType_minor <- as.character(cellType_minor$cellType_minor)
cellType_minor$cellType_minor[cellType_minor$barcodes %in% Endothelial_minorLabels$barcode] <- Endothelial_minorLabels$cellType_minor

table(colnames(combined_Seurat_Endothelial_CCA) == cellType_minor$barcodes)
combined_Seurat_Endothelial_CCA$cellType_minor <- cellType_minor$cellType_minor

combined_Seurat_Endothelial_CCA$cellType_minor <- factor(combined_Seurat_Endothelial_CCA$cellType_minor,
                                                         levels = c("Endothelial_HMOX1", "Endothelial_stalk", "Endothelial_tip", "Endothelial_lymphatic", "Endothelial_notClassified"))

UMAP_Endothelial <- DimPlot(combined_Seurat_Endothelial_CCA, reduction = "umap", group.by = "cellType_minor", shuffle = T, cols = colorBrewer_5) + ggtitle("Endothelial cells")

# PVL cells
combined_Seurat_PVL_CCA <- readRDS("human_scrnaseq_132_dataset_cca_PVL_CCA.rds", refhook = NULL)
PVL_minorLabels <- read.table("human_scrnaseq_132_dataset_cca_PVL_CCA_cellType_minor_labels.txt", header = T, sep = "\t", check.names = F, row.names = 1)

cellType_minor <- data.frame("barcodes" = colnames(combined_Seurat_PVL_CCA), "cellType_minor" = combined_Seurat_PVL_CCA$cellType_major)
cellType_minor$cellType_minor <- as.character(cellType_minor$cellType_minor)
cellType_minor$cellType_minor[cellType_minor$barcodes %in% PVL_minorLabels$barcode] <- PVL_minorLabels$cellType_minor

table(colnames(combined_Seurat_PVL_CCA) == cellType_minor$barcodes)
combined_Seurat_PVL_CCA$cellType_minor <- cellType_minor$cellType_minor

combined_Seurat_PVL_CCA$cellType_minor <- factor(combined_Seurat_PVL_CCA$cellType_minor,
                                                 levels = c("PVL_HMOX1", "PVL_immature", "PVL_intermediate", "PVL_differentiated","PVL_cycling", "PVL_notClassified"))

UMAP_PVL <- DimPlot(combined_Seurat_PVL_CCA, reduction = "umap", group.by = "cellType_minor", shuffle = T, cols = colorBrewer_6) + ggtitle("PVL cells")

# Myeloid cells
combined_Seurat_Myeloid_CCA <- readRDS("human_scrnaseq_132_dataset_cca_Myeloid_CCA.rds", refhook = NULL)
Myeloid_minorLabels <- read.table("human_scrnaseq_132_dataset_cca_Myeloid_CCA_cellType_minor_labels.txt", header = T, sep = "\t", check.names = F, row.names = 1)
Mac_Mono_minorLabels <- read.table("human_scrnaseq_132_dataset_cca_Mac_Mono_CCA_cellType_minor_labels.txt", header = T, sep = "\t", check.names = F, row.names = 1)

cellType_minor <- data.frame("barcodes" = colnames(combined_Seurat_Myeloid_CCA), "cellType_minor" = combined_Seurat_Myeloid_CCA$cellType_major)
cellType_minor$cellType_minor <- as.character(cellType_minor$cellType_minor)
cellType_minor$cellType_minor[cellType_minor$barcodes %in% Myeloid_minorLabels$barcode] <- Myeloid_minorLabels$cellType_minor
cellType_minor$cellType_minor[cellType_minor$barcodes %in% Mac_Mono_minorLabels$barcode] <- Mac_Mono_minorLabels$cellType_minor
cellType_minor$cellType_minor[cellType_minor$cellType_minor == "Macrophage_CLEC10A"] <- "DCs_conventional_2"
cellType_minor$cellType_minor[cellType_minor$cellType_minor == "DCs_conventional"] <- "DCs_conventional_1"

table(colnames(combined_Seurat_Myeloid_CCA) == cellType_minor$barcodes)
combined_Seurat_Myeloid_CCA$cellType_minor <- cellType_minor$cellType_minor

combined_Seurat_Myeloid_CCA$cellType_minor <- factor(combined_Seurat_Myeloid_CCA$cellType_minor,
                                                     levels = c("Macrophage_APOE", "Macrophage_IFN", "Macrophage_CCR7", "Macrophage_SPP1", "Macrophage_TREM2",
                                                                "Macrophage_cycling", "Macrophage_FOLR2", "Macrophage_FABP5", "Macrophage_Metallothionein",
                                                                "Macrophage_Mono_derived", "Monocytes", "Macrophage_notClassified",
                                                                "DCs_conventional_1", "DCs_conventional_2", "DCs_plasmacytoid", "Mast_cells"))

UMAP_Myeloid <- DimPlot(combined_Seurat_Myeloid_CCA, reduction = "umap", group.by = "cellType_minor", shuffle = T, cols = colorBrewer_15) + ggtitle("Myeloid cells")

# Figure 1C - minor cell types
ggarrange(UMAP_T_NK_cells, UMAP_B_Plasma, UMAP_Myeloid, UMAP_Fibroblasts, UMAP_Endothelial, UMAP_PVL)

# Figure 1E - tumor cell pseudobulk intrinsic cluster
pseudo_metadata <- read.table("Hs_scRNAseq_TME_manuscript/S_Tables_manuscript/S_Table_scRNAseq_metadata_bySample.txt", header = T, sep = "\t", check.names = F)
pseudo_metadata_n73 <- pseudo_metadata[is.na(pseudo_metadata$n73_filtered) == F,]

pseudo_tumorCell <- read.table("pseudo_combined_tumorCells_UQN_log2_dwdadj.txt", header = T, sep = "\t", row.names = 1, check.names = F)
colnames(pseudo_tumorCell) <- gsub("g", "", colnames(pseudo_tumorCell))
colnames(pseudo_tumorCell) <- gsub("\\.", "_", colnames(pseudo_tumorCell))

table(pseudo_metadata_n73$Sample %in% colnames(pseudo_tumorCell)) ### should be all TRUE n=73
pseudo_tumorCell_n73 <- pseudo_tumorCell[,colnames(pseudo_tumorCell) %in% pseudo_metadata_n73$Sample]
pseudo_tumorCell_n73 <- scale(pseudo_tumorCell_n73)
pseudo_tumorCell_n73 <- medianCtr(pseudo_tumorCell_n73)

intrinsic <- read.table("Human intrinisic wMouseID.txt", header = T, sep = "\t", check.names = F)
pseudo_tumorCell_n73_intrinsic <- pseudo_tumorCell_n73[rownames(pseudo_tumorCell_n73) %in% intrinsic$Name,]
dim(pseudo_tumorCell_n73_intrinsic)
## intrinsic cluster exported and performed hierarchical clustering in Cluster3.0 (centered correlation, centroid linkage); .atr and .gtr files then uploaded to manuscript file directory

pseudo_metadata_n73 <- pseudo_metadata_n73[match(colnames(pseudo_tumorCell_n73_intrinsic), pseudo_metadata_n73$Sample),]
pseudo_metadata_n73$Study[pseudo_metadata_n73$Study == "Swarbrick"] <- "Wu"
pseudo_metadata_n73$Study[pseudo_metadata_n73$Study == "Visvader"] <- "Pal"

column_ha <- HeatmapAnnotation("Study" = pseudo_metadata_n73$Study,
                               "Clinical subtype" = pseudo_metadata_n73$`Clinical Subtype`,
                               "PAM50 subtype" = pseudo_metadata_n73$PAM50_wCLOW,
                               col = list("Clinical subtype" = c("HR+/HER2-" = "blue", "HER2+" = "hotpink", "TNBC" = "red"),
                                          "PAM50 subtype" = c("LumA" = "darkblue", "LumB" = "lightblue", "HER2-E" = "pink", "Basal-like" = "red"),
                                          "Study" = c("Wu" = '#7fc97f', "Pal" = '#beaed4', "Bassez" = '#fdc086', "Regner" = '#ffff99')))

cluster_file <- "pseudo_combined_tumorCells_UQN_log2_dwdadj_n73_colstd_medctr_intrinsic"
my_cluster_columns <- xcluster2r(file = paste0(cluster_file, ".atr"), distance = "pearson", labels = FALSE, fast = FALSE, clean = TRUE, dec='.')
my_cluster_rows <- xcluster2r(file = paste0(cluster_file, ".gtr"), distance = "pearson", labels = FALSE, fast = FALSE, clean = TRUE, dec='.')

#draw heatmap
hm <- Heatmap(pseudo_tumorCell_n73_intrinsic, name = "Gene expression",
              show_column_names = F, show_row_names = F,
              top_annotation = column_ha,
              row_title = "genes", column_title = "samples",
              row_names_gp = gpar(fontsize = 8, fontface = "bold"),
              column_names_gp = gpar(fontsize = 8, fontface = "bold"),
              column_title_side = "bottom",
              cluster_rows = my_cluster_rows, cluster_columns = my_cluster_columns,
              col = colorRamp2(breaks = c(-1,0,1), c("green","black", "red")),
              row_dend_reorder = TRUE, column_dend_reorder = TRUE,
              use_raster = F)
