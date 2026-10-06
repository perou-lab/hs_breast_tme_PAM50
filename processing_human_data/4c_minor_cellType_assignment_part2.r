set.seed(1)

colorBrewer_6 <- c('#e41a1c','#377eb8','#4daf4a','#984ea3','#ff7f00', 'grey')
colorBrewer_5 <- c('#e41a1c','#377eb8','#4daf4a','#984ea3', 'grey')
colorBrewer_7 <- c('#a6cee3','#1f78b4','#b2df8a','#33a02c','#fb9a99','#e31a1c', 'grey')
colorBrewer_12 <- c('#a6cee3','#1f78b4','#b2df8a','#33a02c','#fb9a99','#e31a1c','#fdbf6f','#ff7f00','#cab2d6','#6a3d9a','#ffff99','#b15928', 'grey')
colorBrewer_4 <- c('#a6cee3','#1f78b4','#b2df8a', 'grey')
colorBrewer_9 <- c('#a6cee3','#1f78b4','#b2df8a','#33a02c','#fb9a99','#e31a1c','#fdbf6f','#ff7f00', 'grey')
PAM50 <- c("red", "gold", "pink", "darkblue", "lightblue", "green", "black")

### T cells
combined_Seurat_Tcells_CCA <- readRDS("human_scrnaseq_132_dataset_cca_Tcells_CCA.rds", refhook = NULL)
combined_Seurat_Tcells_CCA$RNA_snn_res.0.3 <- NULL
combined_Seurat_Tcells_CCA$integrated_snn_res.0.1 <- NULL
combined_Seurat_Tcells_CCA$integrated_snn_res.0.3 <- NULL

combined_Seurat_Tcells_CCA <- FindClusters(combined_Seurat_Tcells_CCA, resolution = 0.125)
combined_Seurat_Tcells_CCA$integrated_snn_res.0.125 <- factor(combined_Seurat_Tcells_CCA$integrated_snn_res.0.125, levels = c(as.character(0:(length(unique(combined_Seurat_Tcells_CCA$integrated_snn_res.0.125))-1))))

dataset_freq <- data.frame(table(combined_Seurat_Tcells_CCA$integrated_snn_res.0.125, combined_Seurat_Tcells_CCA$dataset))
colnames(dataset_freq) <- c("Cluster_res_0.125", "Dataset", "Frequency")
ggplot(dataset_freq, aes(x = Cluster_res_0.125, y = Frequency, fill = Dataset)) + geom_bar(stat = "identity", position = "fill") + theme_classic2()

PAM50_freq <- data.frame(table(combined_Seurat_Tcells_CCA$integrated_snn_res.0.125, combined_Seurat_Tcells_CCA$PAM50_pseudobulk))
colnames(PAM50_freq) <- c("Cluster_res_0.125", "PAM50", "Frequency")
ggplot(PAM50_freq, aes(x = Cluster_res_0.125, y = Frequency, fill = PAM50)) + geom_bar(stat = "identity", position = "fill") + theme_classic2() + scale_fill_manual(values = PAM50)

combined_Seurat_Tcells_CCA$cellType_annotated <- as.character(combined_Seurat_Tcells_CCA$integrated_snn_res.0.125)
combined_Seurat_Tcells_CCA@meta.data$cellType_annotated[combined_Seurat_Tcells_CCA@meta.data$cellType_annotated == "0"] <- "T_cells_CD8_memory"
combined_Seurat_Tcells_CCA@meta.data$cellType_annotated[combined_Seurat_Tcells_CCA@meta.data$cellType_annotated == "1"] <- "T_cells_CD4_memory"
combined_Seurat_Tcells_CCA@meta.data$cellType_annotated[combined_Seurat_Tcells_CCA@meta.data$cellType_annotated == "2"] <- "T_cells_CD4_Treg"
combined_Seurat_Tcells_CCA@meta.data$cellType_annotated[combined_Seurat_Tcells_CCA@meta.data$cellType_annotated == "3"] <- "T_cells_CD8_cytotoxic"
combined_Seurat_Tcells_CCA@meta.data$cellType_annotated[combined_Seurat_Tcells_CCA@meta.data$cellType_annotated == "4"] <- "T_cells_CD4_Tfh"
combined_Seurat_Tcells_CCA@meta.data$cellType_annotated[combined_Seurat_Tcells_CCA@meta.data$cellType_annotated == "5"] <- "NK_cells"
combined_Seurat_Tcells_CCA@meta.data$cellType_annotated[combined_Seurat_Tcells_CCA@meta.data$cellType_annotated == "6"] <- "T_cells_cycling"
combined_Seurat_Tcells_CCA@meta.data$cellType_annotated[combined_Seurat_Tcells_CCA@meta.data$cellType_annotated == "7"] <- "T_cells_innate"
combined_Seurat_Tcells_CCA@meta.data$cellType_annotated[combined_Seurat_Tcells_CCA@meta.data$cellType_annotated == "8"] <- "T_cells_notClassified"
combined_Seurat_Tcells_CCA@meta.data$cellType_annotated[combined_Seurat_Tcells_CCA@meta.data$cellType_annotated == "9"] <- "T_cells_notClassified"
combined_Seurat_Tcells_CCA@meta.data$cellType_annotated[combined_Seurat_Tcells_CCA@meta.data$cellType_annotated == "10"] <- "T_cells_notClassified"
combined_Seurat_Tcells_CCA@meta.data$cellType_annotated[combined_Seurat_Tcells_CCA@meta.data$cellType_annotated == "11"] <- "T_cells_notClassified"
combined_Seurat_Tcells_CCA@meta.data$cellType_annotated[combined_Seurat_Tcells_CCA@meta.data$cellType_annotated == "12"] <- "T_cells_CD8_memory"

combined_Seurat_Tcells_CCA$cellType_annotated <- factor(combined_Seurat_Tcells_CCA$cellType_annotated,
                                                        levels = c("T_cells_CD8_memory", "T_cells_CD8_cytotoxic", "T_cells_CD4_memory", "T_cells_CD4_Tfh", "T_cells_CD4_Treg",
                                                                   "T_cells_cycling", "T_cells_innate", "NK_cells", "T_cells_notClassified"))

DimPlot(combined_Seurat_Tcells_CCA, group.by = "cellType_annotated", cols = colorBrewer_9)

Tcell_minorLabels <- data.frame("barcode" = rownames(combined_Seurat_Tcells_CCA@meta.data),
                                "cellType_minor" = combined_Seurat_Tcells_CCA@meta.data[["cellType_annotated"]])

### Myeloid cells
combined_Seurat_Myeloid_CCA <- readRDS("human_scrnaseq_132_dataset_cca_Myeloid_CCA.rds", refhook = NULL)
combined_Seurat_Myeloid_CCA$RNA_snn_res.0.3 <- NULL
combined_Seurat_Myeloid_CCA$integrated_snn_res.0.1 <- NULL
combined_Seurat_Myeloid_CCA$integrated_snn_res.0.3 <- NULL

combined_Seurat_Myeloid_CCA <- FindClusters(combined_Seurat_Myeloid_CCA, resolution = 0.1)

dataset_freq <- data.frame(table(combined_Seurat_Myeloid_CCA$integrated_snn_res.0.1, combined_Seurat_Myeloid_CCA$dataset))
colnames(dataset_freq) <- c("Cluster_res_0.1", "Dataset", "Frequency")
ggplot(dataset_freq, aes(x = Cluster_res_0.1, y = Frequency, fill = Dataset)) + geom_bar(stat = "identity", position = "fill") + theme_classic2()

PAM50_freq <- data.frame(table(combined_Seurat_Myeloid_CCA$integrated_snn_res.0.1, combined_Seurat_Myeloid_CCA$PAM50_pseudobulk))
colnames(PAM50_freq) <- c("Cluster_res_0.1", "PAM50", "Frequency")
ggplot(PAM50_freq, aes(x = Cluster_res_0.1, y = Frequency, fill = PAM50)) + geom_bar(stat = "identity", position = "fill") + theme_classic2() + scale_fill_manual(values = PAM50)

combined_Seurat_Myeloid_CCA$cellType_annotated <- as.character(combined_Seurat_Myeloid_CCA$integrated_snn_res.0.1)
combined_Seurat_Myeloid_CCA@meta.data$cellType_annotated[combined_Seurat_Myeloid_CCA@meta.data$cellType_annotated == "0"] <- "Macrophage"
combined_Seurat_Myeloid_CCA@meta.data$cellType_annotated[combined_Seurat_Myeloid_CCA@meta.data$cellType_annotated == "1"] <- "Macrophage"
combined_Seurat_Myeloid_CCA@meta.data$cellType_annotated[combined_Seurat_Myeloid_CCA@meta.data$cellType_annotated == "2"] <- "Mast_cells"
combined_Seurat_Myeloid_CCA@meta.data$cellType_annotated[combined_Seurat_Myeloid_CCA@meta.data$cellType_annotated == "3"] <- "Macrophage_notClassified"
combined_Seurat_Myeloid_CCA@meta.data$cellType_annotated[combined_Seurat_Myeloid_CCA@meta.data$cellType_annotated == "4"] <- "DCs_plasmacytoid"
combined_Seurat_Myeloid_CCA@meta.data$cellType_annotated[combined_Seurat_Myeloid_CCA@meta.data$cellType_annotated == "5"] <- "DCs_conventional"
combined_Seurat_Myeloid_CCA@meta.data$cellType_annotated[combined_Seurat_Myeloid_CCA@meta.data$cellType_annotated == "6"] <- "Macrophage_notClassified"
combined_Seurat_Myeloid_CCA@meta.data$cellType_annotated[combined_Seurat_Myeloid_CCA@meta.data$cellType_annotated == "7"] <- "Macrophage"
combined_Seurat_Myeloid_CCA@meta.data$cellType_annotated[combined_Seurat_Myeloid_CCA@meta.data$cellType_annotated == "8"] <- "Macrophage_notClassified"

combined_Seurat_Myeloid_CCA$cellType_annotated <- factor(combined_Seurat_Myeloid_CCA$cellType_annotated,
                                                         levels = c("Macrophage", "DCs_conventional", "DCs_plasmacytoid", "Mast_cells", "Macrophage_notClassified"))

DimPlot(combined_Seurat_Myeloid_CCA, group.by = "cellType_annotated", cols = colorBrewer_5)

Myeloid_minorLabels <- data.frame("barcode" = rownames(combined_Seurat_Myeloid_CCA@meta.data),
                                  "cellType_minor" = combined_Seurat_Myeloid_CCA@meta.data[["cellType_annotated"]])

### Macrophages/monocytes
combined_Seurat_Mac_Mono_CCA <- readRDS("human_scrnaseq_132_dataset_cca_Mac_Mono_CCA.rds", refhook = NULL)
combined_Seurat_Mac_Mono_CCA$RNA_snn_res.0.3 <- NULL
combined_Seurat_Mac_Mono_CCA$integrated_snn_res.0.1 <- NULL
combined_Seurat_Mac_Mono_CCA$integrated_snn_res.0.3 <- NULL

combined_Seurat_Mac_Mono_CCA <- FindClusters(combined_Seurat_Mac_Mono_CCA, resolution = 0.6)

dataset_freq <- data.frame(table(combined_Seurat_Mac_Mono_CCA$integrated_snn_res.0.6, combined_Seurat_Mac_Mono_CCA$dataset))
colnames(dataset_freq) <- c("Cluster_res_0.6", "Dataset", "Frequency")
ggplot(dataset_freq, aes(x = Cluster_res_0.6, y = Frequency, fill = Dataset)) + geom_bar(stat = "identity", position = "fill") + theme_classic2()

PAM50_freq <- data.frame(table(combined_Seurat_Mac_Mono_CCA$integrated_snn_res.0.6, combined_Seurat_Mac_Mono_CCA$PAM50_pseudobulk))
colnames(PAM50_freq) <- c("Cluster_res_0.6", "PAM50", "Frequency")
ggplot(PAM50_freq, aes(x = Cluster_res_0.6, y = Frequency, fill = PAM50)) + geom_bar(stat = "identity", position = "fill") + theme_classic2() + scale_fill_manual(values = PAM50)

combined_Seurat_Mac_Mono_CCA$cellType_annotated <- as.character(combined_Seurat_Mac_Mono_CCA$integrated_snn_res.0.6)
combined_Seurat_Mac_Mono_CCA@meta.data$cellType_annotated[combined_Seurat_Mac_Mono_CCA@meta.data$cellType_annotated == "0"] <- "Macrophage_APOE"
combined_Seurat_Mac_Mono_CCA@meta.data$cellType_annotated[combined_Seurat_Mac_Mono_CCA@meta.data$cellType_annotated == "1"] <- "Macrophage_CCR7"
combined_Seurat_Mac_Mono_CCA@meta.data$cellType_annotated[combined_Seurat_Mac_Mono_CCA@meta.data$cellType_annotated == "2"] <- "Macrophage_Mono_derived"
combined_Seurat_Mac_Mono_CCA@meta.data$cellType_annotated[combined_Seurat_Mac_Mono_CCA@meta.data$cellType_annotated == "3"] <- "Macrophage_SPP1"
combined_Seurat_Mac_Mono_CCA@meta.data$cellType_annotated[combined_Seurat_Mac_Mono_CCA@meta.data$cellType_annotated == "4"] <- "Macrophage_TREM2"
combined_Seurat_Mac_Mono_CCA@meta.data$cellType_annotated[combined_Seurat_Mac_Mono_CCA@meta.data$cellType_annotated == "5"] <- "Macrophage_CLEC10A"
combined_Seurat_Mac_Mono_CCA@meta.data$cellType_annotated[combined_Seurat_Mac_Mono_CCA@meta.data$cellType_annotated == "6"] <- "Macrophage_cycling"
combined_Seurat_Mac_Mono_CCA@meta.data$cellType_annotated[combined_Seurat_Mac_Mono_CCA@meta.data$cellType_annotated == "7"] <- "Macrophage_FOLR2"
combined_Seurat_Mac_Mono_CCA@meta.data$cellType_annotated[combined_Seurat_Mac_Mono_CCA@meta.data$cellType_annotated == "8"] <- "Macrophage_notClassified"
combined_Seurat_Mac_Mono_CCA@meta.data$cellType_annotated[combined_Seurat_Mac_Mono_CCA@meta.data$cellType_annotated == "9"] <- "Macrophage_notClassified"
combined_Seurat_Mac_Mono_CCA@meta.data$cellType_annotated[combined_Seurat_Mac_Mono_CCA@meta.data$cellType_annotated == "10"] <- "Monocytes"
combined_Seurat_Mac_Mono_CCA@meta.data$cellType_annotated[combined_Seurat_Mac_Mono_CCA@meta.data$cellType_annotated == "11"] <- "Macrophage_IFN"
combined_Seurat_Mac_Mono_CCA@meta.data$cellType_annotated[combined_Seurat_Mac_Mono_CCA@meta.data$cellType_annotated == "12"] <- "Macrophage_FABP5"
combined_Seurat_Mac_Mono_CCA@meta.data$cellType_annotated[combined_Seurat_Mac_Mono_CCA@meta.data$cellType_annotated == "13"] <- "Macrophage_notClassified"
combined_Seurat_Mac_Mono_CCA@meta.data$cellType_annotated[combined_Seurat_Mac_Mono_CCA@meta.data$cellType_annotated == "14"] <- "Macrophage_Metallothionein"
combined_Seurat_Mac_Mono_CCA@meta.data$cellType_annotated[combined_Seurat_Mac_Mono_CCA@meta.data$cellType_annotated == "15"] <- "Macrophage_notClassified"
combined_Seurat_Mac_Mono_CCA@meta.data$cellType_annotated[combined_Seurat_Mac_Mono_CCA@meta.data$cellType_annotated == "16"] <- "Macrophage_notClassified"
combined_Seurat_Mac_Mono_CCA@meta.data$cellType_annotated[combined_Seurat_Mac_Mono_CCA@meta.data$cellType_annotated == "17"] <- "Macrophage_notClassified"
combined_Seurat_Mac_Mono_CCA@meta.data$cellType_annotated[combined_Seurat_Mac_Mono_CCA@meta.data$cellType_annotated == "18"] <- "Macrophage_notClassified"

combined_Seurat_Mac_Mono_CCA$cellType_annotated <- factor(combined_Seurat_Mac_Mono_CCA$cellType_annotated,
                                                         levels = c("Macrophage_APOE", "Macrophage_IFN", "Macrophage_CCR7", "Macrophage_SPP1", "Macrophage_TREM2",
                                                                    "Macrophage_CLEC10A", "Macrophage_cycling", "Macrophage_FOLR2", "Macrophage_FABP5",
                                                                    "Macrophage_Metallothionein", "Macrophage_Mono_derived", "Monocytes", "Macrophage_notClassified"))

DimPlot(combined_Seurat_Mac_Mono_CCA, group.by = "cellType_annotated", shuffle = T, cols = colorBrewer_12)

Mac_Mono_minorLabels <- data.frame("barcode" = rownames(combined_Seurat_Mac_Mono_CCA@meta.data),
                                   "cellType_minor" = combined_Seurat_Mac_Mono_CCA@meta.data[["cellType_annotated"]])

### B/Plasma cells
combined_Seurat_Bcells_CCA <- readRDS("human_scrnaseq_132_dataset_cca_Bcells_Plasmablasts_CCA.rds", refhook = NULL)
combined_Seurat_Bcells_CCA <- JoinLayers(combined_Seurat_Bcells_CCA, assay = "RNA")
combined_Seurat_Bcells_CCA$RNA_snn_res.0.3 <- NULL
combined_Seurat_Bcells_CCA$integrated_snn_res.0.1 <- NULL
combined_Seurat_Bcells_CCA$integrated_snn_res.0.3 <- NULL

combined_Seurat_Bcells_CCA <- FindClusters(combined_Seurat_Bcells_CCA, resolution = 0.3)
combined_Seurat_Bcells_CCA$integrated_snn_res.0.3 <- factor(combined_Seurat_Bcells_CCA$integrated_snn_res.0.3, levels = c(as.character(0:(length(unique(combined_Seurat_Bcells_CCA$integrated_snn_res.0.3))-1))))

dataset_freq <- data.frame(table(combined_Seurat_Bcells_CCA$integrated_snn_res.0.3, combined_Seurat_Bcells_CCA$dataset))
colnames(dataset_freq) <- c("Cluster_res_0.3", "Dataset", "Frequency")
ggplot(dataset_freq, aes(x = Cluster_res_0.3, y = Frequency, fill = Dataset)) + geom_bar(stat = "identity", position = "fill") + theme_classic2()

PAM50_freq <- data.frame(table(combined_Seurat_Bcells_CCA$integrated_snn_res.0.3, combined_Seurat_Bcells_CCA$PAM50_pseudobulk))
colnames(PAM50_freq) <- c("Cluster_res_0.3", "PAM50", "Frequency")
ggplot(PAM50_freq, aes(x = Cluster_res_0.3, y = Frequency, fill = PAM50)) + geom_bar(stat = "identity", position = "fill") + theme_classic2() + scale_fill_manual(values = PAM50)

combined_Seurat_Bcells_CCA$cellType_annotated <- as.character(combined_Seurat_Bcells_CCA$integrated_snn_res.0.3)
combined_Seurat_Bcells_CCA@meta.data$cellType_annotated[combined_Seurat_Bcells_CCA@meta.data$cellType_annotated == "0"] <- "B_cells_memory"
combined_Seurat_Bcells_CCA@meta.data$cellType_annotated[combined_Seurat_Bcells_CCA@meta.data$cellType_annotated == "1"] <- "Plasma_cells_IgG"
combined_Seurat_Bcells_CCA@meta.data$cellType_annotated[combined_Seurat_Bcells_CCA@meta.data$cellType_annotated == "2"] <- "B_cells_naive"
combined_Seurat_Bcells_CCA@meta.data$cellType_annotated[combined_Seurat_Bcells_CCA@meta.data$cellType_annotated == "3"] <- "Plasma_cells_IgG"
combined_Seurat_Bcells_CCA@meta.data$cellType_annotated[combined_Seurat_Bcells_CCA@meta.data$cellType_annotated == "4"] <- "Plasma_cells_IgA"
combined_Seurat_Bcells_CCA@meta.data$cellType_annotated[combined_Seurat_Bcells_CCA@meta.data$cellType_annotated == "5"] <- "Plasma_cells_IgG"
combined_Seurat_Bcells_CCA@meta.data$cellType_annotated[combined_Seurat_Bcells_CCA@meta.data$cellType_annotated == "6"] <- "B_cells_notClassified"
combined_Seurat_Bcells_CCA@meta.data$cellType_annotated[combined_Seurat_Bcells_CCA@meta.data$cellType_annotated == "7"] <- "B_cells_cycling"
combined_Seurat_Bcells_CCA@meta.data$cellType_annotated[combined_Seurat_Bcells_CCA@meta.data$cellType_annotated == "8"] <- "B_cells_notClassified"
combined_Seurat_Bcells_CCA@meta.data$cellType_annotated[combined_Seurat_Bcells_CCA@meta.data$cellType_annotated == "9"] <- "B_cells_memory"
combined_Seurat_Bcells_CCA@meta.data$cellType_annotated[combined_Seurat_Bcells_CCA@meta.data$cellType_annotated == "10"] <- "B_cells_notClassified"
combined_Seurat_Bcells_CCA@meta.data$cellType_annotated[combined_Seurat_Bcells_CCA@meta.data$cellType_annotated == "11"] <- "Plasma_cells_IgG"
combined_Seurat_Bcells_CCA@meta.data$cellType_annotated[combined_Seurat_Bcells_CCA@meta.data$cellType_annotated == "12"] <- "Plasma_cells_IgM"
combined_Seurat_Bcells_CCA@meta.data$cellType_annotated[combined_Seurat_Bcells_CCA@meta.data$cellType_annotated == "13"] <- "B_cells_notClassified"
combined_Seurat_Bcells_CCA@meta.data$cellType_annotated[combined_Seurat_Bcells_CCA@meta.data$cellType_annotated == "14"] <- "B_cells_notClassified"
combined_Seurat_Bcells_CCA@meta.data$cellType_annotated[combined_Seurat_Bcells_CCA@meta.data$cellType_annotated == "15"] <- "Plasma_cells_IgG"
combined_Seurat_Bcells_CCA@meta.data$cellType_annotated[combined_Seurat_Bcells_CCA@meta.data$cellType_annotated == "16"] <- "B_cells_notClassified"

combined_Seurat_Bcells_CCA$cellType_annotated <- factor(combined_Seurat_Bcells_CCA$cellType_annotated,
                                                        levels = c("Plasma_cells_IgG", "Plasma_cells_IgA", "Plasma_cells_IgM",
                                                                   "B_cells_naive", "B_cells_memory", "B_cells_cycling", "B_cells_notClassified"))

DimPlot(combined_Seurat_Bcells_CCA, group.by = "cellType_annotated", cols = colorBrewer_7)

Bcell_minorLabels <- data.frame("barcode" = rownames(combined_Seurat_Bcells_CCA@meta.data),
                                "cellType_minor" = combined_Seurat_Bcells_CCA@meta.data[["cellType_annotated"]])

### Fibroblasts
combined_Seurat_Fibroblast_CCA <- readRDS("human_scrnaseq_132_dataset_cca_Fibroblasts_CCA.rds", refhook = NULL)
combined_Seurat_Fibroblast_CCA$RNA_snn_res.0.3 <- NULL
combined_Seurat_Fibroblast_CCA$integrated_snn_res.0.1 <- NULL
combined_Seurat_Fibroblast_CCA$integrated_snn_res.0.3 <- NULL

combined_Seurat_Fibroblast_CCA <- FindClusters(combined_Seurat_Fibroblast_CCA, resolution = 0.15)

dataset_freq <- data.frame(table(combined_Seurat_Fibroblast_CCA$integrated_snn_res.0.15, combined_Seurat_Fibroblast_CCA$dataset))
colnames(dataset_freq) <- c("Cluster_res_0.15", "Dataset", "Frequency")
ggplot(dataset_freq, aes(x = Cluster_res_0.15, y = Frequency, fill = Dataset)) + geom_bar(stat = "identity", position = "fill") + theme_classic2()

PAM50_freq <- data.frame(table(combined_Seurat_Fibroblast_CCA$integrated_snn_res.0.15, combined_Seurat_Fibroblast_CCA$PAM50_pseudobulk))
colnames(PAM50_freq) <- c("Cluster_res_0.15", "PAM50", "Frequency")
ggplot(PAM50_freq, aes(x = Cluster_res_0.15, y = Frequency, fill = PAM50)) + geom_bar(stat = "identity", position = "fill") + theme_classic2() + scale_fill_manual(values = PAM50)

combined_Seurat_Fibroblast_CCA$cellType_annotated <- as.character(combined_Seurat_Fibroblast_CCA$integrated_snn_res.0.15)
combined_Seurat_Fibroblast_CCA@meta.data$cellType_annotated[combined_Seurat_Fibroblast_CCA@meta.data$cellType_annotated == "0"] <- "CAF_inflammatory"
combined_Seurat_Fibroblast_CCA@meta.data$cellType_annotated[combined_Seurat_Fibroblast_CCA@meta.data$cellType_annotated == "1"] <- "Fibroblast_normal"
combined_Seurat_Fibroblast_CCA@meta.data$cellType_annotated[combined_Seurat_Fibroblast_CCA@meta.data$cellType_annotated == "2"] <- "CAF_myofibroblast"
combined_Seurat_Fibroblast_CCA@meta.data$cellType_annotated[combined_Seurat_Fibroblast_CCA@meta.data$cellType_annotated == "3"] <- "CAF_intermediate"
combined_Seurat_Fibroblast_CCA@meta.data$cellType_annotated[combined_Seurat_Fibroblast_CCA@meta.data$cellType_annotated == "4"] <- "CAF_interferon"
combined_Seurat_Fibroblast_CCA@meta.data$cellType_annotated[combined_Seurat_Fibroblast_CCA@meta.data$cellType_annotated == "5"] <- "Epithelial_EMT"
combined_Seurat_Fibroblast_CCA@meta.data$cellType_annotated[combined_Seurat_Fibroblast_CCA@meta.data$cellType_annotated == "6"] <- "Fibroblast_notClassified"
combined_Seurat_Fibroblast_CCA@meta.data$cellType_annotated[combined_Seurat_Fibroblast_CCA@meta.data$cellType_annotated == "7"] <- "CAF_inflammatory"
combined_Seurat_Fibroblast_CCA@meta.data$cellType_annotated[combined_Seurat_Fibroblast_CCA@meta.data$cellType_annotated == "8"] <- "Fibroblast_notClassified"
combined_Seurat_Fibroblast_CCA@meta.data$cellType_annotated[combined_Seurat_Fibroblast_CCA@meta.data$cellType_annotated == "9"] <- "Fibroblast_notClassified"

DimPlot(combined_Seurat_Fibroblast_CCA, group.by = "cellType_annotated", cols = colorBrewer_7)

Fibroblast_minorLabels <- data.frame("barcode" = rownames(combined_Seurat_Fibroblast_CCA@meta.data),
                                     "cellType_minor" = combined_Seurat_Fibroblast_CCA@meta.data[["cellType_annotated"]])

### Epithelial cells
combined_Seurat_Epithelial_CCA <- readRDS("human_scrnaseq_132_dataset_cca_Epithelial_inferCNVneg_CCA.rds", refhook = NULL)
combined_Seurat_Epithelial_CCA$RNA_snn_res.0.3 <- NULL
combined_Seurat_Epithelial_CCA$integrated_snn_res.0.1 <- NULL
combined_Seurat_Epithelial_CCA$integrated_snn_res.0.3 <- NULL

combined_Seurat_Epithelial_CCA <- FindClusters(combined_Seurat_Epithelial_CCA, resolution = 0.1)

dataset_freq <- data.frame(table(combined_Seurat_Epithelial_CCA$integrated_snn_res.0.1, combined_Seurat_Epithelial_CCA$dataset))
colnames(dataset_freq) <- c("Cluster_res_0.1", "Dataset", "Frequency")
ggplot(dataset_freq, aes(x = Cluster_res_0.1, y = Frequency, fill = Dataset)) + geom_bar(stat = "identity", position = "fill") + theme_classic2()

PAM50_freq <- data.frame(table(combined_Seurat_Epithelial_CCA$integrated_snn_res.0.1, combined_Seurat_Epithelial_CCA$PAM50_pseudobulk))
colnames(PAM50_freq) <- c("Cluster_res_0.1", "PAM50", "Frequency")
ggplot(PAM50_freq, aes(x = Cluster_res_0.1, y = Frequency, fill = PAM50)) + geom_bar(stat = "identity", position = "fill") + theme_classic2() + scale_fill_manual(values = PAM50)

combined_Seurat_Epithelial_CCA$cellType_annotated <- as.character(combined_Seurat_Epithelial_CCA$integrated_snn_res.0.1)
combined_Seurat_Epithelial_CCA@meta.data$cellType_annotated[combined_Seurat_Epithelial_CCA@meta.data$cellType_annotated == "0"] <- "Luminal_progenitor"
combined_Seurat_Epithelial_CCA@meta.data$cellType_annotated[combined_Seurat_Epithelial_CCA@meta.data$cellType_annotated == "1"] <- "Mature_luminal"
combined_Seurat_Epithelial_CCA@meta.data$cellType_annotated[combined_Seurat_Epithelial_CCA@meta.data$cellType_annotated == "2"] <- "Basal_myoepithelial"
combined_Seurat_Epithelial_CCA@meta.data$cellType_annotated[combined_Seurat_Epithelial_CCA@meta.data$cellType_annotated == "3"] <- "Epithelial_notClassified"
combined_Seurat_Epithelial_CCA@meta.data$cellType_annotated[combined_Seurat_Epithelial_CCA@meta.data$cellType_annotated == "4"] <- "Epithelial_notClassified"
combined_Seurat_Epithelial_CCA@meta.data$cellType_annotated[combined_Seurat_Epithelial_CCA@meta.data$cellType_annotated == "5"] <- "Epithelial_notClassified"
combined_Seurat_Epithelial_CCA@meta.data$cellType_annotated[combined_Seurat_Epithelial_CCA@meta.data$cellType_annotated == "6"] <- "Epithelial_notClassified"
combined_Seurat_Epithelial_CCA@meta.data$cellType_annotated[combined_Seurat_Epithelial_CCA@meta.data$cellType_annotated == "7"] <- "Epithelial_notClassified"
combined_Seurat_Epithelial_CCA@meta.data$cellType_annotated[combined_Seurat_Epithelial_CCA@meta.data$cellType_annotated == "8"] <- "Epithelial_notClassified"
combined_Seurat_Epithelial_CCA@meta.data$cellType_annotated[combined_Seurat_Epithelial_CCA@meta.data$cellType_annotated == "9"] <- "Epithelial_notClassified"

combined_Seurat_Epithelial_CCA$cellType_annotated <- factor(combined_Seurat_Epithelial_CCA$cellType_annotated,
                                                            levels = c("Luminal_progenitor", "Mature_luminal", "Basal_myoepithelial", "Epithelial_notClassified"))

DimPlot(combined_Seurat_Epithelial_CCA, group.by = "cellType_annotated", cols = colorBrewer_4)

Epithelial_minorLabels <- data.frame("barcode" = rownames(combined_Seurat_Epithelial_CCA@meta.data),
                                     "cellType_minor" = combined_Seurat_Epithelial_CCA@meta.data[["cellType_annotated"]])

### PVL cells
combined_Seurat_PVL_CCA <- readRDS("human_scrnaseq_132_dataset_cca_PVL_CCA.rds", refhook = NULL)
combined_Seurat_PVL_CCA$RNA_snn_res.0.3 <- NULL
combined_Seurat_PVL_CCA$integrated_snn_res.0.1 <- NULL
combined_Seurat_PVL_CCA$integrated_snn_res.0.3 <- NULL

combined_Seurat_PVL_CCA <- FindClusters(combined_Seurat_PVL_CCA, resolution = 0.2)

dataset_freq <- data.frame(table(combined_Seurat_PVL_CCA$integrated_snn_res.0.2, combined_Seurat_PVL_CCA$dataset))
colnames(dataset_freq) <- c("Cluster_res_0.2", "Dataset", "Frequency")
ggplot(dataset_freq, aes(x = Cluster_res_0.2, y = Frequency, fill = Dataset)) + geom_bar(stat = "identity", position = "fill") + theme_classic2()

PAM50_freq <- data.frame(table(combined_Seurat_PVL_CCA$integrated_snn_res.0.2, combined_Seurat_PVL_CCA$PAM50_pseudobulk))
colnames(PAM50_freq) <- c("Cluster_res_0.2", "PAM50", "Frequency")
ggplot(PAM50_freq, aes(x = Cluster_res_0.2, y = Frequency, fill = PAM50)) + geom_bar(stat = "identity", position = "fill") + theme_classic2() + scale_fill_manual(values = PAM50)

combined_Seurat_PVL_CCA$cellType_annotated <- as.character(combined_Seurat_PVL_CCA$integrated_snn_res.0.2)
combined_Seurat_PVL_CCA@meta.data$cellType_annotated[combined_Seurat_PVL_CCA@meta.data$cellType_annotated == "0"] <- "PVL_HMOX1"
combined_Seurat_PVL_CCA@meta.data$cellType_annotated[combined_Seurat_PVL_CCA@meta.data$cellType_annotated == "1"] <- "PVL_differentiated"
combined_Seurat_PVL_CCA@meta.data$cellType_annotated[combined_Seurat_PVL_CCA@meta.data$cellType_annotated == "2"] <- "PVL_intermediate"
combined_Seurat_PVL_CCA@meta.data$cellType_annotated[combined_Seurat_PVL_CCA@meta.data$cellType_annotated == "3"] <- "PVL_immature"
combined_Seurat_PVL_CCA@meta.data$cellType_annotated[combined_Seurat_PVL_CCA@meta.data$cellType_annotated == "4"] <- "PVL_immature"
combined_Seurat_PVL_CCA@meta.data$cellType_annotated[combined_Seurat_PVL_CCA@meta.data$cellType_annotated == "5"] <- "PVL_immature"
combined_Seurat_PVL_CCA@meta.data$cellType_annotated[combined_Seurat_PVL_CCA@meta.data$cellType_annotated == "6"] <- "PVL_immature"
combined_Seurat_PVL_CCA@meta.data$cellType_annotated[combined_Seurat_PVL_CCA@meta.data$cellType_annotated == "7"] <- "PVL_notClassified"
combined_Seurat_PVL_CCA@meta.data$cellType_annotated[combined_Seurat_PVL_CCA@meta.data$cellType_annotated == "8"] <- "PVL_notClassified"
combined_Seurat_PVL_CCA@meta.data$cellType_annotated[combined_Seurat_PVL_CCA@meta.data$cellType_annotated == "9"] <- "PVL_cycling"

combined_Seurat_PVL_CCA$cellType_annotated <- factor(combined_Seurat_PVL_CCA$cellType_annotated,
                                                     levels = c("PVL_HMOX1", "PVL_immature", "PVL_intermediate", "PVL_differentiated",
                                                                "PVL_cycling", "PVL_notClassified"))

DimPlot(combined_Seurat_PVL_CCA, group.by = "cellType_annotated", cols = colorBrewer_6)

PVL_minorLabels <- data.frame("barcode" = rownames(combined_Seurat_PVL_CCA@meta.data),
                              "cellType_minor" = combined_Seurat_PVL_CCA@meta.data[["cellType_annotated"]])

### Endothelial cells
combined_Seurat_Endothelial_CCA <- readRDS("human_scrnaseq_132_dataset_cca_Endothelial_CCA.rds", refhook = NULL)
combined_Seurat_Endothelial_CCA$RNA_snn_res.0.3 <- NULL
combined_Seurat_Endothelial_CCA$integrated_snn_res.0.1 <- NULL
combined_Seurat_Endothelial_CCA$integrated_snn_res.0.3 <- NULL

combined_Seurat_Endothelial_CCA <- FindClusters(combined_Seurat_Endothelial_CCA, resolution = 0.1)

dataset_freq <- data.frame(table(combined_Seurat_Endothelial_CCA$integrated_snn_res.0.1, combined_Seurat_Endothelial_CCA$dataset))
colnames(dataset_freq) <- c("Cluster_res_0.1", "Dataset", "Frequency")
ggplot(dataset_freq, aes(x = Cluster_res_0.1, y = Frequency, fill = Dataset)) + geom_bar(stat = "identity", position = "fill") + theme_classic2()

PAM50_freq <- data.frame(table(combined_Seurat_Endothelial_CCA$integrated_snn_res.0.1, combined_Seurat_Endothelial_CCA$PAM50_pseudobulk))
colnames(PAM50_freq) <- c("Cluster_res_0.1", "PAM50", "Frequency")
ggplot(PAM50_freq, aes(x = Cluster_res_0.1, y = Frequency, fill = PAM50)) + geom_bar(stat = "identity", position = "fill") + theme_classic2() + scale_fill_manual(values = PAM50)

combined_Seurat_Endothelial_CCA$cellType_annotated <- as.character(combined_Seurat_Endothelial_CCA$integrated_snn_res.0.1)
combined_Seurat_Endothelial_CCA@meta.data$cellType_annotated[combined_Seurat_Endothelial_CCA@meta.data$cellType_annotated == "0"] <- "Endothelial_HMOX1"
combined_Seurat_Endothelial_CCA@meta.data$cellType_annotated[combined_Seurat_Endothelial_CCA@meta.data$cellType_annotated == "1"] <- "Endothelial_stalk"
combined_Seurat_Endothelial_CCA@meta.data$cellType_annotated[combined_Seurat_Endothelial_CCA@meta.data$cellType_annotated == "2"] <- "Endothelial_tip"
combined_Seurat_Endothelial_CCA@meta.data$cellType_annotated[combined_Seurat_Endothelial_CCA@meta.data$cellType_annotated == "3"] <- "Endothelial_tip"
combined_Seurat_Endothelial_CCA@meta.data$cellType_annotated[combined_Seurat_Endothelial_CCA@meta.data$cellType_annotated == "4"] <- "Endothelial_lymphatic"
combined_Seurat_Endothelial_CCA@meta.data$cellType_annotated[combined_Seurat_Endothelial_CCA@meta.data$cellType_annotated == "5"] <- "Endothelial_notClassified"
combined_Seurat_Endothelial_CCA@meta.data$cellType_annotated[combined_Seurat_Endothelial_CCA@meta.data$cellType_annotated == "6"] <- "Endothelial_notClassified"

combined_Seurat_Endothelial_CCA$cellType_annotated <- factor(combined_Seurat_Endothelial_CCA$cellType_annotated,
                                                             levels = c("Endothelial_HMOX1", "Endothelial_stalk", "Endothelial_tip", "Endothelial_lymphatic", "Endothelial_notClassified"))

DimPlot(combined_Seurat_Endothelial_CCA, group.by = "cellType_annotated", cols = colorBrewer_5)

Epithelial_minorLabels <- data.frame("barcode" = rownames(combined_Seurat_Endothelial_CCA@meta.data),
                                     "cellType_minor" = combined_Seurat_Endothelial_CCA@meta.data[["cellType_annotated"]])
