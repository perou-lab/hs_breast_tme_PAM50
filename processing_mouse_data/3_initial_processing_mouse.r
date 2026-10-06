set.seed(1)

library(Seurat)
library(ggpubr)
library(dplyr)

mouse_seurat <- readRDS("KLUV_T11A_NT_DH_2019_proc.rds", refhook = NULL)
length(unique(mouse_seurat$orig.ident))
SeuratObject <- "KLUV_T11A_NT_DH_2019_proc"

mouse_seurat <- FindClusters(mouse_seurat, resolution = 0.05)

### Feature plots of major cell type markers
epithelial_markers_ft_plot <- FeaturePlot(object = mouse_seurat, order = TRUE,
                                          features = c("Krt5", "Krt8", "Krt14", "Krt17", "Krt18",
                                                       "Epcam", "Cdh1", "Cldn3", "Cldn4", "Cldn7"),
                                          pt.size = 1, ncol = 5, raster = T)

stromal_markers_ft_plot <- FeaturePlot(object = mouse_seurat, order = TRUE,
                                       features = c("Pdgfra", "Pdgfrb", "Acta2", "Col1a1",
                                                    "Mcam", "Pecam1", "Cd34", "Vwf"),
                                       pt.size = 1, ncol = 4, raster = T)

immune_markers_ft_plot <- FeaturePlot(object = mouse_seurat, order = TRUE,
                                      features = c("Ptprc", "Cd3d", "Cd8a", "Cd4", "Foxp3",
                                                   "Ms4a1", "Ighg1", "H2-Aa", "Cd68", "Itgam"),
                                      pt.size = 1, ncol = 5, raster = T)
rm(epithelial_markers_ft_plot, immune_markers_ft_plot, stromal_markers_ft_plot)

### Add cell identity by cluster
ggarrange(DimPlot(object = mouse_seurat, reduction = "umap", label = F, pt.size = 1, group.by = "sample") + ggtitle("sample"),
          DimPlot(object = mouse_seurat, reduction = "umap", label = F, pt.size = 1, group.by = "inferCNV_PAMK") + ggtitle("inferCNV_PAMK"),
          DimPlot(object = mouse_seurat, reduction = "umap", label = F, pt.size = 1, group.by = "singleR") + ggtitle("singleR"),
          DimPlot(object = mouse_seurat, reduction = "umap", label = T, pt.size = 1, group.by = "RNA_snn_res.0.05") + ggtitle("RNA_snn_res.0.05"))

mouse_seurat$cellType_major_cluster <- ""
mouse_seurat@meta.data$cellType_major_cluster[mouse_seurat@meta.data$RNA_snn_res.0.05 == "0"] <- "Tumor_T11-Apobec"
mouse_seurat@meta.data$cellType_major_cluster[mouse_seurat@meta.data$RNA_snn_res.0.05 == "1"] <- "Myeloid"
mouse_seurat@meta.data$cellType_major_cluster[mouse_seurat@meta.data$RNA_snn_res.0.05 == "2"] <- "T cells"
mouse_seurat@meta.data$cellType_major_cluster[mouse_seurat@meta.data$RNA_snn_res.0.05 == "3"] <- "Tumor_KPB25L-UV"
mouse_seurat@meta.data$cellType_major_cluster[mouse_seurat@meta.data$RNA_snn_res.0.05 == "4"] <- "Neutrophils"
mouse_seurat@meta.data$cellType_major_cluster[mouse_seurat@meta.data$RNA_snn_res.0.05 == "5"] <- "Endothelial"
mouse_seurat@meta.data$cellType_major_cluster[mouse_seurat@meta.data$RNA_snn_res.0.05 == "6"] <- "Epithelial"
mouse_seurat@meta.data$cellType_major_cluster[mouse_seurat@meta.data$RNA_snn_res.0.05 == "7"] <- "B cells"
mouse_seurat@meta.data$cellType_major_cluster[mouse_seurat@meta.data$RNA_snn_res.0.05 == "8"] <- "Stroma"
mouse_seurat@meta.data$cellType_major_cluster[mouse_seurat@meta.data$RNA_snn_res.0.05 == "9"] <- "Epithelial"
mouse_seurat@meta.data$cellType_major_cluster[mouse_seurat@meta.data$RNA_snn_res.0.05 == "10"] <- "Myeloid"

saveRDS(mouse_seurat, "KLUV_T11A_NT_DH_2019_proc.rds", refhook = NULL)
