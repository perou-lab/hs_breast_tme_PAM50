set.seed(1)

library(Seurat)
library(ggplot2)
library(ggpubr)
library(dplyr)
PAM50 <- c("red", "gold", "pink", "darkblue", "lightblue", "green", "black")

### Minor cell type assignment

### T cells
combined_Seurat_Tcells_CCA <- readRDS("human_scrnaseq_132_dataset_cca_Tcells_CCA.rds", refhook = NULL)
combined_Seurat_Tcells_CCA <- JoinLayers(combined_Seurat_Tcells_CCA, assay = "RNA")

combined_Seurat_Tcells_CCA <- FindClusters(combined_Seurat_Tcells_CCA, resolution = 0.1)
combined_Seurat_Tcells_CCA <- FindClusters(combined_Seurat_Tcells_CCA, resolution = 0.2)
combined_Seurat_Tcells_CCA <- FindClusters(combined_Seurat_Tcells_CCA, resolution = 0.3)
combined_Seurat_Tcells_CCA <- FindClusters(combined_Seurat_Tcells_CCA, resolution = 0.4)
combined_Seurat_Tcells_CCA <- FindClusters(combined_Seurat_Tcells_CCA, resolution = 0.5)
combined_Seurat_Tcells_CCA <- FindClusters(combined_Seurat_Tcells_CCA, resolution = 0.6)

combined_Seurat_Tcells_CCA$integrated_snn_res.0.1 <- factor(combined_Seurat_Tcells_CCA$integrated_snn_res.0.1, levels = c(as.character(0:(length(unique(combined_Seurat_Tcells_CCA$integrated_snn_res.0.1))-1))))
combined_Seurat_Tcells_CCA$integrated_snn_res.0.2 <- factor(combined_Seurat_Tcells_CCA$integrated_snn_res.0.2, levels = c(as.character(0:(length(unique(combined_Seurat_Tcells_CCA$integrated_snn_res.0.2))-1))))
combined_Seurat_Tcells_CCA$integrated_snn_res.0.3 <- factor(combined_Seurat_Tcells_CCA$integrated_snn_res.0.3, levels = c(as.character(0:(length(unique(combined_Seurat_Tcells_CCA$integrated_snn_res.0.3))-1))))
combined_Seurat_Tcells_CCA$integrated_snn_res.0.4 <- factor(combined_Seurat_Tcells_CCA$integrated_snn_res.0.4, levels = c(as.character(0:(length(unique(combined_Seurat_Tcells_CCA$integrated_snn_res.0.4))-1))))
combined_Seurat_Tcells_CCA$integrated_snn_res.0.5 <- factor(combined_Seurat_Tcells_CCA$integrated_snn_res.0.5, levels = c(as.character(0:(length(unique(combined_Seurat_Tcells_CCA$integrated_snn_res.0.5))-1))))
combined_Seurat_Tcells_CCA$integrated_snn_res.0.6 <- factor(combined_Seurat_Tcells_CCA$integrated_snn_res.0.6, levels = c(as.character(0:(length(unique(combined_Seurat_Tcells_CCA$integrated_snn_res.0.6))-1))))

a <- DimPlot(combined_Seurat_Tcells_CCA, reduction = "umap", shuffle = T, label = T, group.by = "integrated_snn_res.0.1") + ggtitle("res = 0.1")
b <- DimPlot(combined_Seurat_Tcells_CCA, reduction = "umap", shuffle = T, label = T, group.by = "integrated_snn_res.0.2") + ggtitle("res = 0.2")
c <- DimPlot(combined_Seurat_Tcells_CCA, reduction = "umap", shuffle = T, label = T, group.by = "integrated_snn_res.0.3") + ggtitle("res = 0.3")
d <- DimPlot(combined_Seurat_Tcells_CCA, reduction = "umap", shuffle = T, label = T, group.by = "integrated_snn_res.0.4") + ggtitle("res = 0.4")
e <- DimPlot(combined_Seurat_Tcells_CCA, reduction = "umap", shuffle = T, label = T, group.by = "integrated_snn_res.0.5") + ggtitle("res = 0.5")
f <- DimPlot(combined_Seurat_Tcells_CCA, reduction = "umap", shuffle = T, label = T, group.by = "integrated_snn_res.0.6") + ggtitle("res = 0.6")

ggarrange(a,b,c,d,e,f)

combined_Seurat_Tcells_CCA <- FindClusters(combined_Seurat_Tcells_CCA, resolution = 0.125)
combined_Seurat_Tcells_CCA$integrated_snn_res.0.125 <- factor(combined_Seurat_Tcells_CCA$integrated_snn_res.0.125, levels = c(as.character(0:(length(unique(combined_Seurat_Tcells_CCA$integrated_snn_res.0.125))-1))))
DimPlot(combined_Seurat_Tcells_CCA, reduction = "umap", shuffle = T, label = T) + ggtitle("res = 0.125")

resolutions <- c("integrated_snn_res.0.1", "integrated_snn_res.0.2", "integrated_snn_res.0.3", "integrated_snn_res.0.4", "integrated_snn_res.0.5", "integrated_snn_res.0.6", "integrated_snn_res.0.125")

for (var in 1:length(resolutions)) {
  res <- resolutions[var]
  print(res)
  combined_Seurat_Tcells_CCA <- SetIdent(combined_Seurat_Tcells_CCA, value = res)
  Top.markers <- FindAllMarkers(object = combined_Seurat_Tcells_CCA, only.pos = TRUE, min.pct = 0.5, logfc.threshold = 0.5, min.diff.pct = 0.05,
                                test.use = "MAST", latent.vars = "dataset", assay = "RNA", return.thresh = 0.05)
  top10 <- Top.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
  sc_heatmap <- DoHeatmap(object = subset(combined_Seurat_Tcells_CCA, downsample = 1000), features = top10$gene, raster = F, assay = "RNA") +
    theme(axis.text.y = element_text(size = 6, face = "bold")) + NoLegend() + ggtitle(paste0("Human scRNAseq 132, T cells only\nCCA ", res))
}

for (var in 1:length(resolutions)) {
  res <- resolutions[var]
  print(res)
  combined_Seurat_Tcells_CCA <- SetIdent(combined_Seurat_Tcells_CCA, value = res)
  VlnPlot(combined_Seurat_Tcells_CCA, c("nFeature_RNA", "nCount_RNA", "percent.mt"), pt.size = 0)
}

DefaultAssay(combined_Seurat_Tcells_CCA) <- "RNA"

FeaturePlot(combined_Seurat_Tcells_CCA, c("PDCD1", "HAVCR2", "SLAMF6", "ENTPD1",
                                          "IFIT1", "IL7R", "MKI67", "CCR7",
                                          "GZMB", "GZMK", "PRF1", "FOS"), ncol = 4)

FeaturePlot(combined_Seurat_Tcells_CCA, c("CD3D", "CD8A", "CD4", "MKI67", "CXCL13",
                                          "FOXP3", "KLRC1", "KLRB1", "AREG", "FCGR3A",
                                          "PDCD1", "CTLA4", "CD274", "TRDC", "TCF7"), ncol = 5)

### Myeloid
combined_Seurat_Myeloid_CCA <- readRDS("human_scrnaseq_132_dataset_cca_Myeloid_CCA.rds", refhook = NULL)
combined_Seurat_Myeloid_CCA <- JoinLayers(combined_Seurat_Myeloid_CCA, assay = "RNA")

combined_Seurat_Myeloid_CCA <- FindClusters(combined_Seurat_Myeloid_CCA, resolution = 0.1)
combined_Seurat_Myeloid_CCA <- FindClusters(combined_Seurat_Myeloid_CCA, resolution = 0.2)
combined_Seurat_Myeloid_CCA <- FindClusters(combined_Seurat_Myeloid_CCA, resolution = 0.3)

combined_Seurat_Myeloid_CCA$integrated_snn_res.0.1 <- factor(combined_Seurat_Myeloid_CCA$integrated_snn_res.0.1, levels = c(as.character(0:(length(unique(combined_Seurat_Myeloid_CCA$integrated_snn_res.0.1))-1))))
combined_Seurat_Myeloid_CCA$integrated_snn_res.0.2 <- factor(combined_Seurat_Myeloid_CCA$integrated_snn_res.0.2, levels = c(as.character(0:(length(unique(combined_Seurat_Myeloid_CCA$integrated_snn_res.0.2))-1))))
combined_Seurat_Myeloid_CCA$integrated_snn_res.0.3 <- factor(combined_Seurat_Myeloid_CCA$integrated_snn_res.0.3, levels = c(as.character(0:(length(unique(combined_Seurat_Myeloid_CCA$integrated_snn_res.0.3))-1))))

a <- DimPlot(combined_Seurat_Myeloid_CCA, reduction = "umap", shuffle = T, label = T, group.by = "integrated_snn_res.0.1") + ggtitle("res = 0.1")
b <- DimPlot(combined_Seurat_Myeloid_CCA, reduction = "umap", shuffle = T, label = T, group.by = "integrated_snn_res.0.2") + ggtitle("res = 0.2")
c <- DimPlot(combined_Seurat_Myeloid_CCA, reduction = "umap", shuffle = T, label = T, group.by = "integrated_snn_res.0.3") + ggtitle("res = 0.3")

ggarrange(a,b,c, ncol = 3)

resolutions <- c("integrated_snn_res.0.1", "integrated_snn_res.0.2", "integrated_snn_res.0.3")

for (var in 1:length(resolutions)) {
  res <- resolutions[var]
  print(res)
  combined_Seurat_Myeloid_CCA <- SetIdent(combined_Seurat_Myeloid_CCA, value = res)
  Top.markers <- FindAllMarkers(object = combined_Seurat_Myeloid_CCA, only.pos = TRUE, min.pct = 0.5, logfc.threshold = 0.5, min.diff.pct = 0.05,
                                test.use = "MAST", latent.vars = "dataset", assay = "RNA", return.thresh = 0.05)
  top10 <- Top.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
  sc_heatmap <- DoHeatmap(object = subset(combined_Seurat_Myeloid_CCA, downsample = 1000), features = top10$gene, raster = F, assay = "RNA") +
    theme(axis.text.y = element_text(size = 6, face = "bold")) + NoLegend() + ggtitle(paste0("Human scRNAseq 132, Myeloid cells only\nCCA ", res))
}

for (var in 1:length(resolutions)) {
  res <- resolutions[var]
  print(res)
  combined_Seurat_Myeloid_CCA <- SetIdent(combined_Seurat_Myeloid_CCA, value = res)
  VlnPlot(combined_Seurat_Myeloid_CCA, c("nFeature_RNA", "nCount_RNA", "percent.mt"), pt.size = 0)
}

DefaultAssay(combined_Seurat_Myeloid_CCA) <- "RNA"
FeaturePlot(combined_Seurat_Myeloid_CCA, c("FOLR2", "CD68", "S100A9", "S100A8",
                                           "XCR1", "IRF7", "TPSAB1", "MKI67"), ncol = 4)

FeaturePlot(combined_Seurat_Myeloid_CCA, c("CSF1R", "CXCL9", "CXCR2", "FABP5",
                                           "FOLR2", "LYVE1", "MRC1", "S100A8",
                                           "S100A9", "SPP1", "TREM2", "HLA-DRA"), ncol = 4)

### B/Plasma cells
combined_Seurat_Bcells_CCA <- readRDS("human_scrnaseq_132_dataset_cca_Bcells_Plasmablasts_CCA.rds", refhook = NULL)
combined_Seurat_Bcells_CCA <- JoinLayers(combined_Seurat_Bcells_CCA, assay = "RNA")

combined_Seurat_Bcells_CCA <- FindClusters(combined_Seurat_Bcells_CCA, resolution = 0.1)
combined_Seurat_Bcells_CCA <- FindClusters(combined_Seurat_Bcells_CCA, resolution = 0.2)
combined_Seurat_Bcells_CCA <- FindClusters(combined_Seurat_Bcells_CCA, resolution = 0.3)
combined_Seurat_Bcells_CCA <- FindClusters(combined_Seurat_Bcells_CCA, resolution = 0.4)
combined_Seurat_Bcells_CCA <- FindClusters(combined_Seurat_Bcells_CCA, resolution = 0.5)
combined_Seurat_Bcells_CCA <- FindClusters(combined_Seurat_Bcells_CCA, resolution = 0.6)

combined_Seurat_Bcells_CCA$integrated_snn_res.0.1 <- factor(combined_Seurat_Bcells_CCA$integrated_snn_res.0.1, levels = c(as.character(0:(length(unique(combined_Seurat_Bcells_CCA$integrated_snn_res.0.1))-1))))
combined_Seurat_Bcells_CCA$integrated_snn_res.0.2 <- factor(combined_Seurat_Bcells_CCA$integrated_snn_res.0.2, levels = c(as.character(0:(length(unique(combined_Seurat_Bcells_CCA$integrated_snn_res.0.2))-1))))
combined_Seurat_Bcells_CCA$integrated_snn_res.0.3 <- factor(combined_Seurat_Bcells_CCA$integrated_snn_res.0.3, levels = c(as.character(0:(length(unique(combined_Seurat_Bcells_CCA$integrated_snn_res.0.3))-1))))
combined_Seurat_Bcells_CCA$integrated_snn_res.0.4 <- factor(combined_Seurat_Bcells_CCA$integrated_snn_res.0.4, levels = c(as.character(0:(length(unique(combined_Seurat_Bcells_CCA$integrated_snn_res.0.4))-1))))
combined_Seurat_Bcells_CCA$integrated_snn_res.0.5 <- factor(combined_Seurat_Bcells_CCA$integrated_snn_res.0.5, levels = c(as.character(0:(length(unique(combined_Seurat_Bcells_CCA$integrated_snn_res.0.5))-1))))
combined_Seurat_Bcells_CCA$integrated_snn_res.0.6 <- factor(combined_Seurat_Bcells_CCA$integrated_snn_res.0.6, levels = c(as.character(0:(length(unique(combined_Seurat_Bcells_CCA$integrated_snn_res.0.6))-1))))

a <- DimPlot(combined_Seurat_Bcells_CCA, reduction = "umap", shuffle = T, label = T, group.by = "integrated_snn_res.0.1") + ggtitle("res = 0.1")
b <- DimPlot(combined_Seurat_Bcells_CCA, reduction = "umap", shuffle = T, label = T, group.by = "integrated_snn_res.0.2") + ggtitle("res = 0.2")
c <- DimPlot(combined_Seurat_Bcells_CCA, reduction = "umap", shuffle = T, label = T, group.by = "integrated_snn_res.0.3") + ggtitle("res = 0.3")
d <- DimPlot(combined_Seurat_Bcells_CCA, reduction = "umap", shuffle = T, label = T, group.by = "integrated_snn_res.0.4") + ggtitle("res = 0.4")
e <- DimPlot(combined_Seurat_Bcells_CCA, reduction = "umap", shuffle = T, label = T, group.by = "integrated_snn_res.0.5") + ggtitle("res = 0.5")
f <- DimPlot(combined_Seurat_Bcells_CCA, reduction = "umap", shuffle = T, label = T, group.by = "integrated_snn_res.0.6") + ggtitle("res = 0.6")

ggarrange(a,b,c,d,e,f)

resolutions <- c("integrated_snn_res.0.1", "integrated_snn_res.0.2", "integrated_snn_res.0.3", "integrated_snn_res.0.4", "integrated_snn_res.0.5", "integrated_snn_res.0.6")

for (var in 1:length(resolutions)) {
  res <- resolutions[var]
  print(res)
  combined_Seurat_Bcells_CCA <- SetIdent(combined_Seurat_Bcells_CCA, value = res)
  Top.markers <- FindAllMarkers(object = combined_Seurat_Bcells_CCA, only.pos = TRUE, min.pct = 0.5, logfc.threshold = 0.5, min.diff.pct = 0.05,
                                test.use = "MAST", latent.vars = "dataset", assay = "RNA", return.thresh = 0.05)
  top10 <- Top.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
  sc_heatmap <- DoHeatmap(object = subset(combined_Seurat_Bcells_CCA, downsample = 1000), features = top10$gene, raster = F, assay = "RNA") +
    theme(axis.text.y = element_text(size = 6, face = "bold")) + NoLegend() + ggtitle(paste0("Human scRNAseq 132, B/Plasma cells only\nCCA ", res))
}

for (var in 1:length(resolutions)) {
  res <- resolutions[var]
  print(res)
  combined_Seurat_Bcells_CCA <- SetIdent(combined_Seurat_Bcells_CCA, value = res)
  VlnPlot(combined_Seurat_Bcells_CCA, c("nFeature_RNA", "nCount_RNA", "percent.mt"), pt.size = 0)
}

DefaultAssay(combined_Seurat_Bcells_CCA) <- "RNA"
FeaturePlot(combined_Seurat_Bcells_CCA, c("MS4A1", "CD19", "HLA-DRA", "CD27", "IGHD",
                                          "IGHG1", "JCHAIN", "IGHA1", "IGHM"), ncol = 5)

## Epithelial_inferCNVneg
combined_Seurat_epi_CCA <- readRDS("human_scrnaseq_132_dataset_cca_Epithelial_inferCNVneg_CCA.rds", refhook = NULL)
combined_Seurat_epi_CCA <- JoinLayers(combined_Seurat_epi_CCA, assay = "RNA")

combined_Seurat_epi_CCA <- FindClusters(combined_Seurat_epi_CCA, resolution = 0.1)
combined_Seurat_epi_CCA <- FindClusters(combined_Seurat_epi_CCA, resolution = 0.2)
combined_Seurat_epi_CCA <- FindClusters(combined_Seurat_epi_CCA, resolution = 0.3)
combined_Seurat_epi_CCA <- FindClusters(combined_Seurat_epi_CCA, resolution = 0.4)
combined_Seurat_epi_CCA <- FindClusters(combined_Seurat_epi_CCA, resolution = 0.5)
combined_Seurat_epi_CCA <- FindClusters(combined_Seurat_epi_CCA, resolution = 0.6)

combined_Seurat_epi_CCA$integrated_snn_res.0.1 <- factor(combined_Seurat_epi_CCA$integrated_snn_res.0.1, levels = c(as.character(0:(length(unique(combined_Seurat_epi_CCA$integrated_snn_res.0.1))-1))))
combined_Seurat_epi_CCA$integrated_snn_res.0.2 <- factor(combined_Seurat_epi_CCA$integrated_snn_res.0.2, levels = c(as.character(0:(length(unique(combined_Seurat_epi_CCA$integrated_snn_res.0.2))-1))))
combined_Seurat_epi_CCA$integrated_snn_res.0.3 <- factor(combined_Seurat_epi_CCA$integrated_snn_res.0.3, levels = c(as.character(0:(length(unique(combined_Seurat_epi_CCA$integrated_snn_res.0.3))-1))))
combined_Seurat_epi_CCA$integrated_snn_res.0.4 <- factor(combined_Seurat_epi_CCA$integrated_snn_res.0.4, levels = c(as.character(0:(length(unique(combined_Seurat_epi_CCA$integrated_snn_res.0.4))-1))))
combined_Seurat_epi_CCA$integrated_snn_res.0.5 <- factor(combined_Seurat_epi_CCA$integrated_snn_res.0.5, levels = c(as.character(0:(length(unique(combined_Seurat_epi_CCA$integrated_snn_res.0.5))-1))))
combined_Seurat_epi_CCA$integrated_snn_res.0.6 <- factor(combined_Seurat_epi_CCA$integrated_snn_res.0.6, levels = c(as.character(0:(length(unique(combined_Seurat_epi_CCA$integrated_snn_res.0.6))-1))))

a <- DimPlot(combined_Seurat_epi_CCA, reduction = "umap", shuffle = T, label = T, group.by = "integrated_snn_res.0.1") + ggtitle("res = 0.1")
b <- DimPlot(combined_Seurat_epi_CCA, reduction = "umap", shuffle = T, label = T, group.by = "integrated_snn_res.0.2") + ggtitle("res = 0.2")
c <- DimPlot(combined_Seurat_epi_CCA, reduction = "umap", shuffle = T, label = T, group.by = "integrated_snn_res.0.3") + ggtitle("res = 0.3")
d <- DimPlot(combined_Seurat_epi_CCA, reduction = "umap", shuffle = T, label = T, group.by = "integrated_snn_res.0.4") + ggtitle("res = 0.4")
e <- DimPlot(combined_Seurat_epi_CCA, reduction = "umap", shuffle = T, label = T, group.by = "integrated_snn_res.0.5") + ggtitle("res = 0.5")
f <- DimPlot(combined_Seurat_epi_CCA, reduction = "umap", shuffle = T, label = T, group.by = "integrated_snn_res.0.6") + ggtitle("res = 0.6")

ggarrange(a,b,c,d,e,f)

resolutions <- c("integrated_snn_res.0.1", "integrated_snn_res.0.2", "integrated_snn_res.0.3", "integrated_snn_res.0.4", "integrated_snn_res.0.5", "integrated_snn_res.0.6")

for (var in 1:length(resolutions)) {
  res <- resolutions[var]
  print(res)
  combined_Seurat_epi_CCA <- SetIdent(combined_Seurat_epi_CCA, value = res)
  Top.markers <- FindAllMarkers(object = combined_Seurat_epi_CCA, only.pos = TRUE, min.pct = 0.5, logfc.threshold = 0.5, min.diff.pct = 0.05,
                                test.use = "MAST", latent.vars = "dataset", assay = "RNA", return.thresh = 0.05)
  top10 <- Top.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
  sc_heatmap <- DoHeatmap(object = subset(combined_Seurat_epi_CCA, downsample = 1000), features = top10$gene, raster = F, assay = "RNA") +
    theme(axis.text.y = element_text(size = 6, face = "bold")) + NoLegend() + ggtitle(paste0("Human scRNAseq 132, inferCNVneg_epithelial only\nCCA ", res))
}

for (var in 1:length(resolutions)) {
  res <- resolutions[var]
  print(res)
  combined_Seurat_epi_CCA <- SetIdent(combined_Seurat_epi_CCA, value = res)
  VlnPlot(combined_Seurat_epi_CCA, c("nFeature_RNA", "nCount_RNA", "percent.mt"), pt.size = 0)
}

DefaultAssay(combined_Seurat_epi_CCA) <- "RNA"
FeaturePlot(combined_Seurat_epi_CCA, c("KRT8", "KRT18", "KRT14", "KRT17", "KRT5",
                                       "KRT19", "CDH1", "CLDN3", "ESR1", "TFF3"), ncol = 5)

# Fibroblasts
combined_Seurat_Fibroblast_CCA <- readRDS("human_scrnaseq_132_dataset_cca_Fibroblasts_CCA.rds", refhook = NULL)
combined_Seurat_Fibroblast_CCA <- JoinLayers(combined_Seurat_Fibroblast_CCA, assay = "RNA")

combined_Seurat_Fibroblast_CCA <- FindClusters(combined_Seurat_Fibroblast_CCA, resolution = 0.1)
combined_Seurat_Fibroblast_CCA <- FindClusters(combined_Seurat_Fibroblast_CCA, resolution = 0.2)
combined_Seurat_Fibroblast_CCA <- FindClusters(combined_Seurat_Fibroblast_CCA, resolution = 0.3)
combined_Seurat_Fibroblast_CCA <- FindClusters(combined_Seurat_Fibroblast_CCA, resolution = 0.4)
combined_Seurat_Fibroblast_CCA <- FindClusters(combined_Seurat_Fibroblast_CCA, resolution = 0.5)
combined_Seurat_Fibroblast_CCA <- FindClusters(combined_Seurat_Fibroblast_CCA, resolution = 0.6)

combined_Seurat_Fibroblast_CCA$integrated_snn_res.0.1 <- factor(combined_Seurat_Fibroblast_CCA$integrated_snn_res.0.1, levels = c(as.character(0:(length(unique(combined_Seurat_Fibroblast_CCA$integrated_snn_res.0.1))-1))))
combined_Seurat_Fibroblast_CCA$integrated_snn_res.0.2 <- factor(combined_Seurat_Fibroblast_CCA$integrated_snn_res.0.2, levels = c(as.character(0:(length(unique(combined_Seurat_Fibroblast_CCA$integrated_snn_res.0.2))-1))))
combined_Seurat_Fibroblast_CCA$integrated_snn_res.0.3 <- factor(combined_Seurat_Fibroblast_CCA$integrated_snn_res.0.3, levels = c(as.character(0:(length(unique(combined_Seurat_Fibroblast_CCA$integrated_snn_res.0.3))-1))))
combined_Seurat_Fibroblast_CCA$integrated_snn_res.0.4 <- factor(combined_Seurat_Fibroblast_CCA$integrated_snn_res.0.4, levels = c(as.character(0:(length(unique(combined_Seurat_Fibroblast_CCA$integrated_snn_res.0.4))-1))))
combined_Seurat_Fibroblast_CCA$integrated_snn_res.0.5 <- factor(combined_Seurat_Fibroblast_CCA$integrated_snn_res.0.5, levels = c(as.character(0:(length(unique(combined_Seurat_Fibroblast_CCA$integrated_snn_res.0.5))-1))))
combined_Seurat_Fibroblast_CCA$integrated_snn_res.0.6 <- factor(combined_Seurat_Fibroblast_CCA$integrated_snn_res.0.6, levels = c(as.character(0:(length(unique(combined_Seurat_Fibroblast_CCA$integrated_snn_res.0.6))-1))))

a <- DimPlot(combined_Seurat_Fibroblast_CCA, reduction = "umap", shuffle = T, label = T, group.by = "integrated_snn_res.0.1") + ggtitle("res = 0.1")
b <- DimPlot(combined_Seurat_Fibroblast_CCA, reduction = "umap", shuffle = T, label = T, group.by = "integrated_snn_res.0.2") + ggtitle("res = 0.2")
c <- DimPlot(combined_Seurat_Fibroblast_CCA, reduction = "umap", shuffle = T, label = T, group.by = "integrated_snn_res.0.3") + ggtitle("res = 0.3")
d <- DimPlot(combined_Seurat_Fibroblast_CCA, reduction = "umap", shuffle = T, label = T, group.by = "integrated_snn_res.0.4") + ggtitle("res = 0.4")
e <- DimPlot(combined_Seurat_Fibroblast_CCA, reduction = "umap", shuffle = T, label = T, group.by = "integrated_snn_res.0.5") + ggtitle("res = 0.5")
f <- DimPlot(combined_Seurat_Fibroblast_CCA, reduction = "umap", shuffle = T, label = T, group.by = "integrated_snn_res.0.6") + ggtitle("res = 0.6")

ggarrange(a,b,c,d,e,f)

combined_Seurat_Fibroblast_CCA <- FindClusters(combined_Seurat_Fibroblast_CCA, resolution = 0.15)
DimPlot(combined_Seurat_Fibroblast_CCA, shuffle = T, label = T)

resolutions <- c("integrated_snn_res.0.1", "integrated_snn_res.0.2", "integrated_snn_res.0.3", "integrated_snn_res.0.4", "integrated_snn_res.0.5", "integrated_snn_res.0.6", "integrated_snn_res.0.15")

for (var in 1:length(resolutions)) {
  res <- resolutions[var]
  print(res)
  combined_Seurat_Fibroblast_CCA <- SetIdent(combined_Seurat_Fibroblast_CCA, value = res)
  Top.markers <- FindAllMarkers(object = combined_Seurat_Fibroblast_CCA, only.pos = TRUE, min.pct = 0.5, logfc.threshold = 0.5, min.diff.pct = 0.05,
                                test.use = "MAST", latent.vars = "dataset", assay = "RNA", return.thresh = 0.05)
  top10 <- Top.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
  sc_heatmap <- DoHeatmap(object = subset(combined_Seurat_Fibroblast_CCA, downsample = 1000), features = top10$gene, raster = F, assay = "RNA") +
    theme(axis.text.y = element_text(size = 6, face = "bold")) + NoLegend() + ggtitle(paste0("Human scRNAseq 132, Fibroblasts only\nCCA ", res))
}

for (var in 1:length(resolutions)) {
  res <- resolutions[var]
  print(res)
  combined_Seurat_Fibroblast_CCA <- SetIdent(combined_Seurat_Fibroblast_CCA, value = res)
  VlnPlot(combined_Seurat_Fibroblast_CCA, c("nFeature_RNA", "nCount_RNA", "percent.mt"), pt.size = 0)
}

DefaultAssay(combined_Seurat_Fibroblast_CCA) <- "RNA"
FeaturePlot(combined_Seurat_Fibroblast_CCA, c("ALDH1A1", "KLF4", "CXCL12", "CXCL14", "C3", # MSC/iCAF markers
                                              "IFIT3", "ISG15", "ACTA2", "COL1A1", "POSTN", # MyCAF markers
                                              "CXCL1", "CXCL2", "CXCL3", "CXCL8", "MMP3"), ncol = 5) # Normal fibroblast

## Macrophage/monocytes
combined_Seurat_Mac_Mono_CCA <- readRDS("human_scrnaseq_132_dataset_cca_Mac_Mono_CCA.rds", refhook = NULL)
combined_Seurat_Mac_Mono_CCA <- JoinLayers(combined_Seurat_Mac_Mono_CCA, assay = "RNA")

combined_Seurat_Mac_Mono_CCA <- FindClusters(combined_Seurat_Mac_Mono_CCA, resolution = 0.2)
combined_Seurat_Mac_Mono_CCA <- FindClusters(combined_Seurat_Mac_Mono_CCA, resolution = 0.3)
combined_Seurat_Mac_Mono_CCA <- FindClusters(combined_Seurat_Mac_Mono_CCA, resolution = 0.4)
combined_Seurat_Mac_Mono_CCA <- FindClusters(combined_Seurat_Mac_Mono_CCA, resolution = 0.5)
combined_Seurat_Mac_Mono_CCA <- FindClusters(combined_Seurat_Mac_Mono_CCA, resolution = 0.6)
combined_Seurat_Mac_Mono_CCA <- FindClusters(combined_Seurat_Mac_Mono_CCA, resolution = 0.7)

combined_Seurat_Mac_Mono_CCA$integrated_snn_res.0.2 <- factor(combined_Seurat_Mac_Mono_CCA$integrated_snn_res.0.2, levels = c(as.character(0:(length(unique(combined_Seurat_Mac_Mono_CCA$integrated_snn_res.0.2))-1))))
combined_Seurat_Mac_Mono_CCA$integrated_snn_res.0.3 <- factor(combined_Seurat_Mac_Mono_CCA$integrated_snn_res.0.3, levels = c(as.character(0:(length(unique(combined_Seurat_Mac_Mono_CCA$integrated_snn_res.0.3))-1))))
combined_Seurat_Mac_Mono_CCA$integrated_snn_res.0.4 <- factor(combined_Seurat_Mac_Mono_CCA$integrated_snn_res.0.4, levels = c(as.character(0:(length(unique(combined_Seurat_Mac_Mono_CCA$integrated_snn_res.0.4))-1))))
combined_Seurat_Mac_Mono_CCA$integrated_snn_res.0.5 <- factor(combined_Seurat_Mac_Mono_CCA$integrated_snn_res.0.5, levels = c(as.character(0:(length(unique(combined_Seurat_Mac_Mono_CCA$integrated_snn_res.0.5))-1))))
combined_Seurat_Mac_Mono_CCA$integrated_snn_res.0.6 <- factor(combined_Seurat_Mac_Mono_CCA$integrated_snn_res.0.6, levels = c(as.character(0:(length(unique(combined_Seurat_Mac_Mono_CCA$integrated_snn_res.0.6))-1))))
combined_Seurat_Mac_Mono_CCA$integrated_snn_res.0.7 <- factor(combined_Seurat_Mac_Mono_CCA$integrated_snn_res.0.7, levels = c(as.character(0:(length(unique(combined_Seurat_Mac_Mono_CCA$integrated_snn_res.0.7))-1))))

a <- DimPlot(combined_Seurat_Mac_Mono_CCA, reduction = "umap", shuffle = T, label = T, group.by = "integrated_snn_res.0.2") + ggtitle("res = 0.2")
b <- DimPlot(combined_Seurat_Mac_Mono_CCA, reduction = "umap", shuffle = T, label = T, group.by = "integrated_snn_res.0.3") + ggtitle("res = 0.3")
c <- DimPlot(combined_Seurat_Mac_Mono_CCA, reduction = "umap", shuffle = T, label = T, group.by = "integrated_snn_res.0.4") + ggtitle("res = 0.4")
d <- DimPlot(combined_Seurat_Mac_Mono_CCA, reduction = "umap", shuffle = T, label = T, group.by = "integrated_snn_res.0.5") + ggtitle("res = 0.5")
e <- DimPlot(combined_Seurat_Mac_Mono_CCA, reduction = "umap", shuffle = T, label = T, group.by = "integrated_snn_res.0.6") + ggtitle("res = 0.6")
f <- DimPlot(combined_Seurat_Mac_Mono_CCA, reduction = "umap", shuffle = T, label = T, group.by = "integrated_snn_res.0.7") + ggtitle("res = 0.7")

ggarrange(a,b,c,d,e,f)

resolutions <- c("integrated_snn_res.0.2", "integrated_snn_res.0.3", "integrated_snn_res.0.4", "integrated_snn_res.0.5", "integrated_snn_res.0.6", "integrated_snn_res.0.7")

for (var in 1:length(resolutions)) {
  res <- resolutions[var]
  print(res)
  combined_Seurat_Mac_Mono_CCA <- SetIdent(combined_Seurat_Mac_Mono_CCA, value = res)
  Top.markers <- FindAllMarkers(object = combined_Seurat_Mac_Mono_CCA, only.pos = TRUE, min.pct = 0.5, logfc.threshold = 0.5, min.diff.pct = 0.05,
                                test.use = "MAST", latent.vars = "dataset", assay = "RNA", return.thresh = 0.05)
  top10 <- Top.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
  sc_heatmap <- DoHeatmap(object = subset(combined_Seurat_Mac_Mono_CCA, downsample = 1000), features = top10$gene, raster = F, assay = "RNA") +
    theme(axis.text.y = element_text(size = 6, face = "bold")) + NoLegend() + ggtitle(paste0("Human scRNAseq 132, Mac/Mono only\nCCA ", res))
}

for (var in 1:length(resolutions)) {
  res <- resolutions[var]
  print(res)
  combined_Seurat_Mac_Mono_CCA <- SetIdent(combined_Seurat_Mac_Mono_CCA, value = res)
  VlnPlot(combined_Seurat_Mac_Mono_CCA, c("nFeature_RNA", "nCount_RNA", "percent.mt"), pt.size = 0)
}

DefaultAssay(combined_Seurat_Mac_Mono_CCA) <- "RNA"
FeaturePlot(combined_Seurat_Mac_Mono_CCA, c("FOLR2", "S100A8", "APOE", "TREM2", "IFIT3",
                                            "CCR7", "CLEC10A", "SPP1", "FABP5", "MT1X"), ncol = 5)

FeaturePlot(combined_Seurat_Mac_Mono_CCA, c("CSF1R", "CXCL9", "CXCR2", "FABP5",
                                           "FOLR2", "LYVE1", "MRC1", "S100A8",
                                           "S100A9", "SPP1", "TREM2", "HLA-DRA"), ncol = 4)

### PVL
combined_Seurat_PVL_CCA <- readRDS("human_scrnaseq_132_dataset_cca_PVL_CCA.rds", refhook = NULL)
combined_Seurat_PVL_CCA <- JoinLayers(combined_Seurat_PVL_CCA, assay = "RNA")

combined_Seurat_PVL_CCA <- FindClusters(combined_Seurat_PVL_CCA, resolution = 0.1)
combined_Seurat_PVL_CCA <- FindClusters(combined_Seurat_PVL_CCA, resolution = 0.2)
combined_Seurat_PVL_CCA <- FindClusters(combined_Seurat_PVL_CCA, resolution = 0.3)
combined_Seurat_PVL_CCA <- FindClusters(combined_Seurat_PVL_CCA, resolution = 0.4)
combined_Seurat_PVL_CCA <- FindClusters(combined_Seurat_PVL_CCA, resolution = 0.5)
combined_Seurat_PVL_CCA <- FindClusters(combined_Seurat_PVL_CCA, resolution = 0.6)

combined_Seurat_PVL_CCA$integrated_snn_res.0.1 <- factor(combined_Seurat_PVL_CCA$integrated_snn_res.0.1, levels = c(as.character(0:(length(unique(combined_Seurat_PVL_CCA$integrated_snn_res.0.1))-1))))
combined_Seurat_PVL_CCA$integrated_snn_res.0.2 <- factor(combined_Seurat_PVL_CCA$integrated_snn_res.0.2, levels = c(as.character(0:(length(unique(combined_Seurat_PVL_CCA$integrated_snn_res.0.2))-1))))
combined_Seurat_PVL_CCA$integrated_snn_res.0.3 <- factor(combined_Seurat_PVL_CCA$integrated_snn_res.0.3, levels = c(as.character(0:(length(unique(combined_Seurat_PVL_CCA$integrated_snn_res.0.3))-1))))
combined_Seurat_PVL_CCA$integrated_snn_res.0.4 <- factor(combined_Seurat_PVL_CCA$integrated_snn_res.0.4, levels = c(as.character(0:(length(unique(combined_Seurat_PVL_CCA$integrated_snn_res.0.4))-1))))
combined_Seurat_PVL_CCA$integrated_snn_res.0.5 <- factor(combined_Seurat_PVL_CCA$integrated_snn_res.0.5, levels = c(as.character(0:(length(unique(combined_Seurat_PVL_CCA$integrated_snn_res.0.5))-1))))
combined_Seurat_PVL_CCA$integrated_snn_res.0.6 <- factor(combined_Seurat_PVL_CCA$integrated_snn_res.0.6, levels = c(as.character(0:(length(unique(combined_Seurat_PVL_CCA$integrated_snn_res.0.6))-1))))

a <- DimPlot(combined_Seurat_PVL_CCA, reduction = "umap", shuffle = T, label = T, group.by = "integrated_snn_res.0.1") + ggtitle("res = 0.1")
b <- DimPlot(combined_Seurat_PVL_CCA, reduction = "umap", shuffle = T, label = T, group.by = "integrated_snn_res.0.2") + ggtitle("res = 0.2")
c <- DimPlot(combined_Seurat_PVL_CCA, reduction = "umap", shuffle = T, label = T, group.by = "integrated_snn_res.0.3") + ggtitle("res = 0.3")
d <- DimPlot(combined_Seurat_PVL_CCA, reduction = "umap", shuffle = T, label = T, group.by = "integrated_snn_res.0.4") + ggtitle("res = 0.4")
e <- DimPlot(combined_Seurat_PVL_CCA, reduction = "umap", shuffle = T, label = T, group.by = "integrated_snn_res.0.5") + ggtitle("res = 0.5")
f <- DimPlot(combined_Seurat_PVL_CCA, reduction = "umap", shuffle = T, label = T, group.by = "integrated_snn_res.0.6") + ggtitle("res = 0.6")

ggarrange(a,b,c,d,e,f)

resolutions <- c("integrated_snn_res.0.1", "integrated_snn_res.0.2", "integrated_snn_res.0.3", "integrated_snn_res.0.4", "integrated_snn_res.0.5", "integrated_snn_res.0.6")

for (var in 1:length(resolutions)) {
  res <- resolutions[var]
  print(res)
  combined_Seurat_PVL_CCA <- SetIdent(combined_Seurat_PVL_CCA, value = res)
  Top.markers <- FindAllMarkers(object = combined_Seurat_PVL_CCA, only.pos = TRUE, min.pct = 0.5, logfc.threshold = 0.5, min.diff.pct = 0.05,
                                test.use = "MAST", latent.vars = "dataset", assay = "RNA", return.thresh = 0.05)
  top10 <- Top.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
  sc_heatmap <- DoHeatmap(object = subset(combined_Seurat_PVL_CCA, downsample = 1000), features = top10$gene, raster = F, assay = "RNA") +
    theme(axis.text.y = element_text(size = 6, face = "bold")) + NoLegend() + ggtitle(paste0("Human scRNAseq 132, PVL only\nCCA ", res))
}

for (var in 1:length(resolutions)) {
  res <- resolutions[var]
  print(res)
  combined_Seurat_PVL_CCA <- SetIdent(combined_Seurat_PVL_CCA, value = res)
  VlnPlot(combined_Seurat_PVL_CCA, c("nFeature_RNA", "nCount_RNA", "percent.mt"), pt.size = 0)
}

DefaultAssay(combined_Seurat_PVL_CCA) <- "RNA"
FeaturePlot(combined_Seurat_PVL_CCA, c("ACTA2", "MCAM", "MYH11", "CD36", "MKI67",
                                       "AKR1C1", "THY1", "POSTN", "HMOX1", "CXCL2"), ncol = 5)

### Endothelial
combined_Seurat_Endothelial_CCA <- readRDS("human_scrnaseq_132_dataset_cca_Endothelial_CCA.rds", refhook = NULL)
combined_Seurat_Endothelial_CCA <- JoinLayers(combined_Seurat_Endothelial_CCA, assay = "RNA")

combined_Seurat_Endothelial_CCA <- FindClusters(combined_Seurat_Endothelial_CCA, resolution = 0.1)
combined_Seurat_Endothelial_CCA <- FindClusters(combined_Seurat_Endothelial_CCA, resolution = 0.2)
combined_Seurat_Endothelial_CCA <- FindClusters(combined_Seurat_Endothelial_CCA, resolution = 0.3)
combined_Seurat_Endothelial_CCA <- FindClusters(combined_Seurat_Endothelial_CCA, resolution = 0.4)
combined_Seurat_Endothelial_CCA <- FindClusters(combined_Seurat_Endothelial_CCA, resolution = 0.5)
combined_Seurat_Endothelial_CCA <- FindClusters(combined_Seurat_Endothelial_CCA, resolution = 0.6)

combined_Seurat_Endothelial_CCA$integrated_snn_res.0.1 <- factor(combined_Seurat_Endothelial_CCA$integrated_snn_res.0.1, levels = c(as.character(0:(length(unique(combined_Seurat_Endothelial_CCA$integrated_snn_res.0.1))-1))))
combined_Seurat_Endothelial_CCA$integrated_snn_res.0.2 <- factor(combined_Seurat_Endothelial_CCA$integrated_snn_res.0.2, levels = c(as.character(0:(length(unique(combined_Seurat_Endothelial_CCA$integrated_snn_res.0.2))-1))))
combined_Seurat_Endothelial_CCA$integrated_snn_res.0.3 <- factor(combined_Seurat_Endothelial_CCA$integrated_snn_res.0.3, levels = c(as.character(0:(length(unique(combined_Seurat_Endothelial_CCA$integrated_snn_res.0.3))-1))))
combined_Seurat_Endothelial_CCA$integrated_snn_res.0.4 <- factor(combined_Seurat_Endothelial_CCA$integrated_snn_res.0.4, levels = c(as.character(0:(length(unique(combined_Seurat_Endothelial_CCA$integrated_snn_res.0.4))-1))))
combined_Seurat_Endothelial_CCA$integrated_snn_res.0.5 <- factor(combined_Seurat_Endothelial_CCA$integrated_snn_res.0.5, levels = c(as.character(0:(length(unique(combined_Seurat_Endothelial_CCA$integrated_snn_res.0.5))-1))))
combined_Seurat_Endothelial_CCA$integrated_snn_res.0.6 <- factor(combined_Seurat_Endothelial_CCA$integrated_snn_res.0.6, levels = c(as.character(0:(length(unique(combined_Seurat_Endothelial_CCA$integrated_snn_res.0.6))-1))))

a <- DimPlot(combined_Seurat_Endothelial_CCA, reduction = "umap", shuffle = T, label = T, group.by = "integrated_snn_res.0.1") + ggtitle("res = 0.1")
b <- DimPlot(combined_Seurat_Endothelial_CCA, reduction = "umap", shuffle = T, label = T, group.by = "integrated_snn_res.0.2") + ggtitle("res = 0.2")
c <- DimPlot(combined_Seurat_Endothelial_CCA, reduction = "umap", shuffle = T, label = T, group.by = "integrated_snn_res.0.3") + ggtitle("res = 0.3")
d <- DimPlot(combined_Seurat_Endothelial_CCA, reduction = "umap", shuffle = T, label = T, group.by = "integrated_snn_res.0.4") + ggtitle("res = 0.4")
e <- DimPlot(combined_Seurat_Endothelial_CCA, reduction = "umap", shuffle = T, label = T, group.by = "integrated_snn_res.0.5") + ggtitle("res = 0.5")
f <- DimPlot(combined_Seurat_Endothelial_CCA, reduction = "umap", shuffle = T, label = T, group.by = "integrated_snn_res.0.6") + ggtitle("res = 0.6")

ggarrange(a,b,c,d,e,f)

resolutions <- c("integrated_snn_res.0.1", "integrated_snn_res.0.2", "integrated_snn_res.0.3", "integrated_snn_res.0.4", "integrated_snn_res.0.5", "integrated_snn_res.0.6")

for (var in 1:length(resolutions)) {
  res <- resolutions[var]
  print(res)
  combined_Seurat_Endothelial_CCA <- SetIdent(combined_Seurat_Endothelial_CCA, value = res)
  Top.markers <- FindAllMarkers(object = combined_Seurat_Endothelial_CCA, only.pos = TRUE, min.pct = 0.5, logfc.threshold = 0.5, min.diff.pct = 0.05,
                                test.use = "MAST", latent.vars = "dataset", assay = "RNA", return.thresh = 0.05)
  top10 <- Top.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
  sc_heatmap <- DoHeatmap(object = subset(combined_Seurat_Endothelial_CCA, downsample = 1000), features = top10$gene, raster = F, assay = "RNA") +
    theme(axis.text.y = element_text(size = 6, face = "bold")) + NoLegend() + ggtitle(paste0("Human scRNAseq 132, Endothelial only\nCCA ", res))
}

for (var in 1:length(resolutions)) {
  res <- resolutions[var]
  print(res)
  combined_Seurat_Endothelial_CCA <- SetIdent(combined_Seurat_Endothelial_CCA, value = res)
  VlnPlot(combined_Seurat_Endothelial_CCA, c("nFeature_RNA", "nCount_RNA", "percent.mt"), pt.size = 0)
}

DefaultAssay(combined_Seurat_Endothelial_CCA) <- "RNA"
FeaturePlot(combined_Seurat_Endothelial_CCA, c("CD34", "PECAM1", "VWF", "LYVE1", "ACKR1",
                                               "RGS5", "CXCL12", "HMOX1", "HLA-DRA", "DLL4"), ncol = 5)
