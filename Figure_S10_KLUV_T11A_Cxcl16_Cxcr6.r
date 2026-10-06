set.seed(1)

library(Seurat)
library(ggpubr)
library(dplyr)

mouse_seurat <- readRDS("KLUV_T11A_NT_DH_2019_proc.rds", refhook = NULL)

### S_Figure A-D
ggarrange(DimPlot(object = mouse_seurat, reduction = "umap", label = F, pt.size = 1, group.by = "sample", shuffle = T),
          DimPlot(object = mouse_seurat, reduction = "umap", label = T, pt.size = 1, group.by = "cellType_major_cluster", shuffle = T) + NoLegend(),
          FeaturePlot(mouse_seurat, "Cxcl16"), FeaturePlot(mouse_seurat, "Cxcr6"))

x <- FindMarkers(mouse_seurat, ident.1 = "Tumor_KPB25L-UV", ident.2 = "Tumor_T11-Apobec", group.by = "cellType_major_cluster", min.pct.diff = 0.1)
y <- FindMarkers(subset(mouse_seurat, cellType_major_cluster == "T cells"), ident.1 = "KPB25L-UV", ident.2 = "T11-Apobec", group.by = "sample")

### S_Figure E
VlnPlot(subset(mouse_seurat, grepl("Tumor", cellType_major_cluster)), "Cxcl16", group.by = "sample") + NoLegend() +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 1)) +
  ylim(0,3.5) + annotate("text", x = "KPB25L-UV", y = 3.25, label = "Fold change = ~2.67\np.adjusted = 0")

### S_Figure F
VlnPlot(subset(mouse_seurat, grepl("T cells", cellType_major_cluster)), "Cxcr6", group.by = "sample") + NoLegend() +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 1))
