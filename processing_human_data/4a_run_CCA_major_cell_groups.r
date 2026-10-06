### This script runs CCA integration on each major cell group and saves the resulting Seurat objects

library(Seurat)
set.seed(1)

print("Reading in combined dataset")
combined_CCA <- readRDS("all_combined_samples_cca_curated.rds", refhook = NULL)

SeuratObject <- "human_scrnaseq_132_dataset_cca"

combined_CCA@assays$integrated <- NULL
DefaultAssay(combined_CCA) <- "RNA"
combined_CCA <- JoinLayers(combined_CCA, assay = "RNA")

### Subset T cells only
print("Subsetting T cells only")
combined_CCA_Tcells <- subset(combined_CCA, cellType_major == "T-cells")

print("Splitting object by dataset")
all.list <- SplitObject(combined_CCA_Tcells, split.by = "dataset")

print("Process datasets individually")
all.list <- lapply(X = all.list, FUN = function(x) {
  x <- NormalizeData(x)
  x <- FindVariableFeatures(x, selection.method = "vst", nfeatures = 2000)})

print("Run CCA")
features <- SelectIntegrationFeatures(object.list = all.list, nfeatures = 2000)
all.anchors <- FindIntegrationAnchors(object.list = all.list, anchor.features = features, dims = 1:50)
rm(all.list)
gc()
combined_CCA_Tcells_CCA <- IntegrateData(anchorset = all.anchors, dims = 1:50)

combined_CCA_Tcells_CCA <- ScaleData(combined_CCA_Tcells_CCA, verbose = FALSE)
combined_CCA_Tcells_CCA <- RunPCA(combined_CCA_Tcells_CCA, npcs = 50, verbose = FALSE)
combined_CCA_Tcells_CCA <- FindNeighbors(combined_CCA_Tcells_CCA, reduction = "pca", dims = 1:50)
combined_CCA_Tcells_CCA <- FindClusters(combined_CCA_Tcells_CCA, resolution = 0.1)
combined_CCA_Tcells_CCA <- RunUMAP(combined_CCA_Tcells_CCA, dims = 1:50)

print("Save RDS file")
saveRDS(combined_CCA_Tcells_CCA, paste0(SeuratObject, "_Tcells_CCA.rds"), refhook = NULL)
rm(combined_CCA_Tcells, combined_CCA_Tcells_CCA)
gc()

### Subset B cells only
print("Subsetting B cells and plasmablasts only")
combined_CCA_Bcells <- subset(combined_CCA, cellType_major == "B-cells" | cellType_major == "Plasmablasts")

print("Splitting object by dataset")
all.list <- SplitObject(combined_CCA_Bcells, split.by = "dataset")

print("Process datasets individually")
all.list <- lapply(X = all.list, FUN = function(x) {
  x <- NormalizeData(x)
  x <- FindVariableFeatures(x, selection.method = "vst", nfeatures = 2000)})

print("Run CCA")
features <- SelectIntegrationFeatures(object.list = all.list, nfeatures = 2000)
all.anchors <- FindIntegrationAnchors(object.list = all.list, anchor.features = features, dims = 1:50)
rm(all.list)
gc()
combined_CCA_Bcells_CCA <- IntegrateData(anchorset = all.anchors, dims = 1:50)

combined_CCA_Bcells_CCA <- ScaleData(combined_CCA_Bcells_CCA, verbose = FALSE)
combined_CCA_Bcells_CCA <- RunPCA(combined_CCA_Bcells_CCA, npcs = 50, verbose = FALSE)
combined_CCA_Bcells_CCA <- FindNeighbors(combined_CCA_Bcells_CCA, reduction = "pca", dims = 1:50)
combined_CCA_Bcells_CCA <- FindClusters(combined_CCA_Bcells_CCA, resolution = 0.1)
combined_CCA_Bcells_CCA <- RunUMAP(combined_CCA_Bcells_CCA, dims = 1:50)

print("Save RDS file")
saveRDS(combined_CCA_Bcells_CCA, paste0(SeuratObject, "_Bcells_Plasmablasts_CCA.rds"), refhook = NULL)
rm(combined_CCA_Bcells, combined_CCA_Bcells_CCA)
gc()

### Subset Myeloid cells only
print("Subsetting Myeloid cells only")
combined_CCA_Myeloid <- subset(combined_CCA, cellType_major == "Myeloid")

print("Splitting object by dataset")
all.list <- SplitObject(combined_CCA_Myeloid, split.by = "dataset")

print("Process datasets individually")
all.list <- lapply(X = all.list, FUN = function(x) {
  x <- NormalizeData(x)
  x <- FindVariableFeatures(x, selection.method = "vst", nfeatures = 2000)})

print("Run CCA")
features <- SelectIntegrationFeatures(object.list = all.list, nfeatures = 2000)
all.anchors <- FindIntegrationAnchors(object.list = all.list, anchor.features = features, dims = 1:50)
rm(all.list)
gc()
combined_CCA_Myeloid_CCA <- IntegrateData(anchorset = all.anchors, dims = 1:50)

combined_CCA_Myeloid_CCA <- ScaleData(combined_CCA_Myeloid_CCA, verbose = FALSE)
combined_CCA_Myeloid_CCA <- RunPCA(combined_CCA_Myeloid_CCA, npcs = 50, verbose = FALSE)
combined_CCA_Myeloid_CCA <- FindNeighbors(combined_CCA_Myeloid_CCA, reduction = "pca", dims = 1:50)
combined_CCA_Myeloid_CCA <- FindClusters(combined_CCA_Myeloid_CCA, resolution = 0.1)
combined_CCA_Myeloid_CCA <- RunUMAP(combined_CCA_Myeloid_CCA, dims = 1:50)

print("Save RDS file")
saveRDS(combined_CCA_Myeloid_CCA, paste0(SeuratObject, "_Myeloid_CCA.rds"), refhook = NULL)
rm(combined_CCA_Myeloid, combined_CCA_Myeloid_CCA)
gc()

### Subset Epithelial_inferCNVneg cells only
print("Subsetting Epithelial_inferCNVneg cells only")
combined_CCA_epi <- subset(combined_CCA, cellType_major == "Epithelial_inferCNVneg")

print("Splitting object by dataset")
all.list <- SplitObject(combined_CCA_epi, split.by = "dataset")

print("Process datasets individually")
all.list <- lapply(X = all.list, FUN = function(x) {
  x <- NormalizeData(x)
  x <- FindVariableFeatures(x, selection.method = "vst", nfeatures = 2000)})

print("Run CCA")
features <- SelectIntegrationFeatures(object.list = all.list, nfeatures = 2000)
all.anchors <- FindIntegrationAnchors(object.list = all.list, anchor.features = features, dims = 1:50)
rm(all.list)
gc()
combined_CCA_epi_CCA <- IntegrateData(anchorset = all.anchors, dims = 1:50)

combined_CCA_epi_CCA <- ScaleData(combined_CCA_epi_CCA, verbose = FALSE)
combined_CCA_epi_CCA <- RunPCA(combined_CCA_epi_CCA, npcs = 50, verbose = FALSE)
combined_CCA_epi_CCA <- FindNeighbors(combined_CCA_epi_CCA, reduction = "pca", dims = 1:50)
combined_CCA_epi_CCA <- FindClusters(combined_CCA_epi_CCA, resolution = 0.1)
combined_CCA_epi_CCA <- RunUMAP(combined_CCA_epi_CCA, dims = 1:50)

print("Save RDS file")
saveRDS(combined_CCA_epi_CCA, paste0(SeuratObject, "_Epithelial_inferCNVneg_CCA.rds"), refhook = NULL)
rm(combined_CCA_epi, combined_CCA_epi_CCA)
gc()

### Subset fibroblasts only
print("Subsetting Fibroblasts only")
combined_CCA_CAFs <- subset(combined_CCA, cellType_major == "Fibroblasts")

print("Splitting object by dataset")
all.list <- SplitObject(combined_CCA_CAFs, split.by = "dataset")

print("Process datasets individually")
all.list <- lapply(X = all.list, FUN = function(x) {
  x <- NormalizeData(x)
  x <- FindVariableFeatures(x, selection.method = "vst", nfeatures = 2000)})

print("Run CCA")
features <- SelectIntegrationFeatures(object.list = all.list, nfeatures = 2000)
all.anchors <- FindIntegrationAnchors(object.list = all.list, anchor.features = features, dims = 1:50)
rm(all.list)
gc()
combined_CCA_CAFs_CCA <- IntegrateData(anchorset = all.anchors, dims = 1:50)

combined_CCA_CAFs_CCA <- ScaleData(combined_CCA_CAFs_CCA, verbose = FALSE)
combined_CCA_CAFs_CCA <- RunPCA(combined_CCA_CAFs_CCA, npcs = 50, verbose = FALSE)
combined_CCA_CAFs_CCA <- FindNeighbors(combined_CCA_CAFs_CCA, reduction = "pca", dims = 1:50)
combined_CCA_CAFs_CCA <- FindClusters(combined_CCA_CAFs_CCA, resolution = 0.1)
combined_CCA_CAFs_CCA <- RunUMAP(combined_CCA_CAFs_CCA, dims = 1:50)

print("Save RDS file")
saveRDS(combined_CCA_CAFs_CCA, paste0(SeuratObject, "_Fibroblasts_CCA.rds"), refhook = NULL)
rm(combined_CCA_CAFs, combined_CCA_CAFs_CCA)
gc()

### Subset macrophages only and CCA
combined_Seurat_Myeloid_CCA <- readRDS("human_scrnaseq_132_dataset_cca_Myeloid_CCA.rds", refhook = NULL)
combined_Seurat_Myeloid_CCA <- FindClusters(combined_Seurat_Myeloid_CCA, resolution = 0.1)

combined_Mac_Mono <- subset(combined_Seurat_Myeloid_CCA, integrated_snn_res.0.1 == 0 | integrated_snn_res.0.1 == 1 | integrated_snn_res.0.1 == 7)
combined_Mac_Mono@assays$integrated <- NULL
DefaultAssay(combined_Mac_Mono) <- "RNA"
combined_Mac_Mono <- JoinLayers(combined_Mac_Mono, assay = "RNA")

print("Splitting object by dataset")
all.list <- SplitObject(combined_Mac_Mono, split.by = "dataset")

print("Process datasets individually")
all.list <- lapply(X = all.list, FUN = function(x) {
  x <- NormalizeData(x)
  x <- FindVariableFeatures(x, selection.method = "vst", nfeatures = 2000)})

print("Run CCA")
features <- SelectIntegrationFeatures(object.list = all.list, nfeatures = 2000)
all.anchors <- FindIntegrationAnchors(object.list = all.list, anchor.features = features, dims = 1:50)
rm(all.list)
gc()
combined_Mac_Mono_CCA <- IntegrateData(anchorset = all.anchors, dims = 1:50)

combined_Mac_Mono_CCA <- ScaleData(combined_Mac_Mono_CCA, verbose = FALSE)
combined_Mac_Mono_CCA <- RunPCA(combined_Mac_Mono_CCA, npcs = 50, verbose = FALSE)
combined_Mac_Mono_CCA <- FindNeighbors(combined_Mac_Mono_CCA, reduction = "pca", dims = 1:50)
combined_Mac_Mono_CCA <- FindClusters(combined_Mac_Mono_CCA, resolution = 0.1)
combined_Mac_Mono_CCA <- RunUMAP(combined_Mac_Mono_CCA, dims = 1:50)

print("Save RDS file")
saveRDS(combined_Mac_Mono_CCA, paste0(SeuratObject, "_Mac_Mono_CCA_new.rds"), refhook = NULL)
rm(combined_Mac_Mono, combined_Mac_Mono_CCA)
gc()

### Subset PVL only
print("Subsetting PVL only")
combined_CCA_PVL <- subset(combined_CCA, cellType_major == "PVL")

print("Splitting object by dataset")
all.list <- SplitObject(combined_CCA_PVL, split.by = "dataset")

print("Process datasets individually")
all.list <- lapply(X = all.list, FUN = function(x) {
  x <- NormalizeData(x)
  x <- FindVariableFeatures(x, selection.method = "vst", nfeatures = 2000)})

print("Run CCA")
features <- SelectIntegrationFeatures(object.list = all.list, nfeatures = 2000)
all.anchors <- FindIntegrationAnchors(object.list = all.list, anchor.features = features, dims = 1:50)
rm(all.list)
gc()
combined_CCA_PVL_CCA <- IntegrateData(anchorset = all.anchors, dims = 1:50)

combined_CCA_PVL_CCA <- ScaleData(combined_CCA_PVL_CCA, verbose = FALSE)
combined_CCA_PVL_CCA <- RunPCA(combined_CCA_PVL_CCA, npcs = 50, verbose = FALSE)
combined_CCA_PVL_CCA <- FindNeighbors(combined_CCA_PVL_CCA, reduction = "pca", dims = 1:50)
combined_CCA_PVL_CCA <- FindClusters(combined_CCA_PVL_CCA, resolution = 0.1)
combined_CCA_PVL_CCA <- RunUMAP(combined_CCA_PVL_CCA, dims = 1:50)

print("Save RDS file")
saveRDS(combined_CCA_PVL_CCA, paste0(SeuratObject, "_PVL_CCA.rds"), refhook = NULL)
rm(combined_CCA_PVL, combined_CCA_PVL_CCA)
gc()

### Subset Endothelial only
print("Subsetting Endothelial only")
combined_CCA_Endothelial <- subset(combined_CCA, cellType_major == "Endothelial")

print("Splitting object by dataset")
all.list <- SplitObject(combined_CCA_Endothelial, split.by = "dataset")

print("Process datasets individually")
all.list <- lapply(X = all.list, FUN = function(x) {
  x <- NormalizeData(x)
  x <- FindVariableFeatures(x, selection.method = "vst", nfeatures = 2000)})

print("Run CCA")
features <- SelectIntegrationFeatures(object.list = all.list, nfeatures = 2000)
all.anchors <- FindIntegrationAnchors(object.list = all.list, anchor.features = features, dims = 1:50)
rm(all.list)
gc()
combined_CCA_Endothelial_CCA <- IntegrateData(anchorset = all.anchors, dims = 1:50)

combined_CCA_Endothelial_CCA <- ScaleData(combined_CCA_Endothelial_CCA, verbose = FALSE)
combined_CCA_Endothelial_CCA <- RunPCA(combined_CCA_Endothelial_CCA, npcs = 50, verbose = FALSE)
combined_CCA_Endothelial_CCA <- FindNeighbors(combined_CCA_Endothelial_CCA, reduction = "pca", dims = 1:50)
combined_CCA_Endothelial_CCA <- FindClusters(combined_CCA_Endothelial_CCA, resolution = 0.1)
combined_CCA_Endothelial_CCA <- RunUMAP(combined_CCA_Endothelial_CCA, dims = 1:50)

print("Save RDS file")
saveRDS(combined_CCA_Endothelial_CCA, paste0(SeuratObject, "_Endothelial_CCA.rds"), refhook = NULL)
rm(combined_CCA_Endothelial, combined_CCA_Endothelial_CCA)
gc()
