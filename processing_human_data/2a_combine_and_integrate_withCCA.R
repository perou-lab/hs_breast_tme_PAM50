#Integrate datasets with CCA
#Alec Lobanov

library(Seurat)
library(data.table)
library(ggplot2)
library(tibble)
library(dplyr)
set.seed(1)

## Regner Dataset
Regner_rna <- readRDS('combined_processed_regner_samples_all.rds')
Regner_rna$celltypeLabel <- Regner_rna$SingleR
Regner_rna$SingleR <- NULL
Regner_rna$sample <- Regner_rna$orig.ident
Regner_rna$dataset <- 'Regner'

## Wu Dataset
Wu_rna <- readRDS('combined_processed_wu_samples.rds')
Wu_rna$celltypeLabel <- Wu_rna$celltype_major
Wu_rna$celltype_major <- NULL
Wu_rna$sample <- Wu_rna$orig.ident
Wu_rna$dataset <- 'Wu'

## Pal Dataset
Pal_rna <- readRDS('combined_processed_vis_samples_all.rds')
Pal_rna$celltypeLabel <- Pal_rna$SingleR
Pal_rna$SingleR <- NULL
Pal_rna$sample <- Pal_rna$orig.ident
Pal_rna$dataset <- 'Pal'

## Bassez Dataset
Bassez_rna <- readRDS('combined_processed_bassez_samples.rds')
Bassez_rna$celltypeLabel <- Bassez_rna$SingleR
Bassez_rna$SingleR <- NULL
Bassez_rna$sample <- Bassez_rna$patient
Bassez_rna$patient <- NULL
Bassez_rna$dataset <- 'Bassez'

## Merge All
all_combined <- merge(Regner_rna,c(Wu_rna,Pal_rna,Bassez_rna))
rm(Regner_rna)
rm(Wu_rna)
rm(Pal_rna)
rm(Bassez_rna)
gc()

all_combined@assays$integrated <- NULL
all_combined <- JoinLayers(all_combined)
dim(all_combined)

all_combined_clean <- CreateSeuratObject(all_combined@assays$RNA@layers$counts)
colnames(all_combined_clean) <- colnames(all_combined)
rownames(all_combined_clean) <- rownames(all_combined)
all_combined_clean$dataset <- all_combined$dataset
all_combined_clean$sample <- all_combined$sample
all_combined_clean$celltypeLabel <- all_combined$celltypeLabel
table(all_combined_clean$sample)
table(all_combined_clean$celltypeLabel)
rm(all_combined)

#Seurat Processing
all_combined_clean <- NormalizeData(all_combined_clean)
all_combined_clean <- FindVariableFeatures(all_combined_clean, selection.method = "vst")
all_combined_clean <- ScaleData(all_combined_clean, verbose = FALSE)
all_combined_clean <- RunPCA(all_combined_clean, npcs = 50, verbose = FALSE)
all_combined_clean <- FindNeighbors(all_combined_clean, reduction = "pca", dims = 1:50)
all_combined_clean <- FindClusters(all_combined_clean, resolution = 0.3)
all_combined_clean <- RunUMAP(all_combined_clean,dims = 1:50)
saveRDS(all_combined_clean,'combined_processed_samples.rds')

## Running CCA Integration
all.list <- SplitObject(all_combined_clean, split.by = "dataset")
rm(all_combined_clean)
gc()

#normalize and identify variable features for each dataset independently
all.list <- lapply(X = all.list, FUN = function(x) {
  x <- NormalizeData(x)
  x <- FindVariableFeatures(x, selection.method = "vst", nfeatures = 2000)})

features <- SelectIntegrationFeatures(object.list = all.list,nfeatures = 2000)
all.anchors <- FindIntegrationAnchors(object.list = all.list,anchor.features = features,dims = 1:50,reference = 2) ## Make Sure its Wu Reference
rm(all.list)
gc()
all.cca <- IntegrateData(anchorset = all.anchors,dims = 1:50)
DefaultAssay(all.cca) <- "integrated"

## Reprocess With CCA Integrated data
all.cca <- ScaleData(all.cca, verbose = FALSE)
all.cca <- RunPCA(all.cca, npcs = 50, verbose = FALSE)
all.cca <- FindNeighbors(all.cca, reduction = "pca", dims = 1:50)
all.cca <- FindClusters(all.cca, resolution = 0.3)
all.cca <- RunUMAP(all.cca,dims = 1:50)
saveRDS(all.cca,'all_combined_samples_cca_dataset.rds')
