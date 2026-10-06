#Processing Wu Dataset
#Alec Lobanov

library(Seurat)
library(SingleR)
library(data.table)
library(dplyr)
library(remotes)
library(matrixStats)
library(ggplot2)
set.seed(1)

wu_data <- Read10X('Wu_etal_2021_BRCA_scRNASeq/',gene.column = 1)
wu_raw <- CreateSeuratObject(wu_data)
wu_raw$dataset <- 'wu'
wu_raw[["percent.mt"]] <- PercentageFeatureSet(wu_raw, pattern = "^MT-")
wu_raw$barcode <- colnames(wu_raw)

Idents(wu_raw) <- wu_raw$orig.ident
VlnPlot(wu_raw,features = 'nFeature_RNA',layer="counts",pt.size = 0)+
  geom_hline(yintercept = 500)+
  NoLegend()

#Add metadata, cell type calls
wu_metadata <- read.table('metadata.csv',header = T,sep = ',')
length(which(wu_raw$barcode != wu_metadata$X)) #should be zero
wu_raw$celltype_major <- wu_metadata$celltype_major
table(wu_raw$celltype_major)

#Filter Low, loses 8k cells
VlnPlot(wu_raw, features = "nFeature_RNA")+geom_hline(yintercept=500)
VlnPlot(wu_raw, features = "percent.mt")
dim(wu_raw)
wu_raw <- subset(wu_raw,subset = percent.mt < 20 & nFeature_RNA > 500)
dim(wu_raw)
Idents(wu_raw) <- wu_raw$orig.ident
VlnPlot(wu_raw, features = "nFeature_RNA")+geom_hline(yintercept=6000)
VlnPlot(wu_raw, features = "nCount_RNA")+geom_hline(yintercept=75000)

feature_stats <- wu_raw@meta.data %>%
  group_by(orig.ident) %>%
  summarise(
    mean_nFeature = mean(nFeature_RNA),
    median_nFeature = median(nFeature_RNA),
    sd_nFeature = sd(nFeature_RNA),
    mad_nFeature = mad(nFeature_RNA),
    min_nFeature = min(nFeature_RNA),
    max_nFeature = max(nFeature_RNA),
    pt98_nFeature = quantile(nFeature_RNA,.98),
    nCells = n() 
  ) %>%
  arrange(desc(mean_nFeature))

count_stats <- wu_raw@meta.data %>%
  group_by(orig.ident) %>%
  summarise(
    mean_nCount = mean(nCount_RNA),
    median_nCount = median(nCount_RNA),
    sd_nCount = sd(nCount_RNA),
    mad_nCount = mad(nCount_RNA),
    min_nCount = min(nCount_RNA),
    max_nCount = max(nCount_RNA),
    pt98_nCount = quantile(nCount_RNA,.98),
    nCells = n()
  ) %>%
  arrange(desc(mean_nCount))
 
#Filter High, loses 2k cells
feat_cutoff <- median(wu_raw$nFeature_RNA)+4*sd(wu_raw$nFeature_RNA)
VlnPlot(wu_raw, features = "nFeature_RNA")+geom_hline(yintercept=feat_cutoff)
print(paste0("Mean Feature Value is ",mean(wu_raw$nFeature_RNA)))
print(paste0("Median Feature Value is ",median(wu_raw$nFeature_RNA)))
count_cutoff <- median(wu_raw$nCount_RNA)+4*sd(wu_raw$nCount_RNA)
VlnPlot(wu_raw, features = "nCount_RNA")+geom_hline(yintercept=count_cutoff)
print(paste0("Mean Count Value is ",mean(wu_raw$nCount_RNA)))
print(paste0("Median Count Value is ",median(wu_raw$nCount_RNA)))

dim(wu_raw)
wu_filter <- subset(wu_raw,subset = nFeature_RNA < feat_cutoff & nCount_RNA < count_cutoff)
dim(wu_filter)
VlnPlot(wu_filter, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)

#Run Pipeline
wu_filter <- NormalizeData(wu_filter)
wu_filter <- FindVariableFeatures(wu_filter, selection.method = "vst")
wu_filter <- ScaleData(wu_filter, verbose = FALSE)
wu_filter <- RunPCA(wu_filter, npcs = 50, verbose = FALSE)
wu_filter <- FindNeighbors(wu_filter, reduction = "pca", dims = 1:50)
wu_filter <- FindClusters(wu_filter, resolution = 0.3)
wu_filter <- RunUMAP(wu_filter,dims = 1:50)
saveRDS(wu_filter,'combined_processed_wu_samples.rds') 