#Processing Regner Dataset
#Alec Lobanov

library(Seurat) 
library(SingleR)
library(data.table)
library(remotes)
library(dplyr)
library(matrixStats)
library(ggplot2)
set.seed(1)

data_35A4AL <- CreateSeuratObject(Read10X("filtered_feature_bc_matrix_35A4AL/"))
data_35A4AL$sample <- "35A4AL"

data_35EE8L <- CreateSeuratObject(Read10X("filtered_feature_bc_matrix_35EE8L/"))
data_35EE8L$sample <- "35EE8L"

data_3821AL <- CreateSeuratObject(Read10X("filtered_feature_bc_matrix_3821AL/"))
data_3821AL$sample <- "3821AL"

data_3B3E9L <- CreateSeuratObject(Read10X("filtered_feature_bc_matrix_3B3E9L/"))
data_3B3E9L$sample <- "3B3E9L"

data_3C7D1L <- CreateSeuratObject(Read10X("filtered_feature_bc_matrix_3C7D1L/"))
data_3C7D1L$sample <- "3C7D1L"

data_3D388L <- CreateSeuratObject(Read10X("filtered_feature_bc_matrix_3D388L/"))
data_3D388L$sample <- "3D388L"

data_3FCDEL <- CreateSeuratObject(Read10X("filtered_feature_bc_matrix_3FCDEL/"))
data_3FCDEL$sample <- "3FCDEL"

data_43E7BL <- CreateSeuratObject(Read10X("filtered_feature_bc_matrix_43E7BL/"))
data_43E7BL$sample <- "43E7BL"

data_43E7CL <- CreateSeuratObject(Read10X("filtered_feature_bc_matrix_43E7CL/"))
data_43E7CL$sample <- "43E7CL"

data_44F0AL <- CreateSeuratObject(Read10X("filtered_feature_bc_matrix_44F0AL/"))
data_44F0AL$sample <- "44F0AL"

data_45CB0L <- CreateSeuratObject(Read10X("filtered_feature_bc_matrix_45CB0L/"))
data_45CB0L$sample <- "45CB0L"

data_4C2E5L <- CreateSeuratObject(Read10X("filtered_feature_bc_matrix_4C2E5L/"))
data_4C2E5L$sample <- "4C2E5L"

data_4D0D2L <- CreateSeuratObject(Read10X("filtered_feature_bc_matrix_4D0D2L/"))
data_4D0D2L$sample <- "4D0D2L"

#Normal Samples
data_49758L <- CreateSeuratObject(Read10X("filtered_feature_bc_matrix_49758L/"))
data_49758L$sample <- "49758L"

data_49CFCL <- CreateSeuratObject(Read10X("filtered_feature_bc_matrix_49CFCL/"))
data_49CFCL$sample <- "49CFCL"

data_4AF75L <- CreateSeuratObject(Read10X("filtered_feature_bc_matrix_4AF75L/"))
data_4AF75L$sample <- "4AF75L"

data_4B146L <- CreateSeuratObject(Read10X("filtered_feature_bc_matrix_4B146L/"))
data_4B146L$sample <- "4B146L"

combined_regner_dataset <- merge(data_35A4AL,c(data_35EE8L,data_3821AL,data_3B3E9L,data_3C7D1L,data_3D388L,data_3FCDEL,data_43E7BL,data_43E7CL,data_44F0AL,data_45CB0L,data_4C2E5L,data_4D0D2L,data_49758L,data_49CFCL,data_4AF75L,data_4B146L))
combined_regner_dataset <- JoinLayers(combined_regner_dataset)

combined_regner_dataset$dataset <- 'regner'
Idents(combined_regner_dataset) <- 'regner'
combined_regner_dataset[["percent.mt"]] <- PercentageFeatureSet(combined_regner_dataset, pattern = "^MT-")

Idents(combined_regner_dataset) <- combined_regner_dataset$sample
VlnPlot(combined_regner_dataset,features = 'nFeature_RNA',layer="counts",pt.size = 0)+
  geom_hline(yintercept = 500)+
  NoLegend()

#Filter Low, loses 15k cells
Idents(combined_regner_dataset) <- combined_regner_dataset$sample
VlnPlot(combined_regner_dataset, features = "percent.mt")
dim(combined_regner_dataset)
combined_regner_dataset <- subset(combined_regner_dataset,subset = percent.mt < 20 & nFeature_RNA > 500)
dim(combined_regner_dataset)
VlnPlot(combined_regner_dataset, features = "nFeature_RNA")+geom_hline(yintercept=6000)
VlnPlot(combined_regner_dataset, features = "nCount_RNA")+geom_hline(yintercept=75000)

feature_stats <- combined_regner_dataset@meta.data %>%
  group_by(sample) %>%
  summarise(
    mean_nFeature = mean(nFeature_RNA),
    median_nFeature = median(nFeature_RNA),
    sd_nFeature = sd(nFeature_RNA),
    mad_nFeature = mad(nFeature_RNA),
    min_nFeature = min(nFeature_RNA),
    max_nFeature = max(nFeature_RNA),
    pt98_nCount = quantile(nFeature_RNA,.98),
    nCells = n() 
  ) %>%
  arrange(desc(mean_nFeature))

count_stats <- combined_regner_dataset@meta.data %>%
  group_by(sample) %>%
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

#Filter High,loses 1k cells
feat_cutoff <- median(combined_regner_dataset$nFeature_RNA)+4*sd(combined_regner_dataset$nFeature_RNA)
VlnPlot(combined_regner_dataset, features = "nFeature_RNA")+geom_hline(yintercept=feat_cutoff)
print(paste0("Mean Feature Value is ",mean(combined_regner_dataset$nFeature_RNA)))
print(paste0("Median Feature Value is ",median(combined_regner_dataset$nFeature_RNA)))
count_cutoff <- median(combined_regner_dataset$nCount_RNA)+4*sd(combined_regner_dataset$nCount_RNA)
VlnPlot(combined_regner_dataset, features = "nCount_RNA")+geom_hline(yintercept=count_cutoff)
print(paste0("Mean Count Value is ",mean(combined_regner_dataset$nCount_RNA)))
print(paste0("Median Count Value is ",median(combined_regner_dataset$nCount_RNA)))

dim(combined_regner_dataset)
combined_regner_dataset_filter <- subset(combined_regner_dataset,subset = nFeature_RNA < feat_cutoff & nCount_RNA < count_cutoff)
dim(combined_regner_dataset_filter)
VlnPlot(combined_regner_dataset_filter, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)

#Run Pipeline
combined_regner_dataset_filter <- NormalizeData(combined_regner_dataset_filter)
combined_regner_dataset_filter <- FindVariableFeatures(combined_regner_dataset_filter, selection.method = "vst")
combined_regner_dataset_filter <- ScaleData(combined_regner_dataset_filter, verbose = FALSE)
combined_regner_dataset_filter <- RunPCA(combined_regner_dataset_filter, npcs = 50, verbose = FALSE)
combined_regner_dataset_filter <- FindNeighbors(combined_regner_dataset_filter, reduction = "pca", dims = 1:50)
combined_regner_dataset_filter <- FindClusters(combined_regner_dataset_filter, resolution = 0.3)
combined_regner_dataset_filter <- RunUMAP(combined_regner_dataset_filter,dims = 1:50)
saveRDS(combined_regner_dataset_filter,'combined_processed_regner_samples_all.rds')

combined_regner <- readRDS('combined_processed_regner_samples_all.rds')
combined_regner$x <- paste0(combined_regner$sample,"_",colnames(combined_regner))

#SingleR Analysis
data.assay <- GetAssayData(combined_regner)
ref.data <- readRDS('combined_processed_wu_samples.rds')
ref.assay <- GetAssayData(ref.data)
predictions <- SingleR(test=data.assay,assay.type.test = "logcounts",assay.type.ref = "logcounts",
                       ref = ref.assay, labels = ref.data$celltype_major)
saveRDS(predictions,'regner_singleR_predictions_all.rds')
predictions <- readRDS('regner_singleR_predictions.rds')

combined_regner$SingleR <- predictions$pruned.labels
saveRDS(combined_regner,'combined_processed_regner_samples_all.rds')