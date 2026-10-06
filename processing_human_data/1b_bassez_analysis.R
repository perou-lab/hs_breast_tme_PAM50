#Processing Bassez Dataset
#Alec Lobanov

library(Seurat) 
library(SingleR)
library(data.table)
library(remotes)
library(matrixStats)
library(ggplot2)
set.seed(1)

TNBCs <- c('BIOKEY_1','BIOKEY_10','BIOKEY_11','BIOKEY_14','BIOKEY_15','BIOKEY_16','BIOKEY_19','BIOKEY_2','BIOKEY_25','BIOKEY_26','BIOKEY_31','BIOKEY_8','BIOKEY_9','BIOKEY_33','BIOKEY_34','BIOKEY_35','BIOKEY_36','BIOKEY_39','BIOKEY_41')

ERs <- c('BIOKEY_12','BIOKEY_17','BIOKEY_18','BIOKEY_20','BIOKEY_21','BIOKEY_22','BIOKEY_24','BIOKEY_27','BIOKEY_29','BIOKEY_3','BIOKEY_30','BIOKEY_4','BIOKEY_5','BIOKEY_6','BIOKEY_7','BIOKEY_32','BIOKEY_37','BIOKEY_40','BIOKEY_42')

HER2s <- c('BIOKEY_13','BIOKEY_23','BIOKEY_28','BIOKEY_38')

cohort1 <- readRDS('1863-counts_cells_cohort1.rds')
cohort2 <- readRDS('1867-counts_cells_cohort2.rds')

cohort1_rna <- CreateSeuratObject(counts = cohort1)
cohort1_rna$treatment <- tstrsplit(colnames(cohort1_rna),'_')[[3]]
cohort1_rna$patient <- paste0(tstrsplit(colnames(cohort1),'_')[[1]],'_',tstrsplit(colnames(cohort1),'_')[[2]])
cohort1_rna$Clinical_subtype <- ifelse(cohort1_rna$patient %in% TNBCs,'TNBC','Other')
cohort1_rna$Clinical_subtype <- ifelse(cohort1_rna$patient %in% ERs,'ER+',cohort1_rna$Clinical_subtype)
cohort1_rna$Clinical_subtype <- ifelse(cohort1_rna$patient %in% HER2s,'HER2+',cohort1_rna$Clinical_subtype)
cohort1_pre <- subset(cohort1_rna,treatment == 'Pre')
cohort1_pre_tnbc <- subset(cohort1_pre,Clinical_subtype == 'TNBC')

cohort2_rna <- CreateSeuratObject(counts = cohort2)
cohort2_rna$treatment <- tstrsplit(colnames(cohort2_rna),'_')[[3]]
cohort2_rna$patient <- paste0(tstrsplit(colnames(cohort2_rna),'_')[[1]],'_',tstrsplit(colnames(cohort2_rna),'_')[[2]])
cohort2_rna$Clinical_subtype <- ifelse(cohort2_rna$patient %in% TNBCs,'TNBC','Other')
cohort2_rna$Clinical_subtype <- ifelse(cohort2_rna$patient %in% ERs,'ER+',cohort2_rna$Clinical_subtype)
cohort2_rna$Clinical_subtype <- ifelse(cohort2_rna$patient %in% HER2s,'HER2+',cohort2_rna$Clinical_subtype)
cohort2_pre <- subset(cohort2_rna,treatment == 'Pre')
cohort2_pre_tnbc <- subset(cohort2_pre,Clinical_subtype == 'TNBC')

#Merge Cohorts All
combined_bassez <- merge(cohort1_pre,cohort2_pre)
combined_bassez <- JoinLayers(combined_bassez)
combined_bassez_pre_tnbc <- merge(cohort1_pre_tnbc,cohort2_pre_tnbc)
combined_bassez_pre_tnbc <- JoinLayers(combined_bassez_pre_tnbc)
combined_bassez_pre_tnbc$barcode <- colnames(combined_bassez_pre_tnbc)

#Seurat Processing, already processed to have MT below 15%
combined_bassez[['percent.mt']] <- PercentageFeatureSet(combined_bassez,pattern = "^MT-")
VlnPlot(combined_bassez,features = 'percent.mt')
VlnPlot(combined_bassez,features = 'nFeature_RNA')+geom_hline(yintercept=500)

#Filter Out Low expressing cells, loses 20k cells, already filtered to have MT below 15%
dim(combined_bassez)
combined_bassez <- subset(combined_bassez,subset = percent.mt < 20 & nFeature_RNA > 500)
dim(combined_bassez)

#Filter Out High, features already cut off at 6k, loses 1k cells
count_cutoff <- median(combined_bassez$nCount_RNA)+4*sd(combined_bassez$nCount_RNA)
print(paste0("Mean Count Value is ",mean(combined_bassez$nCount_RNA)))
print(paste0("Median Count Value is ",median(combined_bassez$nCount_RNA)))
VlnPlot(combined_bassez,features = 'nCount_RNA')+geom_hline(yintercept = count_cutoff)
print(paste0("Mean Feature Value is ",mean(combined_bassez$nFeature_RNA)))
print(paste0("Median Feature Value is ",median(combined_bassez$nFeature_RNA)))

dim(combined_bassez)
combined_bassez <- subset(combined_bassez,subset = nCount_RNA < count_cutoff)
dim(combined_bassez)

#Process Data
combined_bassez$dataset <- 'bassez'
combined_bassez <- NormalizeData(combined_bassez)
combined_bassez <- FindVariableFeatures(combined_bassez, selection.method = "vst")
combined_bassez <- ScaleData(combined_bassez, verbose = FALSE)
combined_bassez <- RunPCA(combined_bassez, npcs = 50, verbose = FALSE)
combined_bassez <- FindNeighbors(combined_bassez, reduction = "pca", dims = 1:50)
combined_bassez <- FindClusters(combined_bassez, resolution = 0.3)
combined_bassez <- RunUMAP(combined_bassez,dims = 1:50)

#SingleR Analysis
data.assay <- GetAssayData(combined_bassez)
ref.data <- readRDS('combined_processed_wu_samples.rds')
ref.assay <- GetAssayData(ref.data)
predictions <- SingleR(test=data.assay,assay.type.test = "logcounts",assay.type.ref = "logcounts",
                         ref = ref.assay, labels = ref.data$celltype_major)
saveRDS(predictions,'bassez_singleR_predictions.rds')
predictions <- readRDS('bassez_singleR_predictions.rds')

combined_bassez$SingleR <- predictions$pruned.labels
saveRDS(combined_bassez,'combined_processed_bassez_samples.rds')