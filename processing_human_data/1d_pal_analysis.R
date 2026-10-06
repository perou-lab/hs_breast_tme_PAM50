#Processing of Pal dataset
#Alec Lobanov

library(Seurat) 
library(SingleR)
library(data.table)
library(dplyr)
library(remotes)
library(matrixStats)
library(ggplot2)
set.seed(1)

ER_MH0001 <- CreateSeuratObject(Read10X("ER_MH0001/"))
ER_MH0001$sample <- "ER_MH0001"

ER_MH0025 <- CreateSeuratObject(Read10X("ER_MH0025/"))
ER_MH0025$sample <- "ER_MH0025"

ER_MH0029_7C <- CreateSeuratObject(Read10X("ER_MH0029-7C/"))
ER_MH0029_7C$sample <- "ER_MH0029_7C"

ER_MH0029_9C <- CreateSeuratObject(Read10X("ER_MH0029-9C/"))
ER_MH0029_9C$sample <- "ER_MH0029_9C"

ER_MH0032 <- CreateSeuratObject(Read10X("ER_MH0032/"))
ER_MH0032$sample <- "ER_MH0032"

ER_MH0040 <- CreateSeuratObject(Read10X("ER_MH0040/"))
ER_MH0040$sample <- "ER_MH0040"

ER_MH0042 <- CreateSeuratObject(Read10X("ER_MH0042/"))
ER_MH0042$sample <- "ER_MH0042"

ER_MH0043 <- CreateSeuratObject(Read10X("ER_MH0043/"))
ER_MH0043$sample <- "ER_MH0043"

ER_MH0056 <- CreateSeuratObject(Read10X("ER_MH0056/"))
ER_MH0056$sample <- "ER_MH0056"

ER_MH0064 <- CreateSeuratObject(Read10X("ER_MH0064/"))
ER_MH0064$sample <- "ER_MH0064"

ER_MH0068_Male <- CreateSeuratObject(Read10X("ER_MH0068_Male/"))
ER_MH0068_Male$sample <- "ER_MH0068_Male"

ER_MH0114 <- CreateSeuratObject(Read10X("ER_MH0114/"))
ER_MH0114$sample <- "ER_MH0114"

ER_MH0125 <- CreateSeuratObject(Read10X("ER_MH0125/"))
ER_MH0125$sample <- "ER_MH0125"

ER_MH0151 <- CreateSeuratObject(Read10X("ER_MH0151/"))
ER_MH0151$sample <- "ER_MH0151"

ER_MH0163 <- CreateSeuratObject(Read10X("ER_MH0163/"))
ER_MH0163$sample <- "ER_MH0163"

ER_MH0167 <- CreateSeuratObject(Read10X("ER_MH0167/"))
ER_MH0167$sample <- "ER_MH0167"

ER_MH0173 <- CreateSeuratObject(Read10X("ER_MH0173/"))
ER_MH0173$sample <- "ER_MH0173"

ER_PM0178_Male <- CreateSeuratObject(Read10X("ER_PM0178_Male/"))
ER_PM0178_Male$sample <- "ER_PM0178_Male"

ER_PM0360 <- CreateSeuratObject(Read10X("ER_PM0360/"))
ER_PM0360$sample <- "ER_PM0360"

HER2_AH0308 <- CreateSeuratObject(Read10X("HER2_AH0308/"))
HER2_AH0308$sample <- "HER2_AH0308"

HER2_MH0031 <- CreateSeuratObject(Read10X("HER2_MH0031/"))
HER2_MH0031$sample <- "HER2_MH0031"

HER2_MH0069 <- CreateSeuratObject(Read10X("HER2_MH0069/"))
HER2_MH0069$sample <- "HER2_MH0069"

HER2_MH0161 <- CreateSeuratObject(Read10X("HER2_MH0161/"))
HER2_MH0161$sample <- "HER2_MH0161"

HER2_MH0176 <- CreateSeuratObject(Read10X("HER2_MH0176/"))
HER2_MH0176$sample <- "HER2_MH0176"

HER2_PM0337 <- CreateSeuratObject(Read10X("HER2_PM0337/"))
HER2_PM0337$sample <- "HER2_PM0337"

PR_AH0319 <- CreateSeuratObject(Read10X("PR_AH0319/"))
PR_AH0319$sample <- "PR_AH0319"

TNBC_BRCA1_MH0131 <- CreateSeuratObject(Read10X("TNBC_BRCA1_MH0131/"))
TNBC_BRCA1_MH0131$sample <- "TNBC_BRCA1_MH0131"

TNBC_BRCA1_MH0177 <- CreateSeuratObject(Read10X("TNBC_BRCA1_MH0177/"))
TNBC_BRCA1_MH0177$sample <- "TNBC_BRCA1_MH0177"

TNBC_BRCA1_MH0554 <- CreateSeuratObject(Read10X("TNBC_BRCA1_MH0554/"))
TNBC_BRCA1_MH0554$sample <- "TNBC_BRCA1_MH0554"

TNBC_BRCA1_MH4031 <- CreateSeuratObject(Read10X("TNBC_BRCA1_MH4031/"))
TNBC_BRCA1_MH4031$sample <- "TNBC_BRCA1_MH4031"

TNBC_MH0114 <- CreateSeuratObject(Read10X("TNBC_MH0114/"))
TNBC_MH0114$sample <- "TNBC_MH0114"

TNBC_MH0126 <- CreateSeuratObject(Read10X("TNBC_MH0126/"))
TNBC_MH0126$sample <- "TNBC_MH0126"

TNBC_MH0135 <- CreateSeuratObject(Read10X("TNBC_MH0135/"))
TNBC_MH0135$sample <- "TNBC_MH0135"

TNBC_SH0106 <- CreateSeuratObject(Read10X("TNBC_SH0106/"))
TNBC_SH0106$sample <- "TNBC_SH0106"

Normal_MH0021 <- CreateSeuratObject(Read10X("Normal_MH0021/"))
Normal_MH0021$sample <- "Normal_MH0021"

Normal_MH0023 <- CreateSeuratObject(Read10X("Normal_MH0023/"))
Normal_MH0023$sample <- "Normal_MH0023"

Normal_MH0064 <- CreateSeuratObject(Read10X("Normal_MH0064/"))
Normal_MH0064$sample <- "Normal_MH0064"

Normal_MH0169 <- CreateSeuratObject(Read10X("Normal_MH0169/"))
Normal_MH0169$sample <- "Normal_MH0169"

Normal_MH0275 <- CreateSeuratObject(Read10X("Normal_MH0275/"))
Normal_MH0275$sample <- "Normal_MH0275"

Normal_MH0288 <- CreateSeuratObject(Read10X("Normal_MH0288/"))
Normal_MH0288$sample <- "Normal_MH0288"

Normal_PM0019 <- CreateSeuratObject(Read10X("Normal_PM0019/"))
Normal_PM0019$sample <- "Normal_PM0019"

Normal_PM0092 <- CreateSeuratObject(Read10X("Normal_PM0092/"))
Normal_PM0092$sample <- "Normal_PM0092"

Normal_PM0095 <- CreateSeuratObject(Read10X("Normal_PM0095/"))
Normal_PM0095$sample <- "Normal_PM0095"

Normal_PM0230 <- CreateSeuratObject(Read10X("Normal_PM0230/"))
Normal_PM0230$sample <- "Normal_PM0230"

Normal_PM0233 <- CreateSeuratObject(Read10X("Normal_PM0233/"))
Normal_PM0233$sample <- "Normal_PM0233"

Normal_PM0342 <- CreateSeuratObject(Read10X("Normal_PM0342/"))
Normal_PM0342$sample <- "Normal_PM0342"

Normal_PM0372 <- CreateSeuratObject(Read10X("Normal_PM0372/"))
Normal_PM0372$sample <- "Normal_PM0372"

combined_vis <- merge(ER_MH0001,c(ER_MH0025,ER_MH0029_7C,ER_MH0029_9C,ER_MH0032,ER_MH0040,ER_MH0042,ER_MH0043,ER_MH0056,ER_MH0064,ER_MH0068_Male,ER_MH0114,ER_MH0125,ER_MH0151,ER_MH0163,ER_MH0167,ER_MH0173,ER_PM0178_Male,ER_PM0360,HER2_AH0308,HER2_MH0031,HER2_MH0069,HER2_MH0161,HER2_MH0176,HER2_PM0337,PR_AH0319,TNBC_BRCA1_MH0131,TNBC_BRCA1_MH0177,TNBC_BRCA1_MH0554,TNBC_BRCA1_MH4031,TNBC_MH0114,TNBC_MH0126,TNBC_MH0135,TNBC_SH0106,Normal_MH0021,Normal_MH0023,Normal_MH0064,Normal_MH0169,Normal_MH0275,Normal_MH0288,Normal_PM0019,Normal_PM0092,Normal_PM0095,Normal_PM0230,Normal_PM0233,Normal_PM0342,Normal_PM0372))
combined_vis <- JoinLayers(combined_vis)

combined_vis$dataset <- 'visvader'
combined_vis[["percent.mt"]] <- PercentageFeatureSet(combined_vis, pattern = "^MT-")

#Filter Low, loses 70k cells
Idents(combined_vis) <- combined_vis$sample
VlnPlot(combined_vis, features = "percent.mt")
dim(combined_vis)
combined_vis <- subset(combined_vis,subset = percent.mt < 20 & nFeature_RNA > 500)
dim(combined_vis)
VlnPlot(combined_vis, features = "nFeature_RNA")+geom_hline(yintercept=6000)
VlnPlot(combined_vis, features = "nCount_RNA")+geom_hline(yintercept=75000)

feature_stats <- combined_vis@meta.data %>%
  group_by(sample) %>%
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

count_stats <- combined_vis@meta.data %>%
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

#Filter High,loses 2k cells
feat_cutoff <- median(combined_vis$nFeature_RNA)+4*sd(combined_vis$nFeature_RNA)
VlnPlot(combined_vis, features = "nFeature_RNA")+geom_hline(yintercept=feat_cutoff)
print(paste0("Mean Feature Value is ",mean(combined_vis$nFeature_RNA)))
print(paste0("Median Feature Value is ",median(combined_vis$nFeature_RNA)))
count_cutoff <- median(combined_vis$nCount_RNA)+4*sd(combined_vis$nCount_RNA)
VlnPlot(combined_vis, features = "nCount_RNA")+geom_hline(yintercept=count_cutoff)
print(paste0("Mean Count Value is ",mean(combined_vis$nCount_RNA)))
print(paste0("Median Count Value is ",median(combined_vis$nCount_RNA)))

#dim(combined_vis)
combined_vis_filter <- subset(combined_vis,subset = nFeature_RNA < feat_cutoff & nCount_RNA < count_cutoff)
dim(combined_vis_filter)
VlnPlot(combined_vis_filter, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)

#Run Pipeline
combined_vis_filter <- NormalizeData(combined_vis_filter)
combined_vis_filter <- FindVariableFeatures(combined_vis_filter, selection.method = "vst")
combined_vis_filter <- ScaleData(combined_vis_filter, verbose = FALSE)
combined_vis_filter <- RunPCA(combined_vis_filter, npcs = 50, verbose = FALSE)
combined_vis_filter <- FindNeighbors(combined_vis_filter, reduction = "pca", dims = 1:50)
combined_vis_filter <- FindClusters(combined_vis_filter, resolution = 0.3)
combined_vis_filter <- RunUMAP(combined_vis_filter,dims = 1:50)
saveRDS(combined_vis_filter,'combined_processed_vis_samples_all.rds')

combined_vis <- readRDS('combined_processed_vis_samples_all.rds')

#SingleR Analysis
data.assay <- GetAssayData(combined_vis)
ref.data <- readRDS('combined_processed_wu_samples.rds')
ref.assay <- GetAssayData(ref.data)
print('here')
predictions <- SingleR(test=data.assay,assay.type.test = "logcounts",assay.type.ref = "logcounts",
                      ref = ref.assay, labels = ref.data$celltype_major)
saveRDS(predictions,'visvader_singleR_predictions_all.rds')
predictions <- readRDS('visvader_singleR_predictions_all.rds')
length(which(rownames(predictions) != colnames(combined_vis))) #should be zero

combined_vis$SingleR <- predictions$pruned.labels
saveRDS(combined_vis,'combined_processed_vis_samples_all.rds')