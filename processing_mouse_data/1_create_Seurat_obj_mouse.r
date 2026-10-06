set.seed(1)

library(Seurat)
library(ggplot2)

KLUV_NT <- readRDS("KPB25Luv-7day-NT-June2019.rds", refhook = NULL)
T11A_NT <- readRDS("T-11-A3-NT-1118.rds", refhook = NULL)

KLUV_T11A_DH_CellPaper <- merge(KLUV_NT, T11A_NT)
KLUV_T11A_DH_CellPaper[["percent.mt"]] <- PercentageFeatureSet(KLUV_T11A_DH_CellPaper, pattern = "^mt-")
saveRDS(KLUV_T11A_DH_CellPaper, "KLUV_T11A_NT_DH_2019.rds", refhook = NULL)

KLUV_T11A_DH_CellPaper <- subset(KLUV_T11A_DH_CellPaper, percent.mt < 20 & nFeature_RNA > 500)
VlnPlot(KLUV_T11A_DH_CellPaper, "nFeature_RNA", group.by = "orig.ident", pt.size = 0) + NoLegend()
VlnPlot(KLUV_T11A_DH_CellPaper, "percent.mt", group.by = "orig.ident", pt.size = 0) + NoLegend()

### apply high feature/count cut-offs
nFeature_high <- median(KLUV_T11A_DH_CellPaper$nFeature_RNA) + 3*sd(KLUV_T11A_DH_CellPaper$nFeature_RNA)
nCount_high <- median(KLUV_T11A_DH_CellPaper$nCount_RNA) + 3*sd(KLUV_T11A_DH_CellPaper$nCount_RNA)
nFeature_low <- median(KLUV_T11A_DH_CellPaper$nFeature_RNA) - 3*sd(KLUV_T11A_DH_CellPaper$nFeature_RNA)
nCount_low <- median(KLUV_T11A_DH_CellPaper$nCount_RNA) - 3*sd(KLUV_T11A_DH_CellPaper$nCount_RNA)
# using high cutoffs only, low cutoffs calculated were < 0

VlnPlot(KLUV_T11A_DH_CellPaper, "nFeature_RNA", group.by = "orig.ident", pt.size = 0) + NoLegend() + geom_hline(yintercept = nFeature_high)
VlnPlot(KLUV_T11A_DH_CellPaper, "nCount_RNA", group.by = "orig.ident", pt.size = 0) + NoLegend() + geom_hline(yintercept = nCount_high)

KLUV_T11A_DH_CellPaper <- subset(KLUV_T11A_DH_CellPaper, nFeature_RNA < nFeature_high & nCount_RNA < nCount_high)

KLUV_T11A_DH_CellPaper <- JoinLayers(KLUV_T11A_DH_CellPaper)
KLUV_T11A_DH_CellPaper <- NormalizeData(KLUV_T11A_DH_CellPaper)
KLUV_T11A_DH_CellPaper <- FindVariableFeatures(KLUV_T11A_DH_CellPaper, selection.method = "vst", nfeatures = 2000)
KLUV_T11A_DH_CellPaper <- ScaleData(KLUV_T11A_DH_CellPaper)
KLUV_T11A_DH_CellPaper <- RunPCA(KLUV_T11A_DH_CellPaper)
KLUV_T11A_DH_CellPaper <- FindNeighbors(KLUV_T11A_DH_CellPaper, reduction = "pca", dims = 1:50)
KLUV_T11A_DH_CellPaper <- FindClusters(KLUV_T11A_DH_CellPaper, resolution = 0.3)
KLUV_T11A_DH_CellPaper <- RunUMAP(KLUV_T11A_DH_CellPaper, dims = 1:50)

saveRDS(KLUV_T11A_DH_CellPaper, "KLUV_T11A_NT_DH_2019_proc.rds", refhook = NULL)

### run inferCNV and singleR here

# Add inferCNV calls
inferCNV_KLUV_NT <- read.table("KPB25Luv-7day-NT-June2019_inferCNV_metadata.txt", header = T, sep = "\t", check.names = F, row.names = 1)
inferCNV_T11A_NT <- read.table("T-11-A3-NT-1118_inferCNV_metadata.txt", header = T, sep = "\t", check.names = F, row.names = 1)

inferCNV_all <- rbind(inferCNV_KLUV_NT[,c("normal_cell_call", "barcode")], inferCNV_T11A_NT[,c("normal_cell_call", "barcode")])
inferCNV_all$inferCNV_call[inferCNV_all$normal_cell_call == "cancer"] <- "Positive"
inferCNV_all$inferCNV_call[inferCNV_all$normal_cell_call != "cancer"] <- "Negative"
inferCNV_all$barcode <- sub("tumor_", "", inferCNV_all$barcode)

inferCNV_all <- inferCNV_all[match(colnames(KLUV_T11A_DH_CellPaper), inferCNV_all$barcode),]
table(colnames(KLUV_T11A_DH_CellPaper) == inferCNV_all$barcode)
KLUV_T11A_DH_CellPaper$inferCNV_PAMK <- inferCNV_all$inferCNV_call

# Add singleR calls
singleR <- read.table("KLUV_T11A_NT_DH_2019_proc_singleR_cell_labels.txt", header = T, sep = "\t", check.names = F)
table(singleR$V1 == colnames(KLUV_T11A_DH_CellPaper))
KLUV_T11A_DH_CellPaper$singleR <- singleR$V2

KLUV_T11A_DH_CellPaper$sample <- ""
KLUV_T11A_DH_CellPaper$sample[KLUV_T11A_DH_CellPaper@meta.data$orig.ident == "KPB25Luv-7day-NT-June2019"] <- "KPB25L-UV"
KLUV_T11A_DH_CellPaper$sample[KLUV_T11A_DH_CellPaper@meta.data$orig.ident == "T-11-A3-NT-1118"] <- "T11-Apobec"
DimPlot(KLUV_T11A_DH_CellPaper, group.by = "sample")

saveRDS(KLUV_T11A_DH_CellPaper, "KLUV_T11A_NT_DH_2019_proc.rds", refhook = NULL)
