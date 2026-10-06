library(Seurat)
library(dplyr)
library(cowplot)
library(ggplot2)
theme_set(theme_cowplot())
library(RColorBrewer)
library(reticulate)
library(SingleR)
library(celldex)

set.seed(1)
immgen.ref <- celldex::ImmGenData(ensembl=FALSE)

mouse_seurat <- readRDS("KLUV_T11A_NT_DH_2019_proc.rds", refhook = NULL)

pred.immgen.ref <- SingleR(test = mouse_seurat@assays$RNA$data,
                           ref = immgen.ref, assay.type.test=1,
                           labels = immgen.ref$label.main)
  
mouse_seurat@meta.data$immgen.pred <- pred.immgen.ref$labels
cell_labels <- t(rbind(colnames(mouse_seurat), mouse_seurat@meta.data$immgen.pred))
write.table(cell_labels, "KLUV_T11A_NT_DH_2019_proc_singleR_cell_labels.txt", sep = "\t", quote = F, row.names = F)
