set.seed(1)

library(ComplexHeatmap)
library(circlize)
library(ctc)
library(ggpubr)

medianCtr<-function(x){
  annAll <- dimnames(x)
  medians <- apply(x,1,median,na.rm=T)
  x <- t(scale(t(x),center=medians,scale=F))
  dimnames(x) <- annAll
  return(x)
}

# Panel A - intrinsic hierarchical clustering, pseudobulk of all cells
pseudo_132_allCells <- read.table("pseudo_combined_UQN_log2_0to1_sharedgenes_dwdadj_colstd.txt", header = T, sep = "\t", check.names = F, row.names = 1)
pseudo_132_allCells <- medianCtr(pseudo_132_allCells)
colnames(pseudo_132_allCells) <- gsub("g", "", colnames(pseudo_132_allCells))
colnames(pseudo_132_allCells) <- gsub("\\.", "_", colnames(pseudo_132_allCells))
pseudo_metadata <- read.table("S_Table_scRNAseq_metadata_bySample.txt", header = T, sep = "\t", check.names = F)
table(colnames(pseudo_132_allCells) %in% pseudo_metadata$Sample)
dim(pseudo_132_allCells)

intrinsic <- read.table("Human intrinisic wMouseID.txt", header = T, sep = "\t", check.names = F) ### PMID 19204204

pseudo_132_allCells_intrinsic <- pseudo_132_allCells[rownames(pseudo_132_allCells) %in% intrinsic$Name,]
dim(pseudo_132_allCells_intrinsic)
write.table(pseudo_132_allCells_intrinsic, "pseudo_combined_UQN_log2_0to1_sharedgenes_dwdadj_colstd_medctr_intrinsic.txt", sep = "\t", col.names = NA, quote = F)

pseudo_metadata <- pseudo_metadata[match(colnames(pseudo_132_allCells_intrinsic), pseudo_metadata$Sample),]
pseudo_metadata$Study[pseudo_metadata$Study == "Swarbrick"] <- "Wu"
pseudo_metadata$Study[pseudo_metadata$Study == "Visvader"] <- "Pal"

column_ha <- HeatmapAnnotation("Study" = pseudo_metadata$Study,
                               "Clinical subtype" = pseudo_metadata$`Clinical Subtype`,
                               "PAM50 subtype" = pseudo_metadata$PAM50_wCLOW,
                               col = list("Clinical subtype" = c("HR+/HER2-" = "blue", "HER2+" = "hotpink", "TNBC" = "red", "True normal" = "black"),
                                          "PAM50 subtype" = c("LumA" = "darkblue", "LumB" = "lightblue", "HER2-E" = "pink",
                                                              "Basal-like" = "red", "CLOW" = "gold", "Normal-like" = "green", "Normal breast" = "black"),
                                          "Study" = c("Wu" = '#7fc97f', "Pal" = '#beaed4', "Bassez" = '#fdc086', "Regner" = '#ffff99')))

cluster_file <- "pseudo_combined_UQN_log2_0to1_sharedgenes_dwdadj_colstd_medctr_intrinsic"
my_cluster_columns <- xcluster2r(file = paste0(cluster_file, ".atr"), distance = "pearson", labels = FALSE, fast = FALSE, clean = TRUE, dec='.')
my_cluster_rows <- xcluster2r(file = paste0(cluster_file, ".gtr"), distance = "pearson", labels = FALSE, fast = FALSE, clean = TRUE, dec='.')

#draw heatmap
hm <- Heatmap(pseudo_132_allCells_intrinsic, name = "Gene expression",
              show_column_names = F, show_row_names = F,
              top_annotation = column_ha,
              row_title = "genes", column_title = "samples",
              row_names_gp = gpar(fontsize = 8, fontface = "bold"),
              column_names_gp = gpar(fontsize = 8, fontface = "bold"),
              column_title_side = "bottom",
              cluster_rows = my_cluster_rows, cluster_columns = my_cluster_columns,
              col = colorRamp2(breaks = c(-1,0,1), c("green","black", "red")),
              row_dend_reorder = TRUE, column_dend_reorder = TRUE,
              use_raster = F)

# Panel B - UMAP annotated by dataset
combined_CCA <- readRDS("all_combined_samples_cca_curated.rds", refhook = NULL)
DimPlot(object = combined_CCA, reduction = "umap", label = F, pt.size = 1, group.by = "dataset", shuffle = T) + ggtitle(NULL)
