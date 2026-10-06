#External CNV calculations for calling inferCNV+ cells
#Alec Lobanov

library(scales)
library(ggplot2)
library(dplyr)
library(Seurat)
library(infercnv)
library(cluster)
library(fpc)
set.seed(1)

ID = ###
print(ID)

rna <- readRDS(paste0(ID,'_processed.rds'))
dim(rna)
DimPlot(rna,reduction = 'umap',group.by = 'celltype_major')

normalrna <- readRDS('CID4378Normal.rds')
rna_combined <- merge(normalrna,rna,add.cell.ids=c('normal','tumor'))
rna_combined <- JoinLayers(rna_combined)

infercnv_obj <- CreateInfercnvObject(raw_counts_matrix = GetAssayData(rna_combined,layer = 'counts'),
                                             annotations_file = as.matrix(rna_combined$orig.ident),
                                             gene_order_file = 'refdata-cellranger-GRCh38-3_0_0-gene-ordering-file.txt',
                                             delim = '\t',
                                             ref_group_names = 'CID4378N')

infercnv_obj = infercnv::run(infercnv_obj,
                             out_dir= paste("./",ID,sep = ''),
                             cutoff=0.1,
                             window_length=101,
                             num_threads = 64,
                             max_centered_threshold=3,
                             cluster_by_groups=F,
                             plot_steps=F,
                             denoise=T,
                             sd_amplifier=1.3,
                             analysis_mode = "samples",
                             write_expr_matrix = T,
                             HMM=F)


# Read in denoised values and perform scatter plot method for cancer cell detection
##Correlation to itself
#1) Read in your CNA values file for the TUMOR
tumor <- read.table(paste(ID,'/infercnv.observations.txt',sep = ''),header = TRUE)
infercnv_output <- as.data.frame(t(tumor))

#2) Rescale all the CNA values for the TUMOR
scaled_df <- as.data.frame(rescale(as.matrix(infercnv_output), c(-1,1)))

#3) Correlate values to the top 5% of cells with high CNA values in the TUMOR
CNA_values <- apply(scaled_df, 1, function(y) {
  #y[is.na(y)] <- 0
  #scaled_y <- rescale(y, c(-1, 1))
  return(mean(y^2))
})
CNA_value_df <- data.frame(
  row.names = names(CNA_values),
  CNA_value = CNA_values
)
CNA_order <- order(CNA_value_df$CNA_value, decreasing=T)
ordered_CNA_values  <- data.frame(
  row.names = rownames(CNA_value_df)[CNA_order],
  CNA_value = CNA_value_df[CNA_order,]
)
top_cancer <- head(ordered_CNA_values, nrow(ordered_CNA_values)*0.05)
top_cancer_CNV_average <- apply(infercnv_output[rownames(top_cancer),], 2, mean)
cancer_correlations <- apply(infercnv_output, 1, function(x) {
  if (length(unique(as.numeric(x))) == 1) {
    cor_result <- data.frame(cor.estimate="no_CNVs_recorded",
                             cor.p.value="no_CNVs_recorded")
  } else {
    cor <- cor.test(as.numeric(x), top_cancer_CNV_average, method = "kendall")
    cor_result <- data.frame(cor$estimate, cor$p.value)
  }
  return(cor_result)
})
correlation_df <- do.call("rbind", cancer_correlations)

epithelial_metadata<-cbind(CNA_value_df, correlation_df)
saveRDS(epithelial_metadata,paste0(ID,"/Epithelial_Metadata_",ID,".rds"))

print(paste0("Rownames check CNA_value_df with correlation_df: ",identical(rownames(CNA_value_df), rownames(correlation_df))))

print(paste0("Rownames check infercnv_output with epithelial_metadata: ",identical(rownames(infercnv_output), rownames(epithelial_metadata))))

xint <- mean(epithelial_metadata$CNA_value)
yint <- mean(epithelial_metadata$cor.estimate)

# Plot scatter plot
ggplot(epithelial_metadata,aes(x=CNA_value,y=cor.estimate))+
  geom_point()+
  geom_vline(xintercept = xint,linetype="dashed")+
  geom_hline(yintercept = yint,linetype="dashed")+
  ggtitle(paste0("inferCNV cancer cell detection: ",ID))+
  theme_bw()

# Label cancer cells
quad_df <- data.frame(
  row.names = rownames(epithelial_metadata),
  CNA_value = epithelial_metadata$CNA_value, 
  cor.estimate = epithelial_metadata$cor.estimate
)
# scale data:
scaled_quad_df <- scale(quad_df) %>% as.data.frame()
# run silhouette cluster analysis to determine clusters and thresholds:
pamk_result <- pamk(scaled_quad_df, krange=1:4)
print(pamk_result$nc)
silhouette_result <- pam(scaled_quad_df, pamk_result$nc)
saveRDS(silhouette_result,paste0("./inferCNV_scRNA/output_infercnv_ob_",ID,"/silhouette_result_",ID,".rds"))

# if number of clusters estimated to be > 1, use cluster information to set 
# normal vs cancer thresholds:
if (pamk_result$nc > 1) {
  
  cancer_x_threshold_sd_multiplier <- 2
  cancer_y_threshold_sd_multiplier <- 1.5
  
  sil_values <- as.data.frame(silhouette_result$silinfo$widths)
  sil_result <- data.frame(row.names=names(silhouette_result$clustering),
                           cluster=silhouette_result$clustering,
                           sil_width=sil_values$sil_width)
  
  # add sil_result to epithelial_metadata:
  epithelial_metadata <- cbind(epithelial_metadata, sil_result)
  
  # determine normal and cancer clusters by determining the max CNA values and
  # correlation with top 5% cancer:
  cluster_split <- split(epithelial_metadata, epithelial_metadata$cluster)
  names(cluster_split) <- paste0("cluster_", names(cluster_split))
  # determine order of clusters by adding mean CNA and correlation values:
  cluster_means <- sort(
    unlist(
      lapply(cluster_split, function(x) {
        return(mean(x$CNA_value) + mean(x$cor.estimate))
      })
    )
  )
  # determine second cluster from axes as cancer cluster closest to axes:
  first_cancer_cluster <- names(cluster_means[2])
  first_cancer_df <- eval(parse(text=paste0("cluster_split$", first_cancer_cluster)))
  
  # define x-axis as 2 std devs left of mean:
  CNA_mean <- mean(first_cancer_df$CNA_value)
  CNA_std_dev <- sd(first_cancer_df$CNA_value)
  x_int <- round(CNA_mean - (cancer_x_threshold_sd_multiplier*CNA_std_dev), 3)
  # define y-axis as 1.5 std devs below mean:
  cor_mean <- mean(first_cancer_df$cor.estimate)
  cor_std_dev <- sd(first_cancer_df$cor.estimate)
  y_int <- round(cor_mean - (cancer_y_threshold_sd_multiplier*cor_std_dev), 3)
  
  # define normal and cancer cells:
  epithelial_metadata$normal_cell_call <- "cancer"
  
  epithelial_metadata$normal_cell_call[
    epithelial_metadata$CNA_value < x_int & epithelial_metadata$cor.estimate < y_int
  ] <- "normal"
  epithelial_metadata$normal_cell_call[
    epithelial_metadata$CNA_value < x_int & epithelial_metadata$cor.estimate > y_int
  ] <- "unassigned"
  epithelial_metadata$normal_cell_call[
    epithelial_metadata$CNA_value > x_int & epithelial_metadata$cor.estimate < y_int
  ] <- "unassigned"
  
  # create quad plot:
  ggplot(epithelial_metadata, 
         aes(x=CNA_value, y=cor.estimate, color=as.factor(normal_cell_call)))+
    geom_point()+
    scale_color_manual(values=c("black", "#74add1", "#b2182b"), 
                       labels=c("Cancer", "Normal", "Unassigned"))+
    xlab("Infercnv level")+
    ylab("Corr. with top 5% cancer")+
    theme(legend.title = element_blank())+
    geom_vline(xintercept = x_int)+
    geom_hline(yintercept = y_int)+
    ggtitle(paste(ID,'PAMK inferCNV plot',sep = ''))
  saveRDS(epithelial_metadata, paste0(ID,"/Epithelial_Metadata_",ID,".rds"))
} else {
  cancer_x_threshold_sd_multiplier <- 1
  cancer_y_threshold_sd_multiplier <- 1.25
  
  # define x-axis as 1 std devs left of mean:
  CNA_mean <- mean(epithelial_metadata$CNA_value)
  CNA_std_dev <- sd(epithelial_metadata$CNA_value)
  x_int <- round(CNA_mean - (cancer_x_threshold_sd_multiplier*CNA_std_dev), 3)
  # define y-axis as 1.25 std devs below mean:
  cor_mean <- mean(epithelial_metadata$cor.estimate)
  cor_std_dev <- sd(epithelial_metadata$cor.estimate)
  y_int <- round(cor_mean - (cancer_y_threshold_sd_multiplier*cor_std_dev), 3)
  
  # define normal and cancer cells:
  epithelial_metadata$normal_cell_call <- "cancer"
  
  epithelial_metadata$normal_cell_call[
    epithelial_metadata$CNA_value < x_int & epithelial_metadata$cor.estimate < y_int
  ] <- "normal"
  epithelial_metadata$normal_cell_call[
    epithelial_metadata$CNA_value < x_int & epithelial_metadata$cor.estimate > y_int
  ] <- "unassigned"
  epithelial_metadata$normal_cell_call[
    epithelial_metadata$CNA_value > x_int & epithelial_metadata$cor.estimate < y_int
  ] <- "unassigned"
  
  # create quad plot:
  ggplot(epithelial_metadata, 
         aes(x=CNA_value, y=cor.estimate, color=as.factor(normal_cell_call)))+
    geom_point()+
    scale_color_manual(values=c("black", "#74add1", "#b2182b"), 
                       labels=c("Cancer", "Normal", "Unassigned"))+
    xlab("Infercnv level")+
    ylab("Corr. with top 5% cancer")+
    theme(legend.title = element_blank())+
    geom_vline(xintercept = x_int)+
    geom_hline(yintercept = y_int)
  
  saveRDS(epithelial_metadata,paste0(ID,"/Epithelial_Metadata_",ID,".rds"))
}

Finalsubset <- epithelial_metadata[epithelial_metadata$normal_cell_call == 'cancer',]
Finalsubset$barcode <- gsub("tumor_","",rownames(Finalsubset))

rna$barcode <- colnames(rna)
rna$inferCNV <- ifelse(rna$barcode %in% Finalsubset$barcode,"inferCNV+","inferCNV-")
print(table(rna$inferCNV))

DimPlot(rna,reduction = 'umap',group.by = 'inferCNV')+ggtitle(paste(ID,'inferCNV external normal output'))
DimPlot(rna,reduction = 'umap',group.by = 'celltype_major')+ggtitle(paste(ID,'inferCNV external normal output'))

saveRDS(rna,paste0(ID,'_processed.rds'))

cancer_rna <- subset(x=rna,subset = inferCNV == 'inferCNV+')
saveRDS(cancer_rna,paste0("inferCNV_pos_",ID,".rds"))
