#This script performs pseudobulking on scRNA_seq data to be used for bulk operations such as PAM50, intrinsic clustering, and heatmaps

#Read in File
all_combined_clean <- readRDS('combined_processed_samples.rds')
dim(all_combined_clean)

#Run Pseudobulk command from Seurat
pseudo_combined <- AggregateExpression(all_combined_clean, assays = "RNA", return.seurat = F,group.by = 'sample')

#Finding Genes represented across all datasets
pseudo_combined_dataset <- AggregateExpression(all_combined_clean, assays = "RNA", return.seurat = F,group.by = 'dataset')
pseudo_combined_data <- as.matrix(pseudo_combined_dataset$RNA)
pseudo_filtered <- pseudo_combined_data[apply(pseudo_combined_data,1,function(x) all(x != 0)),]
all_dataset_genes <- rownames(pseudo_filtered)

quartileNorm<- function(x,y=1000){
  uqs<- apply(x,2,function(x){ quantile(x[x>0 & !is.na(x)],0.75)})
  if(is.na(y)){
    y<- median(uqs)
  }
  x.norm <- t(apply(x,1,function(x,y){x*y},y/uqs))
  dimnames(x.norm) <- dimnames(x)
  return(x.norm)
}

#Run UQN
pseudo_combined_data <- pseudo_combined$RNA
dim(pseudo_combined_data)
pseudo_combined_data <- as.data.frame(pseudo_combined_data)

pseudo_all_uqn <- quartileNorm(pseudo_combined_data)

#Log2
pseudo_all_uqn <- as_tibble(pseudo_all_uqn)
pseudo_all_uqn <- pseudo_all_uqn %>%
  mutate_all(~ifelse(. == 0,1,.))
pseudo_all_uqn <- log2(pseudo_all_uqn)
pseudo_all_uqn <- as.data.frame(pseudo_all_uqn)
rownames(pseudo_all_uqn) <- rownames(all_combined_clean)

write.table(pseudo_all_uqn,'pseudo_combined_UQN_log2_0to1.txt',sep = '\t')
