set.seed(1)

library(survminer)
library(survival)
library(devtools)
load_all("Breast-Cancer-Modules") ### Github repository at github.com/perou-lab/Breast-Cancer-Modules

scanb <- read.table("SCAN-B_6329_salmon_gene_normalized.matrix.tsv", header = T, sep = "\t", check.names = F, row.names = 1)
mods_scanb <- calculate_modules(scanb) ### from Breast-Cancer-Modules
write.table(mods_scanb, "SCAN-B_6329_Breast_Cancer_Modules.txt", quote = F, sep = "\t", col.names = NA)

mod_matrix_original <- read.table("SCAN-B_6329_Breast_Cancer_Modules.txt", header = T, sep = "\t", check.names = F, row.names = 1)
metadata_original <- read.table("SCAN-B_6329_Clinical_Data.txt", header = T, sep = "\t", check.names = F)

mods <- c("CIBERSORT_T_cells_CD4_memory_activated_Nat.Methods.2015_PMID.25822800",
          "Single_cell_human_breast_atlas_Bplasma_IgG_Nature.2023_PMID.37380767",
          "T_cell_activation_Nature.2020_PMID.31942077")

for (i in 1:length(mods)) {
  
  signature <- mods[i]
  sample_ID_col <- "Merged"
  quantile <- c(0.33, 0.67)
  surv_days <- "OS_days"
  surv_event <- "OS_event"
  population <- "SCAN-B basal-like"
  
  metadata <- metadata_original[which(metadata_original$PAM50z_Call_CLOW == "Basal"),]
  matrix <- mod_matrix_original[,colnames(mod_matrix_original) %in% metadata[,sample_ID_col]]
  
  t_mod <- as.matrix(t(matrix[signature,]))
  names <- rownames(t_mod)
  t_mod <- cbind(t_mod, names)
  colnames(t_mod)[ncol(t_mod)] <- sample_ID_col
  metadata <- merge(metadata, t_mod, by = sample_ID_col, all.x = T, all.y = T)
  metadata[,signature] <- as.numeric(metadata[,signature])
  
  metadata_working <- metadata[,c(sample_ID_col, signature)]
  quant <- as.matrix(quantile(metadata_working[,signature], prob = quantile))
  
  ev <- c()
  for (var in 1:nrow(metadata_working)) {
    x <- metadata_working[var, signature]
    if (x > quant[2]){
      ev <- c(ev,"High")
    }
    else if (x < quant[1]){
      ev <- c(ev,"Low")
    }
    else if (x >= quant[1] & x <= quant[2]){
      ev <- c(ev, "Int")
    }
    else{ev <- c(ev, "NA")}
  }
  
  metadata_working$signature_bins <- ev
  metadata <- merge(metadata, metadata_working[,-2], by = sample_ID_col, all.x = T, all.y = T)
  
  x.survival <- Surv(time = metadata[,surv_days]/365, event = metadata[,surv_event])
  myfit <- survfit(x.survival~signature_bins, data = metadata)
  
  group.name <- gsub("(.*~ )(.*)", "\\2=",myfit$call[2])
  mylevels <- gsub(group.name,'',names(myfit$strata))
  
  coxph.output <- coxph(Surv(OS_days, OS_event) ~ metadata[,mods[i]], data = metadata)
  
  ggsurv <- ggsurvplot(fit = myfit, data = metadata,
                       title = paste0(population, ", ", signature),
                       risk.table = TRUE,
                       fontsize = 4.5,
                       pval = T, pval.size = 4,
                       legend.labs = mylevels,
                       legend = c(0.15,0.3),
                       pval.coord = c(0.1, 0.01),
                       size = 1.2,
                       xlab = "Time (years)",
                       ylab = "Surviving Proportion",
                       palette = c("red", "black", "green"),
                       
                       font.main = c(10, "bold", "black"),
                       font.x = c(11, "bold", "black"),
                       font.y = c(11, "bold", "black"),
                       font.tickslab = c(10, "plain", "black"),
                       
                       risk.table.y.text = F,
                       risk.table.y.text.col = TRUE,
                       risk.table.col = "strata",
                       tables.theme = theme_survminer(font.main = 12),
                       risk.table.height = .3)
  print(ggsurv$plot +
          annotate(geom = "text", label = paste0("Cox HR = ", round(summary(coxph.output)[[7]][2], 2)), x = 10, y = 0.1) +
          annotate(geom = "text", label = paste0("p = ", signif(summary(coxph.output)[[7]][5], 2)), x = 9, y = 0.03)
  )
  
  rm(ggsurv, metadata_working, myfit, quant, t_mod, ev, group.name, mylevels, names, x, x.survival, var)
}

