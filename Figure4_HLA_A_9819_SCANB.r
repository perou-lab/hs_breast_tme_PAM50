set.seed(1)

library(ggplot2)
library(ggpubr)
library(survminer)
library(survival)
library(gtsummary)

# LCCC-9819 figures
clinical_metadata <- read.table("S_Table_3_LCCC_9819_metadata_bySample.txt", header = T, sep = "\t", check.names = F)
clinical_metadata$PAM50_Zhao4_wCLOW <- factor(clinical_metadata$PAM50_Zhao4_wCLOW, levels = c("LumA", "LumB", "HER2-E", "Basal-like", "Clow", "Normal-like"))
clinical_metadata$Clinical_subtype <- factor(clinical_metadata$Clinical_subtype, levels = c("ER+/HER2-", "HER2+", "TNBC"))

### Figure 4E - HLA-A tumor H-score by subtypes
ggplot(clinical_metadata[is.na(clinical_metadata$tumor_Hscore) == F & clinical_metadata$PAM50_Zhao4_wCLOW != "Clow" & clinical_metadata$PAM50_Zhao4_wCLOW != "Normal-like",],
       aes(x = PAM50_Zhao4_wCLOW, y = tumor_Hscore, fill = PAM50_Zhao4_wCLOW)) +
  geom_boxplot(outlier.shape = NA) + geom_jitter(width = 0.1, height = 0) + theme_classic2() +
  scale_fill_manual(values = c("darkblue", "lightblue", "pink", "red")) + theme(legend.position = "none") +
  labs(x = "PAM50 subtype", y = "Tumor cell H-score") + ylim(0, 200) +
  stat_compare_means(label = "p.format")

ggplot(clinical_metadata[is.na(clinical_metadata$tumor_Hscore) == F,], aes(x = Clinical_subtype, y = tumor_Hscore, fill = Clinical_subtype)) +
  geom_boxplot(outlier.shape = NA) + geom_jitter(width = 0.1, height = 0) + theme_classic2() + theme(legend.position = "none") +
  scale_fill_manual(values = c("blue", "hotpink", "darkred")) +
  labs(x = "Clinical subtype", y = "Tumor cell H-score") + ylim(0, 200) +
  stat_compare_means(label = "p.format")

# SCAN-B figures
SCANB_6329 <- read.table("SCAN-B_6329_salmon_gene_normalized.matrix.tsv", header = T, sep = "\t", row.names = 1, check.names = F)
SCANB_6329_HLA_A <- t(log2(SCANB_6329["HLA-A",]))
SCANB_6329_HLA_A <- cbind(rownames(SCANB_6329_HLA_A), SCANB_6329_HLA_A)
colnames(SCANB_6329_HLA_A)[1] <- "Merged"

SCANB_metadata <- read.table("SCAN-B_6329_Clinical_Data.txt", header = T, sep = "\t", check.names = F)
SCANB_metadata <- merge(SCANB_metadata, SCANB_6329_HLA_A, by = "Merged")
SCANB_metadata$`HLA-A` <- as.numeric(SCANB_metadata$`HLA-A`)
SCANB_metadata$PAM50z_Call_CLOW[SCANB_metadata$PAM50z_Call_CLOW == "Her2"] <- "HER2E"

SCANB_metadata$PAM50z_Call_CLOW <- factor(SCANB_metadata$PAM50z_Call_CLOW, levels = c("LumA", "LumB", "HER2E", "Basal"))
SCANB_metadata$clinical_group <- factor(SCANB_metadata$clinical_group, levels = c("HR+/Her2-", "Her2+", "TNBC"))

### Figure 4F
# HLA-A transcript by PAM50 subtype
ggplot(SCANB_metadata[is.na(SCANB_metadata$PAM50z_Call_CLOW) == F,], aes(x = PAM50z_Call_CLOW, y = `HLA-A`, fill = PAM50z_Call_CLOW)) +
  geom_boxplot(outlier.shape = NA) + geom_jitter(width = 0.2, shape = 1, size = 1) +
  theme_classic2() + theme(legend.position = "none") +
  scale_fill_manual(values = c("darkblue", "lightblue", "pink", "red")) +
  labs(x = "PAM50 subtype", y = "HLA-A transcript (UQN, log2)") +
  stat_compare_means(method = "anova", label.x.npc = 0.85, label.y.npc = 0)

# HLA-A transcript by clinical subtype
ggplot(SCANB_metadata[SCANB_metadata$True_normal == F,], aes(x = clinical_group, y = `HLA-A`, fill = clinical_group)) +
  geom_boxplot(outlier.shape = NA) + geom_jitter(width = 0.2, shape = 1, size = 1) +
  theme_classic2() + theme(legend.position = "none") +
  scale_fill_manual(values = c("blue", "hotpink", "darkred")) +
  labs(x = "Clinical subtype", y = "HLA-A transcript (UQN, log2)") +
  stat_compare_means(method = "anova", label.x.npc = 0.85, label.y.npc = 0)

# Figure 4G - univariate Cox models of HLA-A by subtypes
hr_list <- c()
PAM50 <- c("LumA", "LumB", "HER2E", "Basal")
clinical <- c("HR+/Her2-", "Her2+", "TNBC")

SCANB_metadata_PAM50 <- SCANB_metadata[is.na(SCANB_metadata$PAM50z_Call_CLOW) == F,]
SCANB_metadata_clinical <- SCANB_metadata[SCANB_metadata$True_normal == F,]

coxph.output <- coxph(Surv(OS_days, OS_event) ~ `HLA-A`, data = SCANB_metadata_clinical)
hazard.ratio <- c("Overall",
                  signif(summary(coxph.output)[[7]][2], digits = 3),
                  signif(summary(coxph.output)[[8]][3], digits = 3),
                  signif(summary(coxph.output)[[8]][4], digits = 3),
                  signif(summary(coxph.output)[[7]][5], digits = 3),
                  nrow(SCANB_metadata_clinical))
hr_list <- rbind(hr_list, hazard.ratio)

for (var in clinical){
  coxph.output <- coxph(Surv(OS_days, OS_event) ~ SCANB_metadata_clinical[SCANB_metadata_clinical$clinical_group == var, "HLA-A"],
                        data = SCANB_metadata_clinical[SCANB_metadata_clinical$clinical_group == var,])
  hazard.ratio <- c(var,
                    signif(summary(coxph.output)[[7]][2], digits = 3),
                    signif(summary(coxph.output)[[8]][3], digits = 3),
                    signif(summary(coxph.output)[[8]][4], digits = 3),
                    signif(summary(coxph.output)[[7]][5], digits = 3),
                    nrow(SCANB_metadata_clinical[SCANB_metadata_clinical$clinical_group == var,]))
  hr_list <- rbind(hr_list, hazard.ratio)
  
}

for (var in PAM50){
  coxph.output <- coxph(Surv(OS_days, OS_event) ~ SCANB_metadata_PAM50[SCANB_metadata_PAM50$PAM50z_Call_CLOW == var, "HLA-A"],
                        data = SCANB_metadata_PAM50[SCANB_metadata_PAM50$PAM50z_Call_CLOW == var,])
  hazard.ratio <- c(var,
                    signif(summary(coxph.output)[[7]][2], digits = 3),
                    signif(summary(coxph.output)[[8]][3], digits = 3),
                    signif(summary(coxph.output)[[8]][4], digits = 3),
                    signif(summary(coxph.output)[[7]][5], digits = 3),
                    nrow(SCANB_metadata_PAM50[SCANB_metadata_PAM50$PAM50z_Call_CLOW == var,]))
  hr_list <- rbind(hr_list, hazard.ratio)
}

colnames(hr_list) <- c("Group", "HR", "95pct_CI_low", "95pct_CI_high", "P value", "Sample size")
rownames(hr_list) <- hr_list[,1]

hr_list <- data.frame(hr_list[,-c(5,6)], check.names = F)

hr_list[,5] <- "                         "
colnames(hr_list)[5] <- ""
hr_list$HR <- as.numeric(hr_list$HR)
hr_list$`95pct_CI_low` <- as.numeric(hr_list$`95pct_CI_low`)
hr_list$`95pct_CI_high` <- as.numeric(hr_list$`95pct_CI_high`)

for (var in 1:nrow(hr_list)) {
  hr_list$`HR (95% CI)`[var] <- paste0(hr_list$HR[var], " (", hr_list$`95pct_CI_low`[var], " - ", hr_list$`95pct_CI_high`[var], ")")
}

library(forestploter)
x <- forest(hr_list[,c(1,5,6)], est = hr_list$HR,
            lower = hr_list$`95pct_CI_low`, upper = hr_list$`95pct_CI_high`,
            ci_column = 2, ref_line = 1, ticks_at = c(0.4, 0.6, 0.8, 1, 1.2, 1.4, 1.6, 1.8),
            is_summary = c(T, rep(F, 7)), title = "Univariate HLA-A")

### Figure 4H - Multivariate Cox model of HLA-A by subtypes

SCANB_metadata$pT_simple <- SCANB_metadata$pT
SCANB_metadata$pT_simple[grep("T1", SCANB_metadata$pT)] <- "T1"

SCANB_metadata$LN_simple <- SCANB_metadata$LN_spec
SCANB_metadata$LN_simple[SCANB_metadata$LN_spec == "SubMicroMet"] <- "N1mi"
SCANB_metadata$LN_simple[SCANB_metadata$LN_spec == "1to3"] <- "N1"
SCANB_metadata$LN_simple[SCANB_metadata$LN_spec == "4toX"] <- "N2"

SCANB_metadata$Stage_Path_DO <- ""
SCANB_metadata$Stage_Path_DO[SCANB_metadata$pT_simple == "T1" & SCANB_metadata$LN_simple == "N0"] <- "Stage_I"
SCANB_metadata$Stage_Path_DO[SCANB_metadata$pT_simple == "T1" & SCANB_metadata$LN_simple == "N1mi"] <- "Stage_I"

SCANB_metadata$Stage_Path_DO[SCANB_metadata$pT_simple == "T1" & SCANB_metadata$LN_simple == "N1"] <- "Stage_II"
SCANB_metadata$Stage_Path_DO[SCANB_metadata$pT_simple == "T2" & SCANB_metadata$LN_simple == "N0"] <- "Stage_II"
SCANB_metadata$Stage_Path_DO[SCANB_metadata$pT_simple == "T2" & SCANB_metadata$LN_simple == "N1"] <- "Stage_II"
SCANB_metadata$Stage_Path_DO[SCANB_metadata$pT_simple == "T3" & SCANB_metadata$LN_simple == "N0"] <- "Stage_II"

SCANB_metadata$Stage_Path_DO[SCANB_metadata$LN_simple == "N2" | SCANB_metadata$LN_simple == "N3"] <- "Stage_III"
SCANB_metadata$Stage_Path_DO[SCANB_metadata$pT_simple == "T3" & SCANB_metadata$LN_simple == "N1"] <- "Stage_III"
SCANB_metadata$Stage_Path_DO[SCANB_metadata$pT_simple == "T4" & SCANB_metadata$LN_simple == "N1"] <- "Stage_III"

hr_list <- c()
PAM50 <- c("LumA", "LumB", "HER2E", "Basal")
clinical <- c("HR+/Her2-", "Her2+", "TNBC")

SCANB_metadata_PAM50 <- SCANB_metadata[is.na(SCANB_metadata$PAM50z_Call_CLOW) == F,]
SCANB_metadata_PAM50$NHG <- factor(SCANB_metadata_PAM50$NHG, levels = c(1,2,3))
SCANB_metadata_PAM50$Stage_Path_DO <- factor(SCANB_metadata_PAM50$Stage_Path_DO, levels = c("Stage_I", "Stage_II", "Stage_III"))
SCANB_metadata_PAM50$Age_dichotomized <- "Less_than_equal_to_50"
SCANB_metadata_PAM50$Age_dichotomized[SCANB_metadata_PAM50$Age_5_yr_range %in% c("51-55", "56-60", "61-65", "66-70", "71-75",
                                                                                 "76-80", "81-85", "86-90", "91-95", "96-100")] <- "Greater_50"
SCANB_metadata_PAM50$Age_dichotomized <- factor(SCANB_metadata_PAM50$Age_dichotomized, levels = c("Less_than_equal_to_50", "Greater_50"))

SCANB_metadata_clinical <- SCANB_metadata[SCANB_metadata$True_normal == F,]
SCANB_metadata_clinical$NHG <- factor(SCANB_metadata_clinical$NHG, levels = c(1,2,3))
SCANB_metadata_clinical$Stage_Path_DO <- factor(SCANB_metadata_clinical$Stage_Path_DO, levels = c("Stage_I", "Stage_II", "Stage_III"))
SCANB_metadata_clinical$Age_dichotomized <- "Less_than_equal_to_50"
SCANB_metadata_clinical$Age_dichotomized[SCANB_metadata_clinical$Age_5_yr_range %in% c("51-55", "56-60", "61-65", "66-70", "71-75",
                                                                                       "76-80", "81-85", "86-90", "91-95", "96-100")] <- "Greater_50"
SCANB_metadata_clinical$Age_dichotomized <- factor(SCANB_metadata_clinical$Age_dichotomized, levels = c("Less_than_equal_to_50", "Greater_50"))

coxph.output <- coxph(Surv(OS_days, OS_event) ~ `HLA-A` + Stage_Path_DO + Age_dichotomized + NHG, data = SCANB_metadata_clinical)

hazard.ratio <- c("Overall",
                  signif(summary(coxph.output)[[7]][1,2], digits = 3),
                  signif(summary(coxph.output)[[8]][1,3], digits = 3),
                  signif(summary(coxph.output)[[8]][1,4], digits = 3),
                  signif(summary(coxph.output)[[7]][1,5], digits = 3),
                  nrow(SCANB_metadata_clinical))
hr_list <- rbind(hr_list, hazard.ratio)

for (var in clinical){
  SCANB_metadata_working <- SCANB_metadata_clinical[SCANB_metadata_clinical$clinical_group == var,]
  coxph.output <- coxph(Surv(OS_days, OS_event) ~ `HLA-A` + Stage_Path_DO + Age_dichotomized + NHG,
                        data = SCANB_metadata_working)
  hazard.ratio <- c(var,
                    signif(summary(coxph.output)[[7]][1,2], digits = 3),
                    signif(summary(coxph.output)[[8]][1,3], digits = 3),
                    signif(summary(coxph.output)[[8]][1,4], digits = 3),
                    signif(summary(coxph.output)[[7]][1,5], digits = 3),
                    nrow(SCANB_metadata_working))
  hr_list <- rbind(hr_list, hazard.ratio)
  
}

for (var in PAM50){
  SCANB_metadata_working <- SCANB_metadata_PAM50[SCANB_metadata_PAM50$PAM50z_Call_CLOW == var,]
  coxph.output <- coxph(Surv(OS_days, OS_event) ~ `HLA-A` + Stage_Path_DO + Age_dichotomized + NHG,
                        data = SCANB_metadata_working)
  hazard.ratio <- c(var,
                    signif(summary(coxph.output)[[7]][1,2], digits = 3),
                    signif(summary(coxph.output)[[8]][1,3], digits = 3),
                    signif(summary(coxph.output)[[8]][1,4], digits = 3),
                    signif(summary(coxph.output)[[7]][1,5], digits = 3),
                    nrow(SCANB_metadata_working))
  hr_list <- rbind(hr_list, hazard.ratio)
}

colnames(hr_list) <- c("Group", "HR", "95pct_CI_low", "95pct_CI_high", "P value", "Sample size")
rownames(hr_list) <- hr_list[,1]

hr_list <- data.frame(hr_list[,-c(5,6)], check.names = F)

hr_list[,5] <- "                         "
colnames(hr_list)[5] <- ""
hr_list$HR <- as.numeric(hr_list$HR)
hr_list$`95pct_CI_low` <- as.numeric(hr_list$`95pct_CI_low`)
hr_list$`95pct_CI_high` <- as.numeric(hr_list$`95pct_CI_high`)

for (var in 1:nrow(hr_list)) {
  hr_list$`HR (95% CI)`[var] <- paste0(hr_list$HR[var], " (", hr_list$`95pct_CI_low`[var], " - ", hr_list$`95pct_CI_high`[var], ")")
}

library(forestploter)
x <- forest(hr_list[,c(1,5,6)], est = hr_list$HR,
            lower = hr_list$`95pct_CI_low`, upper = hr_list$`95pct_CI_high`,
            ci_column = 2, ref_line = 1, ticks_at = c(0.4, 0.6, 0.8, 1, 1.2, 1.4, 1.6, 1.8),
            is_summary = c(T, rep(F, 7)), title = "Multivariate HLA-A + Stage + Grade + Age (>/< 50)")
