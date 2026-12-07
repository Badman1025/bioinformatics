#conda create -n TCGA -c conda-forge -c bioconda bioconductor-tcgabiolinks r-base
#conda activate TCGA

# ============================================================
# TCGA-PAAD 基因诊断与预后分析（发表级）
# ============================================================

library(TCGAbiolinks)
library(SummarizedExperiment)
library(survival)
library(survminer)
library(pROC)
library(timeROC)
library(ggplot2)
library(dplyr)
library(gridExtra)
library(grid)
library(glmnet)
library(randomForestSRC)
library(survivalsvm)
library(reshape2)
library(cowplot)

cancer_type <- "TCGA-PAAD"
genes <- c("FLNA", "MMP9", "APOE", "FASN", "TREM2", "SCD", "GPC1")

# 发表级绘图主题
theme_pub <- theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(linewidth = 0.3, color = "grey90"),
        axis.text = element_text(color = "black"),
        axis.title = element_text(face = "bold"),
        plot.title = element_text(face = "bold", hjust = 0.5),
        legend.position = "top")

# ============================================================
# 模块1：数据下载与表达矩阵构建
# ============================================================

query <- GDCquery(
  project = cancer_type,
  data.category = "Transcriptome Profiling",
  data.type = "Gene Expression Quantification",
  workflow.type = "STAR - Counts"
)
# GDCdownload(query, method = "api", files.per.chunk = 50)
expdat <- GDCprepare(query = query, save = TRUE, save.filename = "TCGA-PAAD_expdat.rda")

expr_matrix <- assay(expdat, "unstranded")

gene_info   <- rowRanges(expdat)
gene_symbol <- gene_info$gene_name
gene_type   <- gene_info$gene_type

keep <- gene_type == "protein_coding" & !is.na(gene_symbol)
expr_matrix <- expr_matrix[keep, ]
gene_symbol <- gene_symbol[keep]

expr_df <- as.data.frame(expr_matrix)
expr_df$symbol <- gene_symbol
expr_df <- aggregate(. ~ symbol, data = expr_df, FUN = mean)
rownames(expr_df) <- expr_df$symbol
expr_df$symbol <- NULL

sample_type <- substr(colnames(expr_df), 14, 15)
expr_df <- expr_df[, sample_type %in% c("01", "11")]

# ============================================================
# 模块2：目标基因提取与样本信息整理
# ============================================================

expr_9     <- expr_df[genes, , drop = FALSE]
expr_9_log <- log2(expr_9 + 1)
expr_9_t   <- as.data.frame(t(expr_9_log))

expr_9_t$barcode     <- rownames(expr_9_t)
expr_9_t$sample_type <- substr(expr_9_t$barcode, 14, 15)
expr_9_t$patient     <- substr(expr_9_t$barcode, 1, 12)

# ============================================================
# 模块3：临床数据整理
# ============================================================

clinical <- GDCquery_clinic(project = cancer_type, type = "clinical")

sex_col <- grep("sex|gender", colnames(clinical),
                ignore.case = TRUE, value = TRUE)[1]

need_cols <- c("submitter_id","vital_status","days_to_death",
               "days_to_last_follow_up","age_at_index",
               "ajcc_pathologic_stage","ajcc_pathologic_t",
               "ajcc_pathologic_n","ajcc_pathologic_m", sex_col)

clin <- clinical %>%
  select(any_of(need_cols)) %>%
  mutate(
    OS.time = ifelse(vital_status == "Dead",
                     days_to_death,
                     days_to_last_follow_up),
    OS   = ifelse(vital_status == "Dead", 1, 0),
    stage = ajcc_pathologic_stage
  ) %>%
  filter(!is.na(OS.time), OS.time > 0)

if (sex_col != "gender") clin$gender <- clin[[sex_col]]

if ("age_at_index" %in% colnames(clin)) {
  clin$age <- clin$age_at_index
} else if ("age_at_diagnosis" %in% colnames(clinical)) {
  clin$age <- clinical$age_at_diagnosis[match(clin$submitter_id,
                                              clinical$submitter_id)] / 365.25
}

# ============================================================
# 模块4：表达与临床合并，生成生存分析数据
# ============================================================

expr_tumor <- expr_9_t %>% filter(sample_type == "01")

surv_df <- merge(expr_tumor, clin,
                 by.x = "patient", by.y = "submitter_id")
surv_df <- surv_df[!duplicated(surv_df$patient), ]

surv_df$stage_simple <- ifelse(grepl("III|IV", surv_df$stage), "III_IV",
                        ifelse(grepl("I|II", surv_df$stage), "I_II", NA))

write.csv(surv_df, "00_surv_df_merged.csv", row.names = FALSE)

# ============================================================
# 模块5：KM 生存分析（9基因）
# ============================================================

km_summary <- data.frame()

for (g in genes) {
  cp <- surv_cutpoint(surv_df, time = "OS.time", event = "OS", variables = g)
  cutoff_val <- cp$cutpoint$cutpoint

  surv_df$group <- ifelse(surv_df[[g]] > cutoff_val, "High", "Low")
  fit <- survfit(Surv(OS.time, OS) ~ group, data = surv_df)

  sd   <- survdiff(Surv(OS.time, OS) ~ group, data = surv_df)
  pval <- 1 - pchisq(sd$chisq, length(sd$n) - 1)

  km_summary <- rbind(km_summary, data.frame(
    Gene = g, Cutoff = cutoff_val, LogRank_P = pval))
}

write.csv(km_summary, "01_KM_summary.csv", row.names = FALSE)

cell_list <- list()
for (g in genes) {
  cutoff_val <- km_summary$Cutoff[km_summary$Gene == g]
  surv_df$group <- ifelse(surv_df[[g]] > cutoff_val, "High", "Low")

  p <- ggsurvplot(
    survfit(Surv(OS.time, OS) ~ group, data = surv_df),
    data = surv_df, pval = TRUE, risk.table = TRUE,
    palette = c("#E41A1C", "#377EB8"),
    legend.title = g, legend.labs = c("High", "Low"),
    title = paste0(g, " (cutoff = ", round(cutoff_val, 2), ")"),
    xlab = "Time (days)", ylab = "Overall Survival",
    ggtheme = theme_pub, risk.table.height = 0.25
  )

  cell_list[[g]] <- plot_grid(p$plot, p$table,
                              ncol = 1, rel_heights = c(3, 1), align = "v")
}

pdf("01_KM_survival_7genes.pdf", width = 18, height = 18)
print(plot_grid(plotlist = cell_list, ncol = 3, nrow = 3))
dev.off()
# ============================================================
# 模块6：诊断 ROC（肿瘤 vs 正常）
# ============================================================

roc_df <- as.data.frame(t(expr_9_log))
roc_df$group <- ifelse(substr(rownames(roc_df),14,15) == "01", "Tumor",
                ifelse(substr(rownames(roc_df),14,15) == "11", "Normal", NA))
roc_df <- roc_df[!is.na(roc_df$group), ]
roc_df$group <- factor(roc_df$group, levels = c("Normal","Tumor"))

roc_summary <- data.frame()

pdf("02_Diagnostic_ROC_7genes.pdf", width = 12, height = 12)
par(mfrow = c(3, 3))
for (g in genes) {
  roc_obj <- roc(roc_df$group, roc_df[[g]], quiet = TRUE)
  auc_val <- as.numeric(auc(roc_obj))
  ci_val  <- ci.auc(roc_obj)

  roc_summary <- rbind(roc_summary, data.frame(
    Gene = g, AUC = auc_val,
    CI_low = ci_val[1], CI_high = ci_val[3]))

  plot(roc_obj, col = "#E41A1C", lwd = 2, legacy.axes = TRUE,
       main = paste0(g, "\nAUC = ", round(auc_val,3),
                     " (", round(ci_val[1],3), "-", round(ci_val[3],3), ")"))
  abline(a = 1, b = -1, lty = 2, col = "gray")
}
dev.off()

write.csv(roc_summary, "02_Diagnostic_ROC_summary.csv", row.names = FALSE)

# ============================================================
# 模块7：时间依赖 ROC（预后 ROC）
# ============================================================

time_roc_summary <- data.frame()

pdf("03_TimeDependent_ROC_7genes.pdf", width = 12, height = 12)
par(mfrow = c(3, 3))
for (g in genes) {
  ROC <- timeROC(T = surv_df$OS.time,
                 delta = surv_df$OS,
                 marker = surv_df[[g]],
                 cause = 1,
                 times = c(365, 1095, 1825),
                 iid = TRUE)

  time_roc_summary <- rbind(time_roc_summary, data.frame(
    Gene = g,
    AUC_1yr = ROC$AUC[1],
    AUC_3yr = ROC$AUC[2],
    AUC_5yr = ROC$AUC[3]))

  plot(ROC, time = 365,  col = "#E41A1C", title = FALSE)
  plot(ROC, time = 1095, col = "#377EB8", add = TRUE)
  plot(ROC, time = 1825, col = "#4DAF4A", add = TRUE)
  title(main = paste0(g, "\n1yr=", round(ROC$AUC[1],2),
                      " 3yr=", round(ROC$AUC[2],2),
                      " 5yr=", round(ROC$AUC[3],2)))
  legend("bottomright", legend = c("1yr","3yr","5yr"),
         col = c("#E41A1C","#377EB8","#4DAF4A"), lwd = 2, bty = "n")
}
dev.off()

write.csv(time_roc_summary, "03_TimeDependent_ROC_summary.csv", row.names = FALSE)

# ============================================================
# 模块8：单因素 Cox 回归
# ============================================================

uni_vars <- c(genes, "age", "gender", "stage_simple")
uni_results <- data.frame()

for (v in uni_vars) {
  fml <- as.formula(paste0("Surv(OS.time, OS) ~ `", v, "`"))
  fit <- coxph(fml, data = surv_df)
  s   <- summary(fit)
  uni_results <- rbind(uni_results, data.frame(
    Variable = v,
    HR       = s$conf.int[1],
    Lower95  = s$conf.int[3],
    Upper95  = s$conf.int[4],
    P        = s$coefficients[5]))
}

uni_results$FDR <- p.adjust(uni_results$P, method = "BH")
write.csv(uni_results, "04_Univariate_Cox_summary.csv", row.names = FALSE)

uni_results$Variable <- factor(uni_results$Variable,
                               levels = rev(uni_results$Variable))
p_uni <- ggplot(uni_results, aes(x = HR, y = Variable)) +
  geom_point(size = 3, color = "#E41A1C") +
  geom_errorbarh(aes(xmin = Lower95, xmax = Upper95), height = 0.2) +
  geom_vline(xintercept = 1, linetype = 2, color = "gray") +
  labs(title = "Univariate Cox Regression",
       x = "Hazard Ratio (95% CI)", y = "") +
  theme_pub

ggsave("04_Univariate_Cox_forest.pdf", p_uni, width = 8, height = 8)

# ============================================================
# 模块9：多因素 Cox 回归
# ============================================================

sig_vars <- as.character(uni_results$Variable[uni_results$P < 0.1])

fml_multi <- as.formula(paste("Surv(OS.time, OS) ~",
                              paste0("`", sig_vars, "`", collapse = " + ")))

multi_fit <- coxph(fml_multi, data = surv_df)
multi_sum <- summary(multi_fit)

multi_results <- data.frame(
  Variable = rownames(multi_sum$conf.int),
  HR       = multi_sum$conf.int[,1],
  Lower95  = multi_sum$conf.int[,3],
  Upper95  = multi_sum$conf.int[,4],
  P        = multi_sum$coefficients[,5])
multi_results$FDR <- p.adjust(multi_results$P, method = "BH")

write.csv(multi_results, "05_Multivariate_Cox_summary.csv", row.names = FALSE)

multi_results$Variable <- factor(multi_results$Variable,
                                 levels = rev(multi_results$Variable))
p_multi <- ggplot(multi_results, aes(x = HR, y = Variable)) +
  geom_point(size = 3, color = "#377EB8") +
  geom_errorbarh(aes(xmin = Lower95, xmax = Upper95), height = 0.2) +
  geom_vline(xintercept = 1, linetype = 2, color = "gray") +
  labs(title = "Multivariate Cox Regression",
       x = "Hazard Ratio (95% CI)", y = "") +
  theme_pub

ggsave("05_Multivariate_Cox_forest.pdf", p_multi, width = 8, height = 8)

# ============================================================
# 模块10：一致性汇总
# ============================================================

consistency <- data.frame(Gene = genes) %>%
  left_join(km_summary %>% select(Gene, LogRank_P), by = "Gene") %>%
  left_join(roc_summary %>% select(Gene, AUC), by = "Gene") %>%
  left_join(time_roc_summary %>% select(Gene, AUC_1yr, AUC_3yr, AUC_5yr), by = "Gene") %>%
  left_join(uni_results %>% filter(Variable %in% genes) %>%
              select(Gene = Variable, Uni_P = P), by = "Gene") %>%
  left_join(multi_results %>% filter(Variable %in% genes) %>%
              select(Gene = Variable, Multi_P = P), by = "Gene") %>%
  mutate(
    Survival_Sig       = ifelse(LogRank_P < 0.05, "Yes", "No"),
    Diag_ROC_Sig       = ifelse(AUC > 0.7, "Yes", "No"),
    Prognostic_ROC_Sig = ifelse(AUC_1yr > 0.6 | AUC_3yr > 0.6 | AUC_5yr > 0.6,
                                "Yes", "No"),
    UniCox_Sig         = ifelse(Uni_P < 0.05, "Yes", "No"),
    MultiCox_Sig       = ifelse(Multi_P < 0.05, "Yes", "No"),
    Consistent         = ifelse(Survival_Sig == "Yes" & Diag_ROC_Sig == "Yes" &
                                MultiCox_Sig == "Yes",
                                "Consistent", "Not consistent")
  )

write.csv(consistency, "06_Consistency_summary.csv", row.names = FALSE)

pdf("06_Consistency_summary_table.pdf", width = 16, height = 6)
grid.newpage()
grid.table(consistency)
dev.off()

# ============================================================
# 模块11：训练集 / 验证集拆分
# ============================================================

set.seed(123)
train_idx <- sample(1:nrow(surv_df), size = 0.7 * nrow(surv_df))
train_df  <- surv_df[train_idx, ]
test_df   <- surv_df[-train_idx, ]

cat("训练集样本数:", nrow(train_df), "\n")
cat("验证集样本数:", nrow(test_df), "\n")

class_vars <- intersect(c("gender", "stage_simple"), colnames(surv_df))
common_levels <- lapply(surv_df[, class_vars, drop = FALSE],
                        function(x) levels(as.factor(x)))

for (v in class_vars) {
  train_df[[v]] <- factor(train_df[[v]], levels = common_levels[[v]])
  test_df[[v]]  <- factor(test_df[[v]],  levels = common_levels[[v]])
}

cat("分类变量类型检查:\n")
print(sapply(train_df[, class_vars, drop = FALSE], class))

# ============================================================
# 模块12：LASSO 构建风险评分（训练集建模，验证集评估）
# ============================================================

x_train <- as.matrix(train_df[, genes])
y_train <- Surv(train_df$OS.time, train_df$OS)

set.seed(123)
cvfit <- cv.glmnet(x_train, y_train, family = "cox", alpha = 1, nfolds = 10)

pdf("07_LASSO_Cox.pdf", width = 8, height = 6)
plot(cvfit)
dev.off()

coef_mat <- coef(cvfit, s = "lambda.min")
coef_vec <- as.numeric(coef_mat)
names(coef_vec) <- rownames(coef_mat)
selected_genes <- names(coef_vec)[coef_vec != 0]

cat("LASSO 筛选出的基因:", paste(selected_genes, collapse = ", "), "\n")

train_df$riskScore <- as.numeric(
  drop(x_train[, selected_genes, drop = FALSE] %*% coef_vec[selected_genes])
)

cp_rs     <- surv_cutpoint(train_df, time = "OS.time", event = "OS",
                           variables = "riskScore")
cutoff_rs <- cp_rs$cutpoint$cutpoint
train_df$risk_group <- ifelse(train_df$riskScore > cutoff_rs, "High", "Low")

x_test <- as.matrix(test_df[, genes])
test_df$riskScore <- as.numeric(
  drop(x_test[, selected_genes, drop = FALSE] %*% coef_vec[selected_genes])
)
test_df$risk_group <- ifelse(test_df$riskScore > cutoff_rs, "High", "Low")

p_km_train <- ggsurvplot(
  survfit(Surv(OS.time, OS) ~ risk_group, data = train_df),
  data = train_df, pval = TRUE, risk.table = TRUE,
  palette = c("#E41A1C", "#377EB8"),
  legend.title = "Risk", legend.labs = c("High", "Low"),
  title = paste0("Train RiskScore KM (cutoff = ", round(cutoff_rs,3), ")"),
  xlab = "Time (days)", ylab = "Overall Survival",
  ggtheme = theme_pub, risk.table.height = 0.25
)
pdf("07_RiskScore_KM_train.pdf", width = 8, height = 7)
print(p_km_train, newpage = FALSE)
dev.off()

p_km_test <- ggsurvplot(
  survfit(Surv(OS.time, OS) ~ risk_group, data = test_df),
  data = test_df, pval = TRUE, risk.table = TRUE,
  palette = c("#E41A1C", "#377EB8"),
  legend.title = "Risk", legend.labs = c("High", "Low"),
  title = paste0("Test RiskScore KM (cutoff = ", round(cutoff_rs,3), ")"),
  xlab = "Time (days)", ylab = "Overall Survival",
  ggtheme = theme_pub, risk.table.height = 0.25
)
pdf("07_RiskScore_KM_test.pdf", width = 8, height = 7)
print(p_km_test)
dev.off()

# ---- 时间依赖 ROC：只保留 1 年、3 年 ----
ROC_rs <- timeROC(T = test_df$OS.time, delta = test_df$OS,
                  marker = test_df$riskScore, cause = 1,
                  times = c(365, 1095), iid = TRUE)

pdf("07_RiskScore_TimeROC_test.pdf", width = 7, height = 6)
plot(ROC_rs, time = 365,  col = "#E41A1C", title = FALSE)
plot(ROC_rs, time = 1095, col = "#377EB8", add = TRUE)
title(main = paste0("Test RiskScore Time ROC\n1yr=", round(ROC_rs$AUC[1],2),
                    " 3yr=", round(ROC_rs$AUC[2],2)))
legend("bottomright", legend = c("1yr","3yr"),
       col = c("#E41A1C","#377EB8"), lwd = 2, bty = "n")
dev.off()

cox_uni_rs   <- coxph(Surv(OS.time, OS) ~ riskScore, data = test_df)
cox_multi_rs <- coxph(Surv(OS.time, OS) ~ riskScore + age + gender + stage_simple,
                      data = test_df)

write.csv(data.frame(
  Model = c("Univariate","Multivariate"),
  HR = c(summary(cox_uni_rs)$conf.int[1],
         summary(cox_multi_rs)$conf.int[1,1]),
  P  = c(summary(cox_uni_rs)$coefficients[5],
         summary(cox_multi_rs)$coefficients[1,5])
), "07_RiskScore_Cox_summary_test.csv", row.names = FALSE)

write.csv(data.frame(Gene = names(coef_vec), Coef = coef_vec),
          "07_LASSO_coefficients.csv", row.names = FALSE)

# ============================================================
# 模块13：多因素 Cox 建模预测
# ============================================================

cox_vars <- c(genes, "age", "gender", "stage_simple")
fml_cox  <- as.formula(paste("Surv(OS.time, OS) ~",
                             paste0("`", cox_vars, "`", collapse = " + ")))

cox_train <- coxph(fml_cox, data = train_df)
cox_sum   <- summary(cox_train)

cox_results <- data.frame(
  Variable = rownames(cox_sum$conf.int),
  HR       = cox_sum$conf.int[,1],
  Lower95  = cox_sum$conf.int[,3],
  Upper95  = cox_sum$conf.int[,4],
  P        = cox_sum$coefficients[,5]
)
cox_results$FDR <- p.adjust(cox_results$P, method = "BH")

write.csv(cox_results, "08_Cox_model_train.csv", row.names = FALSE)

cox_results$Variable <- factor(cox_results$Variable,
                               levels = rev(cox_results$Variable))
p_cox <- ggplot(cox_results, aes(x = HR, y = Variable)) +
  geom_point(size = 3, color = "darkgreen") +
  geom_errorbarh(aes(xmin = Lower95, xmax = Upper95), height = 0.2) +
  geom_vline(xintercept = 1, linetype = 2, color = "gray") +
  labs(title = "Cox Model (Training Set)",
       x = "Hazard Ratio (95% CI)", y = "") +
  theme_pub

ggsave("08_Cox_forest.pdf", p_cox, width = 8, height = 8)

test_df$cox_risk <- predict(cox_train, newdata = test_df, type = "lp")

cox_cut <- surv_cutpoint(
  data.frame(OS.time = train_df$OS.time, OS = train_df$OS,
             cox_risk = predict(cox_train, newdata = train_df, type = "lp")),
  time = "OS.time", event = "OS", variables = "cox_risk"
)$cutpoint$cutpoint

test_df$cox_group <- ifelse(test_df$cox_risk > cox_cut, "High", "Low")

p_cox_km <- ggsurvplot(
  survfit(Surv(OS.time, OS) ~ cox_group, data = test_df),
  data = test_df, pval = TRUE, risk.table = TRUE,
  palette = c("#E41A1C", "#377EB8"),
  legend.title = "Risk", legend.labs = c("High", "Low"),
  title = paste0("Cox Model KM (Test, cutoff = ", round(cox_cut,3), ")"),
  xlab = "Time (days)", ylab = "Overall Survival",
  ggtheme = theme_pub, risk.table.height = 0.25
)
pdf("08_Cox_KM_test.pdf", width = 8, height = 7)
print(p_cox_km)
dev.off()

# ---- 时间依赖 ROC：只保留 1 年、3 年 ----
ROC_cox <- timeROC(T = test_df$OS.time, delta = test_df$OS,
                   marker = test_df$cox_risk, cause = 1,
                   times = c(365, 1095), iid = TRUE)

pdf("08_Cox_TimeROC_test.pdf", width = 7, height = 6)
plot(ROC_cox, time = 365,  col = "#E41A1C", title = FALSE)
plot(ROC_cox, time = 1095, col = "#377EB8", add = TRUE)
title(main = paste0("Cox Model Time ROC (Test)\n1yr=", round(ROC_cox$AUC[1],2),
                    " 3yr=", round(ROC_cox$AUC[2],2)))
legend("bottomright", legend = c("1yr","3yr"),
       col = c("#E41A1C","#377EB8"), lwd = 2, bty = "n")
dev.off()

# ============================================================
# 模块14：随机森林建模预测
# ============================================================

rf_vars <- c(genes, "age", "gender", "stage_simple")
rf_data_train <- train_df[, c("OS.time", "OS", rf_vars)]
rf_data_train <- rf_data_train[complete.cases(rf_data_train), ]

rf_data_train[] <- lapply(rf_data_train, function(x) {
  if (is.character(x)) as.factor(x) else x
})

set.seed(123)
rf_fit <- rfsrc(Surv(OS.time, OS) ~ .,
                data = rf_data_train,
                ntree = 1000,
                importance = TRUE)

pdf("09_RandomForest_importance.pdf", width = 8, height = 6)
plot(rf_fit)
dev.off()

rf_data_test <- test_df[, c("OS.time", "OS", rf_vars)]
rf_data_test <- rf_data_test[complete.cases(rf_data_test), ]

for (v in names(rf_data_train)) {
  if (is.factor(rf_data_train[[v]])) {
    rf_data_test[[v]] <- factor(rf_data_test[[v]],
                                levels = levels(rf_data_train[[v]]))
  }
}

rf_pred <- predict(rf_fit, newdata = rf_data_test)
test_df$rf_risk <- NA
test_df$rf_risk[complete.cases(test_df[, rf_vars])] <- rf_pred$predicted

rf_train_pred <- predict(rf_fit, newdata = rf_data_train)$predicted
rf_cut <- surv_cutpoint(
  data.frame(OS.time = rf_data_train$OS.time,
             OS = rf_data_train$OS,
             rf_risk = rf_train_pred),
  time = "OS.time", event = "OS", variables = "rf_risk"
)$cutpoint$cutpoint

test_df$rf_group <- ifelse(test_df$rf_risk > rf_cut, "High", "Low")

rf_test_clean <- test_df[!is.na(test_df$rf_group), ]

p_rf_km <- ggsurvplot(
  survfit(Surv(OS.time, OS) ~ rf_group, data = rf_test_clean),
  data = rf_test_clean, pval = TRUE, risk.table = TRUE,
  palette = c("#E41A1C", "#377EB8"),
  legend.title = "Risk", legend.labs = c("High", "Low"),
  title = paste0("Random Forest KM (Test, cutoff = ", round(rf_cut,3), ")"),
  xlab = "Time (days)", ylab = "Overall Survival",
  ggtheme = theme_pub, risk.table.height = 0.25
)
pdf("09_RandomForest_KM_test.pdf", width = 8, height = 7)
print(p_rf_km)
dev.off()

# ---- 时间依赖 ROC：只保留 1 年、3 年 ----
ROC_rf <- timeROC(T = rf_test_clean$OS.time,
                  delta = rf_test_clean$OS,
                  marker = rf_test_clean$rf_risk,
                  cause = 1,
                  times = c(365, 1095), iid = TRUE)

pdf("09_RandomForest_TimeROC_test.pdf", width = 7, height = 6)
plot(ROC_rf, time = 365,  col = "#E41A1C", title = FALSE)
plot(ROC_rf, time = 1095, col = "#377EB8", add = TRUE)
title(main = paste0("Random Forest Time ROC (Test)\n1yr=", round(ROC_rf$AUC[1],2),
                    " 3yr=", round(ROC_rf$AUC[2],2)))
legend("bottomright", legend = c("1yr","3yr"),
       col = c("#E41A1C","#377EB8"), lwd = 2, bty = "n")
dev.off()

# ============================================================
# 模块15：支持向量机建模预测
# ============================================================

svm_vars <- c(genes, "age", "gender", "stage_simple")
svm_data_train <- train_df[, c("OS.time", "OS", svm_vars)]
svm_data_train <- svm_data_train[complete.cases(svm_data_train), ]

svm_data_train[] <- lapply(svm_data_train, function(x) {
  if (is.character(x)) as.factor(x) else x
})

library(quadprog)
library(survivalsvm)
set.seed(123)
svm_fit <- survivalsvm(Surv(OS.time, OS) ~ .,
                       data = svm_data_train,
                       type = "regression",
                       gamma.mu = 0.1)

svm_data_test <- test_df[, c("OS.time", "OS", svm_vars)]
svm_data_test <- svm_data_test[complete.cases(svm_data_test), ]

for (v in names(svm_data_train)) {
  if (is.factor(svm_data_train[[v]])) {
    svm_data_test[[v]] <- factor(svm_data_test[[v]],
                                 levels = levels(svm_data_train[[v]]))
  }
}

svm_pred <- predict(svm_fit, newdata = svm_data_test)
test_df$svm_risk <- NA
test_df$svm_risk[complete.cases(test_df[, svm_vars])] <- svm_pred$predicted

svm_train_pred <- predict(svm_fit, newdata = svm_data_train)$predicted
svm_cut <- surv_cutpoint(
  data.frame(OS.time = svm_data_train$OS.time,
             OS = svm_data_train$OS,
             svm_risk = svm_train_pred),
  time = "OS.time", event = "OS", variables = "svm_risk"
)$cutpoint$cutpoint

test_df$svm_group <- ifelse(test_df$svm_risk > svm_cut, "High", "Low")

svm_test_clean <- test_df[!is.na(test_df$svm_group), ]

p_svm_km <- ggsurvplot(
  survfit(Surv(OS.time, OS) ~ svm_group, data = svm_test_clean),
  data = svm_test_clean, pval = TRUE, risk.table = TRUE,
  palette = c("#E41A1C", "#377EB8"),
  legend.title = "Risk", legend.labs = c("High", "Low"),
  title = paste0("SVM KM (Test, cutoff = ", round(svm_cut,3), ")"),
  xlab = "Time (days)", ylab = "Overall Survival",
  ggtheme = theme_pub, risk.table.height = 0.25
)
pdf("10_SVM_KM_test.pdf", width = 8, height = 7)
print(p_svm_km)
dev.off()

# ---- 时间依赖 ROC：只保留 1 年、3 年 ----
ROC_svm <- timeROC(T = svm_test_clean$OS.time,
                   delta = svm_test_clean$OS,
                   marker = svm_test_clean$svm_risk,
                   cause = 1,
                   times = c(365, 1095), iid = TRUE)

pdf("10_SVM_TimeROC_test.pdf", width = 7, height = 6)
plot(ROC_svm, time = 365,  col = "#E41A1C", title = FALSE)
plot(ROC_svm, time = 1095, col = "#377EB8", add = TRUE)
title(main = paste0("SVM Time ROC (Test)\n1yr=", round(ROC_svm$AUC[1],2),
                    " 3yr=", round(ROC_svm$AUC[2],2)))
legend("bottomright", legend = c("1yr","3yr"),
       col = c("#E41A1C","#377EB8"), lwd = 2, bty = "n")
dev.off()

# ============================================================
# 模块16：四个模型验证集 AUC 汇总与比较
# ============================================================

auc_summary <- data.frame(
  Model   = c("LASSO", "Cox", "RandomForest", "SVM"),
  AUC_1yr = c(ROC_rs$AUC[1],  ROC_cox$AUC[1],  ROC_rf$AUC[1],  ROC_svm$AUC[1]),
  AUC_3yr = c(ROC_rs$AUC[2],  ROC_cox$AUC[2],  ROC_rf$AUC[2],  ROC_svm$AUC[2])
)

write.csv(auc_summary, "11_Model_AUC_comparison.csv", row.names = FALSE)

auc_long <- melt(auc_summary, id.vars = "Model",
                 variable.name = "Time", value.name = "AUC")
auc_long$Time <- factor(auc_long$Time,
                        levels = c("AUC_1yr", "AUC_3yr"),
                        labels = c("1-year", "3-year"))

p_auc <- ggplot(auc_long, aes(x = Model, y = AUC, fill = Time)) +
  geom_bar(stat = "identity", position = "dodge",
           color = "black", linewidth = 0.3) +
  scale_fill_manual(values = c("#E41A1C", "#377EB8")) +
  labs(title = "Model AUC Comparison (Test Set)",
       x = "", y = "AUC") +
  theme_pub

ggsave("11_Model_AUC_comparison.pdf", p_auc, width = 8, height = 5)