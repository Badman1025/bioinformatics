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
library(rstatix)

cancer_type <- "TCGA-PAAD"
genes <- c("FLNA", "MMP9", "APOE", "FASN", "TREM2", "SCD", "GPC1")

theme_pub <- theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(linewidth = 0.3, color = "grey90"),
        axis.text = element_text(color = "black"),
        axis.title = element_text(face = "bold"),
        plot.title = element_text(face = "bold", hjust = 0.5),
        legend.position = "top")

query <- GDCquery(
  project = cancer_type,
  data.category = "Transcriptome Profiling",
  data.type = "Gene Expression Quantification",
  workflow.type = "STAR - Counts"
)
expdat <- GDCprepare(query = query, save = TRUE, save.filename = "TCGA-PAAD_expdat.rda")

expr_matrix <- assay(expdat, "unstranded")
rd <- as.data.frame(rowData(expdat))
gene_symbol_col <- grep("gene_name|symbol", colnames(rd), ignore.case = TRUE, value = TRUE)[1]
if (is.na(gene_symbol_col)) stop("rowData 中未找到基因符号列")

expr_matrix <- expr_matrix[!is.na(rd[[gene_symbol_col]]), , drop = FALSE]
rd <- rd[!is.na(rd[[gene_symbol_col]]), , drop = FALSE]
rownames(expr_matrix) <- rd[[gene_symbol_col]]
expr_matrix <- expr_matrix[!duplicated(rownames(expr_matrix)), , drop = FALSE]

expr_genes <- expr_matrix[rownames(expr_matrix) %in% genes, , drop = FALSE]
missing_genes <- setdiff(genes, rownames(expr_genes))
if (length(missing_genes) > 0) cat("未匹配到的基因：", paste(missing_genes, collapse = ", "), "\n")
if (nrow(expr_genes) == 0) stop("7个基因均未匹配上")

expr_df <- as.data.frame(t(expr_genes))
expr_df$barcode <- rownames(expr_df)
expr_df$patient <- substr(expr_df$barcode, 1, 12)
expr_df <- expr_df %>%
  group_by(patient) %>%
  summarise(across(all_of(intersect(genes, colnames(expr_df))), ~ mean(.x, na.rm = TRUE)), .groups = "drop")

clin <- as.data.frame(colData(expdat))

if ("ajcc_pathologic_stage" %in% colnames(clin)) {
  stage_col <- "ajcc_pathologic_stage"
} else {
  stage_col <- grep("tumor_stage|ajcc_pathologic_stage", colnames(clin), ignore.case = TRUE, value = TRUE)[1]
}
if (is.na(stage_col)) stop("未找到分期字段")
cat("使用的分期列：", stage_col, "\n")
print(table(clin[[stage_col]], useNA = "ifany"))

clin_use <- clin %>%
  dplyr::select(patient, stage = all_of(stage_col)) %>%
  mutate(stage_clean = gsub("Stage ", "", stage),
         stage_clean = gsub("[ABC]$", "", stage_clean),
         stage_num = case_when(
           grepl("^I$", stage_clean) ~ 1,
           grepl("^II$", stage_clean) ~ 2,
           grepl("^III$", stage_clean) ~ 3,
           grepl("^IV$", stage_clean) ~ 4,
           TRUE ~ NA_real_
         )) %>%
  filter(!is.na(stage_num)) %>%
  distinct(patient, .keep_all = TRUE)

merge_df <- inner_join(clin_use, expr_df, by = "patient")
merge_df$stage_factor <- factor(merge_df$stage_num, levels = 1:4, labels = c("I", "II", "III", "IV"))

cat("可分析样本量：", nrow(merge_df), "\n")
print(table(merge_df$stage_factor))
if (nrow(merge_df) < 5) stop("可分析样本量不足")

pdf("TCGA-PAAD_7genes_stage_analysis.pdf", width = 10, height = 8)

# 一、分期组间差异：Kruskal-Wallis + 事后两两 Wilcoxon
kw_results <- data.frame()
pw_results <- data.frame()
p_list <- list()

for (g in genes) {
  if (!g %in% colnames(merge_df)) next
  df_sub <- merge_df[, c("patient", "stage_factor", g)]
  colnames(df_sub)[3] <- "expr"
  df_sub <- df_sub[!is.na(df_sub$expr), , drop = FALSE]
  if (length(unique(df_sub$stage_factor)) < 2) next
  kw <- kruskal.test(expr ~ stage_factor, data = df_sub)
  kw_results <- rbind(kw_results, data.frame(gene = g, p_kw = kw$p.value, n = nrow(df_sub)))
  
  pw <- df_sub %>%
    pairwise_wilcox_test(expr ~ stage_factor, p.adjust.method = "BH") %>%
    mutate(gene = g)
  pw_results <- rbind(pw_results, pw)
  
  p <- ggplot(df_sub, aes(x = stage_factor, y = expr, fill = stage_factor)) +
    geom_boxplot(outlier.size = 0.8, alpha = 0.7) +
    labs(x = "AJCC Stage", y = "Expression (unstranded counts)", title = g) +
    theme_pub + theme(legend.position = "none")
  p_list[[g]] <- p
}

if (length(p_list) > 0) do.call(grid.arrange, c(p_list, ncol = 3))
print(kw_results)
print(pw_results)

# 二、分期与基因表达的相关性：Spearman（分期作为有序变量）
cor_results <- data.frame()
for (g in genes) {
  if (!g %in% colnames(merge_df)) next
  df_sub <- merge_df[, c("stage_num", g)]
  colnames(df_sub)[2] <- "expr"
  df_sub <- df_sub[!is.na(df_sub$expr), , drop = FALSE]
  if (nrow(df_sub) < 5) next
  ct <- cor.test(df_sub$stage_num, df_sub$expr, method = "spearman", exact = FALSE)
  cor_results <- rbind(cor_results, data.frame(gene = g, rho = ct$estimate, p = ct$p.value, n = nrow(df_sub)))
}
print(cor_results)

if (nrow(cor_results) > 0) {
  p_cor <- ggplot(cor_results, aes(x = reorder(gene, rho), y = rho, fill = rho > 0)) +
    geom_bar(stat = "identity", width = 0.6) +
    geom_text(aes(label = paste0("p=", signif(p, 2))), hjust = ifelse(cor_results$rho > 0, -0.1, 1.1), size = 3) +
    coord_flip() +
    labs(x = "", y = "Spearman's rho (Stage vs Expression)",
         title = "Gene expression correlation with AJCC stage") +
    theme_pub + theme(legend.position = "none") +
    scale_fill_manual(values = c("TRUE" = "#C44E52", "FALSE" = "#4C72B0"))
  print(p_cor)
}

dev.off()