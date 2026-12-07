#!/usr/bin/env Rscript

#!/usr/bin/env Rscript

library(maftools)
library(ggplot2)
library(reshape2)
library(ComplexHeatmap)
library(circlize)
library(BSgenome.Hsapiens.UCSC.hg38)

OUT_DIR <- "15.result_pic"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# 读取MAF
maf <- read.maf("9.maf/all_samples.maf")

# 1. 突变数量
sample_summary <- data.frame(
  Sample = names(table(maf@data$Tumor_Sample_Barcode)),
  Count = as.numeric(table(maf@data$Tumor_Sample_Barcode))
)
p1 <- ggplot(sample_summary, aes(x = reorder(Sample, -Count), y = Count)) +
  geom_bar(stat = "identity", fill = "#2E86AB") +
  geom_text(aes(label = Count), vjust = -0.5) +
  labs(title = "Mutation Count", x = "Sample", y = "Count") +
  theme_minimal() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(OUT_DIR, "01_Mutation_Count.pdf"), p1, width = 8, height = 5)

# 2. 变异类型
var_types <- as.data.frame(table(maf@data$Variant_Classification))
colnames(var_types) <- c("Type", "Count")
var_types <- var_types[order(-var_types$Count),]
p2 <- ggplot(var_types[1:10,], aes(x = reorder(Type, -Count), y = Count, fill = Type)) +
  geom_bar(stat = "identity") + 
  labs(title = "Variant Types", x = "", y = "Count") +
  theme_minimal() + theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")
ggsave(file.path(OUT_DIR, "02_Variant_Types.pdf"), p2, width = 8, height = 5)

# 3. Ti/Tv - 修复版
maf_titv <- titv(maf, plot = FALSE)
if (!is.null(maf_titv$TiTv) && nrow(maf_titv$TiTv) > 0) {
  df <- data.frame(
    Sample = maf_titv$TiTv$Tumor_Sample_Barcode,
    TiTv = maf_titv$TiTv$TiTv
  )
  df <- df[!is.na(df$TiTv) & is.finite(df$TiTv), ]
  if (nrow(df) > 0) {
    p3 <- ggplot(df, aes(x = 1, y = TiTv)) + 
      geom_violin(fill = "#3CAEA3") + geom_jitter(width = 0.1, alpha = 0.5) +
      geom_hline(yintercept = mean(df$TiTv, na.rm = TRUE), color = "red", linetype = "dashed") +
      labs(title = paste("Ti/Tv Ratio (Mean =", round(mean(df$TiTv, na.rm = TRUE), 2), ")")) +
      theme_minimal() + theme(axis.title.x = element_blank(), axis.text.x = element_blank())
    ggsave(file.path(OUT_DIR, "03_TiTv.pdf"), p3, width = 5, height = 5)
  }
}

# 4. VAF - 修复版
if ("t_alt_count" %in% colnames(maf@data) && "t_depth" %in% colnames(maf@data)) {
  maf@data$t_alt_count <- as.numeric(maf@data$t_alt_count)
  maf@data$t_depth <- as.numeric(maf@data$t_depth)
  maf@data$VAF <- maf@data$t_alt_count / maf@data$t_depth
  maf@data$VAF <- maf@data$VAF[is.finite(maf@data$VAF)]
  if (length(maf@data$VAF) > 0) {
    p4 <- ggplot(maf@data, aes(x = VAF, fill = Tumor_Sample_Barcode)) +
      geom_density(alpha = 0.4) + labs(title = "VAF Distribution") +
      theme_minimal() + theme(legend.position = "bottom")
    ggsave(file.path(OUT_DIR, "04_VAF.pdf"), p4, width = 8, height = 5)
  }
}

# 5. 染色体分布
chr_counts <- as.data.frame(table(maf@data$Chromosome))
colnames(chr_counts) <- c("Chr", "Count")
chr_counts <- chr_counts[chr_counts$Chr %in% c(as.character(1:22), "X", "Y"),]
chr_counts$Chr <- factor(chr_counts$Chr, levels = c(as.character(1:22), "X", "Y"))
p5 <- ggplot(chr_counts, aes(x = Chr, y = Count, fill = Chr)) +
  geom_bar(stat = "identity") + labs(title = "Mutations per Chromosome") +
  theme_minimal() + theme(legend.position = "none")
ggsave(file.path(OUT_DIR, "05_Chromosome.pdf"), p5, width = 10, height = 5)

# 6. Oncoplot
pdf(file.path(OUT_DIR, "06_Oncoplot.pdf"), width = 12, height = 8)
oncoplot(maf, top = 20, removeNonMutated = TRUE, drawRowBar = TRUE, drawColBar = TRUE)
dev.off()

# 7. 突变热图 - 修复版
genes <- names(sort(table(maf@data$Hugo_Symbol), decreasing = TRUE))[1:20]
samples <- unique(maf@data$Tumor_Sample_Barcode)
mat <- matrix(0, nrow = length(genes), ncol = length(samples))
rownames(mat) <- genes
colnames(mat) <- samples
for (i in 1:nrow(maf@data)) {
  g <- as.character(maf@data$Hugo_Symbol[i])
  s <- as.character(maf@data$Tumor_Sample_Barcode[i])
  if (g %in% genes) {
    mat[g, s] <- mat[g, s] + 1
  }
}
pdf(file.path(OUT_DIR, "07_Heatmap.pdf"), width = 10, height = 8)
Heatmap(mat, name = "Mutations", col = colorRamp2(c(0, 2, 5), c("white", "yellow", "red")),
        cluster_rows = TRUE, cluster_columns = TRUE, show_row_names = TRUE, show_column_names = TRUE)
dev.off()

# 8. TMB
if (file.exists("11.functional_mutations/12.tmb_results.csv")) {
  tmb <- read.csv("11.functional_mutations/12.tmb_results.csv")
  if (nrow(tmb) > 0) {
    p8 <- ggplot(tmb, aes(x = Sample, y = TMB, fill = TMB > 10)) +
      geom_bar(stat = "identity") +
      geom_hline(yintercept = 10, color = "red", linetype = "dashed") +
      labs(title = "TMB") + theme_minimal() + 
      theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")
    ggsave(file.path(OUT_DIR, "08_TMB.pdf"), p8, width = 6, height = 5)
  }
}

# 9. MSI
if (file.exists("14.msi/msi_summary.tsv")) {
  msi <- read.table("14.msi/msi_summary.tsv", header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  msi$MSI_Score <- as.numeric(msi$MSI_Score)
  msi <- msi[!is.na(msi$MSI_Score), ]
  if (nrow(msi) > 0) {
    p9 <- ggplot(msi, aes(x = Sample, y = MSI_Score, fill = Status)) +
      geom_bar(stat = "identity") + labs(title = "MSI Score") +
      theme_minimal() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
    ggsave(file.path(OUT_DIR, "09_MSI.pdf"), p9, width = 6, height = 5)
  }
}

# 10. CNV - 修复版
cnv_files <- list.files("10.cnv", pattern = "\\.cns$", full.names = TRUE)
if (length(cnv_files) > 0) {
  cnv_data <- data.frame()
  for (f in cnv_files) {
    df <- tryCatch(read.table(f, header = TRUE), error = function(e) NULL)
    if (!is.null(df) && nrow(df) > 0) {
      df$Sample <- gsub("\\.cns$", "", basename(f))
      cnv_data <- rbind(cnv_data, df)
    }
  }
  if (nrow(cnv_data) > 0 && "log2" %in% colnames(cnv_data)) {
    cnv_data$log2 <- as.numeric(cnv_data$log2)
    cnv_data <- cnv_data[is.finite(cnv_data$log2), ]
    if (nrow(cnv_data) > 0) {
      p10 <- ggplot(cnv_data, aes(x = log2, fill = Sample)) +
        geom_density(alpha = 0.4) + geom_vline(xintercept = 0, linetype = "dashed") +
        labs(title = "CNV Log2 Ratio") + theme_minimal() + theme(legend.position = "bottom")
      ggsave(file.path(OUT_DIR, "10_CNV.pdf"), p10, width = 8, height = 5)
    }
  }
}

# 11. 汇总报告 - 修复版
pdf(file.path(OUT_DIR, "11_Summary.pdf"), width = 10, height = 12)
par(mfrow = c(3, 2), mar = c(4, 4, 3, 2))

# 突变数量
barplot(sample_summary$Count, names.arg = sample_summary$Sample, col = "#2E86AB",
        main = "Mutation Count", las = 2, cex.names = 0.7)

# 变异类型
barplot(head(var_types$Count, 10), names.arg = head(var_types$Type, 10), 
        col = rainbow(10), main = "Top Variant Types", las = 2, cex.names = 0.7)

# Ti/Tv - 修复
if (exists("df") && nrow(df) > 0) {
  barplot(df$TiTv, names.arg = df$Sample, col = "#3CAEA3", 
          main = paste("Ti/Tv (Mean =", round(mean(df$TiTv, na.rm = TRUE), 2), ")"), 
          ylab = "Ti/Tv", las = 2, cex.names = 0.7)
  abline(h = 2, col = "red", lty = 2)
}

# 染色体
if (exists("chr_counts") && nrow(chr_counts) > 0) {
  barplot(chr_counts$Count, names.arg = chr_counts$Chr, col = "#F6AE2D",
          main = "Mutations by Chromosome", las = 2, cex.names = 0.7)
}

# TMB
if (exists("tmb") && nrow(tmb) > 0) {
  barplot(tmb$TMB, names.arg = tmb$Sample, 
          col = ifelse(tmb$TMB > 10, "red", ifelse(tmb$TMB > 5, "orange", "green")),
          main = "TMB", ylab = "TMB (mut/Mb)", las = 2, cex.names = 0.7)
  abline(h = 10, col = "red", lty = 2)
}

# 统计信息
plot.new()
text(0.5, 0.8, "WES Summary", cex = 2, col = "blue")
text(0.5, 0.6, paste("Samples:", length(unique(maf@data$Tumor_Sample_Barcode))), cex = 1.2)
text(0.5, 0.5, paste("Mutations:", nrow(maf@data)), cex = 1.2)
text(0.5, 0.4, paste("Genes:", length(unique(maf@data$Hugo_Symbol))), cex = 1.2)

dev.off()

message("✅ 完成! 所有图片保存在: ", OUT_DIR)