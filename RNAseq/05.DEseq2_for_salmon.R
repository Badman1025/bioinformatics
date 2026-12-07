#运行代码：
#Rscript 05.DEseq2_for_salmon.R . D0 D4 . 5.salmon/sample_list.txt

#对照在前，实验组在后，sample_list.txt文件格式如下：
#run	condition
#SRR6396823_quant	D0
#SRR6396828_quant	D0
#SRR6396824_quant	D4
#SRR6396829_quant	D4

setwd('/data/zhangyu/结直肠癌/GSE336319_organoid')

########################################
args=(commandArgs(TRUE))
envr=args[1]
sample1=args[2]
sample2=args[3]
dir=args[4]
cmp_file=args[5]

library("DESeq2")
library("tximport")
library("readr")
library("edgeR")
library("methods")
library("BiocParallel")
register(MulticoreParam(4))
library("vsn")
library("pheatmap")
library(data.table)
library(ggrepel)
library(ggplot2)

salmon_dir <- "5.salmon"

out_dir <- "6.DEG_DESeq2"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

samples <- read.table(file.path(dir, cmp_file), header=TRUE)

files <- file.path(salmon_dir, samples$run, "quant.sf")
names(files) <- samples$run
samples$condition <- samples$condition

Nrep1 <- sum(samples$condition == sample1, na.rm = TRUE)
Nrep2 <- sum(samples$condition == sample2, na.rm = TRUE)

cat("=== 样本统计 ===\n")
cat(sample1, "样本数:", Nrep1, "\n")
cat(sample2, "样本数:", Nrep2, "\n")
cat("总样本数:", nrow(samples), "\n")

if (any(is.na(samples$condition))) {
  warning("警告：以下样本未能分配到任何条件:")
  print(samples$run[is.na(samples$condition)])
}

print(samples)

cat("\n=== 比较方向 ===\n")
cat("参考水平(分母):", sample1, "\n")
cat("实验组(分子):", sample2, "\n")
cat("即:", sample2, "vs", sample1, "\n")
cat("log2FoldChange > 0 表示在", sample2, "中上调\n")

t2s <- fread("/data/zhangyu/biosoft/genome/salmon_index/t2s_vm25_gencode_GRCh38_noVer.txt",
             data.table = F, header = F)

txi <- tximport(files, type = "salmon", tx2gene = t2s,
                ignoreAfterBar = T, ignoreTxVersion = TRUE)

sampleTable <- data.frame(
  condition = factor(
    c(rep(sample1, Nrep1), rep(sample2, Nrep2)),
    levels = c(sample1, sample2)
  ),
  row.names = samples$run
)

cat("\n=== 验证样本对齐 ===\n")
cat("sampleTable行名:", rownames(sampleTable), "\n")
cat("txi$counts列名:", colnames(txi$counts), "\n")

if (!identical(rownames(sampleTable), colnames(txi$counts))) {
  cat("警告：样本名不一致！\n")
  cat("sampleTable有但txi没有:", setdiff(rownames(sampleTable), colnames(txi$counts)), "\n")
  cat("txi有但sampleTable没有:", setdiff(colnames(txi$counts), rownames(sampleTable)), "\n")
}

dds <- DESeqDataSetFromTximport(txi, sampleTable, ~condition)

dds <- DESeq(dds)
res <- results(dds)

resSig = res[which(res$padj <= 0.05),]
res.fm<-as.data.frame(res)
resSig.fm<-as.data.frame(resSig)

len.rows.tgw <- match( rownames( resSig.fm ) , rownames( txi$abundance ) )
count.resSig <- cbind(resSig.fm, txi$abundance[len.rows.tgw,] )

wh.rows.tgw <- match( rownames( res.fm ) , rownames( txi$abundance ) )
count.res <- cbind(res.fm, txi$abundance[wh.rows.tgw,] )

de.genes.id <- rownames(resSig[order(resSig$padj, decreasing = F), ])

write.table( de.genes.id,
             file = file.path(out_dir, paste0(sample2, "_vs_", sample1, "_sig_ID.xls")),
             sep = "\t", row.names = FALSE, col.names = FALSE, quote = F)

write.table( count.resSig[order(count.resSig$padj, decreasing = F), ],
             file = file.path(out_dir, paste0(sample2, "_vs_", sample1, "_sig_exp.xls")),
             sep = "\t", row.names = T, col.names = T, quote = F)

write.table( count.res[order(count.res$padj, decreasing = F), ],
             file = file.path(out_dir, paste0(sample2, "_vs_", sample1, "_all_exp.xls")),
             sep = "\t", col.names = T, quote = F, row.names = T)

vsd <- vst(dds, blind=FALSE)
rld <- rlog(dds, blind=FALSE)

pdf(file.path(out_dir, paste0(sample2, "_vs_", sample1, "_rld.pdf")))
pcaData <- plotPCA(rld, intgroup = "condition", returnData = TRUE)
percentVar <- round(100 * attr(pcaData, "percentVar"), 1)
print(
  ggplot(pcaData, aes(x = PC1, y = PC2, color = group, label = name)) +
    geom_point(size = 3) +
    geom_text_repel(
      size = 3.5,
      box.padding = 0.5,
      point.padding = 0.3,
      max.overlaps = 20,
      show.legend = FALSE
    ) +
    xlab(paste0("PC1: ", percentVar[1], "% variance")) +
    ylab(paste0("PC2: ", percentVar[2], "% variance")) +
    theme_bw() +
    ggtitle(paste("PCA:", sample1, "vs", sample2))
)
dev.off()

pdf(file.path(out_dir, paste0(sample2, "_vs_", sample1, "_vsd.pdf")))
pcaData <- plotPCA(vsd, intgroup = "condition", returnData = TRUE)
percentVar <- round(100 * attr(pcaData, "percentVar"), 1)
print(
  ggplot(pcaData, aes(x = PC1, y = PC2, color = group, label = name)) +
    geom_point(size = 3) +
    geom_text_repel(
      size = 3.5,
      box.padding = 0.5,
      point.padding = 0.3,
      max.overlaps = 20,
      show.legend = FALSE
    ) +
    xlab(paste0("PC1: ", percentVar[1], "% variance")) +
    ylab(paste0("PC2: ", percentVar[2], "% variance")) +
    theme_bw() +
    ggtitle(paste("PCA:", sample1, "vs", sample2))
)
dev.off()