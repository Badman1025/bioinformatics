library(dplyr)
library(Seurat)
library(scTenifoldKnk)
library(ggplot2)
library(ggrepel)
pbmc3k <- readRDS("scRNA_seurat_v3_cell_type_rcellmarker.rds")
pbmc3k <- subset(pbmc3k, subset = condition == "PDAC")
pbmc3k <- subset(pbmc3k, subset = cell_type == "Macrophage")
countMatrix <- GetAssayData(pbmc3k, layer ="counts")
dim(countMatrix)

result <- scTenifoldKnk(
  countMatrix = countMatrix,
  gKO = 'FLNA',
  qc_maxMTratio = 0.1,    # 替代 qc_mtThreshold
  qc_minLibSize = 1000,   # 替代 qc_minLSize
  nc_nNet = 10,
  nc_nCells = 500,
  nc_nComp = 3,
  dr_directionRegressLibSize = TRUE
)

head(result$diffRegulation)
write.csv(result$diffRegulation, file = "07.scTenifoldKnk_Results_FLNA/FLNA_KO_diffRegulation.csv")
saveRDS(result,"07.scTenifoldKnk_Results_FLNA/scTenifoldKnk_FLNA_KO_results.rds")

top_genes <- result$diffRegulation %>%
  arrange(desc(abs(FC))) %>%
  head(20)

output_dir <- "07.scTenifoldKnk_Results_FLNA"
if (!dir.exists(output_dir)) {
  dir.create(output_dir)
}

pdf(file.path(output_dir, "01_FLNA_KO_volcano.pdf"), width = 8, height = 6)
volcano_df <- result$diffRegulation
volcano_df$Significance <- ifelse(volcano_df$p.value < 0.05 & abs(volcano_df$FC) > 1, "Significant", "Not Significant")
volcano_df$Label <- ifelse(volcano_df$gene %in% top_genes$gene, volcano_df$gene, "")
ggplot(volcano_df, aes(x = FC, y = -log10(p.value), color = Significance)) +
  geom_point(alpha = 0.7, size = 1.5) +
  scale_color_manual(values = c("Significant" = "red", "Not Significant" = "grey70")) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "blue") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "blue") +
  geom_text_repel(aes(label = Label), size = 3, max.overlaps = 20) +
  labs(title = "FLNA Knockout Differential Regulation", x = "Fold Change", y = "-log10(p-value)") +
  theme_bw() +
  theme(plot.title = element_text(hjust = 0.5))
dev.off()

pdf(file.path(output_dir, "02_FLNA_KO_top20_barplot.pdf"), width = 8, height = 6)
top_genes$gene <- factor(top_genes$gene, levels = top_genes$gene[order(top_genes$FC)])
ggplot(top_genes, aes(x = gene, y = FC, fill = FC > 0)) +
  geom_bar(stat = "identity") +
  scale_fill_manual(values = c("TRUE" = "red", "FALSE" = "blue")) +
  coord_flip() +
  labs(title = "Top 20 Differentially Regulated Genes (FLNA KO)", x = "Gene", y = "Fold Change") +
  theme_bw() +
  theme(plot.title = element_text(hjust = 0.5), legend.position = "none")
dev.off()

pdf(file.path(output_dir, "03_FLNA_KO_pvalue_distribution.pdf"), width = 8, height = 6)
ggplot(result$diffRegulation, aes(x = p.value)) +
  geom_histogram(bins = 50, fill = "steelblue", color = "white", alpha = 0.8) +
  labs(title = "P-value Distribution (FLNA KO)", x = "p-value", y = "Count") +
  theme_bw() +
  theme(plot.title = element_text(hjust = 0.5))
dev.off()

pdf(file.path(output_dir, "04_FLNA_KO_FC_distribution.pdf"), width = 8, height = 6)
ggplot(result$diffRegulation, aes(x = FC)) +
  geom_histogram(bins = 50, fill = "darkorange", color = "white", alpha = 0.8) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "red") +
  labs(title = "Fold Change Distribution (FLNA KO)", x = "Fold Change", y = "Count") +
  theme_bw() +
  theme(plot.title = element_text(hjust = 0.5))
dev.off()

pdf(file.path(output_dir, "05_FLNA_KO_top20_dotplot.pdf"), width = 8, height = 6)
top_genes$negLogP <- -log10(top_genes$p.value)
top_genes$gene <- factor(top_genes$gene, levels = top_genes$gene[order(top_genes$negLogP)])
ggplot(top_genes, aes(x = gene, y = negLogP, size = abs(FC), color = FC)) +
  geom_point() +
  scale_color_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0) +
  coord_flip() +
  labs(title = "Top 20 Genes: Significance vs Effect Size (FLNA KO)", x = "Gene", y = "-log10(p-value)", size = "|FC|") +
  theme_bw() +
  theme(plot.title = element_text(hjust = 0.5))
dev.off()