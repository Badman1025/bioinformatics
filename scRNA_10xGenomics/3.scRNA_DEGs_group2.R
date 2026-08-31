library(Seurat)
library(ggplot2)
library(scales)

combined_seurat<-readRDS('scRNA_seurat_v3_celltype.rds')
# 13. 两个条件比较
pdf("17_condition_cell_proportion.pdf", width = 10, height = 8)
prop_table <- table(combined_seurat$cell_type, combined_seurat$condition)
prop_df <- as.data.frame(prop_table)
colnames(prop_df) <- c("cell_type", "Condition", "Count")

ggplot(prop_df, aes(x = cell_type, y = Count, fill = Condition)) +
  geom_bar(stat = "identity", position = "fill") +
  scale_y_continuous(labels = scales::percent) +
  theme_minimal() +
  labs(title = "Cell Type Proportion by Condition", y = "Proportion") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
dev.off()

# 差异表达分析（按细胞类型）
Idents(combined_seurat) <- "cell_type"
de_results <- list()

for (ct in levels(combined_seurat)) {
  de_genes <- FindMarkers(
    combined_seurat,
    ident.1 = "Ischemia",
    ident.2 = "Control",
    group.by = "condition",
    subset.ident = ct,
    min.pct = 0.1,
    logfc.threshold = 0.1
  )
  
  if (nrow(de_genes) > 0) {
    de_genes$cell_type <- ct
    de_genes$gene <- rownames(de_genes)
    de_results[[ct]] <- de_genes
  }
}

if (length(de_results) > 0) {
  de_all <- do.call(rbind, de_results)
  write.csv(de_all, "18_DE_Ischemia_vs_Control_per_celltype.csv", row.names = FALSE)
}