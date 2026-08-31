# ============================================================
# scRNA-seq 基础可视化 (纯净版)
# 输入: scRNA_seurat_v3_celltype.rds (已完成聚类注释)
# 分组: cell_type (细胞类型); condition (样本/分组)
# 输出: 03.basic_pic/ 目录下 15 张科研级图表
# ============================================================

rm(list = ls())

# ---- 0. 包加载 ----
suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(ggrepel)
  library(patchwork)
  library(RColorBrewer)
  library(viridis)
  library(cowplot)
  library(pheatmap)
})

# ---- 创建输出目录 ----
if (!dir.exists("03.basic_pic")) dir.create("03.basic_pic", recursive = TRUE)

# ---- 1. 读取数据 ----
combined_seurat <- readRDS('scRNA_seurat_v3_celltype.rds')

# 确认分组存在
cat("Cell types:", paste(unique(combined_seurat$cell_type), collapse = ", "), "\n")
cat("Conditions:", paste(unique(combined_seurat$condition), collapse = ", "), "\n")

# 设置默认 ident
Idents(combined_seurat) <- combined_seurat$cell_type

# ---- 科研配色 ----
nature_palette <- c(
  "#E64B35", "#4DBBD5", "#00A087", "#3C5488", "#F39B7F",
  "#8491B4", "#91D1C2", "#DC0000", "#7E6148", "#B09C85",
  "#3B4992", "#EE0000", "#008B45", "#631879", "#008280",
  "#A20056", "#808180", "#1B1919", "#F0E442", "#D55E00",
  "#CC79A7", "#56B4E9", "#009E73", "#F0E442", "#0072B2",
  "#D55E00", "#E69F00", "#999999", "#66C2A5", "#FC8D62"
)

cond_palette <- c("#4DBBD5", "#E64B35", "#00A087", "#F39B7F", "#3C5488", "#8491B4")

# ============================================================
# 图 01: UMAP - 按 cell_type
# ============================================================
cat("[01/15] UMAP - cell_type\n")

p01 <- DimPlot(combined_seurat, reduction = "umap", group.by = "cell_type",
               label = TRUE, label.size = 4, repel = TRUE) +
  scale_color_manual(values = nature_palette) +
  theme_bw(base_size = 14) +
  theme(panel.grid = element_blank(),
        plot.title = element_text(hjust = 0.5, face = "bold", size = 16)) +
  labs(title = "UMAP - Cell Type", x = "UMAP_1", y = "UMAP_2")

ggsave("03.basic_pic/01_UMAP_celltype.pdf", p01, width = 8, height = 7, dpi = 300)
ggsave("03.basic_pic/01_UMAP_celltype.png", p01, width = 8, height = 7, dpi = 300)

# ============================================================
# 图 02: UMAP - 按 condition
# ============================================================
cat("[02/15] UMAP - condition\n")

n_cond <- length(unique(combined_seurat$condition))
p02 <- DimPlot(combined_seurat, reduction = "umap", group.by = "condition",
               label = FALSE) +
  scale_color_manual(values = cond_palette[1:n_cond]) +
  theme_bw(base_size = 14) +
  theme(panel.grid = element_blank(),
        plot.title = element_text(hjust = 0.5, face = "bold", size = 16)) +
  labs(title = "UMAP - Sample Group", x = "UMAP_1", y = "UMAP_2")

ggsave("03.basic_pic/02_UMAP_condition.pdf", p02, width = 8, height = 7, dpi = 300)
ggsave("03.basic_pic/02_UMAP_condition.png", p02, width = 8, height = 7, dpi = 300)

# ============================================================
# 图 03: 分面 UMAP - 按 condition 分面
# ============================================================
cat("[03/15] UMAP split by condition\n")

p03 <- DimPlot(combined_seurat, reduction = "umap", group.by = "cell_type",
               split.by = "condition", label = TRUE, label.size = 3, repel = TRUE,
               ncol = n_cond) +
  scale_color_manual(values = nature_palette) +
  theme_bw(base_size = 12) +
  theme(panel.grid = element_blank(),
        strip.background = element_rect(fill = "grey90"),
        strip.text = element_text(face = "bold", size = 12)) +
  labs(title = "UMAP by Condition")

ggsave("03.basic_pic/03_UMAP_split_condition.pdf", p03, width = 5*n_cond, height = 5, dpi = 300)
ggsave("03.basic_pic/03_UMAP_split_condition.png", p03, width = 5*n_cond, height = 5, dpi = 300)

# ============================================================
# 图 04-07: 样本间细胞群计数统计
# ============================================================
cat("[04-07/15] Cell count statistics\n")

cell_counts <- as.data.frame(table(combined_seurat$cell_type, combined_seurat$condition))
colnames(cell_counts) <- c("CellType", "Condition", "Count")

# 04: 堆叠柱状图
p04 <- ggplot(cell_counts, aes(x = Condition, y = Count, fill = CellType)) +
  geom_bar(stat = "identity", position = "stack", width = 0.7, color = "white", size = 0.2) +
  scale_fill_manual(values = nature_palette) +
  theme_bw(base_size = 14) +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1),
        plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
        legend.position = "right") +
  labs(title = "Cell Count by Condition", x = "Condition", y = "Cell Number", fill = "Cell Type")

ggsave("03.basic_pic/04_cellcount_stacked.pdf", p04, width = 9, height = 7, dpi = 300)
ggsave("03.basic_pic/04_cellcount_stacked.png", p04, width = 9, height = 7, dpi = 300)

# 05: 分组柱状图
p05 <- ggplot(cell_counts, aes(x = CellType, y = Count, fill = Condition)) +
  geom_bar(stat = "identity", position = "dodge", width = 0.7, color = "white", size = 0.2) +
  scale_fill_manual(values = cond_palette[1:n_cond]) +
  theme_bw(base_size = 14) +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1),
        plot.title = element_text(hjust = 0.5, face = "bold", size = 16)) +
  labs(title = "Cell Count by Cell Type", x = "Cell Type", y = "Cell Number")

ggsave("03.basic_pic/05_cellcount_grouped.pdf", p05, width = 10, height = 7, dpi = 300)
ggsave("03.basic_pic/05_cellcount_grouped.png", p05, width = 10, height = 7, dpi = 300)

# 06: 百分比堆叠图
p06 <- ggplot(cell_counts, aes(x = Condition, y = Count, fill = CellType)) +
  geom_bar(stat = "identity", position = "fill", width = 0.7, color = "white", size = 0.2) +
  scale_fill_manual(values = nature_palette) +
  scale_y_continuous(labels = scales::percent) +
  theme_bw(base_size = 14) +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1),
        plot.title = element_text(hjust = 0.5, face = "bold", size = 16)) +
  labs(title = "Cell Proportion by Condition", x = "Condition", y = "Proportion", fill = "Cell Type")

ggsave("03.basic_pic/06_cellcount_proportion.pdf", p06, width = 9, height = 7, dpi = 300)
ggsave("03.basic_pic/06_cellcount_proportion.png", p06, width = 9, height = 7, dpi = 300)

# 07: 计数热图
p07 <- ggplot(cell_counts, aes(x = Condition, y = CellType, fill = Count)) +
  geom_tile(color = "white", size = 0.5) +
  scale_fill_viridis(option = "D", direction = -1) +
  geom_text(aes(label = Count), color = "white", size = 4, fontface = "bold") +
  theme_bw(base_size = 14) +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1),
        plot.title = element_text(hjust = 0.5, face = "bold", size = 16)) +
  labs(title = "Cell Count Heatmap", x = "Condition", y = "Cell Type")

ggsave("03.basic_pic/07_cellcount_heatmap.pdf", p07, width = 7, height = 6, dpi = 300)
ggsave("03.basic_pic/07_cellcount_heatmap.png", p07, width = 7, height = 6, dpi = 300)

# ============================================================
# 图 08-10: Top3 Marker 基因
# ============================================================
cat("[08-10/15] Top3 marker genes\n")

# 计算 marker
all_markers <- FindAllMarkers(combined_seurat, only.pos = TRUE,
                               min.pct = 0.25, logfc.threshold = 0.25)

top3_markers <- all_markers %>%
  group_by(cluster) %>%
  top_n(n = 3, wt = avg_log2FC) %>%
  ungroup()

write.csv(top3_markers, "03.basic_pic/08_top3_markers_table.csv", row.names = FALSE)

top3_genes <- unique(top3_markers$gene)

# 08: DotPlot
p08 <- DotPlot(combined_seurat, features = top3_genes, group.by = "cell_type") +
  scale_color_viridis(option = "D", direction = -1) +
  theme_bw(base_size = 12) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        panel.grid = element_blank(),
        plot.title = element_text(hjust = 0.5, face = "bold", size = 14)) +
  labs(title = "Top3 Marker Genes per Cell Type", x = "Genes", y = "Cell Type")

ggsave("03.basic_pic/08_dotplot_top3_markers.pdf", p08, width = 14, height = 8, dpi = 300)
ggsave("03.basic_pic/08_dotplot_top3_markers.png", p08, width = 14, height = 8, dpi = 300)

# 09: VlnPlot (前6个基因)
p09 <- VlnPlot(combined_seurat, features = head(top3_genes, 6),
               group.by = "cell_type", pt.size = 0, ncol = 3) +
  scale_fill_manual(values = nature_palette) +
  theme_bw(base_size = 12) +
  theme(panel.grid = element_blank(),
        strip.background = element_rect(fill = "grey90"),
        strip.text = element_text(face = "bold")) +
  plot_annotation(title = "Top Marker Gene Expression",
                  theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 16)))

ggsave("03.basic_pic/09_vlnplot_top_markers.pdf", p09, width = 14, height = 10, dpi = 300)
ggsave("03.basic_pic/09_vlnplot_top_markers.png", p09, width = 14, height = 10, dpi = 300)

# 10: FeaturePlot (前4个基因)
p10 <- FeaturePlot(combined_seurat, features = head(top3_genes, 4),
                   reduction = "umap", ncol = 2, cols = c("lightgrey", "#E64B35")) +
  theme_bw(base_size = 12) +
  theme(panel.grid = element_blank(),
        strip.background = element_rect(fill = "grey90"),
        strip.text = element_text(face = "bold")) +
  plot_annotation(title = "Marker Gene Expression on UMAP",
                  theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 16)))

ggsave("03.basic_pic/10_featureplot_top_markers.pdf", p10, width = 12, height = 10, dpi = 300)
ggsave("03.basic_pic/10_featureplot_top_markers.png", p10, width = 12, height = 10, dpi = 300)

# ============================================================
# 图 11: 多组分火山图 (condition 间差异表达)
# ============================================================
cat("[11/15] Multi-panel volcano plot\n")

ctrl_name <- sort(unique(combined_seurat$condition))[1]
trt_names <- setdiff(unique(combined_seurat$condition), ctrl_name)

volcano_plots <- list()
plot_idx <- 1

for (ct in sort(unique(combined_seurat$cell_type))) {
  for (trt in trt_names) {
    sub_cells <- subset(combined_seurat,
                        subset = cell_type == ct & condition %in% c(ctrl_name, trt))

    if (length(unique(sub_cells$condition)) < 2) next
    if (min(table(sub_cells$condition)) < 10) next

    Idents(sub_cells) <- sub_cells$condition
    de_genes <- tryCatch(
      FindMarkers(sub_cells, ident.1 = trt, ident.2 = ctrl_name,
                  min.pct = 0.1, logfc.threshold = 0),
      error = function(e) NULL
    )

    if (is.null(de_genes) || nrow(de_genes) == 0) next

    de_genes$gene <- rownames(de_genes)
    de_genes$significance <- "NS"
    de_genes$significance[de_genes$avg_log2FC > 0.25 & de_genes$p_val_adj < 0.05] <- "Up"
    de_genes$significance[de_genes$avg_log2FC < -0.25 & de_genes$p_val_adj < 0.05] <- "Down"

    de_genes$label <- ""
    top_up <- de_genes %>% filter(significance == "Up") %>% top_n(5, avg_log2FC)
    top_down <- de_genes %>% filter(significance == "Down") %>% top_n(5, -avg_log2FC)
    de_genes$label[de_genes$gene %in% c(top_up$gene, top_down$gene)] <-
      de_genes$gene[de_genes$gene %in% c(top_up$gene, top_down$gene)]

    p_vol <- ggplot(de_genes, aes(x = avg_log2FC, y = -log10(p_val_adj),
                                   color = significance, label = label)) +
      geom_point(alpha = 0.6, size = 1.5) +
      geom_text_repel(max.overlaps = 15, size = 3, box.padding = 0.3) +
      scale_color_manual(values = c("Down" = "#4DBBD5", "NS" = "grey70", "Up" = "#E64B35")) +
      geom_vline(xintercept = c(-0.25, 0.25), linetype = "dashed", color = "grey50") +
      geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey50") +
      theme_bw(base_size = 12) +
      theme(panel.grid = element_blank(),
            plot.title = element_text(hjust = 0.5, face = "bold", size = 12)) +
      labs(title = paste0(ct, ": ", trt, " vs ", ctrl_name),
           x = "log2 Fold Change", y = "-log10(adjusted P-value)")

    volcano_plots[[plot_idx]] <- p_vol
    plot_idx <- plot_idx + 1
  }
}

if (length(volcano_plots) > 0) {
  n_plots <- length(volcano_plots)
  n_col <- min(3, n_plots)
  n_row <- ceiling(n_plots / n_col)

  p11 <- wrap_plots(volcano_plots, ncol = n_col) +
    plot_annotation(title = "Multi-panel Volcano Plot: Differential Expression",
                    theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 16)))

  ggsave("03.basic_pic/11_multivolcano_condition.pdf", p11,
         width = 5*n_col, height = 4.5*n_row, dpi = 300)
  ggsave("03.basic_pic/11_multivolcano_condition.png", p11,
         width = 5*n_col, height = 4.5*n_row, dpi = 300)
} else {
  cat("  警告: 火山图数据不足，跳过\n")
}

# ============================================================
# 图 12: 细胞类型比例变化
# ============================================================
cat("[12/15] Proportion line plot\n")

prop_data <- cell_counts %>%
  group_by(Condition) %>%
  mutate(Proportion = Count / sum(Count)) %>%
  ungroup()

p12 <- ggplot(prop_data, aes(x = CellType, y = Proportion,
                              group = Condition, color = Condition)) +
  geom_line(linewidth = 1) +
  geom_point(size = 3) +
  scale_color_manual(values = cond_palette[1:n_cond]) +
  theme_bw(base_size = 14) +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1),
        plot.title = element_text(hjust = 0.5, face = "bold", size = 16)) +
  labs(title = "Cell Type Proportion Changes", x = "Cell Type", y = "Proportion")

ggsave("03.basic_pic/12_proportion_line.pdf", p12, width = 10, height = 6, dpi = 300)
ggsave("03.basic_pic/12_proportion_line.png", p12, width = 10, height = 6, dpi = 300)

# ============================================================
# 图 13: 样本-细胞类型气泡图
# ============================================================
cat("[13/15] Sample-celltype bubble plot\n")

sample_cell <- as.data.frame(table(combined_seurat$sample, combined_seurat$cell_type))
colnames(sample_cell) <- c("Sample", "CellType", "Count")
sample_cell$Condition <- gsub("_[0-9]+$|_[0-9]+_", "", sample_cell$Sample)

p13 <- ggplot(sample_cell, aes(x = Sample, y = CellType, size = Count, color = Condition)) +
  geom_point(alpha = 0.8) +
  scale_color_manual(values = cond_palette[1:n_cond]) +
  scale_size_continuous(range = c(2, 12)) +
  theme_bw(base_size = 12) +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1),
        plot.title = element_text(hjust = 0.5, face = "bold", size = 14)) +
  labs(title = "Sample-Cell Type Bubble Plot", x = "Sample", y = "Cell Type", size = "Cell Count")

ggsave("03.basic_pic/13_sample_celltype_bubble.pdf", p13, width = 10, height = 7, dpi = 300)
ggsave("03.basic_pic/13_sample_celltype_bubble.png", p13, width = 10, height = 7, dpi = 300)

# ============================================================
# 图 14: 平均表达热图
# ============================================================
cat("[14/15] Average expression heatmap\n")

avg_exp <- AverageExpression(combined_seurat, group.by = "cell_type",
                              assays = "RNA", return.seurat = FALSE)

top_genes_hm <- top3_markers %>%
  group_by(cluster) %>%
  top_n(2, avg_log2FC) %>%
  pull(gene) %>%
  unique()

exp_matrix <- avg_exp$RNA[top_genes_hm, ]
exp_matrix <- t(scale(t(exp_matrix)))

pheatmap(exp_matrix,
         color = colorRampPalette(c("#3C5488", "white", "#E64B35"))(100),
         cluster_rows = TRUE, cluster_cols = TRUE,
         fontsize = 10, fontsize_row = 8, fontsize_col = 12,
         main = "Average Expression Heatmap (Top Markers)",
         angle_col = 45,
         filename = "03.basic_pic/14_avgexp_heatmap.pdf",
         width = 8, height = 10)

pheatmap(exp_matrix,
         color = colorRampPalette(c("#3C5488", "white", "#E64B35"))(100),
         cluster_rows = TRUE, cluster_cols = TRUE,
         fontsize = 10, fontsize_row = 8, fontsize_col = 12,
         main = "Average Expression Heatmap (Top Markers)",
         angle_col = 45,
         filename = "03.basic_pic/14_avgexp_heatmap.png",
         width = 8, height = 10)

# ============================================================
# 图 15: 综合概览图
# ============================================================
cat("[15/15] Overview combined plot\n")

overview <- (p01 | p02) / (p04 | p06) +
  plot_annotation(title = "scRNA-seq Basic Visualization Overview",
                  theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 18))) +
  plot_layout(guides = "collect")

ggsave("03.basic_pic/15_overview_combined.pdf", overview, width = 16, height = 12, dpi = 300)
ggsave("03.basic_pic/15_overview_combined.png", overview, width = 16, height = 12, dpi = 300)

# ---- 完成 ----
cat("\n✅ 全部 15 张图已生成完毕！\n")
cat("输出目录: 03.basic_pic/\n")
print(list.files("03.basic_pic/", pattern = "\\.(pdf|png|csv)$"))
