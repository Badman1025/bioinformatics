# ============================================================
# scRNA-seq 基础可视化 (纯净版)
# 输入: scRNA_seurat_v3_celltype.rds (已完成聚类注释)
# 分组: cell_type (细胞类型); condition (样本/分组)
# 输出: 03.basic_pic/ 目录下 15 张科研级图表
# ============================================================

rm(list = ls())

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
  library(scRNAtoolVis)
})

outdir <- "03.basic_pic"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

combined_seurat <- readRDS("scRNA_seurat_v3_cell_type_rcellmarker.rds")

stopifnot(
  "cell_type" %in% colnames(combined_seurat@meta.data),
  "condition" %in% colnames(combined_seurat@meta.data),
  "RNA" %in% Assays(combined_seurat)
)

combined_seurat$cell_type <- as.character(combined_seurat$cell_type)
combined_seurat$condition <- factor(
  combined_seurat$condition,
  levels = c("sham", "BRKT_1week", "BRKT_3months")
)

Idents(combined_seurat) <- "cell_type"

cell_types <- sort(unique(na.omit(combined_seurat$cell_type)))
conditions <- levels(droplevels(combined_seurat$condition))

nature_palette <- colorRampPalette(brewer.pal(12, "Paired"))(
  max(length(cell_types), 3)
)
names(nature_palette) <- cell_types

cond_palette <- setNames(
  c("#4DBBD5", "#E64B35", "#00A087", "#F39B7F", "#3C5488")[
    seq_along(conditions)
  ],
  conditions
)

save_plot <- function(p, name, width, height) {
  ggsave(
    file.path(outdir, paste0(name, ".pdf")),
    plot = p, width = width, height = height,
    device = cairo_pdf
  )
  ggsave(
    file.path(outdir, paste0(name, ".png")),
    plot = p, width = width, height = height,
    dpi = 600, bg = "white"
  )
}

theme_pub <- theme_bw(base_size = 13) +
  theme(
    panel.grid = element_blank(),
    plot.title = element_text(
      hjust = 0.5, face = "bold", size = 15
    ),
    axis.title = element_text(face = "bold"),
    legend.title = element_text(face = "bold")
  )

p01 <- DimPlot(
  combined_seurat, reduction = "umap",
  group.by = "cell_type", label = TRUE,
  repel = TRUE, label.size = 4
) +
  scale_color_manual(values = nature_palette) +
  theme_pub +
  labs(title = "UMAP - Cell Types", x = "UMAP 1", y = "UMAP 2")

save_plot(p01, "01_UMAP_celltype", 9, 7)

p02 <- DimPlot(
  combined_seurat, reduction = "umap",
  group.by = "condition"
) +
  scale_color_manual(values = cond_palette, na.value = "grey80") +
  theme_pub +
  labs(title = "UMAP - Conditions", x = "UMAP 1", y = "UMAP 2")

save_plot(p02, "02_UMAP_condition", 8, 7)

p03 <- DimPlot(
  combined_seurat, reduction = "umap",
  group.by = "cell_type", split.by = "condition",
  label = TRUE, repel = TRUE, label.size = 3,
  ncol = length(conditions)
) +
  scale_color_manual(values = nature_palette) +
  theme_pub +
  labs(title = "UMAP Split by Condition")

save_plot(p03, "03_UMAP_split_condition",
          max(6, 5 * length(conditions)), 5)

cell_counts <- as.data.frame(
  table(
    CellType = combined_seurat$cell_type,
    Condition = combined_seurat$condition
  )
) %>%
  filter(!is.na(CellType), !is.na(Condition))

p04 <- ggplot(
  cell_counts,
  aes(Condition, Freq, fill = CellType)
) +
  geom_col(width = 0.72, color = "white", linewidth = 0.2) +
  scale_fill_manual(values = nature_palette) +
  theme_pub +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(
    title = "Cell Counts by Condition",
    x = "Condition", y = "Cell Number", fill = "Cell Type"
  )

save_plot(p04, "04_cellcount_stacked", 10, 7)

p05 <- ggplot(
  cell_counts,
  aes(CellType, Freq, fill = Condition)
) +
  geom_col(position = position_dodge(0.8), width = 0.72) +
  scale_fill_manual(values = cond_palette, na.value = "grey80") +
  theme_pub +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(
    title = "Cell Counts by Cell Type",
    x = "Cell Type", y = "Cell Number"
  )

save_plot(p05, "05_cellcount_grouped", 12, 7)

p06 <- ggplot(
  cell_counts,
  aes(Condition, Freq, fill = CellType)
) +
  geom_col(position = "fill", width = 0.72, color = "white") +
  scale_fill_manual(values = nature_palette) +
  scale_y_continuous(labels = scales::label_percent()) +
  theme_pub +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(
    title = "Cell Proportions by Condition",
    x = "Condition", y = "Cell Proportion", fill = "Cell Type"
  )

save_plot(p06, "06_cellcount_proportion", 10, 7)

p07 <- ggplot(
  cell_counts,
  aes(Condition, CellType, fill = Freq)
) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = Freq), size = 3.5) +
  scale_fill_viridis_c(option = "D") +
  theme_pub +
  labs(
    title = "Cell Count Heatmap",
    x = "Condition", y = "Cell Type", fill = "Cell Number"
  )

save_plot(p07, "07_cellcount_heatmap", 8, 7)

all_markers <- FindAllMarkers(
  combined_seurat,
  assay = "RNA",
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25,
  test.use = "wilcox"
)

write.csv(
  all_markers,
  file.path(outdir, "10_cluster_markers_cell_type.csv"),
  row.names = FALSE
)

top3_markers <- all_markers %>%
  filter(!is.na(avg_log2FC)) %>%
  group_by(cluster) %>%
  slice_max(
    order_by = avg_log2FC,
    n = 3,
    with_ties = FALSE
  ) %>%
  ungroup()

write.csv(
  top3_markers,
  file.path(outdir, "08_top3_markers_table.csv"),
  row.names = FALSE
)

top3_genes <- unique(top3_markers$gene)
top3_genes <- intersect(top3_genes, rownames(combined_seurat))

if (length(top3_genes) > 0) {
  p08 <- DotPlot(
    combined_seurat,
    features = top3_genes,
    group.by = "cell_type",
    assay = "RNA"
  ) +
    scale_color_viridis_c(option = "D") +
    theme_pub +
    theme(axis.text.x = element_text(
      angle = 90, hjust = 1, vjust = 0.5
    )) +
    labs(title = "Top 3 Marker Genes", x = "Gene", y = "Cell Type")

  save_plot(p08, "08_dotplot_top3_markers", 15, 8)

  p09 <- VlnPlot(
    combined_seurat,
    features = head(top3_genes, 6),
    group.by = "cell_type",
    pt.size = 0,
    ncol = 3,
    assay = "RNA"
  ) &
    theme_pub

  save_plot(p09, "09_vlnplot_top_markers", 14, 10)

  p10 <- FeaturePlot(
    combined_seurat,
    features = head(top3_genes, 4),
    reduction = "umap",
    ncol = 2,
    cols = c("grey90", "#E64B35"),
    order = TRUE
  ) &
    theme_pub

  save_plot(p10, "10_featureplot_top_markers", 12, 10)
}

volcano_data <- all_markers %>%
  filter(
    !is.na(avg_log2FC),
    !is.na(p_val_adj),
    is.finite(avg_log2FC),
    is.finite(p_val_adj)
  ) %>%
  mutate(
    p_val_adj = pmax(p_val_adj, .Machine$double.xmin)
  ) %>%
  group_by(cluster) %>%
  slice_max(
    order_by = -log10(p_val_adj),
    n = 500,
    with_ties = FALSE
  ) %>%
  ungroup() %>%
  select(
    gene, cluster, p_val, avg_log2FC,
    pct.1, pct.2, p_val_adj
  )

write.csv(
  volcano_data,
  file.path(outdir, "11_cluster_markers_cell_type_volcano_input.csv"),
  row.names = FALSE
)

p11 <- scRNAtoolVis::jjVolcano(
  diffData = volcano_data,
  log2FC.cutoff = 0.5,
  col.type = "adjustP",
  topGeneN = 3,
  aesCol = c("#3C5488", "#E64B35"),
  size = 3.2,
  fontface = "italic"
)

save_plot(p11, "11_single_cell_multigroup_volcano", 14, 8)

if ("sample" %in% colnames(combined_seurat@meta.data)) {
  sample_cell <- as.data.frame(
    table(
      Sample = combined_seurat$sample,
      CellType = combined_seurat$cell_type
    )
  ) %>%
    filter(!is.na(Sample), !is.na(CellType)) %>%
    mutate(
      Condition = sub("_[0-9]+$", "", as.character(Sample))
    )

  p12 <- ggplot(
    sample_cell,
    aes(Sample, CellType, size = Freq, color = Condition)
  ) +
    geom_point(alpha = 0.85) +
    scale_color_manual(
      values = cond_palette, na.value = "grey50"
    ) +
    scale_size_continuous(range = c(2, 12)) +
    theme_pub +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    labs(
      title = "Sample-Cell Type Bubble Plot",
      x = "Sample", y = "Cell Type",
      size = "Cell Number", color = "Condition"
    )

  save_plot(p12, "12_sample_celltype_bubble", 11, 7)
}

avg_exp <- AverageExpression(
  combined_seurat,
  assays = "RNA",
  group.by = "cell_type",
  layer = "data",
  return.seurat = FALSE
)

top_genes_hm <- top3_markers %>%
  group_by(cluster) %>%
  slice_max(
    order_by = avg_log2FC,
    n = 2,
    with_ties = FALSE
  ) %>%
  pull(gene) %>%
  unique()

top_genes_hm <- intersect(top_genes_hm, rownames(avg_exp$RNA))

if (length(top_genes_hm) > 1) {
  exp_matrix <- avg_exp$RNA[top_genes_hm, , drop = FALSE]
  exp_matrix <- t(scale(t(as.matrix(exp_matrix))))
  exp_matrix[!is.finite(exp_matrix)] <- 0

  pheatmap(
    exp_matrix,
    color = colorRampPalette(
      c("#3C5488", "white", "#E64B35")
    )(100),
    cluster_rows = TRUE,
    cluster_cols = TRUE,
    fontsize = 10,
    fontsize_row = 8,
    fontsize_col = 11,
    angle_col = 45,
    border_color = NA,
    main = "Average Expression Heatmap",
    filename = file.path(outdir, "13_avgexp_heatmap.pdf"),
    width = 9,
    height = 10
  )

  pheatmap(
    exp_matrix,
    color = colorRampPalette(
      c("#3C5488", "white", "#E64B35")
    )(100),
    cluster_rows = TRUE,
    cluster_cols = TRUE,
    fontsize = 10,
    fontsize_row = 8,
    fontsize_col = 11,
    angle_col = 45,
    border_color = NA,
    main = "Average Expression Heatmap",
    filename = file.path(outdir, "13_avgexp_heatmap.png"),
    width = 9,
    height = 10
  )
}

cat("Finished. Results saved in:", normalizePath(outdir), "\n")



