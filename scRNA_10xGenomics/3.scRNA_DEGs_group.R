#只需修改样本分组即可，依次从后往前比较：c("sham", "BRKT_1week", "BRKT_3months")
######################################################细胞在样本间的差异表达基因分析
library(Seurat)
library(dplyr)
library(tibble)

obj <- readRDS("scRNA_seurat_v3_cell_type_rcellmarker.rds")

obj$condition <- factor(
  obj$condition,
  levels = c("sham", "BRKT_1week", "BRKT_3months")
)
table(obj$condition, useNA = "ifany")
obj$cell_type <- as.character(obj$cell_type)

Idents(obj) <- "cell_type"

conditions <- levels(droplevels(obj$condition))
cell_types <- sort(unique(na.omit(obj$cell_type)))

outdir <- "04.DEGs/01.DEG_celltype"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

comparison_list <- list()

for (i in seq(length(conditions), 2)) {
  for (j in seq_len(i - 1)) {
    comparison_list[[length(comparison_list) + 1]] <- c(
      group1 = conditions[i],
      group2 = conditions[j]
    )
  }
}

all_deg <- list()

for (ct in cell_types) {
  cells_ct <- colnames(obj)[!is.na(obj$cell_type) & obj$cell_type == ct]
  sub_obj <- subset(obj, cells = cells_ct)

  for (cmp in comparison_list) {
    group1 <- unname(cmp["group1"])
    group2 <- unname(cmp["group2"])

    cells_use <- colnames(sub_obj)[
      sub_obj$condition %in% c(group1, group2)
    ]

    sub_cmp <- subset(sub_obj, cells = cells_use)
    sub_cmp$condition <- droplevels(factor(
      sub_cmp$condition,
      levels = c(group2, group1)
    ))

    if (length(unique(sub_cmp$condition)) < 2) next

    Idents(sub_cmp) <- "condition"

    deg <- FindMarkers(
      sub_cmp,
      ident.1 = group1,
      ident.2 = group2,
      test.use = "wilcox",
      logfc.threshold = 0,
      min.pct = 0.1,
      min.cells.group = 3
    )

    deg <- deg %>%
      rownames_to_column("gene") %>%
      mutate(
        cell_type = ct,
        comparison = paste0(group1, "_vs_", group2),
        group1 = group1,
        group2 = group2,
        regulation = case_when(
          avg_log2FC > 0 & p_val_adj < 0.05 ~ "Up",
          avg_log2FC < 0 & p_val_adj < 0.05 ~ "Down",
          TRUE ~ "NotSig"
        )
      )

    filename <- paste0(
      gsub("[^A-Za-z0-9_-]", "_", ct), "__",
      group1, "_vs_", group2, ".csv"
    )

    write.csv(
      deg,
      file.path(outdir, filename),
      row.names = FALSE
    )

    all_deg[[paste(ct, group1, group2, sep = "__")]] <- deg
  }
}

if (length(all_deg) > 0) {
  deg_all <- bind_rows(all_deg)

  write.csv(
    deg_all,
    file.path(outdir, "01.All_celltypes_all_comparisons.csv"),
    row.names = FALSE
  )

  deg_sig <- deg_all %>%
    filter(!is.na(p_val_adj), p_val_adj < 0.05)

  write.csv(
    deg_sig,
    file.path(outdir, "02.Significant_DEGs_all_comparisons.csv"),
    row.names = FALSE
  )
}
################################################指定基于可视化
library(Seurat)
library(ggplot2)
library(dplyr)
library(tidyr)
library(tibble)
library(patchwork)

genes <- c(
  "Piezo1", "Klf2", "Nos3", "Col1a1", "Tgfbr1", "Tgfbr2",
  "Yap1", "Acta2", "Thbs2", "Dcn", "Trpv4", "Pkd1", "Ccn2"
)

genes <- intersect(genes, rownames(obj))
conditions <- levels(droplevels(obj$condition))

if (!exists("deg_all")) {
  deg_all <- read.csv(
    "04.DEGs/01.DEG_celltype/01.All_celltypes_all_comparisons.csv",
    check.names = FALSE
  )
}

plot_dir <- "04.DEGs/02_DEG_significance"
dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)

obj$condition <- factor(obj$condition, levels = conditions)
obj$cell_type <- as.character(obj$cell_type)

expr <- FetchData(
  obj,
  vars = c("condition", "cell_type", genes)
) %>%
  rownames_to_column("cell") %>%
  pivot_longer(
    cols = all_of(genes),
    names_to = "gene",
    values_to = "expression"
  ) %>%
  filter(
    !is.na(condition),
    !is.na(cell_type)
  ) %>%
  mutate(
    condition = factor(condition, levels = conditions),
    gene = factor(gene, levels = genes)
  )

deg_sig <- deg_all %>%
  filter(
    gene %in% genes,
    !is.na(p_val_adj),
    p_val_adj < 0.05
  ) %>%
  mutate(
    stars = case_when(
      p_val_adj < 0.0001 ~ "****",
      p_val_adj < 0.001 ~ "***",
      p_val_adj < 0.01 ~ "**",
      p_val_adj < 0.05 ~ "*"
    ),
    xmin = match(group2, conditions),
    xmax = match(group1, conditions)
  ) %>%
  filter(!is.na(xmin), !is.na(xmax), xmin < xmax) %>%
  distinct(cell_type, gene, group1, group2, .keep_all = TRUE)

comparison_key <- deg_all %>%
  distinct(comparison, group1, group2) %>%
  arrange(desc(match(group1, conditions)), match(group2, conditions))

write.csv(
  comparison_key,
  file.path(plot_dir, "comparison_reference.csv"),
  row.names = FALSE
)

cell_types <- sort(unique(expr$cell_type))

for (ct in cell_types) {

  dat <- expr %>%
    filter(cell_type == ct)

  ann <- deg_sig %>%
    filter(cell_type == ct) %>%
    group_by(gene) %>%
    arrange(p_val_adj, .by_group = TRUE) %>%
    mutate(comp_order = row_number()) %>%
    ungroup()

  ymax_df <- dat %>%
    group_by(gene) %>%
    summarise(
      ymax = max(expression, na.rm = TRUE),
      ymin = min(expression, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(spread = pmax(ymax - ymin, 0.5))

  ann <- ann %>%
    left_join(ymax_df, by = "gene") %>%
    mutate(
      y.position = ymax + spread * (0.08 + 0.14 * comp_order),
      y.label = y.position + spread * 0.035
    )

  p <- ggplot(
    dat,
    aes(x = condition, y = expression, fill = condition)
  ) +
    geom_violin(
      scale = "width",
      trim = TRUE,
      linewidth = 0.25,
      color = "grey30"
    ) +
    geom_boxplot(
      width = 0.12,
      outlier.shape = NA,
      fill = "white",
      linewidth = 0.25
    ) +
    scale_fill_manual(
      values = c(
        "sham" = "#4DBBD5",
        "BRKT_1week" = "#E64B35",
        "BRKT_3months" = "#00A087"
      ),
      drop = FALSE
    ) +
    facet_wrap(
      ~gene,
      ncol = 4,
      scales = "free_y"
    ) +
    scale_y_continuous(
      expand = expansion(mult = c(0.05, 0.40))
    ) +
    labs(
      title = paste0("Gene expression and DEG significance: ", ct),
      subtitle = "Brackets connect the compared conditions; stars indicate adjusted p-values",
      x = NULL,
      y = "Expression"
    ) +
    theme_classic(base_size = 11) +
    theme(
      plot.title = element_text(
        size = 14, face = "bold", hjust = 0.5
      ),
      plot.subtitle = element_text(
        size = 9, hjust = 0.5, color = "grey35"
      ),
      strip.background = element_rect(
        fill = "#EAEAEA", color = NA
      ),
      strip.text = element_text(
        face = "bold", size = 10
      ),
      axis.text.x = element_text(
        angle = 35, hjust = 1, color = "black", size = 8
      ),
      axis.text.y = element_text(
        color = "black", size = 8
      ),
      axis.title.y = element_text(size = 10),
      legend.position = "none",
      panel.spacing = grid::unit(1.2, "lines"),
      plot.margin = margin(12, 12, 12, 12)
    )

  if (nrow(ann) > 0) {
    p <- p +
      geom_segment(
        data = ann,
        aes(
          x = xmin, xend = xmax,
          y = y.position, yend = y.position
        ),
        inherit.aes = FALSE,
        linewidth = 0.35
      ) +
      geom_segment(
        data = ann,
        aes(
          x = xmin, xend = xmin,
          y = y.position - spread * 0.025,
          yend = y.position
        ),
        inherit.aes = FALSE,
        linewidth = 0.35
      ) +
      geom_segment(
        data = ann,
        aes(
          x = xmax, xend = xmax,
          y = y.position - spread * 0.025,
          yend = y.position
        ),
        inherit.aes = FALSE,
        linewidth = 0.35
      ) +
      geom_text(
        data = ann,
        aes(
          x = (xmin + xmax) / 2,
          y = y.label,
          label = stars
        ),
        inherit.aes = FALSE,
        size = 3.5,
        color = "black"
      )
  }

  filename <- paste0(
    gsub("[^A-Za-z0-9_-]", "_", ct),
    "_DEG_significance.pdf"
  )

  ggsave(
    file.path(plot_dir, filename),
    plot = p,
    width = 14,
    height = 10,
    device = grDevices::cairo_pdf,
    limitsize = FALSE
  )
}

################################其它类型图可视化
library(Seurat)
library(dplyr)
library(tibble)
library(ggplot2)
library(patchwork)
library(RColorBrewer)
library(viridis)

Idents(obj) <- "cell_type"

genes <- c("Tgfbr1", "Tgfbr2", "Yap1", "Trpv4", "Pkd1", "Ccn2")

dir.create("04.DEGs", showWarnings = FALSE, recursive = TRUE)

expr_cols <- c("#2166AC", "#67A9CF", "#D1E5F0", "#FDDBC7", "#EF8A62", "#B2182B")

p_feature_all <- FeaturePlot(
  obj,
  features = genes,
  ncol = 3,
  order = TRUE,
  cols = expr_cols,
  pt.size = 0.3
) &
  theme_void(base_size = 12) &
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 13, margin = margin(b = 6)),
    legend.position = "right",
    legend.key.height = unit(1.2, "cm"),
    legend.key.width = unit(0.4, "cm"),
    legend.text = element_text(size = 9),
    legend.title = element_text(size = 10),
    plot.margin = margin(10, 10, 10, 10)
  )

ggsave("04.DEGs/01.FeaturePlot_all_cells.pdf", p_feature_all, width = 13, height = 10)
ggsave("04.DEGs/01.FeaturePlot_all_cells.png", p_feature_all, width = 13, height = 10, dpi = 300)

for (g in genes) {
  p_g <- FeaturePlot(
    obj,
    features = g,
    split.by = "condition",
    order = TRUE,
    cols = expr_cols,
    pt.size = 0.2,
    combine = TRUE
  ) &
    theme_void(base_size = 11) &
    theme(
      plot.title = element_text(hjust = 0.5, size = 14, face = "bold",
                                margin = margin(b = 8)),
      strip.text = element_text(size = 11, face = "bold", margin = margin(b = 4)),
      legend.position = "right",
      legend.key.height = unit(1, "cm"),
      legend.key.width = unit(0.35, "cm"),
      legend.text = element_text(size = 8),
      legend.title = element_text(size = 9),
      plot.margin = margin(6, 6, 6, 6)
    )

  p_g <- p_g +
    plot_annotation(
      title = g,
      theme = theme(
        plot.title = element_text(hjust = 0.5, face = "bold", size = 16,
                                  margin = margin(b = 10))
      )
    )

  ggsave(
    filename = file.path("04.DEGs", paste0("02.FeaturePlot_split_", g, ".pdf")),
    plot = p_g, width = 15, height = 4.5
  )
  ggsave(
    filename = file.path("04.DEGs", paste0("02.FeaturePlot_split_", g, ".png")),
    plot = p_g, width = 15, height = 4.5, dpi = 300
  )
}

####
p_feature_split <- FeaturePlot(
  obj,
  features = genes,
  split.by = "condition",
  ncol = 3,
  order = TRUE,
  cols = expr_cols,
  pt.size = 0.2,
  combine = TRUE
) &
  theme_void(base_size = 9) &
  theme(
    plot.title = element_text(hjust = 0.5, size = 10, face = "bold", margin = margin(b = 4)),
    strip.text = element_text(size = 8, face = "bold", margin = margin(b = 3)),
    legend.position = "right",
    legend.key.height = unit(0.9, "cm"),
    legend.key.width = unit(0.3, "cm"),
    legend.text = element_text(size = 7),
    legend.title = element_text(size = 8),
    plot.margin = margin(6, 6, 6, 6)
  )

ggsave("04.DEGs/02.FeaturePlot_split_condition.pdf", p_feature_split, width = 15, height = 22)
ggsave("04.DEGs/02.FeaturePlot_split_condition.png", p_feature_split, width = 15, height = 22, dpi = 300)

red_cols <- c("#FFF5F0", "#FCBBA1", "#FC9272", "#FB6A4A", "#DE2D26", "#A50F15")

p_dot_all <- DotPlot(obj, features = genes, group.by = "cell_type") +
  RotatedAxis() +
  scale_color_gradientn(colors = red_cols) +
  scale_size(range = c(2, 7)) +
  theme_bw(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1, color = "black", face = "italic", size = 11),
    axis.text.y = element_text(color = "black", size = 11),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 13, margin = margin(b = 8)),
    legend.position = "right",
    legend.key.height = unit(1, "cm"),
    legend.key.width = unit(0.4, "cm"),
    panel.border = element_rect(color = "black", linewidth = 0.6),
    plot.margin = margin(10, 10, 10, 10)
  ) +
  labs(x = NULL, y = NULL, title = "Gene expression across cell types")

ggsave("04.DEGs/03.DotPlot_all_cells.pdf", p_dot_all, width = 8, height = 7)
ggsave("04.DEGs/03.DotPlot_all_cells.png", p_dot_all, width = 8, height = 7, dpi = 300)

n_cond <- length(levels(obj$condition))
cond_cols <- colorRampPalette(c("#4E79A7", "#F28E2B", "#59A14F", "#B07AA1", "#76B7B2"))(n_cond)
names(cond_cols) <- levels(obj$condition)

p_dot_split <- DotPlot(
  obj,
  features = genes,
  group.by = "cell_type",
  split.by = "condition",
  cols = cond_cols
) +
  RotatedAxis() +
  scale_size(range = c(1.5, 6)) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1, color = "black", face = "italic", size = 10),
    axis.text.y = element_text(color = "black", size = 10),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 12, margin = margin(b = 8)),
    legend.position = "right",
    legend.key.height = unit(0.8, "cm"),
    legend.key.width = unit(0.35, "cm"),
    legend.text = element_text(size = 8),
    legend.title = element_text(size = 9),
    strip.text = element_text(face = "bold", size = 9),
    panel.border = element_rect(color = "black", linewidth = 0.6),
    plot.margin = margin(10, 10, 10, 10)
  ) +
  labs(x = NULL, y = NULL, title = "Gene expression by condition")

ggsave("04.DEGs/04.DotPlot_split_condition.pdf", p_dot_split, width = 13, height = 8)
ggsave("04.DEGs/04.DotPlot_split_condition.png", p_dot_split, width = 13, height = 8, dpi = 300)

p_vln_split <- VlnPlot(
  obj,
  features = genes,
  group.by = "cell_type",
  split.by = "condition",
  pt.size = 0,
  ncol = 3,
  cols = cond_cols
) &
  theme_classic(base_size = 10) &
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, color = "black", size = 7),
    axis.text.y = element_text(color = "black", size = 8),
    axis.title.x = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 11),
    legend.position = "bottom",
    legend.text = element_text(size = 9),
    legend.title = element_blank(),
    strip.text = element_text(face = "bold"),
    plot.margin = margin(6, 6, 6, 6)
  )

ggsave("04.DEGs/05.VlnPlot_split_condition.pdf", p_vln_split, width = 16, height = 11)
ggsave("04.DEGs/05.VlnPlot_split_condition.png", p_vln_split, width = 16, height = 11, dpi = 300)

p_dot_by_cond <- DotPlot(
  obj,
  features = genes,
  group.by = "condition"
) +
  RotatedAxis() +
  scale_color_gradientn(colors = red_cols) +
  scale_size(range = c(2.5, 8)) +
  theme_bw(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1, color = "black", face = "italic", size = 11),
    axis.text.y = element_text(color = "black", size = 11),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 13, margin = margin(b = 8)),
    legend.position = "right",
    legend.key.height = unit(1, "cm"),
    legend.key.width = unit(0.4, "cm"),
    panel.border = element_rect(color = "black", linewidth = 0.6),
    plot.margin = margin(10, 10, 10, 10)
  ) +
  labs(x = NULL, y = NULL, title = "Gene expression across conditions")

ggsave("04.DEGs/06.DotPlot_by_condition.pdf", p_dot_by_cond, width = 8, height = 5)
ggsave("04.DEGs/06.DotPlot_by_condition.png", p_dot_by_cond, width = 8, height = 5, dpi = 300)
