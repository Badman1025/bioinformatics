
#只分析选定细胞类型中的DEGs。同样，修改样本分组即可，依次从后往前比较：c("sham", "BRKT_1week", "BRKT_3months")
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
table(obj$cell_type, useNA = "ifany")

obj$cell_type <- as.character(obj$cell_type)

Idents(obj) <- "cell_type"

conditions <- levels(droplevels(obj$condition))

# ==============================
# 1. 指定需要分析的细胞类型
# ==============================
target_cell_type <- "T cell"  #T cell

cell_types <- target_cell_type

# ==============================
# 2. 设置输出目录
# ==============================
outdir <- "04.DEGs/DEG_celltype"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

# ==============================
# 3. 构建两两比较组合
# ==============================
comparison_list <- list()

for (i in seq(length(conditions), 2)) {
  for (j in seq_len(i - 1)) {
    comparison_list[[length(comparison_list) + 1]] <- c(
      group1 = conditions[i],
      group2 = conditions[j]
    )
  }
}

# ==============================
# 4. 进行差异表达分析
# ==============================
all_deg <- list()

for (ct in cell_types) {

  cells_ct <- colnames(obj)[
    !is.na(obj$cell_type) & obj$cell_type == ct
  ]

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

    if (length(unique(na.omit(sub_cmp$condition))) < 2) next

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

# ==============================
# 5. 汇总所有比较的结果，新加了文件，重新汇总
# ==============================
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


################################################指定基因可视化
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
    "04.DEGs/DEG_celltype/01.All_celltypes_all_comparisons.csv",
    check.names = FALSE
  )
}

plot_dir <- "04.DEGs/07_DEG_significance"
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