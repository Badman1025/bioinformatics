library(Seurat)
library(dplyr)
library(tibble)
library(ggplot2)
library(patchwork)
library(RColorBrewer)
library(viridis)

obj <- readRDS("scRNA_seurat_v3_cell_type_rcellmarker.rds")

print(table(obj$cell_type))

smc <- subset(obj, subset = cell_type == "Smooth muscle cell")

Idents(smc) <- "condition"

print(table(smc$condition))

genes_ecm <- c("Col1a1", "Fn1", "Spp1")
genes_smc <- c("Actg2", "Myh11", "Tagln")
genes <- c(genes_ecm, genes_smc)

dir.create("05.SMC_genes", showWarnings = FALSE, recursive = TRUE)

expr_cols <- c("#2166AC", "#67A9CF", "#D1E5F0", "#FDDBC7", "#EF8A62", "#B2182B")

p_feature_all <- FeaturePlot(
  smc,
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

ggsave("05.SMC_genes/01.FeaturePlot_SMC_all.pdf", p_feature_all, width = 13, height = 10)
ggsave("05.SMC_genes/01.FeaturePlot_SMC_all.png", p_feature_all, width = 13, height = 10, dpi = 300)

for (g in genes) {
  p_g <- FeaturePlot(
    smc,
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
    filename = file.path("05.SMC_genes", paste0("02.FeaturePlot_SMC_split_", g, ".pdf")),
    plot = p_g, width = 15, height = 4.5
  )
  ggsave(
    filename = file.path("05.SMC_genes", paste0("02.FeaturePlot_SMC_split_", g, ".png")),
    plot = p_g, width = 15, height = 4.5, dpi = 300
  )
}

red_cols <- c("#FFF5F0", "#FCBBA1", "#FC9272", "#FB6A4A", "#DE2D26", "#A50F15")

n_cond <- length(levels(smc$condition))
cond_cols <- colorRampPalette(c("#4E79A7", "#F28E2B", "#59A14F", "#B07AA1", "#76B7B2"))(n_cond)
names(cond_cols) <- levels(smc$condition)

p_dot_cond <- DotPlot(
  smc,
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
  labs(x = NULL, y = NULL, title = "SMC gene expression across conditions")

ggsave("05.SMC_genes/03.DotPlot_SMC_by_condition.pdf", p_dot_cond, width = 7, height = 4.5)
ggsave("05.SMC_genes/03.DotPlot_SMC_by_condition.png", p_dot_cond, width = 7, height = 4.5, dpi = 300)

avg_expr <- AverageExpression(smc, features = genes, group.by = "condition", slot = "data")$RNA
write.csv(as.data.frame(avg_expr), "05.SMC_genes/04.AverageExpression_SMC_by_condition.csv")

pct_expr <- DotPlot(smc, features = genes, group.by = "condition")$data
write.csv(pct_expr, "05.SMC_genes/05.PctExpression_SMC_by_condition.csv", row.names = FALSE)

message("完成：结果保存在 05.SMC_genes/ 目录。")