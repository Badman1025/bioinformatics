library(Seurat)
library(dplyr)
library(ggplot2)
library(patchwork)
library(RColorBrewer)

set.seed(123)

dir.create("07.SMC_subclusters", showWarnings = FALSE, recursive = TRUE)

obj <- readRDS("scRNA_seurat_v3_cell_type_rcellmarker.rds")
print(table(obj$cell_type))

smc <- subset(obj, subset = cell_type == "Smooth muscle cell")
print(dim(smc))

smc <- NormalizeData(smc, verbose = FALSE)
smc <- FindVariableFeatures(smc, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
smc <- ScaleData(smc, verbose = FALSE)
smc <- RunPCA(smc, npcs = 30, verbose = FALSE)

p_elbow <- ElbowPlot(smc, ndims = 30)
ggsave("07.SMC_subclusters/00.ElbowPlot.pdf", plot = p_elbow, width = 6, height = 5)

smc <- FindNeighbors(smc, dims = 1:10, verbose = FALSE)
smc <- FindClusters(smc, resolution = 0.18, verbose = FALSE)
print(table(smc$seurat_clusters))

smc <- RunUMAP(smc, dims = 1:10, verbose = FALSE)

p_umap <- DimPlot(smc, reduction = "umap", label = TRUE, repel = TRUE) +
  ggtitle("SMC subclusters") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))
ggsave("07.SMC_subclusters/01.UMAP_subclusters.pdf", p_umap, width = 7, height = 6)
ggsave("07.SMC_subclusters/01.UMAP_subclusters.png", p_umap, width = 7, height = 6, dpi = 300)

p_cond <- DimPlot(smc, reduction = "umap", group.by = "condition") +
  ggtitle("SMC by condition") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))
ggsave("07.SMC_subclusters/02.UMAP_condition.pdf", p_cond, width = 7, height = 6)
ggsave("07.SMC_subclusters/02.UMAP_condition.png", p_cond, width = 7, height = 6, dpi = 300)

markers <- FindAllMarkers(
  smc,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25,
  verbose = FALSE
)
write.csv(markers, "07.SMC_subclusters/03.FindAllMarkers.csv", row.names = FALSE)

top10 <- markers %>%
  group_by(cluster) %>%
  slice_max(n = 10, order_by = avg_log2FC)
write.csv(top10, "07.SMC_subclusters/04.Top10_markers.csv", row.names = FALSE)
saveRDS(smc, "07.SMC_subclusters/smc_subclustered.rds")

genes_check <- c("Col1a1", "Fn1", "Spp1", "Actg2", "Myh11", "Tagln")
genes_check <- genes_check[genes_check %in% rownames(smc)]

p_dot <- DotPlot(smc, features = genes_check, group.by = "seurat_clusters") +
  RotatedAxis() +
  theme_bw(base_size = 11) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1, face = "italic", color = "black"),
    axis.text.y = element_text(color = "black"),
    panel.border = element_rect(color = "black", linewidth = 0.6)
  ) +
  labs(x = NULL, y = NULL, title = "Marker genes across SMC subclusters")
ggsave("07.SMC_subclusters/05.DotPlot_markers.pdf", p_dot, width = 8, height = 5)
ggsave("07.SMC_subclusters/05.DotPlot_markers.png", p_dot, width = 8, height = 5, dpi = 300)

p_vln <- VlnPlot(smc, features = genes_check, group.by = "seurat_clusters", pt.size = 0, ncol = 3)
ggsave("07.SMC_subclusters/06.VlnPlot_markers.pdf", p_vln, width = 13, height = 8)
ggsave("07.SMC_subclusters/06.VlnPlot_markers.png", p_vln, width = 13, height = 8, dpi = 300)

p_heat <- DoHeatmap(smc, features = top10$gene, group.by = "seurat_clusters", size = 3) +
  theme(axis.text.y = element_text(size = 6))
ggsave("07.SMC_subclusters/07.Heatmap_top10.pdf", p_heat, width = 8, height = 12)

expr_cols <- c("#2166AC", "#67A9CF", "#D1E5F0", "#FDDBC7", "#EF8A62", "#B2182B")

dir.create("07.SMC_subclusters/genes", showWarnings = FALSE, recursive = TRUE)

p_feature_all <- FeaturePlot(
  smc,
  features = genes_check,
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

ggsave("07.SMC_subclusters/genes/01.FeaturePlot_SMC_all.pdf", p_feature_all, width = 13, height = 10)
ggsave("07.SMC_subclusters/genes/01.FeaturePlot_SMC_all.png", p_feature_all, width = 13, height = 10, dpi = 300)

for (g in genes_check) {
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
    filename = file.path("07.SMC_subclusters/genes", paste0("02.FeaturePlot_SMC_split_", g, ".pdf")),
    plot = p_g, width = 15, height = 4.5
  )
  ggsave(
    filename = file.path("07.SMC_subclusters/genes", paste0("02.FeaturePlot_SMC_split_", g, ".png")),
    plot = p_g, width = 15, height = 4.5, dpi = 300
  )
}

red_cols <- c("#FFF5F0", "#FCBBA1", "#FC9272", "#FB6A4A", "#DE2D26", "#A50F15")

n_cond <- length(levels(smc$condition))
cond_cols <- colorRampPalette(c("#4E79A7", "#F28E2B", "#59A14F", "#B07AA1", "#76B7B2"))(n_cond)
names(cond_cols) <- levels(smc$condition)

p_dot_cond <- DotPlot(
  smc,
  features = genes_check,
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

ggsave("07.SMC_subclusters/genes/03.DotPlot_SMC_by_condition.pdf", p_dot_cond, width = 7, height = 4.5)
ggsave("07.SMC_subclusters/genes/03.DotPlot_SMC_by_condition.png", p_dot_cond, width = 7, height = 4.5, dpi = 300)

avg_expr <- AverageExpression(smc, features = genes_check, group.by = "condition", slot = "data")$RNA
write.csv(as.data.frame(avg_expr), "07.SMC_subclusters/genes/04.AverageExpression_SMC_by_condition.csv")

pct_expr <- DotPlot(smc, features = genes_check, group.by = "condition")$data
write.csv(pct_expr, "07.SMC_subclusters/genes/05.PctExpression_SMC_by_condition.csv", row.names = FALSE)

meta_data <- smc@meta.data

p_umap <- DimPlot(smc, reduction = "umap",
                  group.by = "seurat_clusters", split.by = "condition",
                  label = TRUE, repel = TRUE) +
  ggtitle("UMAP by cluster (faceted by condition)")
ggsave("07.SMC_subclusters/genes/06.UMAP_cluster_facet_by_condition.pdf", p_umap, width = 12, height = 5, device = "pdf")

cluster_count <- meta_data %>%
  group_by(condition, seurat_clusters) %>%
  summarise(Count = n(), .groups = "drop")

p_bar <- ggplot(cluster_count, aes(x = seurat_clusters, y = Count, fill = seurat_clusters)) +
  geom_col(position = "dodge") +
  facet_wrap(~ condition, scales = "free_y") +
  labs(title = "Cell counts per cluster (faceted by condition)",
       x = "Cluster", y = "Cell count") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")
ggsave("07.SMC_subclusters/genes/07.Cluster_count_facet_by_condition.pdf", p_bar, width = 10, height = 5, device = "pdf")

message("完成：结果保存在 07.SMC_subclusters/ 目录。")

#细胞注释
new_ids <- c("0" = "Contractile_SMC", "1" = "Synthetic_SMC", "2" = "Transitional_SMC",
             "3" = "Inflammatory_SMC", "4" = "Proliferative_SMC")
smc <- RenameIdents(smc, new_ids)
smc$subcluster <- Idents(smc)
saveRDS(smc, "07.SMC_subclusters/smc_subclustered_named.rds")