#先验知识
1. 如果你想研究“胰腺癌细胞的恶性演化/EMT”
推荐 root_cell_type: Epithelial cell（上皮细胞）
理由：在胰腺癌中，Epithelial cell 通常包含了正常的导管细胞和恶性的肿瘤上皮细胞。肿瘤进展（如 EMT、获得侵袭性）往往是从上皮细胞开始的。你可以将其设为起点，观察它如何向 Fibroblast（成纤维细胞）或 Macrophage（巨噬细胞）等状态分化或发生信号交流。

2. 如果你想研究“免疫细胞的发育/极化”
推荐 root_cell_type: Monocyte（单核细胞）
理由：在图中，Monocyte 是一个独立的、相对原始的群。在肿瘤微环境中，单核细胞通常会分化为 Macrophage（巨噬细胞）。你可以把 Monocyte 设为根，观察它向 Macrophage 的轨迹。
或者：把 B cell 或 T cell 设为根，研究淋巴细胞在肿瘤中的耗竭或活化轨迹。

3. 如果你想研究“基质细胞的来源”
推荐 root_cell_type: Pericyte（周细胞）或 Schwann cell（雪旺细胞）
理由：Pericyte 和 Fibroblast 在发育上可能有关联。如果你关注肿瘤纤维化（desmoplasia），可以尝试将 Pericyte 设为根，看它是否向 Fibroblast 转化（这在胰腺癌中非常常见）。

4. 如果你想研究“血管生成”
推荐 root_cell_type: Endothelial cell（内皮细胞）
理由：内皮细胞是血管生成的核心，通常作为该过程的起点。
##############################################################
#remotes::install_github('satijalab/seurat-wrappers')
library(Seurat)
library(monocle3)
library(SeuratWrappers)
library(ggplot2)
library(dplyr)

dir.create("06.monocle3", showWarnings = FALSE, recursive = TRUE)

seurat_obj <- readRDS("FB-Anno-1-reannotated_with_condition_final.rds")
seurat_obj <- subset(seurat_obj, subset = condition == c("1_NRM", "2_RM-5d", "3_M2W", "4_M6W"))

cds <- as.cell_data_set(seurat_obj)

cds <- cluster_cells(cds, reduction_method = "UMAP")

cds <- learn_graph(cds)

p <- plot_cells(cds, color_cells_by = "cell_type", label_principal_points = TRUE)
cairo_pdf("06.monocle3/node_labels.pdf", width = 8, height = 6)
print(p)
dev.off()

cds <- order_cells(cds, root_pr_nodes = c("Y_3"))

p1 <- plot_cells(cds,
                 color_cells_by = "pseudotime",
                 label_cell_groups = FALSE,
                 label_leaves = FALSE,
                 label_branch_points = FALSE,
                 graph_label_size = 1.5,
                 cell_size = 0.8) +
  ggtitle("Pseudotime trajectory") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
        legend.position = "right")

cairo_pdf("06.monocle3/01_pseudotime_trajectory.pdf", width = 7, height = 6)
print(p1)
dev.off()
ggsave("06.monocle3/01_pseudotime_trajectory.png",
       plot = p1, width = 7, height = 6, dpi = 300)

p2 <- plot_cells(cds,
                 color_cells_by = "cell_type",
                 label_cell_groups = FALSE,
                 label_leaves = TRUE,
                 label_branch_points = TRUE,
                 graph_label_size = 1.5,
                 cell_size = 0.8) +
  ggtitle("Trajectory by cell type") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
        legend.position = "right")

cairo_pdf("06.monocle3/02_trajectory_cell_type.pdf", width = 8, height = 6)
print(p2)
dev.off()
ggsave("06.monocle3/02_trajectory_cell_type.png",
       plot = p2, width = 8, height = 6, dpi = 300)

cds@rowRanges@elementMetadata@listData[["gene_short_name"]] <- rownames(seurat_obj[["RNA"]])

p3 <- plot_cells(cds,
                 genes = c("FASN", "FLNA", "GPC1"),
                 label_cell_groups = FALSE,
                 label_leaves = FALSE,
                 label_branch_points = FALSE,
                 graph_label_size = 1.5,
                 cell_size = 0.8) +
  ggtitle("RBP4 expression along trajectory") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
        legend.position = "right")

cairo_pdf("06.monocle3/03_marker_gene_trajectory.pdf", width = 12, height = 6)
print(p3)
dev.off()
ggsave("06.monocle3/03_marker_gene_trajectory.png",
       plot = p3, width = 12, height = 6, dpi = 300)

pseudotime_df <- data.frame(
  pseudotime = pseudotime(cds),
  cell_type = colData(cds)$cell_type
)

p4 <- ggplot(pseudotime_df, aes(x = reorder(cell_type, pseudotime, FUN = median),
                                 y = pseudotime, fill = cell_type)) +
  geom_violin(scale = "width", trim = FALSE, color = NA) +
  geom_boxplot(width = 0.15, outlier.size = 0.2, fill = "white", color = "black") +
  theme_classic(base_size = 13) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, color = "black"),
        axis.text.y = element_text(color = "black"),
        legend.position = "none",
        plot.title = element_text(hjust = 0.5, face = "bold", size = 14)) +
  labs(x = "", y = "Pseudotime", title = "Pseudotime distribution by cell type")

cairo_pdf("06.monocle3/04_pseudotime_violin.pdf", width = 8, height = 5)
print(p4)
dev.off()
ggsave("06.monocle3/04_pseudotime_violin.png",
       plot = p4, width = 8, height = 5, dpi = 300)

saveRDS(cds, "06.monocle3/PDAC_cds_monocle3.rds")

### 提取特定细胞可视化
epi_cells <- colnames(cds)[which(colData(cds)$cell_type == "Epithelial cell")]
cds_epi <- cds[, epi_cells]

p5 <- plot_cells(cds_epi,
                 color_cells_by = "pseudotime",
                 label_cell_groups = FALSE,
                 label_leaves = FALSE,
                 label_branch_points = FALSE,
                 graph_label_size = 1.5,
                 cell_size = 0.8) +
  ggtitle("Epithelial cell pseudotime trajectory") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
        legend.position = "right")

cairo_pdf("06.monocle3/05_epithelial_pseudotime.pdf", width = 7, height = 6)
print(p5)
dev.off()
ggsave("06.monocle3/05_epithelial_pseudotime.png",
       plot = p5, width = 7, height = 6, dpi = 300)

p6 <- plot_cells(cds_epi,
                 genes = c("FASN", "FLNA", "GPC1"),
                 label_cell_groups = FALSE,
                 label_leaves = FALSE,
                 label_branch_points = FALSE,
                 graph_label_size = 1.5,
                 cell_size = 0.8) +
  ggtitle("Marker gene expression in epithelial cells") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
        legend.position = "right")

cairo_pdf("06.monocle3/06_epithelial_marker_gene.pdf", width = 7, height = 6)
print(p6)
dev.off()
ggsave("06.monocle3/06_epithelial_marker_gene.png",
       plot = p6, width = 7, height = 6, dpi = 300)