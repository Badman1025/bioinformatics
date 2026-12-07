library(Seurat)
library(monocle3)
library(SeuratWrappers)
library(ggplot2)
library(dplyr)
library(Matrix)

set.seed(123)

dir.create("07.SMC_subclusters_trajectory", showWarnings = FALSE, recursive = TRUE)

smc <- readRDS("07.SMC_subclusters/smc_subclustered.rds")
print(table(smc$seurat_clusters))
print(table(smc$condition))

Idents(smc) <- "seurat_clusters"

cds <- as.cell_data_set(smc)
rowData(cds)$gene_short_name <- rownames(cds)

cds <- cluster_cells(cds, reduction_method = "UMAP", cluster_method = "louvain")

cds <- learn_graph(cds, use_partition = TRUE)

p_traj <- plot_cells(
  cds,
  color_cells_by = "seurat_clusters",
  label_cell_groups = TRUE,
  label_leaves = TRUE,
  label_branch_points = TRUE,
  graph_label_size = 1.5
) +
  ggtitle("SMC subcluster trajectory") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave("07.SMC_subclusters_trajectory/01.trajectory_by_subcluster.pdf", p_traj, width = 8, height = 6)
ggsave("07.SMC_subclusters_trajectory/01.trajectory_by_subcluster.png", p_traj, width = 8, height = 6, dpi = 300)

p_traj_cond <- plot_cells(
  cds,
  color_cells_by = "condition",
  label_cell_groups = FALSE,
  label_leaves = TRUE,
  label_branch_points = TRUE,
  graph_label_size = 1.5
) +
  ggtitle("SMC trajectory by condition") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave("07.SMC_subclusters_trajectory/01b.trajectory_by_condition.pdf", p_traj_cond, width = 8, height = 6)
ggsave("07.SMC_subclusters_trajectory/01b.trajectory_by_condition.png", p_traj_cond, width = 8, height = 6, dpi = 300)

get_contractile_root <- function(cds, marker_genes = c("Actg2", "Myh11", "Tagln")) {
  marker_genes <- marker_genes[marker_genes %in% rownames(cds)]
  expr_mat <- as.matrix(exprs(cds)[marker_genes, , drop = FALSE])
  score <- colMeans(expr_mat, na.rm = TRUE)
  high_cells <- names(sort(score, decreasing = TRUE))[1:round(length(score) * 0.05)]
  closest_vertex <- cds@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex
  closest_vertex <- as.matrix(closest_vertex[high_cells, , drop = FALSE])
  root_pr_nodes <- igraph::V(principal_graph(cds)[["UMAP"]])$name[
    as.numeric(names(which.max(table(closest_vertex[, 1]))))
  ]
  return(root_pr_nodes)
}

root_node <- get_contractile_root(cds, marker_genes = c("Actg2", "Myh11", "Tagln"))
print(root_node)

cds <- order_cells(cds, root_pr_nodes = root_node)
cds$pseudotime <- pseudotime(cds)

p_pt <- plot_cells(
  cds,
  color_cells_by = "pseudotime",
  label_cell_groups = FALSE,
  label_leaves = FALSE,
  label_branch_points = FALSE,
  graph_label_size = 1.5
) +
  ggtitle("SMC pseudotime (root: contractile SMC)") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave("07.SMC_subclusters_trajectory/02.pseudotime.pdf", p_pt, width = 8, height = 6)
ggsave("07.SMC_subclusters_trajectory/02.pseudotime.png", p_pt, width = 8, height = 6, dpi = 300)

genes_traj <- c("Col1a1", "Fn1", "Spp1", "Actg2", "Myh11", "Tagln")
genes_traj <- genes_traj[
  genes_traj %in% rownames(cds) &
    Matrix::rowSums(exprs(cds)[genes_traj, , drop = FALSE]) > 0
]
print(genes_traj)

for (g in genes_traj) {
  p_g <- plot_cells(
    cds,
    genes = g,
    show_trajectory_graph = TRUE,
    label_cell_groups = FALSE,
    label_leaves = FALSE,
    label_branch_points = FALSE
  ) +
    ggtitle(g) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  ggsave(
    file.path("07.SMC_subclusters_trajectory", paste0("03.trajectory_", g, ".pdf")),
    p_g, width = 7, height = 5
  )
  ggsave(
    file.path("07.SMC_subclusters_trajectory", paste0("03.trajectory_", g, ".png")),
    p_g, width = 7, height = 5, dpi = 300
  )
}

write.csv(
  data.frame(
    cell = colnames(cds),
    pseudotime = cds$pseudotime,
    condition = cds$condition,
    subcluster = cds$seurat_clusters
  ),
  "07.SMC_subclusters_trajectory/04.pseudotime_values.csv",
  row.names = FALSE
)

graph_test_res <- graph_test(cds, neighbor_graph = "principal_graph", cores = 4)

sig_genes <- graph_test_res %>%
  filter(q_value < 0.05) %>%
  arrange(desc(morans_I))
write.csv(sig_genes, "07.SMC_subclusters_trajectory/05.trajectory_associated_genes.csv", row.names = FALSE)

saveRDS(cds, "07.SMC_subclusters_trajectory/cds_final.rds")

message("完成：结果保存在 07.SMC_subclusters_trajectory/ 目录。")

#若自动选点仍不理想，可先算每个亚群的 Actg2/Myh11/Tagln 平均表达，找出最高的亚群 k，再只在该亚群细胞里选 root 节点
