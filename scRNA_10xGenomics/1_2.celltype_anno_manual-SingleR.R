# ============================================
# 单细胞RNA-seq数据再注释
# ============================================

library(Seurat)
library(dplyr)
library(Matrix)
library(ggplot2)
library(patchwork)
library(DoubletFinder)
library(harmony)
library(clustree)

combined_seurat <- readRDS("scRNA_seurat_v1.rds")
Idents(combined_seurat) <- "RNA_snn_res.0.6"
#############################################Manual: Cell_maker DB
n_clusters  <- length(unique(combined_seurat$RNA_snn_res.0.6))
cluster_ids <- as.character(0:(n_clusters - 1))

cluster_annotation <- data.frame(
  cluster = cluster_ids,
  cell_type = c(
    "Fibroblast", "Smooth muscle cell", "Monocyte", "Fibroblast",
    "Smooth muscle cell", "Endothelial cell", "Chondrocyte", "Smooth muscle cell",
    "Endothelial cell", "T memory cell", "Pericyte", "Smooth muscle cell",
    "Monocyte", "Fibroblast", "Fibroblast", "Monocyte",
    "Monocyte", "B cell", "DCLK1+ progenitor cell", "Schwann cell",
    "Endothelial cell", "T memory cell", "Neural progenitor cell", "MKI67+ progenitor cell",
    "Neutrophil", "Endothelial cell", "MKI67+ progenitor cell", "DCLK1+ progenitor cell",
    "DCLK1+ progenitor cell"
  )[1:n_clusters],
  stringsAsFactors = FALSE
)

combined_seurat$cell_type <- cluster_annotation$cell_type[
  match(combined_seurat$RNA_snn_res.0.6, cluster_annotation$cluster)
]
saveRDS(combined_seurat, "scRNA_seurat_v3_cell_type_manual.rds")

pdf("02.sc_analyse/14_cell_type_annotation.pdf", width = 20, height = 10)
p1 <- DimPlot(combined_seurat, reduction = "umap",
              group.by = "cell_type", label = TRUE,
              label.size = 5, pt.size = 0.5) +
      ggtitle("UMAP - Cell Type Annotation")
p2 <- DimPlot(combined_seurat, reduction = "tsne",
              group.by = "cell_type", label = TRUE,
              label.size = 5, pt.size = 0.5) +
      ggtitle("tSNE - Cell Type Annotation")
print(p1 + p2)
p3 <- DimPlot(combined_seurat, reduction = "umap",
              group.by = "cell_type", label = F,
              label.size = 5, pt.size = 0.5) +
      ggtitle("UMAP - Cell Type Annotation")
p4 <- DimPlot(combined_seurat, reduction = "tsne",
              group.by = "cell_type", label = F,
              label.size = 5, pt.size = 0.5) +
      ggtitle("tSNE - Cell Type Annotation")
print(p3 + p4)
p5 <- DimPlot(combined_seurat, reduction = "umap",
              group.by = "cell_type", label = TRUE,
              label.size = 5, pt.size = 0.5) +
      ggtitle("UMAP - Cell Type Annotation") +
      theme(legend.position = "none")
p6 <- DimPlot(combined_seurat, reduction = "tsne",
              group.by = "cell_type", label = TRUE,
              label.size = 5, pt.size = 0.5) +
      ggtitle("tSNE - Cell Type Annotation") +
      theme(legend.position = "none")
print(p5 + p6)
dev.off()

cell_stats <- table(combined_seurat$sample, combined_seurat$condition)
write.csv(cell_stats, "02.sc_analyse/15_cell_count_stats.csv")

#############################################SingleR

expr_matrix <- GetAssayData(combined_seurat, assay = "RNA", slot = "data")
hpca_data   <- celldex::HumanPrimaryCellAtlasData()

singleR_results <- SingleR(test = expr_matrix, ref = hpca_data,
                           labels = hpca_data$label.main,
                           de.method = "wilcox", aggr.ref = FALSE)

celltype <- data.frame(ClusterID = rownames(singleR_results),
                       celltype  = singleR_results$labels,
                       stringsAsFactors = FALSE)
write.csv(celltype, "02.sc_analyse/13_cell_anno_SingleR.csv", row.names = FALSE)

pdf("02.sc_analyse/14_anno_score_plots.pdf")
print(plotScoreHeatmap(singleR_results))
dev.off()

combined_seurat$cell_type <- singleR_results$labels
saveRDS(combined_seurat, "scRNA_seurat_v2_cell_type_SingleR.rds")

pdf("02.sc_analyse/15_cell_annotation_singleR.pdf", width = 20, height = 10)
p1 <- DimPlot(combined_seurat, reduction = "umap",
              group.by = "cell_type", label = TRUE,
              label.size = 5, pt.size = 0.5) +
      ggtitle("UMAP - Cell Type Annotation")
p2 <- DimPlot(combined_seurat, reduction = "tsne",
              group.by = "cell_type", label = TRUE,
              label.size = 5, pt.size = 0.5) +
      ggtitle("tSNE - Cell Type Annotation")
print(p1 + p2)
dev.off()

pdf("02.sc_analyse/14_cell_type_annotation.pdf", width = 20, height = 10)
p1 <- DimPlot(combined_seurat, reduction = "umap",
              group.by = "cell_type", label = TRUE,
              label.size = 5, pt.size = 0.5) +
      ggtitle("UMAP - Cell Type Annotation")
p2 <- DimPlot(combined_seurat, reduction = "tsne",
              group.by = "cell_type", label = TRUE,
              label.size = 5, pt.size = 0.5) +
      ggtitle("tSNE - Cell Type Annotation")
print(p1 + p2)
p3 <- DimPlot(combined_seurat, reduction = "umap",
              group.by = "cell_type", label = F,
              label.size = 5, pt.size = 0.5) +
      ggtitle("UMAP - Cell Type Annotation")
p4 <- DimPlot(combined_seurat, reduction = "tsne",
              group.by = "cell_type", label = F,
              label.size = 5, pt.size = 0.5) +
      ggtitle("tSNE - Cell Type Annotation")
print(p3 + p4)
p5 <- DimPlot(combined_seurat, reduction = "umap",
              group.by = "cell_type", label = TRUE,
              label.size = 5, pt.size = 0.5) +
      ggtitle("UMAP - Cell Type Annotation") +
      theme(legend.position = "none")
p6 <- DimPlot(combined_seurat, reduction = "tsne",
              group.by = "cell_type", label = TRUE,
              label.size = 5, pt.size = 0.5) +
      ggtitle("tSNE - Cell Type Annotation") +
      theme(legend.position = "none")
print(p5 + p6)
dev.off()

cell_stats <- table(combined_seurat$sample, combined_seurat$condition)
write.csv(cell_stats, "02.sc_analyse/15_cell_count_stats.csv")
