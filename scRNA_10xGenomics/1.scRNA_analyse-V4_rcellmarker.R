# ============================================
# 单细胞RNA-seq数据分析流程
#mkdir 01.raw 02.sc_analyse 04.DEGs
#定义samples，condition
# ============================================

library(Seurat)
library(dplyr)
library(Matrix)
library(ggplot2)
library(patchwork)
library(DoubletFinder)
library(harmony)
library(clustree)

root_dir <- "/data/zhangyu/sc/01.raw"

samples <- c("sham_A68", "sham_A93", "sham_A95",
             "BRKT_1week_A72", "BRKT_1week_A74", "BRKT_1week_B8889",
             "BRKT_3months_A90", "BRKT_3months_A91", "BRKT_3months_A92")

cond_vec <- c("sham", "sham", "sham",
              "BRKT_1week", "BRKT_1week", "BRKT_1week",
              "BRKT_3months", "BRKT_3months", "BRKT_3months")

sample_info <- data.frame(sample_id = samples, condition = cond_vec,
                          stringsAsFactors = FALSE)

seurat_list <- list()

for (i in seq_len(nrow(sample_info))) {
  sample_id <- sample_info$sample_id[i]
  cond      <- sample_info$condition[i]
  data_dir  <- file.path(root_dir, sample_id, "filtered_feature_bc_matrix")

  counts <- Read10X(data.dir = data_dir)

  obj <- CreateSeuratObject(counts, project = sample_id,
                            min.cells = 3, min.features = 200)

  obj$sample    <- sample_id
  obj$condition <- cond
  obj$group     <- factor(cond, levels = c("sham", "BRKT_1week", "BRKT_3months"))

#Rat
  obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^Mt-")
  obj[["percent.rb"]] <- PercentageFeatureSet(obj, pattern = "^Rp[sl]")
#human
  obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")
  obj[["percent.rb"]] <- PercentageFeatureSet(obj, pattern = "^RP[SL]")
#mouse
  obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^mt-")
  obj[["percent.rb"]] <- PercentageFeatureSet(obj, pattern = "^Rp[sl]")
#common-unvalidate
  obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^[Mm][Tt]-")
  obj[["percent.rb"]] <- PercentageFeatureSet(obj, pattern = "^[Rr][Pp][SLsl]")

  obj <- subset(obj, subset = nFeature_RNA > 200 &
                              nFeature_RNA < 5000 &
                              nCount_RNA   < 25000 &
                              percent.mt   < 20)

  obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 10000)
  obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = 2000)
  obj <- ScaleData(obj, features = rownames(obj))
  obj <- RunPCA(obj, features = VariableFeatures(obj), npcs = 30)

  sweep_res   <- paramSweep_v3(obj, PCs = 1:20, sct = FALSE)
  sweep_stats <- summarizeSweep(sweep_res, GT = FALSE)
  bcmvn       <- find.pK(sweep_stats)
  pK_optimal  <- as.numeric(as.character(bcmvn$pK[which.max(bcmvn$BCmetric)]))

  nExp <- round(ncol(obj) * 0.075)

  obj <- doubletFinder_v3(obj, PCs = 1:20, pN = 0.25,
                          pK = pK_optimal, nExp = nExp,
                          reuse.pANN = FALSE, sct = FALSE)

  DF_col <- grep("DF.classifications", colnames(obj@meta.data), value = TRUE)
  obj$doublet_class <- obj@meta.data[[DF_col[length(DF_col)]]]

  seurat_list[[sample_id]] <- obj
}

combined_seurat <- merge(seurat_list[[1]], y = seurat_list[-1],
                         add.cell.ids = names(seurat_list),
                         project = "scRNAseq")
combined_seurat$group <- factor(combined_seurat$condition,
                                levels = c("sham","BRKT_1week","BRKT_3months"))

pdf("02.sc_analyse/01_QC_metrics.pdf", width = 14, height = 10)
print(VlnPlot(combined_seurat,
              features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.rb"),
              ncol = 2, group.by = "sample", pt.size = 0.1))
dev.off()

pdf("02.sc_analyse/02_QC_scatter.pdf", width = 12, height = 6)
p1 <- FeatureScatter(combined_seurat, "nCount_RNA", "nFeature_RNA",
                     group.by = "sample", pt.size = 0.5)
p2 <- FeatureScatter(combined_seurat, "nCount_RNA", "percent.mt",
                     group.by = "sample", pt.size = 0.5)
print(p1 + p2)
dev.off()

pdf("02.sc_analyse/03_doublet_finder_results.pdf", width = 14, height = 10)
combined_seurat <- NormalizeData(combined_seurat)
combined_seurat <- FindVariableFeatures(combined_seurat, nfeatures = 2000)
combined_seurat <- ScaleData(combined_seurat)
combined_seurat <- RunPCA(combined_seurat, npcs = 30)
combined_seurat <- RunUMAP(combined_seurat, reduction = "pca", dims = 1:20)

p1 <- DimPlot(combined_seurat, reduction = "umap",
              group.by = "doublet_class", pt.size = 0.5) +
      ggtitle("Doublet Distribution on UMAP")

doublet_df <- as.data.frame(prop.table(
  table(combined_seurat$sample, combined_seurat$doublet_class), margin = 1))
colnames(doublet_df) <- c("Sample", "Doublet_Status", "Proportion")

p2 <- ggplot(doublet_df, aes(Sample, Proportion, fill = Doublet_Status)) +
      geom_bar(stat = "identity", position = "stack") +
      scale_y_continuous(labels = scales::percent) +
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
      labs(title = "Doublet Proportion by Sample", y = "Proportion")

p3 <- VlnPlot(combined_seurat,
              features = c("nCount_RNA", "nFeature_RNA", "percent.mt"),
              group.by = "doublet_class", pt.size = 0.1, ncol = 3)

print(p1); print(p2); print(p3)
dev.off()

combined_seurat <- subset(combined_seurat, subset = doublet_class == "Singlet")
cat("Remaining cells:", ncol(combined_seurat), "\n")

combined_seurat <- NormalizeData(combined_seurat)
combined_seurat <- FindVariableFeatures(combined_seurat, nfeatures = 2000)

pdf("02.sc_analyse/04_highly_variable_genes.pdf", width = 10, height = 6)
top10  <- head(VariableFeatures(combined_seurat), 10)
plot1  <- VariableFeaturePlot(combined_seurat)
plot2  <- LabelPoints(plot1, points = top10, repel = TRUE)
print(plot1 + plot2)
dev.off()

combined_seurat <- ScaleData(combined_seurat,
                             #features = rownames(combined_seurat),
                             features = VariableFeatures(combined_seurat),
                             vars.to.regress = c("nCount_RNA", "percent.mt"))
combined_seurat <- RunPCA(combined_seurat,
                          features = VariableFeatures(combined_seurat), npcs = 50)

pdf("02.sc_analyse/05_PCA_results.pdf", width = 14, height = 10)
print(ElbowPlot(combined_seurat, ndims = 50))
print(DimPlot(combined_seurat, reduction = "pca", group.by = "sample"))
print(DimPlot(combined_seurat, reduction = "pca", group.by = "condition"))
print(DimHeatmap(combined_seurat, dims = 1:2, cells = 500, balanced = TRUE))
dev.off()

combined_seurat <- RunHarmony(combined_seurat,
                              group.by.vars = "sample", max_iter = 20)

pdf("02.sc_analyse/06_batch_correction.pdf", width = 14, height = 8)
p1 <- DimPlot(combined_seurat, reduction = "pca",
              group.by = "sample", pt.size = 0.5) +
      ggtitle("Before Harmony (PCA)")
p2 <- DimPlot(combined_seurat, reduction = "harmony",
              group.by = "sample", pt.size = 0.5) +
      ggtitle("After Harmony")
print(p1 + p2)
dev.off()

combined_seurat <- FindNeighbors(combined_seurat, reduction = "harmony", dims = 1:30)

for (res in c(0.2, 0.4, 0.6, 0.8, 1.0)) {
  combined_seurat <- FindClusters(combined_seurat, resolution = res,
                                  cluster.name = paste0("RNA_snn_res.", res))
}

pdf("02.sc_analyse/07_clustree_publication.pdf",
    width = 12, height = 9, paper = "a4r", bg = "white", colormodel = "cmyk")
p <- clustree(combined_seurat, prefix = "RNA_snn_res.",
              node_colour = "sc3_stability",
              node_size_range = c(5, 15), edge_arrow = TRUE) +
     scale_color_gradient(low = "blue", high = "red") +
     labs(title = "Clustering Resolution Tree",
          x = "Resolution Parameter", y = "Cluster Identity") +
     theme_classic() +
     theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 18),
           axis.title = element_text(size = 14),
           axis.text  = element_text(size = 12),
           legend.title = element_text(size = 12),
           legend.text  = element_text(size = 10))
print(p)
dev.off()

Idents(combined_seurat) <- "RNA_snn_res.0.6"

combined_seurat <- RunUMAP(combined_seurat, reduction = "harmony", dims = 1:30)
combined_seurat <- RunTSNE(combined_seurat, reduction = "harmony", dims = 1:30)

saveRDS(combined_seurat, "scRNA_seurat_v1.rds")#reAnno cell

#分组顺序调整
combined_seurat$condition <- factor(
  combined_seurat$condition,
  levels = c("sham", "BRKT_1week", "BRKT_3months")
)

combined_seurat$sample <- factor(
  combined_seurat$sample,
  levels = c("sham_A68", "sham_A93", "sham_A95",
             "BRKT_1week_A72", "BRKT_1week_A74", "BRKT_1week_B8889",
             "BRKT_3months_A90", "BRKT_3months_A91", "BRKT_3months_A92")
)
pdf("02.sc_analyse/08_clustering_visualization.pdf", width = 16, height = 12)
p1 <- DimPlot(combined_seurat, reduction = "umap", label = TRUE,
              label.size = 6, pt.size = 0.5) + ggtitle("UMAP - Clusters")
p2 <- DimPlot(combined_seurat, reduction = "umap",
              group.by = "condition", pt.size = 0.5) + ggtitle("UMAP - Condition")
p3 <- DimPlot(combined_seurat, reduction = "umap",
              group.by = "sample", pt.size = 0.5) + ggtitle("UMAP - Sample")
p4 <- DimPlot(combined_seurat, reduction = "tsne", label = TRUE,
              label.size = 6, pt.size = 0.5) + ggtitle("tSNE - Clusters")
print(p1 + p2 + p3 + p4 + plot_layout(ncol = 2))
dev.off()

pdf("02.sc_analyse/09_clustering_resolutions.pdf", width = 18, height = 12)
res_list <- c("RNA_snn_res.0.2", "RNA_snn_res.0.4",
              "RNA_snn_res.0.6", "RNA_snn_res.0.8", "RNA_snn_res.1")
plots <- lapply(res_list, function(r) {
  DimPlot(combined_seurat, reduction = "umap", group.by = r,
          label = TRUE, label.size = 5, pt.size = 0.3) +
    ggtitle(paste("Resolution =", gsub("RNA_snn_res.", "", r)))
})
print(wrap_plots(plots, ncol = 3))
dev.off()

markers <- FindAllMarkers(combined_seurat, only.pos = TRUE,
                          min.pct = 0.25, logfc.threshold = 0.25)
write.csv(markers, "02.sc_analyse/10_cluster_markers.csv", row.names = FALSE)

top5_markers <- markers %>% group_by(cluster) %>%
                slice_max(n = 5, order_by = avg_log2FC)

pdf("02.sc_analyse/11_marker_genes_heatmap_top5.pdf", width = 16, height = 14)
print(DoHeatmap(combined_seurat, features = top5_markers$gene,
                group.by = "RNA_snn_res.0.6", size = 3) +
      theme(axis.text.y = element_text(size = 8)))
dev.off()

pdf("02.sc_analyse/12_marker_genes_bubble.pdf", width = 16, height = 12)
print(DotPlot(combined_seurat, features = unique(top5_markers$gene),
              group.by = "RNA_snn_res.0.6") +
      theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8)) +
      ggtitle("Top 5 Marker Genes per Cluster"))
dev.off()

#rcellmarker: support human、mouse and rat 
#library(devtools)
#install_github("guokai8/rcellmarker")

library(rcellmarker)
library(writexl)
marker_list <- split(markers$gene, markers$cluster)

#human、mouse、rat
rcell_res <- lapply(names(marker_list), function(cl) {
  genes <- marker_list[[cl]]
  res <- cells(genes, species = "rat", keytype = "SYMBOL")
  res_df <- as.data.frame(res)
  res_df$cluster <- cl
  res_df
})
rcell_res <- do.call(rbind, rcell_res)

rcell_res <- rcell_res %>%
  mutate(
    Overlap_Ratio = Significant / Annotated,
    Score = Overlap_Ratio * log10(Padj)
  )

top1 <- rcell_res %>%
  group_by(cluster) %>%
  arrange(Score, desc(Significant)) %>%
  slice_head(n = 1) %>%
  select(cluster, cellType, Annotated, Significant, Overlap_Ratio, Padj, Score)

print(top1)

combined_seurat$cell_type <- top1$cellType[
  match(as.character(combined_seurat$RNA_snn_res.0.6), top1$cluster)
]

write_xlsx(top1, "02.sc_analyse/13_cell_anno_top1.xlsx")
write_xlsx(rcell_res, "02.sc_analyse/13_cell_anno_rcellmarker.xlsx")

#correct cell anno
library(readxl)
top1_correct <- read_excel("02.sc_analyse/13_cell_anno_top1_correct.xlsx")
top1_correct$cluster <- as.character(top1_correct$cluster)

combined_seurat$cell_type <- top1_correct$cellType[
  match(as.character(combined_seurat$RNA_snn_res.0.6), top1_correct$cluster)
]

table(combined_seurat$cell_type, useNA = "ifany")
saveRDS(combined_seurat, "scRNA_seurat_v3_cell_type_rcellmarker.rds")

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
p7 <- DimPlot(combined_seurat, reduction = "umap",
              group.by = "condition", label = F,
              label.size = 5, pt.size = 0.5) +
      ggtitle("UMAP - Cell Type Annotation")
p8 <- DimPlot(combined_seurat, reduction = "tsne",
              group.by = "condition", label = F,
              label.size = 5, pt.size = 0.5) +
      ggtitle("tSNE - Cell Type Annotation")
print(p7 + p8)
dev.off()

library(ggsci)
cols <- pal_npg()(length(unique(combined_seurat$cell_type)))
names(cols) <- sort(unique(combined_seurat$cell_type))

pdf("02.sc_analyse/14_cell_type_annotation_changecolor.pdf", width = 20, height = 10)
p9 <- DimPlot(combined_seurat, reduction = "umap",
              group.by = "cell_type", cols = cols, label = TRUE,
              label.size = 5, pt.size = 0.5) +
      ggtitle("UMAP - Cell Type Annotation") +
      theme(legend.position = "none")
p10 <- DimPlot(combined_seurat, reduction = "tsne",
              group.by = "cell_type", cols = cols, label = TRUE,
              label.size = 5, pt.size = 0.5) +
      ggtitle("tSNE - Cell Type Annotation") +
      theme(legend.position = "none")
print(p9 + p10)
dev.off()

cell_stats <- table(combined_seurat$sample, combined_seurat$condition)
write.csv(cell_stats, "02.sc_analyse/15_cell_count_stats.csv")
library(Seurat)
library(dplyr)
library(tidyr)
#combined_seurat <- readRDS("scRNA_seurat_v3_cell_type_rcellmarker.rds")
meta_data <- combined_seurat@meta.data

table_data <- meta_data %>%
  group_by(condition, cell_type) %>%
  summarise(Count = n(), .groups = 'drop') %>%
  group_by(condition) %>%
  mutate(Percentage = Count / sum(Count) * 100) %>%
  ungroup()

count_table <- table_data %>%
  select(condition, cell_type, Count) %>%
  pivot_wider(names_from = condition, values_from = Count, values_fill = 0)

percent_table <- table_data %>%
  select(condition, cell_type, Percentage) %>%
  pivot_wider(names_from = condition, values_from = Percentage, values_fill = 0)

percent_table_formatted <- percent_table %>%
  mutate(across(-cell_type, ~ paste0(round(., 2), "%")))

print(percent_table_formatted)
write.csv(count_table, "02.sc_analyse/15_2.Cell_Count_Table.csv", row.names = FALSE)
write.csv(percent_table_formatted, "02.sc_analyse/15_3.Cell_Percentage_Table.csv", row.names = FALSE)

sink("02.sc_analyse/16_session_info.txt")
print(sessionInfo())
sink()