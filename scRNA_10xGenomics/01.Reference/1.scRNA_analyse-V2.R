Single-cell RNA-seq data analysis pipeline

#主要进行两分组分析，附带SingleR和手动细胞注释，先整合再分析，可用
#mkdir 01.raw 02.sc_analyse 04.DEGs
#define samples and condition
# ============================================read h5 files
/data/zhangyu/Myocardial_Infarction/01.raw
├── AMI_1
│   └── GSM8352052_MA9_filtered_feature_bc_matrix.h5
├── AMI_2
│   └── GSM8352054_MA11_filtered_feature_bc_matrix.h5
├── AMI_3
│   └── GSM8352057_MA19_filtered_feature_bc_matrix.h5
# ============================================

library(Seurat)
library(dplyr)
library(Matrix)
library(ggplot2)
library(patchwork)
library(DoubletFinder)
library(harmony)
library(DropletUtils) 
library(hdf5r)

samples <- c("Ctrl_1", "Ctrl_2", "Ctrl_3", "Ctrl_4", "Ctrl_5", "Ctrl_6", "Ctrl_7", 
             "AMI_1", "AMI_2", "AMI_3", "AMI_4", "AMI_5")
condition <- c("Control", "Control", "Control", "Control", "Control", "Control", "Control", 
               "Acute_Myocardial_Infarction", "Acute_Myocardial_Infarction", 
               "Acute_Myocardial_Infarction", "Acute_Myocardial_Infarction", 
               "Acute_Myocardial_Infarction")

sample_info <- data.frame(
  sample_id = samples,
  condition = condition,
  stringsAsFactors = FALSE
)

seurat_list <- list()

for (i in 1:nrow(sample_info)) {
  sample_id <- sample_info$sample_id[i]
  condition <- sample_info$condition[i]
  
  h5_file <- list.files(path = file.path("01.raw", sample_id), 
                        pattern = "\\.h5$", 
                        full.names = TRUE)
  
  data <- Read10X_h5(filename = h5_file[1])
  
  if (is.list(data)) {
    if ("Gene Expression" %in% names(data)) {
      counts <- data[["Gene Expression"]]
    } else {
      counts <- data[[1]]
    }
  } else {
    counts <- data
  }
  
  seurat_obj <- CreateSeuratObject(
    counts = counts,
    project = sample_id,
    min.cells = 3,
    min.features = 200
  )
  
  seurat_obj$sample <- sample_id
  seurat_obj$condition <- condition
  seurat_obj$group <- factor(condition, levels = c("Control", "Acute_Myocardial_Infarction"))
  
  seurat_list[[sample_id]] <- seurat_obj
  
  cat(paste("Processed:", sample_id, "-", condition, "- Cells:", ncol(seurat_obj), "\n"))
}

combined_seurat <- merge(
  seurat_list[[1]],
  y = seurat_list[-1],
  add.cell.ids = names(seurat_list),
  project = "scRNAseq"
)

print(combined_seurat)

# ============================================barcode
2 groups: /data/01.raw
├── Ctrl_1
│   ├── barcodes.tsv.gz
│   ├── features.tsv.gz
│   └── matrix.mtx.gz
├── Ctrl_2
│   ├── barcodes.tsv.gz
│   ├── features.tsv.gz
│   └── matrix.mtx.gz
==============================================

library(Seurat)
library(dplyr)
library(Matrix)
library(ggplot2)
library(patchwork)
library(DoubletFinder)
library(harmony)

# 1. 读取数据并创建Seurat对象
samples <- c("Ctrl_1", "Ctrl_2", "Ctrl_3", "Isc_1", "Isc_2", "Isc_3")
condition <- c("Control", "Control", "Control", "Ischemia", "Ischemia", "Ischemia")

sample_info <- data.frame(
  sample_id = samples,
  condition = condition,
  stringsAsFactors = FALSE
)

seurat_list <- list()

for (i in 1:nrow(sample_info)) {
  sample_id <- sample_info$sample_id[i]
  condition <- sample_info$condition[i]
  
  data_dir <- file.path("01.raw", sample_id)
  counts <- Read10X(data.dir = data_dir)
  
  seurat_obj <- CreateSeuratObject(
    counts = counts,
    project = sample_id,
    min.cells = 3,
    min.features = 200
  )
  
  seurat_obj$sample <- sample_id
  seurat_obj$condition <- condition
  seurat_obj$group <- factor(condition, levels = c("Control", "Ischemia"))

  seurat_list[[sample_id]] <- seurat_obj
}

combined_seurat <- merge(
  seurat_list[[1]],
  y = seurat_list[-1],
  add.cell.ids = names(seurat_list),
  project = "scRNAseq"
)
####################################################01.raw里的样本套filtered_feature_bc_matrix文件夹
/data/zhangyu/sc/01.raw
├── BRKT_1week_A72
│   └── filtered_feature_bc_matrix
│       ├── barcodes.tsv.gz
│       ├── features.tsv.gz
│       └── matrix.mtx.gz
├── BRKT_1week_A74
│   └── filtered_feature_bc_matrix
│       ├── barcodes.tsv.gz
│       ├── features.tsv.gz
│       └── matrix.mtx.gz
#######################################################
library(Seurat)
library(dplyr)
library(Matrix)
library(ggplot2)
library(patchwork)
library(DoubletFinder)
library(harmony)
root_dir <- "/data/zhangyu/sc/01.raw"

samples <- c("sham_A68", "sham_A93", "sham_A95",
             "BRKT_1week_A72", "BRKT_1week_A74", "BRKT_1week_B8889",
             "BRKT_3months_A90", "BRKT_3months_A91", "BRKT_3months_A92")

cond_vec <- c("sham", "sham", "sham",
              "BRKT_1week", "BRKT_1week", "BRKT_1week",
              "BRKT_3months", "BRKT_3months", "BRKT_3months")

sample_info <- data.frame(
  sample_id = samples,
  condition = cond_vec,
  stringsAsFactors = FALSE
)

seurat_list <- list()

for (i in seq_len(nrow(sample_info))) {
  sample_id <- sample_info$sample_id[i]
  cond      <- sample_info$condition[i]
  data_dir  <- file.path(root_dir, sample_id, "filtered_feature_bc_matrix")

  counts <- Read10X(data.dir = data_dir)

  seurat_obj <- CreateSeuratObject(
    counts       = counts,
    project      = sample_id,
    min.cells    = 3,
    min.features = 200
  )

  seurat_obj$sample    <- sample_id
  seurat_obj$condition <- cond
  seurat_obj$group     <- factor(cond, levels = c("sham", "BRKT_1week", "BRKT_3months"))

  seurat_list[[sample_id]] <- seurat_obj
}

combined_seurat <- merge(
  seurat_list[[1]],
  y = seurat_list[-1],
  add.cell.ids = names(seurat_list),
  project = "scRNAseq"
)
#############################################

# 2. 质控 (QC)
# 计算线粒体基因比例
combined_seurat[["percent.mt"]] <- PercentageFeatureSet(
  combined_seurat, 
  pattern = "^MT-"
)
# 计算核糖体基因比例
combined_seurat[["percent.rb"]] <- PercentageFeatureSet(
  combined_seurat, 
  pattern = "^RP[SL]"
)

pdf("02.sc_analyse/01_QC_metrics.pdf", width = 14, height = 10)
VlnPlot(
  combined_seurat,
  features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.rb"),
  ncol = 2,
  group.by = "sample",
  pt.size = 0.1
)
dev.off()

pdf("02.sc_analyse/02_QC_scatter.pdf", width = 12, height = 6)
p1 <- FeatureScatter(
  combined_seurat,
  feature1 = "nCount_RNA",
  feature2 = "nFeature_RNA",
  group.by = "sample",
  pt.size = 0.5
)
p2 <- FeatureScatter(
  combined_seurat,
  feature1 = "nCount_RNA",
  feature2 = "percent.mt",
  group.by = "sample",
  pt.size = 0.5
)
p1 + p2
dev.off()

# 3. 过滤低质量细胞
combined_seurat <- subset(
  combined_seurat,
  subset = nFeature_RNA > 200 & 
           nFeature_RNA < 5000 & 
           percent.mt < 20 & 
           nCount_RNA < 25000
)

pdf("02.sc_analyse/03_QC_after_filter.pdf", width = 14, height = 10)# 过滤后QC图
VlnPlot(
  combined_seurat,
  features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.rb"),
  ncol = 2,
  group.by = "sample",
  pt.size = 0.1
)
dev.off()

# 4. 数据标准化，并DoubletFinder去除双细胞
combined_seurat <- NormalizeData(
  combined_seurat,
  normalization.method = "LogNormalize",
  scale.factor = 10000
)

combined_seurat <- FindVariableFeatures(
  combined_seurat,
  selection.method = "vst",
  nfeatures = 2000
)

combined_seurat <- ScaleData(
  combined_seurat,
  features = rownames(combined_seurat)
)

combined_seurat <- RunPCA(
  combined_seurat,
  features = VariableFeatures(combined_seurat),
  npcs = 30
)

# 5. DoubletFinder去除双细胞
pca_embed <- Embeddings(combined_seurat, reduction = "pca")
sweep_res <- paramSweep_v3(combined_seurat, PCs = 1:20, sct = FALSE)
sweep_stats <- summarizeSweep(sweep_res, GT = FALSE)
bcmvn <- find.pK(sweep_stats)
pK_optimal <- as.numeric(as.character(bcmvn$pK[which.max(bcmvn$BCmetric)]))# 选择最优pK

# 估计双细胞比例（根据10X Chromium经验值，通常为1-8%）
n_cells <- ncol(combined_seurat)
doublet_rate <- 0.075  # 7.5% 基于10X v3试剂盒的估算
n_doublets <- round(n_cells * doublet_rate)#计算预期双细胞数

# 运行DoubletFinder
combined_seurat <- doubletFinder_v3(
  combined_seurat,
  PCs = 1:20,
  pN = 0.25,
  pK = pK_optimal,
  nExp = n_doublets,
  reuse.pANN = FALSE
)

# 识别双细胞列名
pANN_col <- grep("pANN", colnames(combined_seurat@meta.data), value = TRUE)
DF_col <- grep("DF.class", colnames(combined_seurat@meta.data), value = TRUE)
# 如果找到多个DF.class列，选择最新的
if (length(DF_col) > 1) {
  DF_col <- DF_col[length(DF_col)]
}

pdf("02.sc_analyse/04_doublet_finder_results.pdf", width = 14, height = 10) # 双细胞分布
# 双细胞在UMAP上的分布（先做临时UMAP用于可视化）
combined_seurat_temp <- RunUMAP(combined_seurat, reduction = "pca", dims = 1:20)
p1 <- DimPlot(
  combined_seurat_temp,
  reduction = "umap",
  group.by = DF_col,
  pt.size = 0.5
) + ggtitle("Doublet Distribution on UMAP")

# 双细胞在各样本中的比例
doublet_counts <- table(combined_seurat$sample, combined_seurat@meta.data[, DF_col])
doublet_prop <- prop.table(doublet_counts, margin = 1)
doublet_df <- as.data.frame(doublet_prop)
colnames(doublet_df) <- c("Sample", "Doublet_Status", "Proportion")

p2 <- ggplot(doublet_df, aes(x = Sample, y = Proportion, fill = Doublet_Status)) +
  geom_bar(stat = "identity", position = "stack") +
  scale_y_continuous(labels = scales::percent) +
  theme_minimal() +
  labs(title = "Doublet Proportion by Sample", y = "Proportion") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# 双细胞特征分布
p3 <- VlnPlot(
  combined_seurat,
  features = c("nCount_RNA", "nFeature_RNA", "percent.mt"),
  group.by = DF_col,
  pt.size = 0.1,
  ncol = 3
)

print(p1)
print(p2)
print(p3)
dev.off()

# 移除双细胞
grep("doublet|DF|Singlet|Doublet", colnames(combined_seurat@meta.data), value = TRUE, ignore.case = TRUE)
combined_seurat <- subset(combined_seurat, 
                          subset = DF.classifications_0.25_0.01_5698 == "Singlet")
print(paste("剩余细胞数:", ncol(combined_seurat)))#75970-70272

# 6. 重新进行标准化和归一化（去除双细胞后）
combined_seurat <- NormalizeData(
  combined_seurat,
  normalization.method = "LogNormalize",
  scale.factor = 10000
)

combined_seurat <- FindVariableFeatures(
  combined_seurat,
  selection.method = "vst",
  nfeatures = 2000
)

pdf("02.sc_analyse/05_highly_variable_genes.pdf", width = 10, height = 6)
top10 <- head(VariableFeatures(combined_seurat), 10)
plot1 <- VariableFeaturePlot(combined_seurat)
plot2 <- LabelPoints(plot1, points = top10, repel = TRUE)
plot1 + plot2
dev.off()

# 数据缩放
all_genes <- rownames(combined_seurat)
combined_seurat <- ScaleData(
  combined_seurat,
  features = all_genes,
  vars.to.regress = c("nCount_RNA", "percent.mt")
)

combined_seurat <- RunPCA(
  combined_seurat,
  features = VariableFeatures(combined_seurat),
  npcs = 50
)

pdf("02.sc_analyse/06_PCA_results.pdf", width = 14, height = 10)
print(ElbowPlot(combined_seurat, ndims = 50))
print(DimPlot(combined_seurat, reduction = "pca", group.by = "sample"))
print(DimPlot(combined_seurat, reduction = "pca", group.by = "condition"))
print(DimHeatmap(combined_seurat, dims = 1:2, cells = 500, balanced = TRUE))
dev.off()

# 8. 批次效应校正 (Harmony)
combined_seurat <- RunHarmony(
  combined_seurat,
  group.by.vars = "sample",
  max_iter = 20
)

pdf("02.sc_analyse/07_batch_correction.pdf", width = 14, height = 8)
p1 <- DimPlot(
  combined_seurat,
  reduction = "pca",
  group.by = "sample",
  pt.size = 0.5
) + ggtitle("Before Harmony (PCA)")

p2 <- DimPlot(
  combined_seurat,
  reduction = "harmony",
  group.by = "sample",
  pt.size = 0.5
) + ggtitle("After Harmony")

p1 + p2
dev.off()

# 9. 聚类分析
combined_seurat <- FindNeighbors(
  combined_seurat,
  reduction = "harmony",
  dims = 1:30
)

resolutions <- c(0.2, 0.4, 0.6, 0.8, 1.0)

for (res in resolutions) {
  combined_seurat <- FindClusters(
    combined_seurat,
    resolution = res,
    cluster.name = paste0("RNA_snn_res.", res)
  )
}
#可视化
library(clustree)
library(ggplot2)

p <- clustree(
  combined_seurat, 
  prefix = "RNA_snn_res.",
  node_colour = "sc3_stability",
  node_size_range = c(5, 15),
  edge_arrow = TRUE
) +
  scale_color_gradient(low = "blue", high = "red") +
  labs(
    title = "Clustering Resolution Tree",
    x = "Resolution Parameter",
    y = "Cluster Identity"
  ) +
  theme_classic() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 18),
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12),
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 10)
  )

pdf("02.sc_analyse/07_2_clustree_publication.pdf", 
    width = 12, 
    height = 9,
    paper = "a4r",
    bg = "white",
    colormodel = "cmyk")
print(p)
dev.off()

#######################
Idents(combined_seurat) <- "RNA_snn_res.0.6"

# 10. UMAP/tSNE降维可视化
combined_seurat <- RunUMAP(
  combined_seurat,
  reduction = "harmony",
  dims = 1:30
)

combined_seurat <- RunTSNE(
  combined_seurat,
  reduction = "harmony",
  dims = 1:30
)

saveRDS(combined_seurat, "scRNA_seurat_v1.rds")

pdf("02.sc_analyse/08_clustering_visualization.pdf", width = 16, height = 12)
p1 <- DimPlot(
  combined_seurat,
  reduction = "umap",
  label = TRUE,
  label.size = 6,
  pt.size = 0.5
) + ggtitle("UMAP - Clusters")

p2 <- DimPlot(
  combined_seurat,
  reduction = "umap",
  group.by = "condition",
  pt.size = 0.5
) + ggtitle("UMAP - Condition")

p3 <- DimPlot(
  combined_seurat,
  reduction = "umap",
  group.by = "sample",
  pt.size = 0.5
) + ggtitle("UMAP - Sample")

p4 <- DimPlot(
  combined_seurat,
  reduction = "tsne",
  label = TRUE,
  label.size = 6,
  pt.size = 0.5
) + ggtitle("tSNE - Clusters")

p1 + p2 + p3 + p4 + plot_layout(ncol = 2)
dev.off()

pdf("02.sc_analyse/09_clustering_resolutions.pdf", width = 18, height = 12)
res_list <- c("RNA_snn_res.0.2", "RNA_snn_res.0.4", 
              "RNA_snn_res.0.6", "RNA_snn_res.0.8", "RNA_snn_res.1")
plots <- list()
for (i in 1:length(res_list)) {
  plots[[i]] <- DimPlot(
    combined_seurat,
    reduction = "umap",
    group.by = res_list[i],
    label = TRUE,
    label.size = 5,
    pt.size = 0.3
  ) + ggtitle(paste("Resolution =", gsub("RNA_snn_res.", "", res_list[i])))
}
wrap_plots(plots, ncol = 3)
dev.off()

# 11. 标记基因鉴定
markers <- FindAllMarkers(
  combined_seurat,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25
)
write.csv(markers, "02.sc_analyse/10_cluster_markers.csv", row.names = FALSE)

top5_markers <- markers %>%
  group_by(cluster) %>%
  slice_max(n = 5, order_by = avg_log2FC)

pdf("02.sc_analyse/11_marker_genes_heatmap_top5.pdf", width = 16, height = 14)
DoHeatmap(
  combined_seurat,
  features = top5_markers$gene,
  group.by = "RNA_snn_res.0.6",
  size = 3
) + theme(axis.text.y = element_text(size = 8))
dev.off()

pdf("02.sc_analyse/12_marker_genes_bubble.pdf", width = 16, height = 12)
DotPlot(
  combined_seurat,
  features = unique(top5_markers$gene),
  group.by = "RNA_snn_res.0.6"
) + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8)) +
  ggtitle("Top 5 Marker Genes per Cluster")
dev.off()

# 12. 细胞类型注释 - SingleR
library(SingleR)
library(SingleCellExperiment)
library(SummarizedExperiment)
library(Matrix)
library(celldex)
library(scrapper)
expr_matrix <- GetAssayData(combined_seurat, assay = "RNA", slot = "data")

# 12.2 下载和使用参考数据库
# 方法1: 使用Human Primary Cell Atlas (HPCA)
hpca_data <- celldex::HumanPrimaryCellAtlasData()
# 方法2: 使用Blueprint + Encode数据库（备选）
# blueprint_data <- celldex::BlueprintEncodeData()

# 12.3 运行SingleR注释
singleR_results <- SingleR(
  test = expr_matrix,
  ref = hpca_data,
  labels = hpca_data$label.main,
  de.method = "wilcox",
  aggr.ref = FALSE
)

celltype = data.frame(ClusterID = rownames(singleR_results), 
                      celltype = singleR_results$labels, 
                      stringsAsFactors = F)
write.csv(celltype, "02.sc_analyse/13_cell_anno_SingleR.csv")
pdf("02.sc_analyse/14_anno_score_plots.pdf")
plotScoreHeatmap(singleR_results)
dev.off()

# 12.4 将SingleR结果添加到Seurat对象
combined_seurat$cell_type_singleR <- singleR_results$labels
saveRDS(combined_seurat, "scRNA_seurat_v2_celltype_singleR.rds")

pdf("02.sc_analyse/15_cell_annotation_singleR.pdf", width = 20, height = 10)
p1 <- DimPlot(
  combined_seurat,
  reduction = "umap",
  group.by = "cell_type_singleR",
  label = TRUE,
  label.size = 5,
  pt.size = 0.5
) + ggtitle("UMAP - Cell Type Annotation")

p2 <- DimPlot(
  combined_seurat,
  reduction = "tsne",
  group.by = "cell_type_singleR",
  label = TRUE,
  label.size = 5,
  pt.size = 0.5
) + ggtitle("tSNE - Cell Type Annotation")

p1 + p2
dev.off()

stop("scRNAseq及自动注释分析已完成，停止运行") 
# 12. 细胞类型注释
n_clusters <- length(unique(combined_seurat$RNA_snn_res.0.6))
cluster_ids <- as.character(0:(n_clusters - 1))

cluster_annotation <- data.frame(
  cluster = cluster_ids,
  cell_type = c(
    "Fibro-adipogenic progenitor cell", "Fibro-adipogenic progenitor cell", "Muscle stem cell", "Endothelial cell",
    "Muscle progenitor cell", "Macrophage", "Endothelial cell", "T cell", "Fibro-adipogenic progenitor cell", "Pericyte", "Smooth muscle cell", "Fibro-adipogenic progenitor cell", "Neutrophil", "Natural killer cell", "Unknown", "Muscle stem cell", "Unknown", "Neutrophil", "Pericyte"
  )[1:n_clusters],
  stringsAsFactors = FALSE
)

combined_seurat$cell_type <- cluster_annotation$cell_type[
  match(combined_seurat$RNA_snn_res.0.6, cluster_annotation$cluster)
]

pdf("02.sc_analyse/16_cell_type_annotation.pdf", width = 20, height = 10)
p1 <- DimPlot(
  combined_seurat,
  reduction = "umap",
  group.by = "cell_type",
  label = TRUE,
  label.size = 5,
  pt.size = 0.5
) + ggtitle("UMAP - Cell Type Annotation")

p2 <- DimPlot(
  combined_seurat,
  reduction = "tsne",
  group.by = "cell_type",
  label = TRUE,
  label.size = 5,
  pt.size = 0.5
) + ggtitle("tSNE - Cell Type Annotation")

p1 + p2
dev.off()

saveRDS(combined_seurat, "scRNA_seurat_v3_celltype.rds")
cell_stats <- table(combined_seurat$sample, combined_seurat$condition)
write.csv(cell_stats, "02.sc_analyse/16_cell_count_stats.csv")

sink("02.sc_analyse/17_session_info.txt")
sessionInfo()
sink()
