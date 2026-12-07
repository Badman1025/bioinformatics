library(Seurat)
library(ggplot2)
library(patchwork)
library(dplyr)

##修改路径，文件名
base <- "~/纯生信/GSE267960_RAW"

# ========== 1. 读取数据 ==========
obj1 <- Load10X_Spatial(
  data.dir = file.path(base, "GSM8282531_S20-12254-L9/S20-12254-L9"),
  filename = "filtered_feature_bc_matrix.h5",
  assay = "Spatial",
  slice = "S20_12254_L9"
)

obj2 <- Load10X_Spatial(
  data.dir = file.path(base, "GSM8282532_S21-19188-1/S21-19188-1"),
  filename = "filtered_feature_bc_matrix.h5",
  assay = "Spatial",
  slice = "S21_19188_1"
)

obj1$sample <- "S20-12254-L9"
obj2$sample <- "S21-19188-1"

st <- merge(obj1, obj2)


pdf("GSE267960_analysis_figures.pdf", width = 10, height = 8)

cat("=== Figure 1: Data overview ===\n")
print(st)

# ---- Figure 2: QC violin plots ----
st[["percent.mt"]] <- PercentageFeatureSet(st, pattern = "^MT-")

p1 <- VlnPlot(st, features = "nCount_Spatial", group.by = "sample", pt.size = 0.1) + ggtitle("nCount")
p2 <- VlnPlot(st, features = "nFeature_Spatial", group.by = "sample", pt.size = 0.1) + ggtitle("nFeature")
p3 <- VlnPlot(st, features = "percent.mt", group.by = "sample", pt.size = 0.1) + ggtitle("percent.mt")
print(p1)
print(p2)
print(p3)

# ---- Figure 3: QC 过滤 ----
st_filtered <- subset(st,
  subset = nFeature_Spatial > 200 &
           nCount_Spatial > 500 &
           percent.mt < 25)

cat("Before QC:", ncol(st), "spots\n")
cat("After QC:", ncol(st_filtered), "spots\n")

print(VlnPlot(st_filtered, features = "nCount_Spatial", group.by = "sample", pt.size = 0.1) + ggtitle("nCount after QC"))

# ---- Figure 4: SCTransform ----
st_filtered <- SCTransform(st_filtered, assay = "Spatial", verbose = FALSE)

# 确保 variable features 被设置（修复报错的关键）
if (length(VariableFeatures(st_filtered, assay = "SCT")) == 0) {
  st_filtered <- FindVariableFeatures(st_filtered, assay = "SCT", nfeatures = 3000)
}

# ---- Figure 5: PCA ----
st_filtered <- RunPCA(
  st_filtered,
  assay = "SCT",
  features = VariableFeatures(st_filtered, assay = "SCT")
)
print(ElbowPlot(st_filtered, ndims = 30) + ggtitle("PCA ElbowPlot"))

# ---- Figure 6: UMAP ----
st_filtered <- RunUMAP(st_filtered, dims = 1:20)
st_filtered <- FindNeighbors(st_filtered, dims = 1:20)
st_filtered <- FindClusters(st_filtered, resolution = 0.5)

print(DimPlot(st_filtered, reduction = "umap", group.by = "seurat_clusters", label = TRUE) + ggtitle("UMAP by Cluster"))
print(DimPlot(st_filtered, reduction = "umap", group.by = "sample", label = TRUE) + ggtitle("UMAP by Sample"))

# ---- Figure 7: 空间聚类图 ----
print(SpatialDimPlot(st_filtered, images = "S20_12254_L9", label = TRUE, pt.size.factor = 1.5) + ggtitle("S20 Cluster"))
print(SpatialDimPlot(st_filtered, images = "S21_19188_1", label = TRUE, pt.size.factor = 1.5) + ggtitle("S21 Cluster"))

# ---- Figure 8: nCount 空间分布 ----
print(SpatialFeaturePlot(st_filtered, features = "nCount_Spatial", images = "S20_12254_L9", pt.size.factor = 1.5) + ggtitle("S20 nCount"))
print(SpatialFeaturePlot(st_filtered, features = "nCount_Spatial", images = "S21_19188_1", pt.size.factor = 1.5) + ggtitle("S21 nCount"))

# ---- Figure 9: 耐药/肿瘤相关基因空间热图 ----
genes_interest <- c("EGFR", "MKI67", "COL1A1", "VEGFA", "PTPRC", "EPCAM", "CD274", "FOXP3")
for (g in genes_interest) {
  if (g %in% rownames(st_filtered)) {
    print(SpatialFeaturePlot(st_filtered, features = g,
                             images = "S20_12254_L9", pt.size.factor = 1.5) + ggtitle(paste("S20 -", g)))
    print(SpatialFeaturePlot(st_filtered, features = g,
                             images = "S21_19188_1", pt.size.factor = 1.5) + ggtitle(paste("S21 -", g)))
  }
}

# ---- Figure 10: Marker genes ----
markers <- FindAllMarkers(st_filtered, assay = "SCT", only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
write.csv(markers, file = "markers.csv", row.names = TRUE)
top10 <- markers %>% group_by(cluster) %>% top_n(10, avg_log2FC)

print(DotPlot(st_filtered, features = unique(top10$gene)[1:30], assay = "SCT") +
      RotatedAxis() + ggtitle("Top Marker Genes by Cluster"))

# ---- Figure 11: 区域注释辅助 ----
print(FeaturePlot(st_filtered, features = c("EPCAM", "COL1A1", "PTPRC", "VEGFA"),
                  reduction = "umap", ncol = 2) + ggtitle("Region Annotation Genes"))

dev.off()
saveRDS(st_filtered, file = "st_data.rds")
cat("Done! PDF saved: GSE267960_analysis_figures.pdf\n")