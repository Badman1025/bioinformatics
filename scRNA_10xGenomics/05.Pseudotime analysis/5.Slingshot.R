suppressPackageStartupMessages({
  library(Seurat)
  library(slingshot)
  library(SingleCellExperiment)
  library(tidyverse)
  library(scater) 
  library(patchwork)
  library(RColorBrewer)
  library(ggplot2)
})

dir.create("07.slingshot", showWarnings = FALSE)

seurat_obj <- readRDS("FB-Anno-1-reannotated_with_condition_final.rds")

seurat_obj <- subset(seurat_obj, subset = condition %in% c("1_NRM", "2_RM-5d", "3_M2W", "4_M6W"))
seurat_obj <- subset(seurat_obj, subset = cell_type %in% c("POSTN⁺ FB", "D-POSTN⁺ FB", "POSTN⁺ COL2A1⁺ FB"))

sce <- as.SingleCellExperiment(seurat_obj, assay = "RNA")

sce <- slingshot(sce, 
                 clusterLabels = "cell_type", 
                 reducedDim = "UMAP", 
                 start.clus = "POSTN⁺ FB")

pt <- slingPseudotime(sce)
pt_median <- apply(pt, 1, median, na.rm = TRUE)
sce$slingshot_pseudotime <- pt_median

p1 <- plotPCA(sce, colour_by = "cell_type") + 
  ggtitle("PCA by Cell Type")

p2 <- plotUMAP(sce, colour_by = "cell_type") + 
  ggtitle("UMAP by Cell Type")

umap_coords <- reducedDim(sce, "UMAP")
curves <- slingCurves(sce, as.df = TRUE)

df_umap <- data.frame(umap_coords) %>%
  setNames(c("UMAP_1", "UMAP_2")) %>%
  mutate(CellType = sce$cell_type, 
         Pseudotime = sce$slingshot_pseudotime)

p3 <- ggplot(df_umap, aes(x = UMAP_1, y = UMAP_2, color = CellType)) +
  geom_point(size = 1, alpha = 0.8) +
  geom_path(data = curves %>% arrange(Order), 
            aes(group = Lineage, x = UMAP_1, y = UMAP_2), 
            size = 1.2, color = "black") +
  theme_classic() +
  labs(title = "Slingshot Trajectory by Cell Type")

p4 <- ggplot(df_umap, aes(x = UMAP_1, y = UMAP_2, color = Pseudotime)) +
  geom_point(size = 1, alpha = 0.8) +
  geom_path(data = curves %>% arrange(Order), 
            aes(group = Lineage, x = UMAP_1, y = UMAP_2), 
            size = 1.2, color = "black") +
  scale_color_viridis_c() +
  theme_classic() +
  labs(title = "Slingshot Trajectory by Pseudotime")

cairo_pdf("07.slingshot/01_slingshot_trajectory.pdf", width = 14, height = 4)
print(p2 + p3 + p4 + plot_layout(ncol = 3))
dev.off()

cairo_pdf("07.slingshot/02_slingshot_pseudotime_density.pdf", width = 7, height = 5)
ggplot(df_umap, aes(x = Pseudotime, fill = CellType)) +
  geom_density(alpha = 0.5, color = NA) +
  theme_classic() +
  labs(title = "Pseudotime Distribution by Cell Type", x = "Pseudotime", y = "Density")
dev.off()

write.csv(df_umap, "07.slingshot/slingshot_pseudotime_results.csv", row.names = FALSE)