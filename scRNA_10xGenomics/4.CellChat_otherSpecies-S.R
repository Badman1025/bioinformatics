#(1)物种的同源转化
#(2)修改样本分组condition和细胞分组cell_type
##########################
library(CellChat)
library(Matrix)
library(Seurat)
library(patchwork)
library(BiocParallel)
library(dplyr)
library(gprofiler2)
library(ComplexHeatmap)
library(wordcloud)

scRNA <- readRDS("scRNAseq_reclustered.rds")

expr_mat <- GetAssayData(scRNA, slot = "data")
rabbit_genes <- rownames(expr_mat)

gorth_res <- gorth(
  query           = rabbit_genes,
  source_organism = "ocuniculus",
  target_organism = "hsapiens",
  mthreshold      = 1,
  filter_na       = TRUE
)

map_df <- gorth_res %>%
  filter(!is.na(ortholog_name), ortholog_name != "") %>%
  select(rabbit_gene = input, human_symbol = ortholog_name) %>%
  distinct(rabbit_gene, .keep_all = TRUE)

cat("转换成功率:",
    round(nrow(map_df) / length(rabbit_genes) * 100, 2), "%",
    "（", nrow(map_df), "/", length(rabbit_genes), "）\n")

genes_keep <- intersect(rownames(expr_mat), map_df$rabbit_gene)
expr_mat <- expr_mat[genes_keep, ]

new_names <- map_df$human_symbol[match(rownames(expr_mat), map_df$rabbit_gene)]
keep_idx  <- !duplicated(new_names)
expr_mat  <- expr_mat[keep_idx, ]
new_names <- new_names[keep_idx]
rownames(expr_mat) <- new_names

meta <- scRNA@meta.data

db_genes <- unique(c(CellChatDB.human$interaction$ligand,
                     CellChatDB.human$interaction$receptor))
db_genes <- db_genes[!is.na(db_genes) & db_genes != ""]
covered  <- intersect(db_genes, rownames(expr_mat))
cat("覆盖率:", round(length(covered)/length(db_genes)*100, 2), "%\n")

common_cells <- intersect(colnames(expr_mat), rownames(meta))
expr_mat <- expr_mat[, common_cells]
meta     <- meta[common_cells, , drop = FALSE]

idx_sub  <- which(meta$condition == "Experiment")
data_sub <- expr_mat[, idx_sub]
data_sub[data_sub < 0] <- 0
meta_sub <- meta[idx_sub, , drop = FALSE]

meta_sub$cell_type <- droplevels(meta_sub$cell_type)
table(meta_sub$cell_type)

cellchat <- createCellChat(object = data_sub, meta = meta_sub, group.by = "cell_type")

CellChatDB <- CellChatDB.human
CellChatDB.use <- subsetDB(CellChatDB, search = "Secreted Signaling")
cellchat@DB <- CellChatDB.use

cellchat <- subsetData(cellchat)
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)
cellchat <- computeCommunProb(cellchat, raw.use = TRUE, population.size = TRUE,
                              type = "truncatedMean", trim = 0.1)
cellchat <- filterCommunication(cellchat, min.cells = 3)
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)
cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")

dir.create("05.cellchat_Experiment", showWarnings = FALSE)

idents_all   <- levels(cellchat@idents)
pathways_all <- cellchat@netP$pathways

cairo_pdf("05.cellchat_Experiment/1.netVisual_circle.pdf", width = 10, height = 8)
par(mfrow = c(1, 2), xpd = TRUE)
netVisual_circle(cellchat@net$count, weight.scale = TRUE, label.edge = FALSE,
                 edge.width.max = 12, title.name = "Number of interactions")
netVisual_circle(cellchat@net$weight, weight.scale = TRUE, label.edge = FALSE,
                 edge.width.max = 12, title.name = "Interaction strength")
dev.off()

cairo_pdf("05.cellchat_Experiment/2.netVisual_heatmap.pdf", width = 8, height = 6)
netVisual_heatmap(cellchat, measure = "count", color.heatmap = "Reds")
netVisual_heatmap(cellchat, measure = "weight", color.heatmap = "Reds")
dev.off()

cairo_pdf("05.cellchat_Experiment/3.signalingRole_scatter.pdf", width = 8, height = 6)
netAnalysis_signalingRole_scatter(cellchat, title = "Experiment")
dev.off()

cairo_pdf("05.cellchat_Experiment/4.signalingRole_heatmap.pdf", width = 12, height = 10)
netAnalysis_signalingRole_heatmap(cellchat, pattern = "outgoing", width = 10, height = 12)
netAnalysis_signalingRole_heatmap(cellchat, pattern = "incoming", width = 10, height = 12)
dev.off()

cairo_pdf("05.cellchat_Experiment/5.rankNet_single.pdf", width = 8, height = 6)
rankNet(cellchat, mode = "single", measure = "weight",
        sources.use = NULL, targets.use = NULL, stacked = TRUE, do.stat = TRUE)
dev.off()

cairo_pdf("05.cellchat_Experiment/6.netVisual_bubble.pdf", width = 20, height = 8)
netVisual_bubble(cellchat, sources.use = idents_all, targets.use = idents_all,
                 angle.x = 45, remove.isolate = TRUE)
dev.off()

cairo_pdf("05.cellchat_Experiment/7.netVisual_chord_gene.pdf", width = 18, height = 14)
netVisual_chord_gene(cellchat,
                     sources.use = idents_all,
                     targets.use = idents_all,
                     small.gap   = 0.5,
                     big.gap     = 5,
                     lab.cex     = 0.3,
                     legend.pos.y = 30)
dev.off()

cairo_pdf("05.cellchat_Experiment/8.netVisual_aggregate_circle.pdf", width = 10, height = 8)
for (pw in pathways_all) {
  tryCatch({
    netVisual_aggregate(cellchat, signaling = pw, layout = "circle")
    title(main = pw)
  }, error = function(e) {
    message("跳过通路 ", pw, ": ", conditionMessage(e))
  })
}
dev.off()

cairo_pdf("05.cellchat_Experiment/9.netVisual_aggregate_chord.pdf", width = 12, height = 8)
for (pw in pathways_all) {
  tryCatch({
    netVisual_aggregate(cellchat, signaling = pw, layout = "chord",
                        small.gap = 0.5, big.gap = 5,
                        signaling.name = pw)
  }, error = function(e) {
    message("跳过通路 ", pw, ": ", conditionMessage(e))
  })
}
dev.off()

cairo_pdf("05.cellchat_Experiment/10.netVisual_heatmap_pathway.pdf", width = 8, height = 6)
for (pw in pathways_all) {
  tryCatch({
    netVisual_heatmap(cellchat, signaling = pw, color.heatmap = "Reds")
    title(main = pw)
  }, error = function(e) {
    message("跳过通路 ", pw, ": ", conditionMessage(e))
  })
}
dev.off()

cairo_pdf("05.cellchat_Experiment/11.plotGeneExpression.pdf", width = 8, height = 6)
for (pw in pathways_all) {
  tryCatch({
    print(plotGeneExpression(cellchat, signaling = pw, type = "violin",
                             colors.ggplot = TRUE))
  }, error = function(e) {
    message("跳过通路 ", pw, ": ", conditionMessage(e))
  })
}
dev.off()

df.net  <- subsetCommunication(cellchat)
df.netp <- subsetCommunication(cellchat, slot.name = "netP")
write.csv(df.net,  "05.cellchat_Experiment/cellchat_net_interactions.csv", row.names = FALSE)
write.csv(df.netp, "05.cellchat_Experiment/cellchat_net_pathways.csv",     row.names = FALSE)

saveRDS(cellchat, "05.cellchat_Experiment/cellchat_Experiment.rds")

#################################挑选细胞，可视化通路
dir.create("05.cellchat_2_RM-5d/1.select_chatcells")
cairo_pdf("05.cellchat_2_RM-5d/1.select_chatcells/1.netVisual_bubble.pdf", width = 6, height = 6)
netVisual_bubble(cellchat,
                 sources.use = c("POSTN⁺ FB", "M2"),
                 targets.use = c("POSTN⁺ FB", "M2"),
                 angle.x = 45,
                 remove.isolate = TRUE)
netVisual_bubble(cellchat,
                 sources.use = c("POSTN⁺ FB"),
                 targets.use = c("M2"),
                 angle.x = 45,
                 remove.isolate = TRUE)
netVisual_bubble(cellchat,
                 sources.use = c("M2"),
                 targets.use = c("POSTN⁺ FB"),
                 angle.x = 45,
                 remove.isolate = TRUE)
dev.off()

########################################SPP1
# 自定义特征和感兴趣的细胞群体可视化
enrich_sig <- findEnrichedSignaling(
  object.list[[2]],
  features = c("SPP1"),
  idents = c("Macrophage", "Fibroblast"),
  pattern = "outgoing"
)

tgf_interactions <- enrich_sig[grepl("SPP1", enrich_sig$interaction_name, ignore.case = TRUE), , drop = FALSE]

pdf("05.cellchat/SPP1/12.SPP1_LR_bubble_Macro_Fibro.pdf", width = 7, height = 5)
netVisual_bubble(
  object.list[[2]],
  pairLR.use = tgf_interactions[, "interaction_name", drop = FALSE],
  sources.use = c("Macrophage", "Fibroblast"),
  targets.use = NULL,
  angle.x = 45,
  remove.isolate = TRUE,
  title.name = "SPP1-related signaling from Macrophage & Fibroblast (PDAC)"
)
dev.off()

pdf("05.cellchat/SPP1/13.signaling_role_scatter_PDAC.pdf", width = 6, height = 5)
netAnalysis_signalingRole_scatter(object.list[[2]], title = "PDAC signaling roles")
dev.off()

pdf("05.cellchat/SPP1/14.SPP1_gene_expression_violin.pdf", width = 8, height = 5)
plotGeneExpression(
  object.list[[2]],
  features = c("SPP1", "ITGA5", "ITGB1", "ITGAV", "ITGB5", "CD44"),
  type = "violin",
  color.use = NULL,
  group.by = "cell_type"
)
dev.off()

pdf("05.cellchat/SPP1/15.SPP1_pathway_contribution.pdf", width = 6, height = 4)
netAnalysis_contribution(
  object.list[[2]],
  signaling = "SPP1"
)
dev.off()

pdf("05.cellchat/SPP1/16.rankNet_Macro_Fibro_outgoing_comparison.pdf", width = 7, height = 6)
rankNet(
  cellchat_merge,
  mode = "comparison",
  measure = "weight",
  sources.use = c("Macrophage", "Fibroblast"),
  targets.use = NULL,
  stacked = TRUE,
  do.stat = TRUE
)
dev.off()

pdf("05.cellchat/SPP1/17.diffInteraction_Macro_Fibro_network.pdf", width = 7, height = 6)
netVisual_diffInteraction(
  cellchat_merge,
  weight.scale = TRUE,
  measure = "count",
  sources.use = c("Macrophage", "Fibroblast"),
  targets.use = NULL,
  title.name = "Differential interactions from Macrophage & Fibroblast (ADJ vs PDAC)"
)
dev.off()

pdf("05.cellchat/SPP1/19.signalingChanges_Macro_Fibro_scatter.pdf", width = 8, height = 5)
gg1 <- netAnalysis_signalingChanges_scatter(
  cellchat_merge,
  idents.use = "Macrophage",
  signaling.exclude = NULL
)
gg2 <- netAnalysis_signalingChanges_scatter(
  cellchat_merge,
  idents.use = "Fibroblast",
  signaling.exclude = NULL
)
patchwork::wrap_plots(plots = list(gg1, gg2))
dev.off()

pdf("05.cellchat/SPP1/20.diffLR_bubble_Macro_Fibro.pdf", width = 8, height = 12)
netVisual_bubble(
  cellchat_merge,
  sources.use = c("Macrophage", "Fibroblast"),
  targets.use = c("Macrophage", "Fibroblast"),
  comparison = c(1, 2),
  angle.x = 45,
  remove.isolate = TRUE,
  title.name = "Differential L-R pairs between Macrophage & Fibroblast (ADJ vs PDAC)"
)
dev.off()