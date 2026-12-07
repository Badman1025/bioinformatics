library(CellChat)
library(Matrix)
library(qs)
library(Seurat)
library(patchwork)
library(BiocParallel)
scRNA <-readRDS('scRNA_seurat_v3_cell_type_rcellmarker.rds')

# 拆分数据，只要 ADJ和 PDAC
ADJ <- scRNA[, scRNA$condition %in% c("ADJ")]
PDAC <- scRNA[, scRNA$condition %in% c("PDAC")]
#DimPlot(ADJ)|DimPlot(PDAC)

#ADJ分析
cellchat <- createCellChat(object=ADJ,group.by = "cell_type")
groupSize <- as.numeric(table(cellchat@idents))  

CellChatDB <- CellChatDB.human
dplyr::glimpse(CellChatDB$interaction)
unique(CellChatDB$interaction$annotation)
CellChatDB.use <- subsetDB(CellChatDB, search = "Secreted Signaling") 
cellchat@DB <- CellChatDB.use
cellchat <- subsetData(cellchat)
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat) 
cellchat <- computeCommunProb(cellchat, raw.use = T, population.size = TRUE)
cellchat <- filterCommunication(cellchat, min.cells = 3) #最小细胞数目
df.net2 <- subsetCommunication(cellchat)
cellchat <- computeCommunProbPathway(cellchat)
df.netp2 <- subsetCommunication(cellchat, slot.name = "netP")
cellchat <- aggregateNet(cellchat)
groupSize2 <- as.numeric(table(cellchat@idents))
cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")

#PDAC分析
cellchat2 <- createCellChat(object=PDAC,group.by = "cell_type")
groupSize <- as.numeric(table(cellchat2@idents))  

CellChatDB <- CellChatDB.human
dplyr::glimpse(CellChatDB$interaction)
unique(CellChatDB$interaction$annotation)
CellChatDB.use <- subsetDB(CellChatDB, search = "Secreted Signaling") 
cellchat2@DB <- CellChatDB.use
cellchat2 <- subsetData(cellchat2)
cellchat2 <- identifyOverExpressedGenes(cellchat2)
cellchat2 <- identifyOverExpressedInteractions(cellchat2) 
cellchat2 <- computeCommunProb(cellchat2, raw.use = T, population.size = TRUE)
cellchat2 <- filterCommunication(cellchat2, min.cells = 3) #最小细胞数目
df.net2 <- subsetCommunication(cellchat2)
cellchat2 <- computeCommunProbPathway(cellchat2)
df.netp2 <- subsetCommunication(cellchat2, slot.name = "netP")
cellchat2 <- aggregateNet(cellchat2)
groupSize2 <- as.numeric(table(cellchat2@idents))
cellchat2 <- netAnalysis_computeCentrality(cellchat2, slot.name = "netP")

#样本整合
object.list <- list(ADJ=cellchat, PDAC=cellchat2)
cellchat_merge <- mergeCellChat(object.list, add.names = names(object.list))
cellchat_merge

pdf("05.cellchat/1.比较相互作用的总数和互作强度.pdf", width = 10, height = 8)
gg1 <- compareInteractions(cellchat_merge, show.legend = F, 
                           group = c(1,2))
gg2 <- compareInteractions(cellchat_merge, show.legend = F, 
                           group = c(1,2),measure = "weight")
gg1 + gg2
dev.off()

pdf("05.cellchat/2.比较不同细胞群体之间的互作数量和强度.pdf", width = 10, height = 8)
netVisual_diffInteraction(cellchat_merge, weight.scale = T)
netVisual_diffInteraction(cellchat_merge, weight.scale = T, measure = "weight")
dev.off()

pdf("05.cellchat/3.两个数据集中不同细胞群体间相互作用数量和相互作用强度的热图.pdf", width = 10, height = 8)
gg1 <- netVisual_heatmap(cellchat)
gg2 <- netVisual_heatmap(cellchat_merge, measure = "weight")
gg1 + gg2
weight.max <- getMaxWeight(object.list, attribute = c("idents","count"))
par(mfrow = c(1,2), xpd=TRUE)
for (i in 1:length(object.list)) {
  netVisual_circle(object.list[[i]]@net$count, weight.scale = T, label.edge= F, edge.weight.max = weight.max[2], edge.width.max = 12, title.name = paste0("Number of interactions - ", names(object.list)[i]))
}
dev.off()

pdf("05.cellchat/3.1两个数据集中不同细胞群体间相互作用数量和相互作用强度的热图.pdf", width = 6, height =4)
gg1 <- netVisual_heatmap(cellchat)
gg2 <- netVisual_heatmap(cellchat_merge, measure = "weight")
gg1 + gg2
dev.off()

pdf("05.cellchat/4.Circle图显示多个数据集中不同细胞群体之间的相互作用数量或相互作用强度.pdf", width = 10, height =8)
weight.max <- getMaxWeight(object.list, attribute = c("idents","count"))
par(mfrow = c(1,2), xpd=TRUE)
for (i in 1:length(object.list)) {
  netVisual_circle(object.list[[i]]@net$count, weight.scale = T, label.edge= F, edge.weight.max = weight.max[2], edge.width.max = 12, title.name = paste0("Number of interactions - ", names(object.list)[i]))
}
dev.off()

pdf("05.cellchat/5.识别发送或接收信号发生显著变化的细胞群体.pdf", width =8, height =4)
num.link <- sapply(object.list, function(x) {rowSums(x@net$count) + colSums(x@net$count)-diag(x@net$count)})
weight.MinMax <- c(min(num.link), max(num.link)) # control the dot size in the different datasets
gg <- list()
for (i in 1:length(object.list)) {
  gg[[i]] <- netAnalysis_signalingRole_scatter(object.list[[i]], title = names(object.list)[i], weight.MinMax = weight.MinMax)
}
patchwork::wrap_plots(plots = gg)
dev.off()

pdf("05.cellchat/6.可视化从ADJ样本到PDAC样本的发出与接收信号差异变化.pdf", width =10, height =4)
gg1 <- netAnalysis_signalingChanges_scatter(cellchat_merge, idents.use = "Epithelial cell", signaling.exclude = "MIF")
gg2 <- netAnalysis_signalingChanges_scatter(cellchat_merge, idents.use = "T cell", signaling.exclude = c("MIF"))
patchwork::wrap_plots(plots = list(gg1,gg2))
dev.off()

pdf("05.cellchat/7.比较每个信号通路或配体-受体对的总体信息流.pdf", width =8, height =6)
gg1 <- rankNet(cellchat_merge, mode = "comparison", measure = "weight", sources.use = NULL, targets.use = NULL, stacked = T, do.stat = TRUE)
gg2 <- rankNet(cellchat_merge, mode = "comparison", measure = "weight", sources.use = NULL, targets.use = NULL, stacked = F, do.stat = TRUE)
gg1 + gg2
dev.off()

pdf("05.cellchat/8.识别上调和下调的信号配体-受体对.pdf", width =8, height =6)
netVisual_bubble(cellchat_merge, sources.use = 4, targets.use = c(5:7),  comparison = c(1, 2), angle.x = 45)
gg1 <- netVisual_bubble(cellchat_merge, sources.use = 4, targets.use = c(5:7),  comparison = c(1, 2), max.dataset = 2, title.name = "Increased signaling in ADJ", angle.x = 45, remove.isolate = T)
gg2 <- netVisual_bubble(cellchat_merge, sources.use = 4, targets.use = c(5:7),  comparison = c(1, 2), max.dataset = 1, title.name = "Decreased signaling in PDAC", angle.x = 45, remove.isolate = T)
gg1 + gg2
dev.off()

#对每个细胞群体在两种生物条件之间进行差异表达分析，然后根据sender细胞中配体的倍数变化和接收细胞中受体的倍数变化来获得上调和下调的信号。
# 设定"实验组"
pos.dataset = "PDAC"
features.name = paste0(pos.dataset, ".merged")
cellchat_merge <- identifyOverExpressedGenes(cellchat_merge, group.dataset = "datasets", pos.dataset = pos.dataset, features.name = features.name, only.pos = FALSE, thresh.pc = 0.1, thresh.fc = 0.05,thresh.p = 0.05, group.DE.combined = FALSE) 

net <- netMappingDEG(cellchat_merge, features.name = features.name, variable.all = TRUE)
net.up <- subsetCommunication(cellchat_merge, net = net, datasets = "ADJ",ligand.logFC = 0.05, receptor.logFC = NULL)
net.down <- subsetCommunication(cellchat_merge, net = net, datasets = "PDAC",ligand.logFC = -0.05, receptor.logFC = NULL)
#参考配对的gene.up和gene.down
write.csv(net.up,  file = "05.cellchat/cellchat_up_interactions.csv",  row.names = FALSE)
write.csv(net.down,file = "05.cellchat/cellchat_down_interactions.csv",row.names = FALSE)
gene.up <- extractGeneSubsetFromPair(net.up, cellchat_merge)
gene.down <- extractGeneSubsetFromPair(net.down, cellchat_merge)

# 自定义特征和感兴趣的细胞群体找到所有显著的outgoing/incoming/both向信号
df <- findEnrichedSignaling(object.list[[2]], features = c("CCL19", "CXCL12"), idents = c("Macrophage", "Fibroblast"), pattern ="outgoing")

pdf("05.cellchat/9.可视化已识别的上下调信号配体-受体对.pdf", width =8, height =6)
# 气泡图
pairLR.use.up = net.up[, "interaction_name", drop = F]
gg1 <- netVisual_bubble(cellchat_merge, pairLR.use = pairLR.use.up, sources.use = 4, targets.use = c(5:11), comparison = c(1, 2),  angle.x = 90, remove.isolate = T,title.name = paste0("Up-regulated signaling in ", names(object.list)[2]))
pairLR.use.down = net.down[, "interaction_name", drop = F]
gg2 <- netVisual_bubble(cellchat_merge, pairLR.use = pairLR.use.down, sources.use = 4, targets.use = c(5:11), comparison = c(1, 2),  angle.x = 90, remove.isolate = T,title.name = paste0("Down-regulated signaling in ", names(object.list)[2]))
gg1 + gg2
# 和弦图Chord diagram
par(mfrow = c(1,2), xpd=TRUE)
netVisual_chord_gene(object.list[[2]], sources.use = 4, targets.use = c(5:11), slot.name = 'net', net = net.up, lab.cex = 0.8, small.gap = 3.5, title.name = paste0("Up-regulated signaling in ", names(object.list)[2]))
netVisual_chord_gene(object.list[[1]], sources.use = 4, targets.use = c(5:11), slot.name = 'net', net = net.down, lab.cex = 0.8, small.gap = 3.5, title.name = paste0("Down-regulated signaling in ", names(object.list)[2]))
# 词云图
library(wordcloud)
computeEnrichmentScore(net.down, species = 'human', variable.both = TRUE)
computeEnrichmentScore(net.up, species = 'human', variable.both = TRUE)
dev.off()

pdf("05.cellchat/10.层次图圆形图或弦图直观比较细胞间通讯.pdf", width =8, height =6)
pathways.show <- c("SPP1") 
weight.max <- getMaxWeight(object.list, slot.name = c("netP"), attribute = pathways.show) # control the edge weights across different datasets
par(mfrow = c(1,2), xpd=TRUE)
for (i in 1:length(object.list)) {
  netVisual_aggregate(object.list[[i]], signaling = pathways.show, layout = "circle", edge.weight.max = weight.max[1], edge.width.max = 10, signaling.name = paste(pathways.show, names(object.list)[i]))
}

pathways.show <- c("SPP1") 
par(mfrow = c(1,2), xpd=TRUE)
ht <- list()
for (i in 1:length(object.list)) {
  ht[[i]] <- netVisual_heatmap(object.list[[i]], signaling = pathways.show, color.heatmap = "Reds",title.name = paste(pathways.show, "signaling ",names(object.list)[i]))
}

ComplexHeatmap::draw(ht[[1]] + ht[[2]], ht_gap = unit(0.5, "cm"))

# Chord diagram
pathways.show <- c("SPP1") 
par(mfrow = c(1,2), xpd=TRUE)
for (i in 1:length(object.list)) {
  netVisual_aggregate(object.list[[i]], signaling = pathways.show, layout = "chord", signaling.name = paste(pathways.show, names(object.list)[i]))
}

# Chord diagram 的另外一种形式
group.cellType <- c(rep("FIB", 4), rep("DC", 4), rep("TC", 4)) # grouping cell clusters into fibroblast, DC and TC cells
names(group.cellType) <- levels(object.list[[1]]@idents)
pathways.show <- c("CXCL") 
par(mfrow = c(1,2), xpd=TRUE)
for (i in 1:length(object.list)) {
 netVisual_chord_cell(object.list[[i]], signaling = pathways.show, group = group.cellType, title.name = paste0(pathways.show, " signaling network - ", names(object.list)[i]))
}

par(mfrow = c(1, 2), xpd=TRUE)
for (i in 1:length(object.list)) {
  netVisual_chord_gene(object.list[[i]], sources.use = 4, targets.use = c(5:6), lab.cex = 0.5, title.name = paste0("Signaling from Tm - ", names(object.list)[i]))
}
dev.off()

pdf("05.cellchat/11.表达情况.pdf", width =8, height =6)
cellchat_merge@meta$datasets = factor(cellchat_merge@meta$datasets, levels = c("ADJ", "PDAC")) # set factor level
plotGeneExpression(cellchat_merge, signaling = "SPP1", split.by = "datasets", colors.ggplot = T, type = "violin")
dev.off()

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

# 自定义特征和感兴趣的细胞群体可视化
enrich_sig <- findEnrichedSignaling(
  object.list[[2]],
  features = c("TGFB1"),
  idents = c("Macrophage", "Fibroblast"),
  pattern = "outgoing"
)

tgf_interactions <- enrich_sig[grepl("TGFB1", enrich_sig$interaction_name, ignore.case = TRUE), , drop = FALSE]

pdf("05.cellchat/12.TGFB1_LR_bubble_Macro_Fibro.pdf", width = 7, height = 5)
netVisual_bubble(
  object.list[[2]],
  pairLR.use = tgf_interactions[, "interaction_name", drop = FALSE],
  sources.use = c("Macrophage", "Fibroblast"),
  targets.use = NULL,
  angle.x = 45,
  remove.isolate = TRUE,
  title.name = "TGFB1-related signaling from Macrophage & Fibroblast (PDAC)"
)
dev.off()

pdf("05.cellchat/13.signaling_role_scatter_PDAC.pdf", width = 6, height = 5)
netAnalysis_signalingRole_scatter(object.list[[2]], title = "PDAC signaling roles")
dev.off()

pdf("05.cellchat/14.TGFB1_gene_expression_violin.pdf", width = 8, height = 5)
plotGeneExpression(
  object.list[[2]],
  features = c("TGFB1", "TGFBR1", "TGFBR2"),
  type = "violin",
  color.use = NULL,
  group.by = "cell_type"
)
dev.off()

pdf("05.cellchat/15.TGFB1_pathway_contribution.pdf", width = 6, height = 4)
netAnalysis_contribution(
  object.list[[2]],
  signaling = "TGFb"
)
dev.off()

pdf("05.cellchat/16.rankNet_Macro_Fibro_outgoing_comparison.pdf", width = 7, height = 6)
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

pdf("05.cellchat/17.diffInteraction_Macro_Fibro_network.pdf", width = 7, height = 6)
netVisual_diffInteraction(
  cellchat_merge,
  weight.scale = TRUE,
  measure = "count",
  sources.use = c("Macrophage", "Fibroblast"),
  targets.use = NULL,
  title.name = "Differential interactions from Macrophage & Fibroblast (ADJ vs PDAC)"
)
dev.off()

pdf("05.cellchat/19.signalingChanges_Macro_Fibro_scatter.pdf", width = 8, height = 5)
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

pdf("05.cellchat/20.diffLR_bubble_Macro_Fibro.pdf", width = 8, height = 12)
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