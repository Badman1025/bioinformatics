library(clusterProfiler)
library(org.Hs.eg.db)
library(ggplot2)
library(readxl)
library(dplyr)

#有ALL_symble列即可
genes <- unique(na.omit(read_excel("DEGs_coExpression.xlsx")$ALL_symble))
entrez <- bitr(genes, "SYMBOL", "ENTREZID", org.Hs.eg.db)

theme_pub <- theme_bw(base_size = 13) +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "black", linewidth = 0.6),
    axis.text.y = element_text(size = 11, color = "black"),
    axis.text.x = element_text(size = 11, color = "black"),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14)
  )

wrap_term <- function(x, width = 45) {
  sapply(x, function(s) paste(strwrap(s, width = width), collapse = "\n"))
}

make_dot <- function(obj, title, show = 15) {
  df <- as.data.frame(obj)
  df <- df[order(df$p.adjust), ]
  df <- df[seq_len(min(show, nrow(df))), ]
  
  ratio_num <- sapply(strsplit(as.character(df$GeneRatio), "/"),
                      function(x) as.numeric(x[1]) / as.numeric(x[2]))
  df$GeneRatio_num <- as.numeric(ratio_num)
  
  df$Description <- wrap_term(as.character(df$Description))
  df$Description <- factor(df$Description, levels = rev(unique(df$Description)))
  
  ggplot(df, aes(x = GeneRatio_num, y = Description)) +
    geom_point(aes(size = Count, color = p.adjust)) +
    scale_color_gradient(low = "#D73027", high = "#4575B4", name = "p.adjust") +
    scale_size_continuous(range = c(2.5, 7), name = "Count") +
    labs(x = "Gene Ratio", y = NULL, title = title) +
    theme_pub
}

pdf("01_GO_BP.pdf", width = 8.5, height = 7)
ego_bp <- enrichGO(entrez$ENTREZID, OrgDb = org.Hs.eg.db, ont = "BP",
                   pAdjustMethod = "BH", pvalueCutoff = 0.05,
                   qvalueCutoff = 0.05, readable = TRUE)
print(make_dot(ego_bp, "GO Biological Process"))
dev.off()

pdf("02_GO_CC.pdf", width = 8.5, height = 7)
ego_cc <- enrichGO(entrez$ENTREZID, OrgDb = org.Hs.eg.db, ont = "CC",
                   pAdjustMethod = "BH", pvalueCutoff = 0.05,
                   qvalueCutoff = 0.05, readable = TRUE)
print(make_dot(ego_cc, "GO Cellular Component"))
dev.off()

pdf("03_GO_MF.pdf", width = 8.5, height = 7)
ego_mf <- enrichGO(entrez$ENTREZID, OrgDb = org.Hs.eg.db, ont = "MF",
                   pAdjustMethod = "BH", pvalueCutoff = 0.05,
                   qvalueCutoff = 0.05, readable = TRUE)
print(make_dot(ego_mf, "GO Molecular Function"))
dev.off()

pdf("04_KEGG.pdf", width = 8.5, height = 7)
ekegg <- enrichKEGG(entrez$ENTREZID, organism = "hsa",
                    pvalueCutoff = 0.05, pAdjustMethod = "BH")
ekegg <- setReadable(ekegg, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
print(make_dot(ekegg, "KEGG Pathway"))
dev.off()

write.csv(as.data.frame(ego_bp), "01_GO_BP.csv", row.names = FALSE)
write.csv(as.data.frame(ego_cc), "02_GO_CC.csv", row.names = FALSE)
write.csv(as.data.frame(ego_mf), "03_GO_MF.csv", row.names = FALSE)
write.csv(as.data.frame(ekegg),  "04_KEGG.csv",  row.names = FALSE)

save(ego_bp, ego_cc, ego_mf, ekegg, file = "GO_KEGG_results.RData")

library(pathview)
pathview(gene.data = eg2D$ENTREZID,#需要提供的基因向量，默认是Entrez_ID。可以由gene.idtype设置
         pathway.id = 'hsa04066', #在KEGG中的ID
         species ="hsa",
         #out.suffix = "gse57691"，#文件输出名称，默认是pathview
         kegg.native =TRUE#默认是TRUE输出完整pathway的png格式文件，反之输出pdf文件
)
#调出选定的KEGG通路：
browseKEGG(kegg, "hsa04066")
