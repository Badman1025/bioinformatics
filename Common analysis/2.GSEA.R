library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(ggplot2)
setwd('C:/Users/chenk/Desktop/R_run')

de_genes <- read.csv("DE_Skeletal_muscle_Ischemia_vs_Control_significant.csv")

gene_list <- de_genes$avg_log2FC
names(gene_list) <- de_genes$gene
gene_list <- sort(gene_list, decreasing = TRUE)

entrez_ids <- bitr(names(gene_list), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
gene_list_entrez <- gene_list[names(gene_list) %in% entrez_ids$SYMBOL]
names(gene_list_entrez) <- entrez_ids$ENTREZID[match(names(gene_list_entrez), entrez_ids$SYMBOL)]
gene_list_entrez <- sort(gene_list_entrez, decreasing = TRUE)

gse_go <- gseGO(geneList = gene_list_entrez, OrgDb = org.Hs.eg.db, keyType = "ENTREZID", ont = "BP", minGSSize = 10, maxGSSize = 500, pvalueCutoff = 0.05)
write.csv(as.data.frame(gse_go), "GSEA_GO_results.csv", row.names = FALSE)

gse_kegg <- gseKEGG(geneList = gene_list_entrez, organism = "hsa", minGSSize = 10, maxGSSize = 500, pvalueCutoff = 0.05)
write.csv(as.data.frame(gse_kegg), "GSEA_KEGG_results.csv", row.names = FALSE)

pdf("GSEA_GO_top6.pdf", width = 10, height = 8)
gseaplot2(gse_go, geneSetID = 1:min(6, nrow(gse_go)))
dev.off()

pdf("GSEA_KEGG_top6.pdf", width = 10, height = 8)
gseaplot2(gse_kegg, geneSetID = 1:min(6, nrow(gse_kegg)))
dev.off()

gse_kegg_df <- as.data.frame(gse_kegg)
ampk_row <- grep("AMPK", gse_kegg_df$Description)

pdf("GSEA_AMPK.pdf", width = 9, height = 7)
#gseaplot2(gse_kegg, geneSetID = ampk_row[1], title = gse_kegg_df$Description[ampk_row[1]], pvalue_table = TRUE)
gseaplot2(gse_kegg, geneSetID = ampk_row[1], title = gse_kegg_df$Description[ampk_row[1]], pvalue_table_columns = c("NES", "pvalue"), pvalue_table = T)
dev.off()


#MSigDB基因集GSEA################################################
library(msigdbr)
library(clusterProfiler)
library(enrichplot)

setwd('C:/Users/chenk/Desktop/R_run')

de_genes <- read.csv("DE_Skeletal_muscle_Ischemia_vs_Control_significant.csv")

gene_list <- de_genes$avg_log2FC
names(gene_list) <- de_genes$gene
gene_list <- gene_list[!is.na(gene_list)]
gene_list <- sort(gene_list, decreasing = TRUE)

c2_reactome <- msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CP:REACTOME")
c2_reactome_term2gene <- c2_reactome[, c("gs_name", "gene_symbol")]

gsea_reactome <- GSEA(geneList = gene_list,
                      TERM2GENE = c2_reactome_term2gene,
                      pvalueCutoff = 0.5,
                      minGSSize = 5,
                      maxGSSize = 2000,
                      seed = 123)
write.csv(as.data.frame(gsea_reactome), "GSEA_gsea_reactome_results.csv", row.names = FALSE)

gsea_reactome@result[grepl("NRF2|NFE2L2|KEAP1", 
                           gsea_reactome@result$Description, ignore.case = TRUE), 
                     c("Description", "NES", "pvalue", "p.adjust")]

###################个性化指定
library(clusterProfiler)
library(enrichplot)

setwd('C:/Users/chenk/Desktop/R_run')

de_genes <- read.csv("DE_Skeletal_muscle_Ischemia_vs_Control_significant.csv")

gene_list <- de_genes$avg_log2FC
names(gene_list) <- de_genes$gene
gene_list <- gene_list[!is.na(gene_list)]
gene_list <- sort(gene_list, decreasing = TRUE)

nrf2_targets <- c("NFE2L2", "KEAP1", "HMOX1", "NQO1", "GCLM", "GCLC", 
                  "SRXN1", "TXNRD1", "GSR", "PRDX1", "SOD1", "SOD2", 
                  "CAT", "GPX1", "GPX2", "GPX3", "GSTP1", "GSTA1", 
                  "GSTA2", "GSTM1", "GSTM2", "AKR1C1", "AKR1C2", 
                  "AKR1B1", "MAF", "MAFG", "MAFF", "PGD", "TKT", 
                  "G6PD", "ME1", "GSS", "PRDX2", "PRDX3", "PRDX6")

nrf2_custom <- data.frame(
  gs_name = "NRF2 signaling pathway",
  gene_symbol = nrf2_targets
)

gsea_nrf2 <- GSEA(geneList = gene_list,
                  TERM2GENE = nrf2_custom,
                  pvalueCutoff = 0.5,
                  minGSSize = 2,
                  maxGSSize = 100,
                  seed = 123)

gsea_nrf2@result[, c("Description", "NES", "pvalue", "p.adjust")]

pdf("GSEA_NRF2.pdf", width = 9, height = 7)
gseaplot2(gsea_nrf2, geneSetID = "NRF2 signaling pathway", pvalue_table_columns = c("NES", "pvalue"), pvalue_table = TRUE)
dev.off()
