library(clusterProfiler)
library(org.Rn.eg.db)
library(enrichplot)
library(dplyr)
library(ggplot2)
library(stringr)

dir.create("GSEA_results/PDF", showWarnings = FALSE, recursive = TRUE)
dir.create("GSEA_results/PDF/MAPK", showWarnings = FALSE, recursive = TRUE)

wrap_desc <- function(x, width = 45) str_wrap(x, width = width)

pub_theme <- theme_bw(base_size = 12) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 13),
        axis.text = element_text(color = "black"),
        panel.grid.minor = element_blank(),
        plot.margin = margin(10, 15, 10, 15))

save_plot <- function(p, file, width, height) {
  ok <- FALSE
  tryCatch({
    cairo_pdf(file, width = width, height = height, onefile = TRUE)
    print(p)
    dev.off()
    ok <- TRUE
  }, error = function(e) {
    message("  PLOT ERROR [", basename(file), "]: ", e$message)
    while (dev.cur() > 1) dev.off()
    if (file.exists(file)) file.remove(file)
  })
  if (ok && (is.na(file.info(file)$size) || file.info(file)$size < 3000)) {
    message("  broken small pdf removed: ", basename(file))
    file.remove(file); ok <- FALSE
  }
  invisible(ok)
}

plot_dotplot <- function(obj, sample_name, prefix) {
  n <- min(20, nrow(as.data.frame(obj)))
  p <- dotplot(obj, showCategory = n, split = ".sign", label_format = 45, font.size = 9) +
    facet_grid(. ~ .sign) + ggtitle(paste0(prefix, " GSEA - ", sample_name)) + pub_theme
  save_plot(p, file.path("GSEA_results/PDF", paste0(prefix, "_dotplot_", sample_name, ".pdf")),
            width = 11, height = max(7, 0.45 * n + 2.5))
}

plot_ridge <- function(obj, sample_name, prefix) {
  n <- min(15, nrow(as.data.frame(obj)))
  p <- ridgeplot(obj, showCategory = n, fill = "p.adjust", label_format = 45) +
    ggtitle(paste0(prefix, " GSEA ridge - ", sample_name)) + pub_theme
  save_plot(p, file.path("GSEA_results/PDF", paste0(prefix, "_ridgeplot_", sample_name, ".pdf")),
            width = 10, height = max(7, 0.55 * n + 2.5))
}

plot_gsea_multi <- function(obj, sample_name, prefix, top_n = 6) {
  ids <- head(obj$ID, top_n)
  p <- gseaplot2(obj, geneSetID = ids,
                 title = paste0(prefix, " GSEA - ", sample_name),
                 pvalue_table = TRUE, base_size = 11,
                 pvalue_table_columns = c("NES", "p.adjust"))
  save_plot(p, file.path("GSEA_results/PDF", paste0(prefix, "_gseaplot_", sample_name, ".pdf")),
            width = 11, height = max(10, 2.2 * length(ids) + 3))
}

plot_one_pathway <- function(obj, desc, sample_name, prefix, out_dir) {
  df <- as.data.frame(obj)
  idx <- grep(desc, df$Description, ignore.case = TRUE)
  if (length(idx) == 0) { message("  not found: ", desc, " in ", sample_name); return(invisible(NULL)) }
  hit <- df$ID[idx[1]]
  nes <- round(df$NES[idx[1]], 3)
  p <- gseaplot2(obj, geneSetID = hit,
                 title = paste0(wrap_desc(desc, 60), " (NES=", nes, ") - ", sample_name),
                 pvalue_table = TRUE, base_size = 11,
                 pvalue_table_columns = c("NES", "p.adjust"))
  save_plot(p, file.path(out_dir, paste0(prefix, "_", gsub("[^A-Za-z0-9]+", "_", desc),
                                         "_", sample_name, ".pdf")),
            width = 8, height = 6.5)
}

plot_pathways_ordered <- function(gse_obj, sample_name, out_prefix = "KEGG", top_n = 10) {
  if (is.null(gse_obj) || nrow(as.data.frame(gse_obj)) == 0) return(invisible(NULL))
  df <- as.data.frame(gse_obj)
  df <- df[order(df$NES, decreasing = TRUE), ]
  df <- head(df, top_n)
  for (i in seq_len(nrow(df))) {
    hit_id <- df$ID[i]; desc <- df$Description[i]; nes <- round(df$NES[i], 3)
    p <- gseaplot2(gse_obj, geneSetID = hit_id,
                   title = paste0(wrap_desc(desc, 60), " (NES=", nes, ") - ", sample_name),
                 pvalue_table = TRUE, base_size = 11,
                 pvalue_table_columns = c("NES", "p.adjust"))
    out_file <- file.path("GSEA_results/PDF",
                          sprintf("%s_%02d_%s_%s.pdf", out_prefix, i,
                                  gsub("[^A-Za-z0-9]+", "_", desc), sample_name))
    save_plot(p, out_file, width = 9, height = 6)
  }
  invisible(df)
}

files <- list.files(pattern = "\\.csv$", full.names = FALSE)

for (f in files) {
  message("Processing: ", f)
  sample_name <- sub("\\.csv$", "", f)
  df <- read.csv(f)
  if (!all(c("gene", "avg_log2FC") %in% colnames(df))) { message("  missing columns"); next }

  stat <- df[["avg_log2FC"]]; names(stat) <- df[["gene"]]
  stat <- sort(stat, decreasing = TRUE)
  ids <- sub("\\..*$", "", names(stat)); names(stat) <- ids
  is_ens <- grepl("^ENSRNOG", ids)

  sym2ens <- suppressWarnings(bitr(ids[!is_ens], "SYMBOL", "ENSEMBL", org.Rn.eg.db))
  names(sym2ens) <- c("SYMBOL", "ENSEMBL")
  ens_all <- unique(c(ids[is_ens], sym2ens$ENSEMBL))
  ens_all <- ens_all[!is.na(ens_all) & ens_all != ""]
  ens2ent <- suppressWarnings(bitr(ens_all, "ENSEMBL", "ENTREZID", org.Rn.eg.db))

  stat_ens <- stat[!is_ens]
  names(stat_ens) <- sym2ens$ENSEMBL[match(names(stat_ens), sym2ens$SYMBOL)]
  stat_ens <- stat_ens[!is.na(names(stat_ens))]
  stat_merged <- c(stat_ens, stat[is_ens])
  stat_merged <- stat_merged[!duplicated(names(stat_merged))]
  stat_entrez <- stat_merged[names(stat_merged) %in% ens2ent$ENSEMBL]
  names(stat_entrez) <- ens2ent$ENTREZID[match(names(stat_entrez), ens2ent$ENSEMBL)]
  stat_entrez <- stat_entrez[!is.na(names(stat_entrez))]
  stat_entrez <- stat_entrez[!duplicated(names(stat_entrez))]
  stat_entrez <- sort(stat_entrez, decreasing = TRUE)

  message("  genes input: ", length(stat), " -> ENTREZID: ", length(stat_entrez))
  if (length(stat_entrez) < 50) { message("  too few genes, skip"); next }

  gse_go <- tryCatch(
    gseGO(stat_entrez, org.Rn.eg.db, ont = "BP", keyType = "ENTREZID",
          minGSSize = 10, maxGSSize = 500, pvalueCutoff = 0.05,
          pAdjustMethod = "BH", nPermSimple = 10000, verbose = FALSE),
    error = function(e) { message("  GO error: ", e$message); NULL })

  gse_kegg <- tryCatch(
    gseKEGG(stat_entrez, organism = "rno", keyType = "kegg",
            minGSSize = 10, maxGSSize = 500, pvalueCutoff = 0.05,
            pAdjustMethod = "BH", nPermSimple = 10000, verbose = FALSE),
    error = function(e) { message("  KEGG error: ", e$message); NULL })

  gse_kegg_all <- tryCatch(
    gseKEGG(stat_entrez, organism = "rno", keyType = "kegg",
            minGSSize = 10, maxGSSize = 500, pvalueCutoff = 1,
            pAdjustMethod = "BH", nPermSimple = 10000, verbose = FALSE),
    error = function(e) { message("  KEGG(all) error: ", e$message); NULL })

  if (!is.null(gse_go) && nrow(as.data.frame(gse_go)) > 0) {
    write.csv(as.data.frame(gse_go), file.path("GSEA_results", paste0("GO_", f)), row.names = FALSE)
    plot_dotplot(gse_go, sample_name, "GO")
    plot_ridge(gse_go, sample_name, "GO")
    plot_gsea_multi(gse_go, sample_name, "GO", 6)
    plot_pathways_ordered(gse_go, sample_name, "GO", 10)
  } else message("  GO: no enriched term")

  if (!is.null(gse_kegg) && nrow(as.data.frame(gse_kegg)) > 0) {
    write.csv(as.data.frame(gse_kegg), file.path("GSEA_results", paste0("KEGG_", f)), row.names = FALSE)
    plot_dotplot(gse_kegg, sample_name, "KEGG")
    plot_ridge(gse_kegg, sample_name, "KEGG")
    plot_gsea_multi(gse_kegg, sample_name, "KEGG", 6)
    plot_pathways_ordered(gse_kegg, sample_name, "KEGG", 10)
  } else message("  KEGG: no enriched term")

  if (!is.null(gse_kegg_all)) {
    plot_one_pathway(gse_kegg_all, "MAPK signaling pathway",
                     sample_name, "KEGG", "GSEA_results/PDF/MAPK")
  }
}