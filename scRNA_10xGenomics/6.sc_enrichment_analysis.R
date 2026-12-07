rm(list = ls())

suppressPackageStartupMessages({
  library(dplyr)
  library(clusterProfiler)
  library(org.Rn.eg.db)
  library(ggplot2)
  library(stringr)
})

input_dir <- "04.DEGs/01.DEG_celltype"
outdir <- "06.sc_enrichment_analysis"

for (d in c("01_GO", "02_KEGG", "03_Summary", "04_GeneLists")) {
  dir.create(file.path(outdir, d), recursive = TRUE, showWarnings = FALSE)
}

files <- list.files(input_dir, pattern = "\\.csv$", full.names = TRUE)
if (!length(files)) stop("未找到 DEG CSV 文件，请检查 input_dir。")

safe_name <- function(x) {
  substr(gsub("[^A-Za-z0-9_-]", "_", x), 1, 150)
}

map_genes <- function(genes) {
  suppressMessages(
    bitr(
      unique(genes),
      fromType = "SYMBOL",
      toType = "ENTREZID",
      OrgDb = org.Rn.eg.db
    )
  )
}

go_all <- list()
kegg_all <- list()

for (f in files) {
  message("Processing: ", basename(f))

  deg <- read.csv(f, check.names = FALSE, stringsAsFactors = FALSE)

  required <- c("gene", "p_val_adj", "cell_type", "comparison")
  if (!all(required %in% names(deg))) {
    warning("跳过字段不完整的文件：", basename(f))
    next
  }

  genes <- deg %>%
    filter(
      !is.na(gene), gene != "",
      !is.na(p_val_adj), p_val_adj < 0.05
    ) %>%
    pull(gene) %>%
    unique()

  if (length(genes) < 5) {
    message("显著基因少于 5 个，跳过：", basename(f))
    next
  }

  prefix <- safe_name(tools::file_path_sans_ext(basename(f)))

  write.csv(
    data.frame(gene = genes),
    file.path(outdir, "04_GeneLists", paste0(prefix, "_DEGs.csv")),
    row.names = FALSE
  )

  mapped <- tryCatch(map_genes(genes), error = function(e) NULL)

  if (is.null(mapped) || nrow(mapped) < 5) {
    warning("可映射到大鼠 Entrez ID 的基因不足：", basename(f))
    next
  }

  ids <- unique(mapped$ENTREZID)

  go <- tryCatch(
    enrichGO(
      gene = ids,
      OrgDb = org.Rn.eg.db,
      keyType = "ENTREZID",
      ont = "ALL",
      pAdjustMethod = "BH",
      pvalueCutoff = 1,
      qvalueCutoff = 1,
      readable = TRUE
    ),
    error = function(e) NULL
  )

  if (!is.null(go) && nrow(as.data.frame(go)) > 0) {
    gd <- as.data.frame(go)
    gd$cell_type <- deg$cell_type[1]
    gd$comparison <- deg$comparison[1]
    gd$source_file <- basename(f)

    write.csv(
      gd,
      file.path(outdir, "01_GO", paste0(prefix, "_GO.csv")),
      row.names = FALSE
    )

    go_all[[prefix]] <- gd

    gp <- gd %>%
      filter(
        ONTOLOGY %in% c("BP", "CC", "MF"),
        !is.na(p.adjust),
        p.adjust < 0.05
      ) %>%
      group_by(ONTOLOGY) %>%
      arrange(p.adjust, .by_group = TRUE) %>%
      slice_head(n = 10) %>%
      ungroup()

    if (nrow(gp) > 0) {
      gp$GeneRatioNum <- vapply(
        strsplit(gp$GeneRatio, "/", fixed = TRUE),
        function(z) as.numeric(z[1]) / as.numeric(z[2]),
        numeric(1)
      )

      gp$Description <- make.unique(as.character(gp$Description))
      gp$Description <- factor(
        gp$Description,
        levels = rev(unique(gp$Description))
      )

      p <- ggplot(
        gp,
        aes(
          x = GeneRatioNum,
          y = Description,
          size = Count,
          color = p.adjust
        )
      ) +
        geom_point(alpha = 0.9) +
        facet_grid(
          ONTOLOGY ~ .,
          scales = "free_y",
          space = "free_y"
        ) +
        scale_color_gradient(
          low = "#B2182B",
          high = "#2166AC",
          name = "Adjusted P"
        ) +
        scale_size_continuous(range = c(2.5, 8), name = "Gene Count") +
        labs(
          title = paste(gsub("_", " ", prefix), "GO Enrichment"),
          x = "Gene Ratio",
          y = NULL
        ) +
        theme_classic(base_size = 12) +
        theme(
          plot.title = element_text(hjust = 0.5, face = "bold"),
          axis.text.y = element_text(color = "black", size = 9),
          axis.text.x = element_text(color = "black"),
          strip.background = element_rect(fill = "grey90", color = "grey70"),
          strip.text.y = element_text(face = "bold"),
          legend.title = element_text(face = "bold")
        )

      ggsave(
        file.path(outdir, "01_GO", paste0(prefix, "_GO_BP_CC_MF.pdf")),
        p, width = 10, height = 9
      )
      ggsave(
        file.path(outdir, "01_GO", paste0(prefix, "_GO_BP_CC_MF.png")),
        p, width = 10, height = 9, dpi = 600, bg = "white"
      )
    }
  }

  kegg <- tryCatch(
    enrichKEGG(
      gene = ids,
      organism = "rno",
      keyType = "ncbi-geneid",
      pAdjustMethod = "BH",
      pvalueCutoff = 1,
      qvalueCutoff = 1
    ),
    error = function(e) NULL
  )

  if (!is.null(kegg) && nrow(as.data.frame(kegg)) > 0) {
    kegg <- tryCatch(
      setReadable(kegg, OrgDb = org.Rn.eg.db, keyType = "ENTREZID"),
      error = function(e) kegg
    )

    kd <- as.data.frame(kegg)
    kd$cell_type <- deg$cell_type[1]
    kd$comparison <- deg$comparison[1]
    kd$source_file <- basename(f)

    write.csv(
      kd,
      file.path(outdir, "02_KEGG", paste0(prefix, "_KEGG.csv")),
      row.names = FALSE
    )

    kegg_all[[prefix]] <- kd

    kp <- kd %>%
      filter(!is.na(p.adjust), p.adjust < 0.05) %>%
      arrange(p.adjust) %>%
      slice_head(n = 20)

    if (nrow(kp) > 0) {
      kp$GeneRatioNum <- vapply(
        strsplit(kp$GeneRatio, "/", fixed = TRUE),
        function(z) as.numeric(z[1]) / as.numeric(z[2]),
        numeric(1)
      )

      kp$Description <- factor(
        kp$Description,
        levels = rev(unique(kp$Description))
      )

      p <- ggplot(
        kp,
        aes(
          x = GeneRatioNum,
          y = Description,
          size = Count,
          color = p.adjust
        )
      ) +
        geom_point(alpha = 0.9) +
        scale_color_gradient(
          low = "#B2182B",
          high = "#2166AC",
          name = "Adjusted P"
        ) +
        scale_size_continuous(range = c(2.5, 8), name = "Gene Count") +
        labs(
          title = paste(gsub("_", " ", prefix), "KEGG Enrichment"),
          x = "Gene Ratio",
          y = NULL
        ) +
        theme_classic(base_size = 12) +
        theme(
          plot.title = element_text(hjust = 0.5, face = "bold"),
          axis.text.y = element_text(color = "black", size = 9),
          axis.text.x = element_text(color = "black"),
          legend.title = element_text(face = "bold")
        )

      ggsave(
        file.path(outdir, "02_KEGG", paste0(prefix, "_KEGG.pdf")),
        p, width = 10, height = 7
      )
      ggsave(
        file.path(outdir, "02_KEGG", paste0(prefix, "_KEGG.png")),
        p, width = 10, height = 7, dpi = 600, bg = "white"
      )
    }
  }
}

if (length(go_all)) {
  go_df <- bind_rows(go_all)

  write.csv(
    go_df,
    file.path(outdir, "03_Summary", "All_GO_enrichment.csv"),
    row.names = FALSE
  )

  write.csv(
    filter(go_df, !is.na(p.adjust), p.adjust < 0.05),
    file.path(outdir, "03_Summary", "Significant_GO_enrichment.csv"),
    row.names = FALSE
  )
}

if (length(kegg_all)) {
  kegg_df <- bind_rows(kegg_all)

  write.csv(
    kegg_df,
    file.path(outdir, "03_Summary", "All_KEGG_enrichment.csv"),
    row.names = FALSE
  )

  write.csv(
    filter(kegg_df, !is.na(p.adjust), p.adjust < 0.05),
    file.path(outdir, "03_Summary", "Significant_KEGG_enrichment.csv"),
    row.names = FALSE
  )
}

message("Analysis completed: ", normalizePath(outdir))

#####################
library(ClusterGVis)
library(org.Rn.eg.db)
library(Seurat)
library(dplyr)
library(jjAnno)

dir.create("06.sc_enrichment_analysis", showWarnings = FALSE)

pbmc <- readRDS("scRNA_seurat_v3_cell_type_rcellmarker.rds")

pbmc.markers.all <- read.csv('03.basic_pic/10_cluster_markers_cell_type.csv')

conditions <- unique(pbmc@meta.data$condition)

for (cond in conditions) {
  
  message("Processing condition: ", cond)
  
  sub_obj <- subset(pbmc, subset = condition == cond)
  
  Idents(sub_obj) <- "cell_type"
  
  valid_cells <- unique(sub_obj@meta.data$cell_type)
  
  pbmc.markers <- pbmc.markers.all %>%
    dplyr::filter(cluster %in% valid_cells) %>%
    dplyr::group_by(cluster) %>%
    dplyr::top_n(n = 20, wt = avg_log2FC) %>%
    dplyr::ungroup() %>%
    as.data.frame()
  
  pbmc.markers$cluster <- factor(pbmc.markers$cluster,
                                 levels = unique(pbmc.markers$cluster))
  
  st.data <- prepareDataFromscRNA(object = sub_obj,
                                  diffData = pbmc.markers,
                                  showAverage = TRUE)
  
  enrich <- enrichCluster(object = st.data,
                          OrgDb = org.Rn.eg.db,
                          type = "BP",
                          organism = "rno",
                          pvalueCutoff = 0.5,
                          topn = 5,
                          seed = 5201314)
  
  n_cluster <- length(unique(pbmc.markers$cluster))
  
  pdf(file.path("06.sc_enrichment_analysis", paste0(cond, "_line.pdf")),
      height = 10, width = 14, onefile = FALSE)
  print(visCluster(object = st.data, plot.type = "line"))
  dev.off()
  
  pdf(file.path("06.sc_enrichment_analysis", paste0(cond, "_heatmap.pdf")),
      height = 10, width = 6, onefile = FALSE)
  print(visCluster(object = st.data,
                   plot.type = "heatmap",
                   column_names_rot = 45,
                   cluster.order = c(1:n_cluster)))
  dev.off()
  
  pdf(file.path("06.sc_enrichment_analysis", paste0(cond, "_both.pdf")),
      height = 18, width = 14, onefile = FALSE)
  print(visCluster(object = st.data,
                   plot.type = "both",
                   column_names_rot = 45,
                   show_row_dend = FALSE,
                   annoTerm.data = enrich,
                   line.side = "left",
                   cluster.order = c(1:n_cluster),
                   go.col = rep(jjAnno::useMyCol("stallion", n = n_cluster), each = 5),
                   add.bar = TRUE))
  dev.off()
}

library(clusterProfiler)
library(org.Rn.eg.db)

enrich_list <- list()

for (grp in unique(pbmc.markers$cluster)) {
  
  genes <- pbmc.markers$gene[pbmc.markers$cluster == grp]
  genes <- unique(as.character(genes))
  genes <- genes[!is.na(genes) & genes != ""]
  
  if (length(genes) < 3) next
  
  ego <- tryCatch(
    enrichGO(gene          = genes,
             OrgDb         = org.Rn.eg.db,
             keyType       = "SYMBOL",
             ont           = "BP",
             pAdjustMethod = "BH",
             pvalueCutoff  = 0.5,
             qvalueCutoff  = 0.5,
             readable      = TRUE),
    error = function(e) NULL
  )
  
  if (is.null(ego)) next
  
  df <- as.data.frame(ego)
  df$group <- grp
  enrich_list[[as.character(grp)]] <- df
}

enrich_full <- dplyr::bind_rows(enrich_list)

write.csv(enrich_full,
          file = file.path("06.sc_enrichment_analysis", paste0(cond, "_enrich.csv")),
          row.names = FALSE)
