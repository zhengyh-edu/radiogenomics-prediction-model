#!/usr/bin/env Rscript

# GEO multi-dataset processing pipeline



suppressPackageStartupMessages({
  library(GEOquery)
  library(limma)
  library(stringr)
  library(dplyr)
  library(sva)
  library(AnnoProbe)
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(ggplot2)
  library(pheatmap)
  library(FactoMineR)
  library(factoextra)
  library(optparse)
})

# ------------------------------
# Config
# ------------------------------
DATASETS <- list(
  list(
    gse = "GSE68417",
    platform = "GPL6244",
    sample_keep_regex = NULL,
    log2_transform = FALSE,
    normal_regex = "Kidney"  # user-provided heuristic
  ),
  list(
    gse = "GSE76351",
    platform = "GPL11532",
    sample_keep_regex = NULL,
    log2_transform = FALSE,
    normal_regex = "Normal"
  ),
  list(
    gse = "GSE46699",
    platform = "GPL570",
    sample_keep_regex = NULL,
    log2_transform = FALSE,
    normal_regex = "normal"
  ),
  list(
    gse = "GSE53000",
    platform = "GPL6244",
    sample_keep_regex = NULL,
    log2_transform = FALSE,
    normal_regex = "Normal"
  ),
  list(
    gse = "GSE53757",
    platform = "GPL570",
    sample_keep_regex = NULL,
    log2_transform = TRUE,
    normal_regex = "\\bN\\b"  # user-provided heuristic
  ),
  list(
    gse = "GSE36895",
    platform = "GPL570",
    sample_keep_regex = "Normal cortex of patient|ccRCC tumor of patient",
    log2_transform = FALSE,
    normal_regex = "Normal"
  ),
  list(
    gse = "GSE15641",
    platform = "GPL96",
    sample_keep_regex = "normal kidney sample|clear cell RCC kidney tumor sample",
    log2_transform = TRUE,
    normal_regex = "normal"
  )
)

# ------------------------------
# Helpers
# ------------------------------

stop_if_missing_pkgs <- function() {
  pkgs <- c(
    "GEOquery","limma","stringr","dplyr","sva","AnnoProbe",
    "clusterProfiler","org.Hs.eg.db","ggplot2","pheatmap",
    "FactoMineR","factoextra","optparse"
  )
  missing <- pkgs[!vapply(pkgs, requireNamespace, FUN.VALUE = logical(1), quietly = TRUE)]
  if (length(missing) > 0) {
    stop(
      "Missing packages: ", paste(missing, collapse = ", "), "\n",
      "Install them before running. (Bioconductor packages: clusterProfiler, org.Hs.eg.db)",
      call. = FALSE
    )
  }
}

download_one_gse <- function(gse_id, destdir = ".") {
  message("Downloading ", gse_id, " ...")
  eset <- getGEO(gse_id, destdir = destdir, getGPL = FALSE)
  if (length(eset) < 1) stop("No ExpressionSet returned for ", gse_id, call. = FALSE)
  eset[[1]]
}

extract_exp_pd <- function(eset) {
  exp <- exprs(eset)
  pd <- pData(eset)
  list(exp = exp, pd = pd)
}

filter_samples_by_title <- function(pd, keep_regex) {
  if (is.null(keep_regex) || is.na(keep_regex) || keep_regex == "") return(pd)
  keep <- str_detect(pd$title, keep_regex)
  pd[keep, , drop = FALSE]
}

align_exp_to_pd <- function(exp, pd) {
  # Ensure columns of expression match rows of phenotype
  if (!identical(rownames(pd), colnames(exp))) {
    exp <- exp[, match(rownames(pd), colnames(exp)), drop = FALSE]
  }
  exp
}

normalize_exp <- function(exp, log2_transform = FALSE) {
  if (log2_transform) {
    exp <- log2(exp + 1)
  }
  normalizeBetweenArrays(exp)
}

annotate_to_symbol <- function(exp, platform_id) {
  # Map probe_id -> gene symbol
  ids <- AnnoProbe::idmap(platform_id)
  if (!all(c("probe_id", "symbol") %in% colnames(ids))) {
    stop("Annotation table for ", platform_id, " does not have probe_id/symbol columns.", call. = FALSE)
  }

  exp_df <- as.data.frame(exp)
  exp_df$probe_id <- rownames(exp_df)

  ids2 <- ids %>%
    distinct(probe_id, symbol, .keep_all = TRUE) %>%
    filter(!is.na(symbol), symbol != "")

  merged <- inner_join(exp_df, ids2[, c("probe_id", "symbol")], by = "probe_id")
  if (nrow(merged) == 0) {
    stop("No probes matched during annotation (platform=", platform_id, ").", call. = FALSE)
  }

  # Collapse multiple probes per symbol by mean
  merged <- merged %>%
    select(-probe_id) %>%
    group_by(symbol) %>%
    summarise(across(where(is.numeric), ~ mean(.x, na.rm = TRUE)), .groups = "drop")

  out <- as.matrix(merged[, -1, drop = FALSE])
  rownames(out) <- merged$symbol
  out
}

infer_group_from_title <- function(pd, normal_regex) {
  ifelse(str_detect(pd$title, normal_regex), "Normal", "Tumor")
}

plot_pca_pdf <- function(exp_mat, batch_factor, outfile) {
  pdf(outfile, width = 7, height = 6)
  pca <- FactoMineR::PCA(t(exp_mat), graph = FALSE)
  print(
    factoextra::fviz_pca_ind(
      pca,
      geom = "point",
      col.ind = batch_factor,
      addEllipses = TRUE,
      legend.title = "Batch"
    )
  )
  dev.off()
}

run_limma <- function(exp_mat, group_factor, logfc = 1.0, fdr = 0.05) {
  design <- model.matrix(~ group_factor)
  fit <- lmFit(exp_mat, design)
  fit <- eBayes(fit)
  deg <- topTable(fit, coef = 2, number = Inf, sort.by = "P")

  deg <- deg %>%
    mutate(
      Change = case_when(
        adj.P.Val < fdr & logFC >  logfc ~ "Up",
        adj.P.Val < fdr & logFC < -logfc ~ "Down",
        TRUE ~ "Stable"
      ),
      Symbol = rownames(deg)
    )
  deg
}

plot_volcano <- function(deg, logfc, fdr, outfile) {
  p <- ggplot(deg, aes(x = logFC, y = -log10(adj.P.Val))) +
    geom_point(aes(color = Change), alpha = 0.5, size = 1.6) +
    geom_vline(xintercept = c(-logfc, logfc), linetype = 4) +
    geom_hline(yintercept = -log10(fdr), linetype = 4) +
    theme_bw()

  ggsave(outfile, p, width = 7, height = 5)
}

plot_deg_heatmap <- function(exp_mat, deg, outfile, top_n = 100) {
  sig <- deg %>% filter(Change != "Stable")
  if (nrow(sig) == 0) {
    warning("No significant genes found; skipping heatmap.")
    return(invisible(NULL))
  }

  top <- sig %>%
    arrange(adj.P.Val) %>%
    head(min(top_n, nrow(sig)))

  m <- exp_mat[top$Symbol, , drop = FALSE]

  pdf(outfile, width = 9, height = 7)
  pheatmap::pheatmap(
    m,
    show_colnames = FALSE,
    show_rownames = FALSE,
    scale = "row"
  )
  dev.off()
}

run_enrichment <- function(symbols, out_prefix) {
  # Convert SYMBOL -> ENTREZID
  s2e <- bitr(
    symbols,
    fromType = "SYMBOL",
    toType = "ENTREZID",
    OrgDb = org.Hs.eg.db
  )
  if (is.null(s2e) || nrow(s2e) == 0) {
    warning("No SYMBOLs converted to ENTREZID; skipping enrichment.")
    return(invisible(NULL))
  }

  gene_diff <- unique(s2e$ENTREZID)

  ego <- enrichGO(
    gene = gene_diff,
    OrgDb = org.Hs.eg.db,
    ont = "ALL",
    readable = TRUE
  )

  ekk <- enrichKEGG(
    gene = gene_diff,
    organism = "hsa"
  )
  ekk <- setReadable(ekk, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")

  saveRDS(list(ego = ego, ekk = ekk, mapping = s2e), paste0(out_prefix, "_enrichment.rds"))

  pdf(paste0(out_prefix, "_GO_dotplot.pdf"), width = 9, height = 7)
  print(dotplot(ego, split = "ONTOLOGY") + facet_grid(ONTOLOGY ~ ., scales = "free_y"))
  dev.off()

  pdf(paste0(out_prefix, "_KEGG_dotplot.pdf"), width = 9, height = 7)
  print(dotplot(ekk))
  dev.off()
}

# ------------------------------
# Main
# ------------------------------

main <- function(outdir = "results", geo_cache = "geo_cache", do_plots = TRUE) {
  stop_if_missing_pkgs()
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  dir.create(geo_cache, showWarnings = FALSE, recursive = TRUE)

  exps <- list()
  pds  <- list()
  groups <- list()

  for (d in DATASETS) {
    eset <- download_one_gse(d$gse, destdir = geo_cache)
    ep <- extract_exp_pd(eset)

    pd <- filter_samples_by_title(ep$pd, d$sample_keep_regex)
    exp <- align_exp_to_pd(ep$exp, pd)

    exp <- normalize_exp(exp, log2_transform = d$log2_transform)
    exp <- annotate_to_symbol(exp, d$platform)

    exps[[d$gse]] <- exp
    pds[[d$gse]]  <- pd
    groups[[d$gse]] <- infer_group_from_title(pd, d$normal_regex)

    message(d$gse, ": ", nrow(exp), " genes x ", ncol(exp), " samples")
  }

  common_symbols <- Reduce(intersect, lapply(exps, rownames))
  if (length(common_symbols) == 0) stop("No common genes across datasets after annotation.", call. = FALSE)

  exps2 <- lapply(exps, function(m) m[common_symbols, , drop = FALSE])
  exp_merged <- do.call(cbind, exps2)

  dataset_label <- rep(names(exps2), times = vapply(exps2, ncol, integer(1)))
  batch <- factor(dataset_label)

  group_label <- unlist(groups, use.names = FALSE)
  Group <- factor(group_label, levels = c("Normal", "Tumor"))

  write.csv(exp_merged, file = file.path(outdir, "expression_merged.csv"))
  saveRDS(list(exp = exp_merged, Group = Group, batch = batch), file.path(outdir, "merged_inputs.rds"))

  if (do_plots) {
    plot_pca_pdf(exp_merged, batch, file.path(outdir, "PCA_before_combat.pdf"))
  }

  exp_combat <- ComBat(dat = exp_merged, batch = batch)
  write.csv(exp_combat, file = file.path(outdir, "expression_combat.csv"))
  saveRDS(exp_combat, file.path(outdir, "expression_combat.rds"))

  if (do_plots) {
    plot_pca_pdf(exp_combat, batch, file.path(outdir, "PCA_after_combat.pdf"))
  }

  # Differential expression
  LOGFC_T <- 1.0
  FDR_T <- 0.05
  deg <- run_limma(exp_combat, Group, logfc = LOGFC_T, fdr = FDR_T)
  write.csv(deg, file.path(outdir, "deg_limma.csv"), row.names = FALSE)
  saveRDS(deg, file.path(outdir, "deg_limma.rds"))

  if (do_plots) {
    plot_volcano(deg, LOGFC_T, FDR_T, file.path(outdir, "volcano.png"))
    plot_deg_heatmap(exp_combat, deg, file.path(outdir, "deg_heatmap_top100.pdf"), top_n = 100)
  }

  # Enrichment (significant genes)
  sig_symbols <- deg %>% filter(Change != "Stable") %>% pull(Symbol)
  run_enrichment(sig_symbols, file.path(outdir, "sig"))

  message("Done. Outputs saved to: ", normalizePath(outdir))
}

option_list <- list(
  make_option(c("-o", "--outdir"), type = "character", default = "results", help = "Output directory [default: %default]"),
  make_option(c("-c", "--cache"),  type = "character", default = "geo_cache", help = "GEO cache directory [default: %default]"),
  make_option(c("--no-plots"), action = "store_true", default = FALSE, help = "Disable plotting" )
)

opt <- parse_args(OptionParser(option_list = option_list))
main(outdir = opt$outdir, geo_cache = opt$cache, do_plots = !opt$`no-plots`)
