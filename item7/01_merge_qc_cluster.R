## 01_merge_qc_cluster.R
## GitHub-ready (no IO)
## Required objects (provide before running):
## - seurat_list OR sce_all

source("R/utils.R")
dedupe_library(c("Seurat", "dplyr", "stringr"))

if (!exists("sce_all", inherits = TRUE)) {
  stop_if_missing("seurat_list")
  sce_all <- merge(x = seurat_list[[1]], y = seurat_list[-1])
}

# Basic QC metrics
sce_all[["percent_mt"]] <- PercentageFeatureSet(sce_all, pattern = "^MT-")
sce_all[["percent_rp"]] <- PercentageFeatureSet(sce_all, pattern = "^RP[SL]")

# Minimal preprocessing (no detailed parameter exposure)
sce_all <- NormalizeData(sce_all)
sce_all <- FindVariableFeatures(sce_all)
sce_all <- ScaleData(sce_all)
sce_all <- RunPCA(sce_all)

sce_all <- FindNeighbors(sce_all, dims = 1:20)
sce_all <- FindClusters(sce_all)
sce_all <- RunUMAP(sce_all, dims = 1:20)
sce_all <- RunTSNE(sce_all, dims = 1:20)

invisible(sce_all)
