## 02_celltype_plots.R
## GitHub-ready (no IO)
## Required objects:
## - seu_obj: Seurat object with identities set (Idents)
## Optional:
## - markers_tbl: marker table for selecting features

source("R/utils.R")
dedupe_library(c("Seurat", "ggplot2", "dplyr"))

stop_if_missing("seu_obj")

# Cell counts per identity
cell_counts <- as.data.frame(table(Idents(seu_obj)))
colnames(cell_counts) <- c("cell_type", "n_cells")

p_bar <- ggplot(cell_counts, aes(x = n_cells, y = cell_type)) +
  geom_col()
print(p_bar)

# DotPlot using top markers if provided
if (exists("markers_tbl", inherits = TRUE)) {
  top_genes <- markers_tbl %>%
    group_by(cluster) %>%
    slice_max(order_by = avg_log2FC, n = 3, with_ties = FALSE) %>%
    pull(gene) %>%
    unique()

  p_dot <- DotPlot(seu_obj, features = top_genes)
  print(p_dot)
}
