#!/usr/bin/env Rscript

source(file.path("R", "utils_io.R"))

expr_path <- file.path("data", "raw", "expression_tpm.csv")
clin_path <- file.path("data", "raw", "clinical_survival.csv")
out_rds <- file.path("data", "processed", "survival_input.rds")

# expression_tpm.csv: first column 'gene', remaining columns are sample IDs
expr_df <- read_csv_strict(expr_path, check.names = FALSE)
assert_cols(expr_df, c("gene"), "expression_tpm")
rownames_expr <- expr_df$gene
expr_df$gene <- NULL
expr <- as.matrix(expr_df)
rownames(expr) <- rownames_expr

# clinical_survival.csv: columns ID, time, event (event must be 0/1)
meta <- read_csv_strict(clin_path, check.names = FALSE)
assert_cols(meta, c("ID", "time", "event"), "clinical_survival")
meta$ID <- as.character(meta$ID)
meta$time <- as.numeric(meta$time)
meta$event <- as.integer(meta$event)

common <- intersect(meta$ID, colnames(expr))
if (length(common) == 0) stop("No overlapping IDs between expression and clinical tables")
meta <- meta[match(common, meta$ID), , drop = FALSE]
expr <- expr[, common, drop = FALSE]
stopifnot(identical(meta$ID, colnames(expr)))

save_rds(list(expr = expr, meta = meta), out_rds)
message("Wrote: ", out_rds)
