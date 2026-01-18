#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(survival)
})

source(file.path("R", "utils_io.R"))

input_rds <- file.path("data", "processed", "survival_input.rds")
genes_path <- file.path("data", "processed", "lasso_genes.csv")
out_rds <- file.path("data", "processed", "cox_model.rds")
out_csv <- file.path("data", "processed", "cox_risk_score.csv")

obj <- load_rds(input_rds)
expr <- obj$expr
meta <- obj$meta

genes_df <- read_csv_strict(genes_path)
assert_cols(genes_df, c("gene"), "lasso_genes")
genes <- intersect(genes_df$gene, rownames(expr))
if (length(genes) == 0) stop("No selected genes found in expression matrix")

dat <- meta
for (g in genes) {
  dat[[g]] <- as.numeric(expr[g, dat$ID])
}

# Optional: add clinical covariates if present; keep this list short
covariates <- intersect(c("age", "gender", "stage"), colnames(dat))
terms <- c(covariates, genes)
form <- as.formula(paste("Surv(time, event) ~", paste(terms, collapse = " + ")))

fit <- coxph(form, data = dat)
score <- as.numeric(stats::predict(fit, type = "lp"))
score_df <- data.frame(ID = dat$ID, risk_score = score)
score_df$risk_group <- ifelse(score_df$risk_score < stats::median(score_df$risk_score), "Low", "High")

save_rds(list(model = fit, genes = genes, covariates = covariates), out_rds)
write_csv(score_df, out_csv)

message("Wrote: ", out_rds)
message("Wrote: ", out_csv)
