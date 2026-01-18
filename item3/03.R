#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(survival)
  library(glmnet)
})

source(file.path("R", "utils_io.R"))

input_rds <- file.path("data", "processed", "survival_input.rds")
out_model <- file.path("data", "processed", "lasso_model.rds")
out_genes <- file.path("data", "processed", "lasso_genes.csv")
out_scores <- file.path("data", "processed", "lasso_risk_score.csv")

obj <- load_rds(input_rds)
expr <- obj$expr
meta <- obj$meta

x <- t(expr)
y <- Surv(meta$time, meta$event)

set.seed(1)
cvfit <- cv.glmnet(x, y, family = "cox")
coef_mat <- coef(cvfit, s = "lambda.min")
idx <- which(as.numeric(coef_mat) != 0)
sel_genes <- rownames(coef_mat)[idx]

save_rds(cvfit, out_model)
write_csv(data.frame(gene = sel_genes), out_genes)

score <- as.numeric(predict(cvfit, newx = x, s = "lambda.min"))
score_df <- data.frame(ID = meta$ID, risk_score = score)
write_csv(score_df, out_scores)

message("Wrote: ", out_model)
message("Wrote: ", out_genes)
message("Wrote: ", out_scores)
