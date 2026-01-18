#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(rms)
  library(survival)
})

source(file.path("R", "utils_io.R"))

input_rds <- file.path("data", "processed", "survival_input.rds")
score_csv <- file.path("data", "processed", "cox_risk_score.csv")
out_png <- file.path("figures", "nomogram.png")

obj <- load_rds(input_rds)
meta <- obj$meta
scores <- read_csv_strict(score_csv)
assert_cols(scores, c("ID", "risk_score"), "risk_score")

df <- merge(meta, scores, by = "ID", all.x = TRUE)

# Choose covariates if available
covariates <- intersect(c("age", "stage", "gender"), colnames(df))
terms <- c(covariates, "risk_score")
form <- as.formula(paste("Surv(time, event) ~", paste(terms, collapse = " + ")))

# Basic imputation for missing values
df2 <- df[, c("time", "event", terms), drop = FALSE]
df2 <- simple_impute(df2)

dd <- datadist(df2)
options(datadist = "dd")
fit <- cph(form, data = df2, x = TRUE, y = TRUE, surv = TRUE)

surv_fun <- Survival(fit)

# Time points (same unit as df2$time)
time_points <- c(12, 36, 60)
fun_list <- lapply(time_points, function(t) {
  function(lp) surv_fun(t, lp)
})
fun_labels <- paste0(time_points, "-time survival")

nom <- nomogram(fit, fun = fun_list, funlabel = fun_labels, lp = TRUE)

dir.create(dirname(out_png), recursive = TRUE, showWarnings = FALSE)
png(out_png, width = 1200, height = 800, res = 150)
plot(nom)
dev.off()

message("Wrote: ", out_png)
