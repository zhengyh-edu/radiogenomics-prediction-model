#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(timeROC)
  library(ggplot2)
})

source(file.path("R", "utils_io.R"))

input_rds <- file.path("data", "processed", "survival_input.rds")
score_csv <- file.path("data", "processed", "cox_risk_score.csv")
out_png <- file.path("figures", "time_dependent_roc.png")

obj <- load_rds(input_rds)
meta <- obj$meta
scores <- read_csv_strict(score_csv)
assert_cols(scores, c("ID", "risk_score"), "risk_score")

df <- merge(meta, scores, by = "ID", all.x = TRUE)

# Time points (same unit as meta$time)
times <- c(12, 36, 60)

res <- with(df, timeROC(T = time, delta = event, marker = risk_score, cause = 1, times = times, iid = TRUE))

plot_df <- data.frame(
  fpr = as.vector(res$FP),
  tpr = as.vector(res$TP),
  time = rep(factor(times), each = nrow(res$TP))
)

p <- ggplot(plot_df, aes(x = fpr, y = tpr, linetype = time)) +
  geom_line() +
  geom_abline(intercept = 0, slope = 1) +
  labs(x = "1 - Specificity", y = "Sensitivity", linetype = "Time") +
  theme_bw()

dir.create(dirname(out_png), recursive = TRUE, showWarnings = FALSE)
ggsave(out_png, p, width = 6, height = 5)
message("Wrote: ", out_png)
