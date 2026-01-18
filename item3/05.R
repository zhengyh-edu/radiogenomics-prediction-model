#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
})

source(file.path("R", "utils_io.R"))

input_rds <- file.path("data", "processed", "survival_input.rds")
score_csv <- file.path("data", "processed", "cox_risk_score.csv")
out_png <- file.path("figures", "risk_summary.png")

obj <- load_rds(input_rds)
meta <- obj$meta
scores <- read_csv_strict(score_csv)
assert_cols(scores, c("ID", "risk_score", "risk_group"), "risk_score")

df <- merge(meta, scores, by = "ID", all.x = TRUE)
df <- df[order(df$risk_score), ]
df$idx <- seq_len(nrow(df))

df$status <- ifelse(df$event == 1, "Event", "Censored")

p1 <- ggplot(df, aes(x = idx, y = risk_score, shape = risk_group)) +
  geom_point() +
  labs(x = "Samples (sorted)", y = "Risk score") +
  theme_bw()

p2 <- ggplot(df, aes(x = idx, y = time, shape = status)) +
  geom_point() +
  labs(x = "Samples (sorted)", y = "Time") +
  theme_bw()

dir.create(dirname(out_png), recursive = TRUE, showWarnings = FALSE)
# Save as two pages (PDF) is possible, but keep one file: stack using patchwork if installed
if (requireNamespace("patchwork", quietly = TRUE)) {
  library(patchwork)
  g <- p1 / p2
  ggsave(out_png, g, width = 7, height = 8)
} else {
  ggsave(out_png, p1, width = 7, height = 4)
}

message("Wrote: ", out_png)
