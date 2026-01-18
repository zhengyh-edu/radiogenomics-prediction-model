#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(survival)
  library(ggplot2)
})

source(file.path("R", "utils_io.R"))

input_rds <- file.path("data", "processed", "survival_input.rds")
out_png <- file.path("figures", "km_plot.png")

obj <- load_rds(input_rds)
meta <- obj$meta

# Change this to any categorical column in meta
stratify_by <- "group"

if (!stratify_by %in% colnames(meta)) {
  stop(paste0("Column not found in meta: ", stratify_by))
}

meta[[stratify_by]] <- as.factor(meta[[stratify_by]])
fit <- survfit(Surv(time, event) ~ meta[[stratify_by]], data = meta)

# Minimal KM plot
plot_df <- data.frame(
  time = fit$time,
  surv = fit$surv,
  strata = rep(names(fit$strata), fit$strata)
)

p <- ggplot(plot_df, aes(x = time, y = surv, group = strata, linetype = strata)) +
  geom_step() +
  labs(x = "Time", y = "Survival probability", linetype = stratify_by) +
  theme_bw()

dir.create(dirname(out_png), recursive = TRUE, showWarnings = FALSE)
ggsave(out_png, p, width = 6, height = 5)
message("Wrote: ", out_png)
