# Utilities for I/O and lightweight preprocessing

assert_cols <- function(df, cols, df_name = "data") {
  missing <- setdiff(cols, colnames(df))
  if (length(missing) > 0) {
    stop(paste0(df_name, " is missing required columns: ", paste(missing, collapse = ", ")))
  }
}

read_csv_strict <- function(path, stringsAsFactors = FALSE, check.names = FALSE) {
  if (!file.exists(path)) {
    stop(paste0("File not found: ", path))
  }
  utils::read.csv(path, stringsAsFactors = stringsAsFactors, check.names = check.names)
}

write_csv <- function(df, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(df, file = path, row.names = FALSE)
}

save_rds <- function(obj, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  saveRDS(obj, file = path)
}

load_rds <- function(path) {
  if (!file.exists(path)) stop(paste0("File not found: ", path))
  readRDS(path)
}

simple_impute <- function(df) {
  out <- df
  for (nm in names(out)) {
    v <- out[[nm]]
    if (is.numeric(v)) {
      if (anyNA(v)) {
        med <- stats::median(v, na.rm = TRUE)
        v[is.na(v)] <- med
      }
      out[[nm]] <- v
    } else {
      v <- as.character(v)
      v[v == ""] <- NA
      if (anyNA(v)) {
        tab <- sort(table(v), decreasing = TRUE)
        mode_val <- if (length(tab) == 0) NA_character_ else names(tab)[1]
        v[is.na(v)] <- mode_val
      }
      out[[nm]] <- factor(v)
    }
  }
  out
}
