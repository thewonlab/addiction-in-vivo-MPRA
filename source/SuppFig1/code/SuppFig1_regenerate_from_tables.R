#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(tibble)
  library(tidyr)
})

script_args <- commandArgs(FALSE)
file_eq_idx <- grep("^--file=", script_args)
file_flag_idx <- match("-f", script_args)
if (length(file_eq_idx) > 0) {
  script_path <- sub("^--file=", "", script_args[file_eq_idx[1]])
} else if (!is.na(file_flag_idx) && length(script_args) >= file_flag_idx + 1) {
  script_path <- script_args[file_flag_idx + 1]
} else {
  script_path <- ""
}
if (is.na(script_path) || script_path == "") script_path <- file.path(getwd(), "SuppFig1_regenerate_from_tables.R")

supp_dir <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
table_dir <- file.path(supp_dir, "tables")
plot_dir <- file.path(supp_dir, "plots")

plot_umap <- function(umap_df, color_col, out_name, title, manual_values = NULL) {
  p <- ggplot(umap_df, aes(x = UMAP1, y = UMAP2, label = sample, color = .data[[color_col]])) +
    geom_point(size = 3) +
    geom_text(vjust = -0.7, size = 3) +
    theme_bw() +
    labs(title = title, color = color_col)

  if (!is.null(manual_values)) {
    p <- p + scale_color_manual(values = manual_values)
  }

  pdf(file.path(plot_dir, out_name))
  print(p)
  dev.off()
}

umap_path <- file.path(table_dir, "SuppFig1c_umap_coordinates_covariates.csv")
if (file.exists(umap_path)) {
  umap_df <- read.csv(umap_path, check.names = FALSE)
  plot_umap(
    umap_df,
    "Sex",
    "SuppFig1c_UMAP_with_sex.regenerated.pdf",
    "UMAP with Sex",
    c("F" = "#fae2d5", "M" = "#b1ecea")
  )
  plot_umap(umap_df, "RIN", "SuppFig1c_UMAP_with_RIN.regenerated.pdf", "UMAP with RIN")
  plot_umap(umap_df, "Virus", "SuppFig1c_UMAP_with_Virus.regenerated.pdf", "UMAP with Virus")
  plot_umap(umap_df, "batch", "SuppFig1c_UMAP_with_batch.regenerated.pdf", "UMAP with Batch")
} else {
  warning("Missing UMAP table: ", umap_path)
}
