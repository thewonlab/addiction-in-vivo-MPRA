#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(pheatmap)
  library(RColorBrewer)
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
if (is.na(script_path) || script_path == "") script_path <- file.path(getwd(), "Fig2c_panelize_chr_acc_dev_zlim_versions.R")
fig_dir <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
table_path <- file.path(fig_dir, "tables", "Fig2c_chr_acc_dev_stage_celltype_scaled_signal.csv")

chr_acc_dev2 <- read.csv(table_path, check.names = FALSE) %>%
  mutate(
    cannabis = grepl("cannabis", id),
    smoking = grepl("smoking", id),
    alcohol = grepl("alcohol", id)
  )

dev_cols <- grep("^(Exc|Inh|Astro|Oligo)_(Infancy|Childhood|Adolescence|Adult)_atac_avg$", names(chr_acc_dev2), value = TRUE)
dev_df <- data.frame(colname = dev_cols, stringsAsFactors = FALSE) %>%
  mutate(
    celltype = sub("_.*$", "", colname),
    stage = sub("^[^_]+_([^_]+)_.*$", "\\1", colname),
    celltype = factor(celltype, levels = c("Exc", "Inh", "Astro", "Oligo")),
    stage = factor(stage, levels = c("Infancy", "Childhood", "Adolescence", "Adult"))
  )

row_scale_na <- function(mat) {
  out <- t(apply(mat, 1, function(x) {
    mu <- mean(x, na.rm = TRUE)
    sdv <- sd(x, na.rm = TRUE)
    if (is.na(sdv) || sdv == 0) return(rep(NA_real_, length(x)))
    (x - mu) / sdv
  }))
  rownames(out) <- rownames(mat)
  colnames(out) <- colnames(mat)
  out
}

plot_emvar_heatmap <- function(emvar_label, out_name) {
  df_sub <- chr_acc_dev2 %>%
    filter(EmVar == emvar_label) %>%
    dplyr::select(id, EmVar, all_of(dev_cols), alcohol, smoking, cannabis)

  mat_na <- df_sub %>%
    dplyr::select(all_of(dev_cols)) %>%
    as.matrix()
  rownames(mat_na) <- df_sub$id
  mat_display <- row_scale_na(mat_na)

  keep <- apply(mat_display, 1, function(x) sum(is.finite(x)) >= 2)
  mat_display <- mat_display[keep, , drop = FALSE]
  df_sub <- df_sub[match(rownames(mat_display), df_sub$id), , drop = FALSE]

  cor_mat <- cor(t(mat_display), use = "pairwise.complete.obs", method = "pearson")
  cor_mat[is.na(cor_mat)] <- 0
  diag(cor_mat) <- 1
  row_hc <- hclust(as.dist(1 - cor_mat), method = "complete")

  ann_col <- dev_df %>% dplyr::select(-colname) %>% as.data.frame()
  rownames(ann_col) <- dev_df$colname
  ann_col <- ann_col[colnames(mat_display), , drop = FALSE]

  ann_row <- df_sub %>% dplyr::select(alcohol, smoking, cannabis) %>% as.data.frame()
  rownames(ann_row) <- df_sub$id
  ann_row$alcohol <- factor(as.character(ann_row$alcohol), levels = c("FALSE", "TRUE"))
  ann_row$smoking <- factor(as.character(ann_row$smoking), levels = c("FALSE", "TRUE"))
  ann_row$cannabis <- factor(as.character(ann_row$cannabis), levels = c("FALSE", "TRUE"))

  ann_colors <- list(
    celltype = c(Exc = "#43AA8B", Inh = "#577590", Astro = "#E76F51", Oligo = "#E9C46A"),
    stage = c(Infancy = "#DFF3EA", Childhood = "#A8DDB5", Adolescence = "#5AAE61", Adult = "#1B7837"),
    alcohol = c("FALSE" = "white", "TRUE" = "#B0D082"),
    smoking = c("FALSE" = "white", "TRUE" = "#6A8D4D"),
    cannabis = c("FALSE" = "white", "TRUE" = "#314D41")
  )

  pdf(file.path(fig_dir, "plots", out_name), width = 7, height = 7)
  pheatmap(
    mat_display,
    cluster_rows = row_hc,
    cluster_cols = FALSE,
    annotation_col = ann_col,
    annotation_colors = ann_colors,
    show_rownames = FALSE,
    na_col = "white",
    annotation_row = ann_row[, c("cannabis", "smoking", "alcohol"), drop = FALSE],
    color = colorRampPalette(rev(brewer.pal(n = 7, name = "RdYlBu")))(101),
    breaks = seq(-3, 3, length.out = 102),
    labels_col = sub("_atac_avg$", "", colnames(mat_display)),
    main = paste0(emvar_label, " (pairwise NA clustering, NA shown in white)")
  )
  dev.off()
}

plot_emvar_heatmap("Enhancing emVar", "Fig2c_chr_acc_dev_enhancing_zlim3.regenerated.pdf")
plot_emvar_heatmap("Silencing emVar", "Fig2c_chr_acc_dev_silencing_zlim3.regenerated.pdf")
