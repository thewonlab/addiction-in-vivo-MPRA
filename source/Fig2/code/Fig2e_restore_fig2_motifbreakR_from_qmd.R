#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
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
if (is.na(script_path) || script_path == "") script_path <- file.path(getwd(), "Fig2e_restore_fig2_motifbreakR_from_qmd.R")
fig_dir <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
table_path <- file.path(fig_dir, "tables", "Fig2e_motifbreakR_Fisher_OR_results.standardized.csv")
if (!file.exists(table_path)) stop("Missing input table: ", table_path, call. = FALSE)

tf_or_result_std <- read.csv(table_path, check.names = FALSE)
eps <- 1e-300

enh_top20 <- tf_or_result_std %>%
  filter(!is.na(Enhancing_OR), Enhancing_OR > 1) %>%
  mutate(neg_log10_p = -log10(pmax(Enhancing_p_value, eps))) %>%
  arrange(Enhancing_p_value) %>%
  slice_head(n = 20) %>%
  mutate(TF = factor(TF, levels = TF))

sil_top20 <- tf_or_result_std %>%
  filter(!is.na(Silencing_OR), Silencing_OR > 1) %>%
  mutate(neg_log10_p = -log10(pmax(Silencing_p_value, eps))) %>%
  arrange(Silencing_p_value) %>%
  slice_head(n = 20) %>%
  mutate(TF = factor(TF, levels = TF))

make_plot <- function(plot_df, color_col, size_col, fdr_col, title_text, low_color, high_color, color_label, size_label) {
  ggplot(plot_df, aes(x = TF, y = neg_log10_p, color = .data[[color_col]], size = .data[[size_col]])) +
    geom_point(alpha = 0.9) +
    geom_point(data = filter(plot_df, .data[[fdr_col]] < 0.1), shape = 21, fill = NA, color = "black", stroke = 1.2, show.legend = FALSE) +
    scale_size_continuous(range = c(2.5, 8), name = size_label) +
    scale_color_gradient(low = low_color, high = high_color, name = color_label) +
    labs(title = title_text, x = NULL, y = "-log10(p-value)") +
    theme_bw() +
    theme(plot.title = element_text(hjust = 0.5), axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "right")
}

p <- make_plot(enh_top20, "Enhancing_emvar_count", "Enhancing_OR", "Enhancing_FDR", "Top 20 Enhancing emVar vs Background", "#ead5ef", "#b724cc", "# of Variants", "Odds Ratio") +
  make_plot(sil_top20, "Silencing_emvar_count", "Silencing_OR", "Silencing_FDR", "Top 20 Silencing emVar vs Background", "#d3f1f0", "#2fbdba", "# of Variants", "Odds Ratio") +
  plot_layout(ncol = 2)

out_pdf <- file.path(fig_dir, "plots", "Fig2e_MotifbreakR_v2.regenerated.pdf")
ggsave(out_pdf, p, width = 16, height = 3, device = cairo_pdf)
message("Wrote ", out_pdf)
