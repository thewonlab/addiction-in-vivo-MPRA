#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(grid)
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
if (is.na(script_path) || script_path == "") script_path <- file.path(getwd(), "SuppFig2f_plot_fig2_emvar_split_sign_boxplot.R")
fig_dir <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
values_csv <- file.path(fig_dir, "tables", "SuppFig2f_enhancing_silencing_emvar_gwas_log_ratio_direction_values.csv")
out_summary_csv <- file.path(fig_dir, "tables", "SuppFig2f_enhancing_silencing_emvar_gwas_log_ratio_direction_summary.regenerated.csv")
out_plot_pdf <- file.path(fig_dir, "plots", "SuppFig2f_enhancing_silencing_emvar_gwas_log_ratio_violin_counts.split_sign_boxplot.regenerated.pdf")

if (!file.exists(values_csv)) stop("Missing required file: ", values_csv, call. = FALSE)

format_count_fraction <- function(n, fraction) sprintf("%s\n%.1f%%", format(n, big.mark = ","), 100 * fraction)

emvar_log_ratio_values <- fread(values_csv)
emvar_log_ratio_values <- emvar_log_ratio_values[
  EmVar %chin% c("Enhancing emVar", "Silencing emVar") &
    metric %chin% c("log(A2/A1)", "log(Risk/Protective)") &
    sign %chin% c("+", "-")
]
emvar_log_ratio_values[, metric := factor(metric, levels = c("log(A2/A1)", "log(Risk/Protective)"))]
emvar_log_ratio_values[, sign_label := factor(fifelse(sign == "+", "+ subset", "- subset"), levels = c("+ subset", "- subset"))]
emvar_log_ratio_values[, metric_x := as.numeric(metric)]
emvar_log_ratio_values[, box_x := metric_x]

emvar_count_plot_dt <- emvar_log_ratio_values[, .(n = .N), by = .(metric, sign)]
emvar_count_plot_dt[, n_total := sum(n), by = metric]
emvar_count_plot_dt[, fraction := n / n_total]
emvar_count_plot_dt[, direction_label := fifelse(
  as.character(metric) == "log(A2/A1)" & sign == "+", "A2 > A1",
  fifelse(as.character(metric) == "log(A2/A1)" & sign == "-", "A1 > A2", fifelse(sign == "+", "Risk > Protective", "Protective > Risk"))
)]
emvar_count_plot_dt[, direction_label := factor(direction_label, levels = c("A1 > A2", "A2 > A1", "Risk > Protective", "Protective > Risk"))]
emvar_count_plot_dt[, label := format_count_fraction(n, fraction)]

summary_out <- copy(emvar_count_plot_dt)
summary_out[, source_scope := fifelse(
  as.character(metric) == "log(A2/A1)",
  "all GWAS-overlap rows with nonzero allelic logFC",
  "harmonized rows with nonzero GWAS beta and allelic logFC"
)]
summary_out[, direction := fifelse(
  as.character(metric) == "log(A2/A1)" & sign == "-", "A1 > A2",
  fifelse(as.character(metric) == "log(A2/A1)" & sign == "+", "A2 > A1", fifelse(sign == "-", "Protective allele higher", "Risk allele higher"))
)]
summary_out[, metric_order := fifelse(as.character(metric) == "log(A2/A1)", 1L, 2L)]
summary_out[, sign_order := fifelse(sign == "-", 1L, 2L)]
summary_out <- summary_out[order(metric_order, sign_order), .(metric, source_scope, sign, direction, n, n_total, fraction)]

ratio_colors <- c("log(A2/A1)" = "#4C78A8", "log(Risk/Protective)" = "#D55E00")
direction_colors <- c("A1 > A2" = "#4C78A8", "A2 > A1" = "#9EC5E6", "Risk > Protective" = "#D55E00", "Protective > Risk" = "#E69F00")
sign_colors <- c("+ subset" = "#222222", "- subset" = "#777777")

emvar_violin_plot <- ggplot(emvar_log_ratio_values, aes(y = log_ratio)) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.35, color = "#555555") +
  geom_violin(aes(x = metric_x, group = metric, fill = metric), width = 0.72, trim = FALSE, color = "#333333", linewidth = 0.35, alpha = 0.82) +
  geom_boxplot(aes(x = box_x, group = interaction(metric, sign), color = sign_label), width = 0.13, outlier.shape = NA, fill = "white", linewidth = 0.42) +
  scale_x_continuous(breaks = c(1, 2), labels = c("log(A2/A1)", "log(Risk/Protective)"), limits = c(0.55, 2.45), expand = expansion(mult = c(0, 0))) +
  scale_fill_manual(values = ratio_colors, guide = "none") +
  scale_color_manual(values = sign_colors, name = NULL) +
  labs(x = NULL, y = "Allelic log ratio", title = "emVar log ratios") +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 13),
    legend.position = "bottom",
    legend.key.size = unit(0.38, "cm"),
    axis.text.x = element_text(color = "#222222"),
    axis.text.y = element_text(color = "#222222"),
    axis.title.y = element_text(color = "#222222"),
    plot.margin = margin(8, 8, 8, 8)
  )

emvar_count_plot <- ggplot(emvar_count_plot_dt, aes(x = metric, y = fraction, fill = direction_label)) +
  geom_col(width = 0.66, color = "white", linewidth = 0.35) +
  geom_text(aes(label = label), position = position_stack(vjust = 0.5), size = 3.2, color = "#1F1F1F", lineheight = 0.9) +
  scale_fill_manual(values = direction_colors, name = NULL) +
  scale_y_continuous(labels = function(x) sprintf("%d%%", round(100 * x)), expand = expansion(mult = c(0, 0.03))) +
  labs(x = NULL, y = "Fraction of emVar rows", title = "emVar positive and negative counts") +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 13),
    legend.position = "bottom",
    legend.key.size = unit(0.38, "cm"),
    axis.text.x = element_text(color = "#222222"),
    axis.text.y = element_text(color = "#222222"),
    axis.title.y = element_text(color = "#222222"),
    plot.margin = margin(8, 8, 8, 8)
  )

fwrite(summary_out, out_summary_csv)
ggsave(out_plot_pdf, emvar_violin_plot + emvar_count_plot + plot_layout(widths = c(1, 1.1)), width = 9.8, height = 4.6, device = cairo_pdf)
message("Wrote ", out_plot_pdf)
message("Wrote ", out_summary_csv)
