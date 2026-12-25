#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(scales)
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
if (is.na(script_path) || script_path == "") script_path <- file.path(getwd(), "SuppFig3a_plot_all_chr_acc_chromhmm.R")
fig_dir <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
final_root <- normalizePath(file.path(fig_dir, ".."), mustWork = TRUE)
table_path <- file.path(final_root, "Fig2", "tables", "Fig2a_all_chromhmm_state_frequencies.csv")
if (!file.exists(table_path)) stop("Missing input table: ", table_path, call. = FALSE)

state_colors <- c(
  "TssA" = "#E41A1C", "TssAFlnk" = "#E46C0A", "TxFlnk" = "#FFD92F",
  "Tx" = "#E5C494", "TxWk" = "#F2E394", "EnhG" = "#B2DF8A",
  "Enh" = "#33A02C", "ZNF/Rpts" = "#CAB2D6", "Het" = "#6A3D9A",
  "TssBiv" = "#A6CEE3", "BivFlnk" = "#1F78B4", "EnhBiv" = "#B3CDE3",
  "ReprPC" = "#7F7F7F", "ReprPCWk" = "#B3B3B3", "Quies" = "#E5E5E5"
)

chromhmm_summary <- read.csv(table_path, check.names = FALSE) %>%
  mutate(chromatin_state = factor(chromatin_state, levels = names(state_colors)))

p <- ggplot(chromhmm_summary, aes(x = EmVar, y = freq, fill = chromatin_state)) +
  geom_col(width = 0.75, color = "white", linewidth = 0.15) +
  scale_fill_manual(values = state_colors, drop = FALSE) +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  coord_cartesian(ylim = c(0.4, 1)) +
  facet_wrap(~ facet_label, ncol = 3) +
  labs(x = NULL, y = "State frequency", title = "All ChromHMM columns", fill = "ChromHMM state") +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), strip.text = element_text(size = 8, face = "bold"), legend.position = "right")

out_pdf <- file.path(fig_dir, "plots", "SuppFig3a_all_chromhmm_state_stacked_barplots.regenerated.pdf")
ggsave(out_pdf, p, width = 16, height = 15, device = cairo_pdf)
message("Wrote ", out_pdf)
