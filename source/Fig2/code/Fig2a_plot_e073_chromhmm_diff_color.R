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
if (is.na(script_path) || script_path == "") script_path <- file.path(getwd(), "Fig2a_plot_e073_chromhmm_diff_color.R")
fig_dir <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
table_path <- file.path(fig_dir, "tables", "Fig2a_all_chromhmm_state_frequencies.csv")

emvar_levels <- c("Silencing emVar", "Non-emVar", "Enhancing emVar")
state_colors <- c(
  "TssA" = "#E41A1C",
  "TssAFlnk" = "#E46C0A",
  "TxFlnk" = "#FFD92F",
  "Tx" = "#E5C494",
  "TxWk" = "#F2E394",
  "EnhG" = "#B2DF8A",
  "Enh" = "#33A02C",
  "ZNF/Rpts" = "#CAB2D6",
  "Het" = "#6A3D9A",
  "TssBiv" = "#A6CEE3",
  "BivFlnk" = "#1F78B4",
  "EnhBiv" = "#B3CDE3",
  "ReprPC" = "#7F7F7F",
  "ReprPCWk" = "#B3B3B3",
  "Quies" = "#E5E5E5"
)

plot_df <- read.csv(table_path, check.names = FALSE) %>%
  filter(eid == "E073") %>%
  mutate(
    EmVar = factor(EmVar, levels = emvar_levels),
    chromatin_state = factor(chromatin_state, levels = names(state_colors))
  )

p <- ggplot(plot_df, aes(x = EmVar, y = freq, fill = chromatin_state)) +
  geom_col(width = 0.75, color = "white", linewidth = 0.15) +
  scale_fill_manual(values = state_colors, drop = FALSE) +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  coord_cartesian(ylim = c(0.4, 1)) +
  labs(
    x = NULL,
    y = "State frequency",
    title = "E073: Brain_Dorsolateral_Prefrontal_Cortex",
    fill = "chromatin_state"
  ) +
  theme_bw(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 30, hjust = 1),
    plot.title = element_text(face = "bold"),
    legend.position = "right"
  )

ggsave(
  file.path(fig_dir, "plots", "Fig2a_E073_DLPFC_chromhmm_stacked_barplot.regenerated.pdf"),
  p,
  width = 7,
  height = 5
)
