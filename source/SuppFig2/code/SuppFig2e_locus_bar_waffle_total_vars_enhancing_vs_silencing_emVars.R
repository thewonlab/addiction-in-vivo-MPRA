#!/usr/bin/env Rscript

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
if (is.na(script_path) || script_path == "") script_path <- file.path(getwd(), "SuppFig2e_locus_bar_waffle_total_vars_enhancing_vs_silencing_emVars.R")


suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(stringr)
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
if (is.na(script_path) || script_path == "") script_path <- file.path(getwd(), "SuppFig2e_locus_bar_waffle_total_vars_enhancing_vs_silencing_emVars.R")
fig_dir <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
table_dir <- file.path(fig_dir, "tables")
plot_dir <- file.path(fig_dir, "plots")

merged_locus_summary_table_variant_level <- read.csv(file.path(table_dir, "SuppFig2e_addiction_mpra_merged_locus_summary_table_variant_level.csv"), check.names = FALSE)
plot_df <- merged_locus_summary_table_variant_level %>%
  mutate(
    alcohol = str_detect(locus, "alcohol"),
    cigarette = str_detect(locus, "cigarette"),
    cannabis = str_detect(locus, "cannabis"),
    n_substances = alcohol + cigarette + cannabis
  ) %>%
  mutate(x = row_number())

top <- ggplot(plot_df, aes(x = x)) +
  geom_col(aes(y = total_variants, fill = "Tested variants"), width = 0.85) +
  geom_rect(aes(
    xmin = x - 0.425,
    xmax = x + 0.425,
    ymin = total_variants - (Enhancing_emVar + Silencing_emVar),
    ymax = total_variants - Enhancing_emVar,
    fill = "Silencing emVar"
  )) +
  geom_rect(aes(
    xmin = x - 0.425,
    xmax = x + 0.425,
    ymin = total_variants - Enhancing_emVar,
    ymax = total_variants,
    fill = "Enhancing emVar"
  )) +
  scale_fill_manual(
    values = c(
      "Tested variants" = "#AEB6BF",
      "Silencing emVar" = "#279e9b",
      "Enhancing emVar" = "#8a1b9a"
    )
  ) +
  scale_x_continuous(breaks = plot_df$x, labels = plot_df$x, expand = c(0.01, 0.01)) +
  labs(x = NULL, y = "# of variants", fill = NULL) +
  theme_minimal(base_size = 11) +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    panel.grid.major.x = element_blank(),
    legend.position = "top",
    plot.margin = margin(5.5, 5.5, 0, 5.5)
  )

tile_df <- plot_df %>%
  select(locus, x, alcohol, cigarette, cannabis) %>%
  pivot_longer(
    cols = c(alcohol, cigarette, cannabis),
    names_to = "substance",
    values_to = "present"
  ) %>%
  mutate(
    substance = factor(substance, levels = c("cannabis", "cigarette", "alcohol")),
    status = ifelse(present, "Association", "No association")
  )

tile <- ggplot(tile_df, aes(x = x, y = substance, fill = status)) +
  geom_tile(color = "grey60", linewidth = 0.35) +
  scale_fill_manual(
    values = c(
      "Association" = "#A9D5DB",
      "No association" = "#EBDDCB"
    ),
    guide = "none"
  ) +
  scale_x_continuous(breaks = plot_df$x, labels = plot_df$x, expand = c(0.01, 0.01)) +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid = element_blank(),
    axis.ticks = element_blank(),
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 7),
    plot.margin = margin(0, 5.5, 5.5, 5.5)
  )

chr_df <- plot_df %>%
  group_by(chr) %>%
  summarise(
    xmin = min(x) - 0.5,
    xmax = max(x) + 0.5,
    xmid = mean(range(x)),
    .groups = "drop"
  ) %>%
  mutate(chr_label = gsub("^chr", "", chr), chr_fill = rep(c("#F2F2F2", "#D9D9D9"), length.out = n()))

chr <- ggplot(chr_df) +
  geom_rect(aes(xmin = xmin, xmax = xmax, ymin = 0, ymax = 1, fill = chr_fill), color = "white", linewidth = 0.3) +
  geom_text(aes(x = xmid, y = 0.5, label = chr_label), angle = 90, size = 2, color = "#4D4D4D") +
  scale_fill_identity() +
  scale_x_continuous(breaks = plot_df$x, labels = plot_df$x, expand = c(0.01, 0.01)) +
  labs(y = "Chr") +
  theme_void() +
  theme(
    axis.title.y = element_text(angle = 0, vjust = 0.5, margin = margin(r = 5), size = 9, color = "#4D4D4D"),
    plot.margin = margin(0, 5.5, 5.5, 5.5)
  )

final_plot <- top / tile / chr + plot_layout(heights = c(2.4, 1.2, 0.35))

pdf(file.path(plot_dir, "SuppFig2e_locus_bar_waffle_total_vars_enhancing_vs_silencing_emVars.regenerated.pdf"), height = 8, width = 20)
final_plot
dev.off()
