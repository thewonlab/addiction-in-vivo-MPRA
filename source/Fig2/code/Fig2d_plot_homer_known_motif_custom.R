#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(forcats)
  library(ggplot2)
  library(patchwork)
  library(readr)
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
if (is.na(script_path) || script_path == "") script_path <- file.path(getwd(), "Fig2d_plot_homer_known_motif_custom.R")
fig_dir <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
table_path <- file.path(fig_dir, "tables", "Fig2d_homer_known_motif_combined_custom_metrics.csv")

known <- read_csv(table_path, show_col_types = FALSE)

top_n <- 20
top_by_set <- known %>%
  group_by(set_label) %>%
  slice_min(order_by = p_value, n = top_n, with_ties = FALSE) %>%
  ungroup()

dot_df <- top_by_set %>%
  group_by(set_label) %>%
  mutate(motif_label = fct_reorder(motif_label, signed_score)) %>%
  ungroup()

dot_df_plot <- dot_df %>%
  group_by(set_label, motif_label) %>%
  slice_min(p_value, n = 1, with_ties = FALSE) %>%
  ungroup()

dot_df_plot <- dot_df_plot %>%
  arrange(neg_log10_p) %>%
  mutate(motif_label = factor(motif_label, levels = unique(motif_label)))

p_dot2_enh <- ggplot(
  dot_df_plot %>% filter(set_label == "Enhancing emVar"),
  aes(x = neg_log10_p, y = motif_label)
) +
  geom_vline(xintercept = 0, linewidth = 0.35, linetype = "dashed", color = "grey65") +
  geom_point(aes(size = log2_enrichment, color = delta_pct), alpha = 0.9) +
  facet_wrap(~set_label, scales = "free_y", ncol = 2) +
  scale_color_gradient2(
    low = "#2C7BB6",
    mid = "#ead5ef",
    high = "#b724cc",
    midpoint = 0,
    name = "Target - background (%)"
  ) +
  scale_size_continuous(range = c(2.2, 7), name = "Log2 enrichment") +
  labs(x = "-log10(p)", y = NULL, title = "Known motif enrichment in HOMER results") +
  theme_bw(base_size = 10) +
  theme(
    strip.background = element_rect(fill = "grey94", color = "grey75"),
    strip.text = element_text(face = "bold"),
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold", hjust = 0.5),
    legend.position = "right"
  )

p_dot2_sil <- ggplot(
  dot_df_plot %>% filter(set_label == "Silencing emVar"),
  aes(x = neg_log10_p, y = motif_label)
) +
  geom_vline(xintercept = 0, linewidth = 0.35, linetype = "dashed", color = "grey65") +
  geom_point(aes(size = log2_enrichment, color = delta_pct), alpha = 0.9) +
  facet_wrap(~set_label, scales = "free_y", ncol = 2) +
  scale_color_gradient2(
    low = "#2C7BB6",
    mid = "#ead5ef",
    high = "#2fbdba",
    midpoint = 0,
    name = "Target - background (%)"
  ) +
  scale_size_continuous(range = c(2.2, 7), name = "Log2 enrichment") +
  labs(x = "-log10(p)", y = NULL, title = "Known motif enrichment in HOMER results") +
  theme_bw(base_size = 10) +
  theme(
    strip.background = element_rect(fill = "grey94", color = "grey75"),
    strip.text = element_text(face = "bold"),
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold", hjust = 0.5),
    legend.position = "right"
  )

p_dot2 <- p_dot2_enh + p_dot2_sil

ggsave(
  file.path(fig_dir, "plots", "Fig2d_known_motif_top20_enrichment_dotplot2.regenerated.pdf"),
  p_dot2,
  width = 11,
  height = 7.5
)
