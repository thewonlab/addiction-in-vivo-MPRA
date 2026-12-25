#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(purrr)
  library(stringr)
  library(tidyr)
})

script_args <- commandArgs(trailingOnly = FALSE)
file_eq_idx <- grep("^--file=", script_args)
file_flag_idx <- match("-f", script_args)
if (length(file_eq_idx) > 0) {
  script_path <- sub("^--file=", "", script_args[file_eq_idx[1]])
} else if (!is.na(file_flag_idx) && length(script_args) >= file_flag_idx + 1) {
  script_path <- script_args[file_flag_idx + 1]
} else {
  script_path <- ""
}
if (is.na(script_path) || script_path == "") script_path <- file.path(getwd(), "SuppFig3bd_plot_chr_acc_signal_boxplots.R")

fig_dir <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
final_root <- normalizePath(file.path(fig_dir, ".."), mustWork = TRUE)
table_dir <- file.path(fig_dir, "tables")
plot_dir <- file.path(fig_dir, "plots")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

signal_path <- file.path(table_dir, "SuppFig3bd_mpralm_chromatine_accessibility.csv")
emvar_path <- file.path(final_root, "Fig1", "tables", "Fig1_pooling_scheme_3_EmVar_summary.csv")

emvar_levels <- c("Silencing emVar", "Non-emVar", "Enhancing emVar")
emvar_comparisons <- list(
  c("Silencing emVar", "Non-emVar"),
  c("Non-emVar", "Enhancing emVar"),
  c("Silencing emVar", "Enhancing emVar")
)
emvar_colors <- c(
  "Silencing emVar" = "#2fbdba",
  "Non-emVar" = "grey75",
  "Enhancing emVar" = "#b724cc"
)

plot_meta <- tibble::tribble(
  ~panel, ~column_name, ~score_type, ~source_filename,
  "SuppFig3b", "average_DNase.seq_imputed_Brain", "DNase", "SuppFig3b_average_dnase_seq_imputed_brain_boxplot.pdf",
  "SuppFig3b", "average_H3K27ac_imputed_Brain", "H3K27ac", "SuppFig3b_average_h3k27ac_imputed_brain_boxplot.pdf",
  "SuppFig3d", "human_LHX2nuclei_atac_epilepsy_pooled_hg19.ucsc", "ATAC", "SuppFig3d_human_lhx2nuclei_atac_boxplot.pdf",
  "SuppFig3d", "human_NEUNnuclei_atac_epilepsy_pooled_hg19.ucsc", "ATAC", "SuppFig3d_human_neunnuclei_atac_boxplot.pdf",
  "SuppFig3d", "human_OLIG2nuclei_atac_epilepsy_pooled_hg19.ucsc", "ATAC", "SuppFig3d_human_olig2nuclei_atac_boxplot.pdf",
  "SuppFig3d", "human_PU1nuclei_atac_epilepsy_pooled_hg19.ucsc", "ATAC", "SuppFig3d_human_pu1nuclei_atac_boxplot.pdf"
)

format_p_label <- function(p) {
  if (is.na(p)) return("P = NA")
  paste0("P = ", formatC(p, format = "e", digits = 3))
}

compute_pairwise_wilcox <- function(df) {
  purrr::map_dfr(emvar_comparisons, function(pair) {
    g1 <- df %>% filter(EmVar == pair[1]) %>% pull(value)
    g2 <- df %>% filter(EmVar == pair[2]) %>% pull(value)
    if (length(g1) < 3 || length(g2) < 3) return(NULL)
    p <- wilcox.test(g1, g2)$p.value
    tibble(
      group1 = pair[1],
      group2 = pair[2],
      p.value = p,
      p_label = format_p_label(p)
    )
  })
}

add_signif_layers <- function(signif_df) {
  list(
    geom_segment(
      data = signif_df,
      aes(x = x1, xend = x2, y = y_bracket, yend = y_bracket),
      inherit.aes = FALSE,
      linewidth = 0.4
    ),
    geom_segment(
      data = signif_df,
      aes(x = x1, xend = x1, y = y_bracket * 10^(-0.025), yend = y_bracket),
      inherit.aes = FALSE,
      linewidth = 0.4
    ),
    geom_segment(
      data = signif_df,
      aes(x = x2, xend = x2, y = y_bracket * 10^(-0.025), yend = y_bracket),
      inherit.aes = FALSE,
      linewidth = 0.4
    ),
    geom_text(
      data = signif_df,
      aes(x = xmid, y = y_bracket * 10^(0.04), label = p_label),
      inherit.aes = FALSE,
      size = 2.8
    )
  )
}

plot_single_score <- function(plot_df, column_name_i, score_type_i) {
  x_pos <- setNames(seq_along(emvar_levels), emvar_levels)
  ymax <- max(plot_df$value[is.finite(plot_df$value) & plot_df$value > 0], na.rm = TRUE)
  signif_df <- compute_pairwise_wilcox(plot_df) %>%
    mutate(
      x1 = x_pos[group1],
      x2 = x_pos[group2],
      xmid = (x1 + x2) / 2,
      step = row_number(),
      y_bracket = ymax * (10 ^ (0.15 * step))
    )

  ggplot(plot_df, aes(x = EmVar, y = value, fill = EmVar)) +
    geom_boxplot(outlier.size = 0.35, width = 0.72) +
    scale_fill_manual(values = emvar_colors, drop = FALSE) +
    scale_y_log10() +
    add_signif_layers(signif_df) +
    labs(
      x = NULL,
      y = paste0(score_type_i, " signal"),
      title = column_name_i,
      subtitle = "Pairwise two-sided Wilcoxon rank-sum tests"
    ) +
    theme_bw(base_size = 12) +
    theme(
      axis.text.x = element_text(angle = 30, hjust = 1),
      legend.position = "none",
      plot.title = element_text(face = "bold"),
      plot.subtitle = element_text(size = 9)
    )
}

signal <- read.csv(signal_path, check.names = FALSE) %>%
  dplyr::select(-matches("^Unnamed: 0$|^$"))
emvar_summary <- read.csv(emvar_path, check.names = FALSE) %>%
  dplyr::select(eid, EmVar)

missing_cols <- setdiff(plot_meta$column_name, colnames(signal))
if (length(missing_cols) > 0) {
  stop("Missing signal columns in ", signal_path, ": ", paste(missing_cols, collapse = ", "))
}

plot_df <- signal %>%
  dplyr::select(id, all_of(plot_meta$column_name)) %>%
  left_join(emvar_summary, by = c("id" = "eid")) %>%
  mutate(EmVar = factor(EmVar, levels = emvar_levels)) %>%
  filter(!is.na(EmVar)) %>%
  pivot_longer(
    cols = all_of(plot_meta$column_name),
    names_to = "column_name",
    values_to = "value"
  ) %>%
  left_join(plot_meta, by = "column_name") %>%
  filter(is.finite(value), value > 0)

summary_path <- file.path(table_dir, "SuppFig3bd_signal_summary_by_emvar.csv")
test_path <- file.path(table_dir, "SuppFig3bd_signal_pairwise_wilcox_tests.csv")

plot_df %>%
  group_by(panel, column_name, score_type, EmVar) %>%
  summarise(
    n = n(),
    median = median(value, na.rm = TRUE),
    q25 = quantile(value, 0.25, na.rm = TRUE),
    q75 = quantile(value, 0.75, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  write.csv(summary_path, row.names = FALSE)

plot_df %>%
  group_by(panel, column_name, score_type) %>%
  group_modify(~ compute_pairwise_wilcox(.x)) %>%
  ungroup() %>%
  group_by(group1, group2) %>%
  mutate(fdr = p.adjust(p.value, method = "BH")) %>%
  ungroup() %>%
  write.csv(test_path, row.names = FALSE)

purrr::pwalk(plot_meta, function(panel, column_name, score_type, source_filename) {
  p <- plot_single_score(
    plot_df %>% filter(column_name == !!column_name),
    column_name,
    score_type
  )
  out_pdf <- file.path(plot_dir, source_filename)
  ggsave(filename = out_pdf, plot = p, width = 6, height = 6)
  message("Wrote: ", out_pdf)
})

message("Wrote: ", summary_path)
message("Wrote: ", test_path)
