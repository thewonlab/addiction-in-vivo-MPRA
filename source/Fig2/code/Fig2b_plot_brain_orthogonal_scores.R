#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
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
if (is.na(script_path) || script_path == "") script_path <- file.path(getwd(), "Fig2b_plot_brain_orthogonal_scores.R")
fig_dir <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
final_root <- normalizePath(file.path(fig_dir, ".."), mustWork = TRUE)

chr_acc <- read.csv(file.path(fig_dir, "tables", "Fig2b_pooling_scheme_3_orthogonal_dataset_comparison_chr_acc.csv"))
emvar_summary <- read.csv(file.path(final_root, "Fig1", "tables", "Fig1b_pooling_scheme_3_emvar_summary_all_tested.csv")) %>%
  dplyr::select(eid, EmVar)

target_col <- "average_ATAC.seq_imputed_Brain"
emvar_levels <- c("Silencing emVar", "Non-emVar", "Enhancing emVar")
emvar_colors <- c(
  "Silencing emVar" = "#2fbdba",
  "Non-emVar" = "grey75",
  "Enhancing emVar" = "#b724cc"
)

plot_df <- chr_acc %>%
  left_join(emvar_summary, by = c("id" = "eid")) %>%
  mutate(EmVar = factor(EmVar, levels = emvar_levels)) %>%
  filter(!is.na(EmVar), is.finite(.data[[target_col]]), .data[[target_col]] > 0)

format_p_value <- function(p_value) {
  if (is.na(p_value)) {
    return("p = NA")
  }
  paste0("p = ", formatC(p_value, format = "e", digits = 3))
}

pairwise_p_label <- function(group1, group2) {
  x <- plot_df %>% filter(EmVar == group1) %>% pull(.data[[target_col]])
  y <- plot_df %>% filter(EmVar == group2) %>% pull(.data[[target_col]])
  format_p_value(wilcox.test(x, y, alternative = "two.sided")$p.value)
}

add_bracket <- function(p, x1, x2, y, label, tick = 0.04) {
  p +
    annotate("segment", x = x1, xend = x2, y = y, yend = y, linewidth = 0.35) +
    annotate("segment", x = x1, xend = x1, y = y, yend = y / (10 ^ tick), linewidth = 0.35) +
    annotate("segment", x = x2, xend = x2, y = y, yend = y / (10 ^ tick), linewidth = 0.35) +
    annotate("text", x = (x1 + x2) / 2, y = y * 1.05, label = label, size = 3.2)
}

p <- ggplot(plot_df, aes(x = EmVar, y = .data[[target_col]], fill = EmVar)) +
  geom_boxplot(outlier.size = 0.35, width = 0.72) +
  scale_fill_manual(values = emvar_colors, drop = FALSE) +
  scale_y_log10() +
  labs(
    x = NULL,
    y = "ATAC signal",
    title = target_col,
    subtitle = "Two-sided Wilcoxon rank-sum test"
  ) +
  theme_bw(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 30, hjust = 1),
    legend.position = "none",
    plot.title = element_text(face = "bold"),
    plot.subtitle = element_text(size = 10)
  )

p <- add_bracket(p, 1, 2, 8000, pairwise_p_label("Silencing emVar", "Non-emVar"))
p <- add_bracket(p, 2, 3, 11500, pairwise_p_label("Non-emVar", "Enhancing emVar"))
p <- add_bracket(p, 1, 3, 16000, pairwise_p_label("Silencing emVar", "Enhancing emVar"))

pdf(file.path(fig_dir, "plots", "Fig2b_brain_average_atac_boxplot.regenerated.pdf"), width = 6, height = 6)
print(p)
dev.off()
