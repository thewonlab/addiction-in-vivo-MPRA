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
if (is.na(script_path) || script_path == "") script_path <- file.path(getwd(), "SuppFig2c_active_map_all_element.R")


suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(tidyr)
  library(tibble)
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
if (is.na(script_path) || script_path == "") script_path <- file.path(getwd(), "SuppFig2c_active_map_all_element.R")
fig_dir <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
table_dir <- file.path(fig_dir, "tables")
plot_dir <- file.path(fig_dir, "plots")

emvar_data_all <- read.csv(file.path(table_dir, "SuppFig2c_pooling_scheme_3_emvar_summary_all_tested.csv"), check.names = FALSE)

case_order <- c("Both Down-reg", "One Down-reg", "Non-active CRE", "One Up-reg", "Both Up-reg", "Other CRE")
case_colors <- c(
  "Both Down-reg" = "#279E9B",
  "One Down-reg" = "#2FBDBA",
  "Non-active CRE" = "gray",
  "One Up-reg" = "#B724CC",
  "Both Up-reg" = "#8A1B9A",
  "Other CRE" = "#AD4914"
)

derive_case2 <- function(df) {
  df %>%
    mutate(
      n_active =
        ((Sig_active_A1 == "Enhancing CRE") & !is.na(Sig_active_A1)) +
          ((Sig_active_A2 == "Enhancing CRE") & !is.na(Sig_active_A2)),
      n_repr =
        ((Sig_active_A1 == "Silencing CRE") & !is.na(Sig_active_A1)) +
          ((Sig_active_A2 == "Silencing CRE") & !is.na(Sig_active_A2)),
      Case = case_when(
        Sig_active_concensus == "Other CRE" ~ "Other CRE",
        n_active == 2 ~ "Both Up-reg",
        n_active == 1 ~ "One Up-reg",
        n_repr == 1 ~ "One Down-reg",
        n_repr == 2 ~ "Both Down-reg",
        TRUE ~ Sig_active_concensus
      ),
      Case = factor(Case, levels = case_order)
    )
}

plot_data <- emvar_data_all %>%
  as_tibble() %>%
  derive_case2() %>%
  mutate(marker = if_else(logFC_active_A1 >= logFC_active_A2, "o", "^"))

plot_data2 <- plot_data %>%
  mutate(x_base = as.numeric(Case)) %>%
  bind_rows(plot_data %>% mutate(Case = factor("Total", levels = c("Total", case_order)), x_base = 0)) %>%
  mutate(x_A1 = x_base - 0.2, x_A2 = x_base + 0.2)

pts <- plot_data2 %>%
  dplyr::select(x_base, x_A1, x_A2, logFC_active_A1, logFC_active_A2, Case, marker) %>%
  pivot_longer(c(logFC_active_A1, logFC_active_A2), names_to = "allele", values_to = "coef") %>%
  mutate(
    allele = recode(allele, logFC_active_A1 = "A1", logFC_active_A2 = "A2"),
    shape = if_else(allele == "A1", "o", "^"),
    x = if_else(allele == "A1", x_A1, x_A2),
    Case_for_color = if_else(as.character(Case) == "Total", "Total", as.character(Case))
  )

color_map <- c(case_colors, Total = "#090101")

n_cases <- plot_data %>%
  dplyr::count(Case) %>%
  right_join(tibble(Case = factor(case_order, levels = case_order)), by = "Case") %>%
  mutate(n = ifelse(is.na(n), 0L, n)) %>%
  pull(n)
x_labels <- c(
  sprintf("Total\nn = %d", nrow(plot_data)),
  sprintf("%s\nn = %d", gsub("_", " ", gsub(" ", "\n", case_order)), n_cases)
)

x_max <- max(plot_data2$x_base, na.rm = TRUE)

p_activemap <- ggplot() +
  annotate("rect", xmin = 0.5, xmax = x_max + 0.5, ymin = -0.13, ymax = 0.13, fill = "gray", alpha = 0.15) +
  annotate("segment", x = 0.5, xend = x_max + 0.5, y = 0, yend = 0, color = "gray50", linetype = "dashed", linewidth = 0.6) +
  geom_vline(xintercept = 0.5, color = "black", linewidth = 1) +
  geom_segment(
    data = plot_data2,
    aes(x = x_A1, xend = x_A2, y = logFC_active_A1, yend = logFC_active_A2, color = if_else(as.character(Case) == "Total", "Total", as.character(Case))),
    alpha = 0.10,
    linewidth = 1
  ) +
  geom_point(data = pts, aes(x = x, y = coef, color = Case_for_color, shape = allele), alpha = 0.7, size = 2) +
  scale_color_manual(values = color_map, name = NULL) +
  scale_shape_manual(values = c(A1 = 16, A2 = 17), name = NULL) +
  scale_x_continuous(breaks = 0:length(case_order), labels = x_labels) +
  labs(x = "Case Type", y = "Relative Effect Size (coef)", title = "Activeness Analysis Map") +
  theme_minimal(base_size = 13) +
  theme(legend.position = "top", panel.grid.minor = element_blank(), axis.text.x = element_text(size = 10))

ggsave(
  filename = file.path(plot_dir, "SuppFig2c_active_map_all_element.regenerated.pdf"),
  plot = p_activemap,
  device = cairo_pdf,
  width = 7,
  height = 5,
  units = "in",
  dpi = 300
)
