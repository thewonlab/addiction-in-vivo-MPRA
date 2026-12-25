#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(tidyr)
  library(tibble)
  library(ggrepel)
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
if (is.na(script_path) || script_path == "") script_path <- file.path(getwd(), "Fig1_render_active_map.R")
fig_dir <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
table_dir <- file.path(fig_dir, "tables")
plot_dir <- file.path(fig_dir, "plots")

emvar_data <- read.csv(file.path(table_dir, "Fig1_pooling_scheme_3_EmVar_summary.csv"), check.names = FALSE)
dna_mat <- read.csv(file.path(table_dir, "Fig1_pooling_scheme_3_DNA.csv"), check.names = FALSE)
row.names(dna_mat) <- dna_mat$Variant
dna_mat$Variant <- NULL
rna_mat <- read.csv(file.path(table_dir, "Fig1_pooling_scheme_3_RNA.csv"), check.names = FALSE)
row.names(rna_mat) <- rna_mat$Variant
rna_mat$Variant <- NULL
mpra_element <- read.csv(file.path(table_dir, "Fig1_pooling_scheme_3_mpra_element.csv"), check.names = FALSE)

# Fig1f: frozen PDF matches an intermediate A1 qmd state: Bidirectional labels
# from the current qmd plus the rendered HTML color scale.
has_ggExtra <- requireNamespace("ggExtra", quietly = TRUE)
plot_data <- emvar_data %>%
  mutate(
    logFC_active = if_else(
      abs(logFC_active_A1) >= abs(logFC_active_A2),
      logFC_active_A1,
      logFC_active_A2,
      missing = NA_real_
    ),
    emVar_simple = case_when(
      EmVar == "Enhancing emVar" ~ "Enhancing",
      EmVar == "Silencing emVar" ~ "Silencing",
      EmVar == "Other emVar" ~ "Bidirectional",
      EmVar %in% c("Non-emVar", "No decision") ~ "O.W.",
      TRUE ~ NA_character_
    ),
    emVar_simple = factor(emVar_simple, levels = c("O.W.", "Bidirectional", "Enhancing", "Silencing"))
  ) %>%
  filter(!is.na(emVar_simple)) %>%
  filter(!is.na(logFC_active), !is.na(logFC_allelic))

cols <- c("O.W." = "grey78", "Enhancing" = "#b724cc", "Silencing" = "#2fbdba", "Bidirectional" = "#AD4914")
x_breaks <- seq(floor(min(plot_data$logFC_active, na.rm = TRUE) / 0.5) * 0.5, ceiling(max(plot_data$logFC_active, na.rm = TRUE) / 0.5) * 0.5, by = 0.5)
y_breaks <- seq(floor(min(plot_data$logFC_allelic, na.rm = TRUE) / 0.5) * 0.5, ceiling(max(plot_data$logFC_allelic, na.rm = TRUE) / 0.5) * 0.5, by = 0.5)

p <- ggplot(plot_data, aes(x = logFC_active, y = logFC_allelic, color = emVar_simple, fill = emVar_simple)) +
  geom_vline(xintercept = x_breaks, color = "grey90", linewidth = 0.35, linetype = "dashed") +
  geom_hline(yintercept = y_breaks, color = "grey90", linewidth = 0.35, linetype = "dashed") +
  geom_point(shape = 21, alpha = 0.35, size = 1) +
  scale_fill_manual(values = cols, name = NULL) +
  scale_color_manual(values = cols, name = NULL) +
  geom_text_repel(
    data = subset(plot_data, emVar_simple == "Bidirectional"),
    aes(label = eid),
    size = 3,
    direction = "y",
    nudge_x = 0.2,
    force = 3,
    segment.color = "grey40",
    arrow = arrow(length = unit(0.01, "npc")),
    box.padding = 0.4,
    point.padding = 0.2,
    seed = 9
  ) +
  theme_classic() +
  theme(legend.position = "bottom")

if (has_ggExtra) {
  p <- ggExtra::ggMarginal(p, type = "density", bins = 40, groupColour = TRUE, groupFill = TRUE)
} else {
  library(patchwork)
  dens <- function(x) {
    ggplot(subset(plot_data,emVar_simple != "Bidirectional"),aes(x=.data[[x]],fill=emVar_simple,color=emVar_simple))+
      geom_density(alpha=.26,linewidth=.4,na.rm=TRUE)+scale_colour_manual(values=cols)+
      scale_fill_manual(values=cols)+theme_void()+theme(legend.position="none")
  }
  top <- dens("logFC_active")+scale_x_continuous(limits=range(plot_data$logFC_active,na.rm=TRUE))
  right <- dens("logFC_allelic")+scale_x_continuous(limits=range(plot_data$logFC_allelic,na.rm=TRUE))+coord_flip()
  p <- wrap_plots(top,plot_spacer(),p,right,ncol=2,widths=c(5,1),heights=c(1,5))
}

pdf(file.path(plot_dir, "Fig1f_logFC_plot_marginal_density.regenerated.pdf"))
p
dev.off()

# Fig1e: original A1.Figure1_generating.qmd active-map-only-allelic chunk.
case_order <- c("Both Down-reg", "One Down-reg", "Non-active CRE", "One Up-reg", "Both Up-reg", "Other emVar")
case_colors <- c(
  "Both Down-reg" = "#279E9B",
  "One Down-reg" = "#2FBDBA",
  "Non-active CRE" = "gray",
  "One Up-reg" = "#B724CC",
  "Both Up-reg" = "#8A1B9A",
  "Other emVar" = "#AD4914"
)

derive_case <- function(df) {
  df %>%
    mutate(
      n_active = (Sig_active_A1 == "Enhancing CRE") + (Sig_active_A2 == "Enhancing CRE"),
      n_repr = (Sig_active_A1 == "Silencing CRE") + (Sig_active_A2 == "Silencing CRE"),
      Case = case_when(
        EmVar == "Non-emVar" ~ "Non-emVar",
        Sig_active_concensus == "Non-active CRE" ~ "Non-active CRE",
        Sig_active_concensus == "Other CRE" ~ "Other emVar",
        n_active == 2 ~ "Both Up-reg",
        n_active == 1 ~ "One Up-reg",
        n_repr == 1 ~ "One Down-reg",
        n_repr == 2 ~ "Both Down-reg"
      ),
      Case = factor(Case, levels = case_order)
    )
}

plot_data <- emvar_data %>%
  as_tibble() %>%
  derive_case() %>%
  mutate(marker = if_else(logFC_active_A1 >= logFC_active_A2, "o", "^"))

plot_data2 <- plot_data %>%
  filter(Sig_allelic == "MPRA allelic") %>%
  mutate(x_base = as.numeric(Case)) %>%
  bind_rows(plot_data %>% mutate(Case = factor("Total", levels = c("Total", case_order)), x_base = 0)) %>%
  filter(!(is.na(logFC_active_A1) | is.na(logFC_active_A2))) %>%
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
n_cases <- plot_data2 %>%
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
  filename = file.path(plot_dir, "Fig1e_active_map_only_allelic.regenerated.pdf"),
  plot = p_activemap,
  device = cairo_pdf,
  width = 7,
  height = 5,
  units = "in",
  dpi = 300
)

# Fig1d: original rendered A1.Figure1_generating.html / old qmd labeled-control logRD violin chunk.
case_colors <- c(
  "Enhancing CRE" = "#B724CC",
  "Non-active CRE" = "#f9dfa9",
  "Silencing CRE" = "#2FBDBA",
  "Negative Control" = "#e97a3e",
  "Positive Control" = "#EDBFF4",
  "nodecision" = "gray"
)

dna_num <- dna_mat[, sapply(dna_mat, is.numeric), drop = FALSE]
rna_num <- rna_mat[, sapply(rna_mat, is.numeric), drop = FALSE]
dna_num[dna_num == 0] <- NA
rna_num[rna_num == 0] <- NA
dna_med <- apply(dna_num, 1, median, na.rm = TRUE)
rna_med <- apply(rna_num, 1, median, na.rm = TRUE)

log2_ratio_mednorm <- log2(rna_med / dna_med) %>% as.data.frame()
colnames(log2_ratio_mednorm) <- "median_logRD"
log2_ratio_mednorm$oligo_name <- row.names(log2_ratio_mednorm)
log2_ratio_mednorm <- log2_ratio_mednorm %>%
  mutate(Class = case_when(
    grepl("reporter|promoter|enhancer", oligo_name) ~ "positive_control",
    grepl("Scrambled", oligo_name) ~ "negative_control",
    grepl("cannabis|alcohol|smoking", oligo_name) ~ "variant",
    TRUE ~ "other"
  ))

element_activity <- merge(log2_ratio_mednorm, mpra_element %>% dplyr::select(target, Sig_active), by.x = "oligo_name", by.y = "target", all = TRUE)
element_activity <- element_activity %>%
  mutate(
    class_plots_temp = case_when(Class == "variant" ~ Sig_active, TRUE ~ Class),
    class_plots = case_when(
      class_plots_temp == "Enhancing CRE" ~ "Enhancing CRE",
      class_plots_temp == "Non-active CRE" ~ "Non-active CRE",
      class_plots_temp == "Silencing CRE" ~ "Silencing CRE",
      class_plots_temp == "nodecision" ~ "nodecision",
      class_plots_temp == "negative_control" ~ "Negative Control",
      class_plots_temp == "positive_control" ~ "Positive Control"
    )
  )

plot_order <- setdiff(names(case_colors), "nodecision")
sil_idx <- match("Silencing emVar", plot_order)
x_line <- sil_idx + 0.5

p_violin_active <- element_activity %>%
  filter(!is.na(class_plots) & (class_plots != "nodecision")) %>%
  filter(!grepl("BAR", oligo_name)) %>%
  filter(!grepl("minTK", oligo_name)) %>%
  mutate(class_plots = factor(class_plots, levels = plot_order)) %>%
  ggplot(aes(x = class_plots, y = median_logRD, fill = class_plots)) +
  geom_violin(alpha = 0.35, linewidth = 0.8) +
  geom_vline(xintercept = x_line, linetype = "dashed", color = "black", linewidth = 0.6) +
  scale_fill_manual(values = case_colors, breaks = plot_order, drop = TRUE) +
  scale_x_discrete(limits = plot_order, drop = TRUE) +
  labs(x = NULL, y = "median log2(RNA/DNA)", fill = NULL) +
  theme_minimal(base_size = 13) +
  theme(panel.grid.minor = element_blank(), legend.position = "top")

ggsave(
  filename = file.path(plot_dir, "Fig1d_logRD_violin_labeled_control.regenerated.pdf"),
  plot = p_violin_active,
  device = cairo_pdf,
  width = 7,
  height = 5,
  units = "in",
  dpi = 300
)

message("Wrote Fig1d/Fig1e/Fig1f regenerated PDFs from original A1 qmd logic.")
