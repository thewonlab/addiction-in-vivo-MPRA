#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table); library(ggplot2)})
args <- commandArgs(FALSE)
idx <- grep("^--file=", args)
script <- if (length(idx)) sub("^--file=", "", args[idx[1]]) else args[match("-f", args) + 1]
root <- dirname(dirname(normalizePath(script)))
input <- file.path(root, "tables", "sign_flip_microc_atac")
out <- file.path(root, "plots", "regenerated")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
curves <- fread(file.path(input, "MPRA_sign_flip_10000_KDE_curves.tsv"))
stats <- fread(file.path(input, "MPRA_sign_flip_10000_summary.tsv"))
labels <- c(INH = "SingleBrain Inh", Ext = "SingleBrain Exc", MetaBrain = "MetaBrain")
layout <- CJ(analysis_plot = names(labels), cohort = c("Full", "Coloc"), sorted = FALSE)
layout[, panel := paste(labels[analysis_plot], "Micro-C + ATAC", cohort, sep = " | ")]
stopifnot(nrow(stats) == 6L, all(stats$permutations == 10000),
          all(stats$method == "Micro-C + ATAC"), all(curves$method == "Micro-C + ATAC"))
for (d in list(curves, stats)) {
  d[, panel := factor(paste(labels[analysis_plot], method, cohort, sep = " | "), levels = layout$panel)]
}
stats[, annotation := sprintf("Observed %.1f%% | n=%d\np = %.4f", 100 * observed_concordance, n_nonzero, p_one_sided)]
for (scope in c("Overview", "MetaBrain")) {
  d <- if (scope == "Overview") curves else curves[analysis_plot == "MetaBrain"]
  st <- if (scope == "Overview") stats else stats[analysis_plot == "MetaBrain"]
  p <- ggplot(d, aes(concordance, density)) +
    geom_area(fill = "#6797AC", alpha = .35) +
    geom_line(color = "#386F86", linewidth = .75) +
    geom_vline(aes(xintercept = .5, linetype = "Null expectation"), color = "grey45", linewidth = .5) +
    geom_vline(data = st, aes(xintercept = observed_concordance, linetype = "Observed MPRA"), color = "#C13D36", linewidth = .9) +
    geom_label(data = st, aes(x = Inf, y = Inf, label = annotation), inherit.aes = FALSE,
               hjust = 1.03, vjust = 1.1, size = 2.8, linewidth = .2, fill = "white") +
    facet_wrap(~panel, ncol = 2) +
    scale_x_continuous(breaks = seq(.3, .8, .1), labels = scales::label_percent(accuracy = 1)) +
    coord_cartesian(xlim = c(.25, .85)) +
    scale_y_continuous(expand = expansion(mult = c(0, .23))) +
    scale_linetype_manual(name = NULL, values = c("Null expectation" = "dashed", "Observed MPRA" = "solid")) +
    labs(title = paste("MPRA sign-flip permutation KDE:", scope),
         subtitle = "Micro-C + ATAC | 10,000 sign flips | TWAS fixed | Gaussian KDE; bandwidth = 1.5 percentage points",
         x = "Sign concordance with TWAS", y = "Density",
         caption = "MPRA score = 0 excluded. KDE is for display only. One-sided p-values use the original 10,000 permutation counts.") +
    theme_bw(base_size = 11) +
    theme(plot.title = element_text(face = "bold", size = 17),
          plot.subtitle = element_text(size = 10),
          strip.text = element_text(face = "bold", size = 9), strip.background = element_rect(fill = "grey94"),
          panel.grid.minor = element_blank(), panel.spacing = grid::unit(1, "lines"),
          legend.position = "bottom", plot.caption = element_text(hjust = 0), plot.margin = margin(12, 12, 12, 12))
  for (ext in c("png", "pdf")) {
    ggsave(file.path(out, paste0("MPRA_sign_flip_10000_KDE_microc_atac_", tolower(scope), ".", ext)),
           p, width = 12, height = if (scope == "Overview") 12 else 5.8, dpi = 300, bg = "white")
  }
}
message("Saved Micro-C + ATAC permutation KDEs from local tables: ", out)
