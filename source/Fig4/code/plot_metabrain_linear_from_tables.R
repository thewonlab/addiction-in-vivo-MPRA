#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
})
args <- commandArgs(FALSE)
idx <- grep("^--file=", args)
script_path <- if (length(idx)) sub("^--file=", "", args[idx[1]]) else args[match("-f", args) + 1]
fig_dir <- dirname(dirname(normalizePath(script_path)))
out <- file.path(fig_dir, "plots", "regenerated")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
input <- if (basename(fig_dir) == "Fig4") "mpra_twas_points.tsv" else "gene_scores_microc_supported.tsv"
d <- fread(file.path(fig_dir, "tables", input))
d <- d[analysis == "MetaBrain" & method == "Micro-C + ATAC" &
       is.finite(score) & score != 0 & gene_ide_class == "any" & pairset == "ide_matched" & cohort %in% c("Full", "Coloc")]
stopifnot(!anyDuplicated(d[, .(cohort, substance, gene)]),
          all(is.finite(d$score)), all(is.finite(d$TWAS.Z)),
          setequal(d$cohort, c("Full", "Coloc")))
setorder(d, cohort, substance, gene)
d[, IDE_class := factor(IDE_class, levels = c("Silencing only", "Enhancing only", "Both"))]
stopifnot(!anyNA(d$IDE_class))
d[, substance := factor(substance, levels = c("alcohol", "smoking", "cannabis"))]
panel_levels <- paste("MetaBrain | Micro-C + ATAC |", c("Full", "Coloc"))
d[, panel := factor(paste("MetaBrain | Micro-C + ATAC |", cohort), levels = panel_levels)]
s <- d[, {
  nz <- score != 0 & TWAS.Z != 0
  .(n = .N, spearman = cor(score, TWAS.Z, method = "spearman"),
    pearson = cor(score, TWAS.Z),
    concordance = mean(sign(score[nz]) == sign(TWAS.Z[nz])))
}, by = .(panel, cohort)]
s[, annotation := sprintf("n=%d | rho=%.2f | r=%.2f\nConcordance %.0f%%", n, spearman, pearson, 100 * concordance)]
hi <- d[, {
  ord <- order(score, gene)
  .SD[unique(c(head(ord, 3L), tail(ord, 3L)))]
}, by = .(panel, substance)]
class_cols <- c("Silencing only" = "#0072B2", "Enhancing only" = "#D55E00", "Both" = "#8B5AA6")
box_cols <- c(alcohol = "#8F7A2E", smoking = "#3D7EA6", cannabis = "#5E8C4A")
common_theme <- theme(
  plot.title = element_text(face = "bold", size = 17),
  plot.subtitle = element_text(size = 10),
  strip.text = element_text(face = "bold", size = 9),
  strip.background = element_rect(fill = "grey94", color = "grey75"),
  panel.spacing = grid::unit(1, "lines"), legend.position = "bottom",
  plot.margin = margin(12, 12, 12, 12))
sp <- ggplot(d, aes(score, TWAS.Z)) +
  geom_hline(yintercept = 0, color = "grey65", linewidth = .3) +
  geom_vline(xintercept = 0, color = "grey65", linewidth = .3) +
  geom_point(aes(color = IDE_class), alpha = .8, size = 1.5) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, color = "black", linewidth = .5) +
  geom_label(data = s, aes(x = Inf, y = Inf, label = annotation), inherit.aes = FALSE,
             hjust = 1, vjust = 1, size = 2.6, linewidth = .2, alpha = .9) +
  facet_wrap(~panel, ncol = 2, scales = "free") +
  scale_x_continuous(breaks = scales::breaks_pretty(n = 3)) +
  scale_color_manual(values = class_cols, name = "IDE gene class", drop = FALSE) +
  labs(title = "TWAS vs MPRA gene score: MetaBrain",
       subtitle = "IDE-matched significant pairs | Micro-C-supported genes; MPRA score != 0 | All substances | Color: IDE gene class; linear x-axis",
       caption = paste("Both = enhancing and silencing IDE evidence.",
                       "Correlations use original scores; black line is an LM fit on the original linear scale.", sep = "\n"),
       x = "MPRA score", y = "TWAS Z") +
  theme_bw(base_size = 11) + common_theme + theme(panel.grid.minor = element_blank())
for (ext in c("png", "pdf")) {
  ggsave(file.path(out, paste0("MetaBrain_microc_atac_full_coloc_scatter_linear.", ext)),
         sp, width = 12, height = 5.8, dpi = 300, bg = "white")
}
fwrite(s, file.path(out, "MetaBrain_microc_atac_full_coloc_scatter_linear_statistics.tsv"), sep = "\t")
message("Linear scatter regenerated from local SuppFig6 table: ", out)
