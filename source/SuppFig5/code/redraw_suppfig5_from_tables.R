#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(grid)
  library(UpSetR)
})

args <- commandArgs(FALSE)
script_path <- sub("^--file=", "", grep("^--file=", args, value = TRUE)[1])
if (is.na(script_path)) {
  file_arg <- which(args %in% c("-f", "--file"))
  if (length(file_arg) && length(args) >= file_arg[1] + 1) script_path <- args[file_arg[1] + 1]
}
script_dir <- if (!is.na(script_path)) dirname(normalizePath(script_path)) else getwd()
fig_dir <- normalizePath(file.path(script_dir, ".."))
table_dir <- file.path(fig_dir, "tables")
plot_dir <- file.path(fig_dir, "plots")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

read_dt <- function(...) {
  path <- file.path(...)
  if (!file.exists(path)) stop("Missing table: ", path)
  data.table::fread(path)
}

as_bool <- function(x) {
  if (is.logical(x)) return(x)
  tolower(trimws(as.character(x))) %in% c("true", "t", "1", "yes", "y")
}

compact_id <- function(x, max_chars = 42L) {
  x <- as.character(x)
  data.table::fifelse(nchar(x) > max_chars, paste0(substr(x, 1L, max_chars - 3L), "..."), x)
}

save_plot <- function(plot, stem, width, height) {
  ggsave(file.path(plot_dir, paste0(stem, ".pdf")), plot, width = width, height = height,
         units = "in", device = grDevices::pdf, useDingbats = FALSE)
  ggsave(file.path(plot_dir, paste0(stem, ".png")), plot, width = width, height = height,
         units = "in", dpi = 300)
}

theme_final <- function(base_size = 11) {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid.minor = element_blank(),
      axis.text = element_text(color = "black"),
      strip.background = element_blank(),
      strip.text = element_text(face = "bold", color = "black"),
      plot.title = element_text(face = "bold", hjust = 0.5)
    )
}

emvar_keep <- c("Silencing emVar", "Non-emVar", "Enhancing emVar")
source_levels <- c("MetaBrain", "meta-sc eQTL", "ABC", "MetaBrain + meta-sc eQTL", "MetaBrain + meta-sc eQTL + ABC")
source_panel_labels <- c(
  "MetaBrain" = "MetaBrain",
  "meta-sc eQTL" = "meta-sc eQTL",
  "ABC" = "ABC",
  "MetaBrain + meta-sc eQTL" = "MetaBrain +\nmeta-sc eQTL",
  "MetaBrain + meta-sc eQTL + ABC" = "MetaBrain +\nmeta-sc eQTL + ABC"
)
fill_values <- c(
  "Coloc + IDE | Enhancing emVar" = "#B729C9", "IDE only | Enhancing emVar" = "#D889E2",
  "eQTL sig only | Enhancing emVar" = "#EBD4F0", "No eQTL sig | Enhancing emVar" = "#F5EAF7",
  "Coloc + IDE | Silencing emVar" = "#43B7B7", "IDE only | Silencing emVar" = "#98D9D9",
  "eQTL sig only | Silencing emVar" = "#DCEEEE", "No eQTL sig | Silencing emVar" = "#EEF7F7",
  "Coloc + IDE | Non-emVar" = "#6F6F6F", "IDE only | Non-emVar" = "#A8A8A8",
  "eQTL sig only | Non-emVar" = "#D0D0D0", "No eQTL sig | Non-emVar" = "#EEEEEE",
  "Mapped to >=1 gene | Enhancing emVar" = "#B729C9", "Not mapped | Enhancing emVar" = "#EBD4F0",
  "Mapped to >=1 gene | Silencing emVar" = "#43B7B7", "Not mapped | Silencing emVar" = "#DCEEEE",
  "Mapped to >=1 gene | Non-emVar" = "#6F6F6F", "Not mapped | Non-emVar" = "#E2E2E2"
)

plot_coverage <- function(file_name, stem, title = NULL) {
  dt <- read_dt(table_dir, "Neuron_ABC", file_name)
  dt[, source_panel := factor(source_set, levels = source_levels)]
  dt[, EmVar := factor(EmVar, levels = emvar_keep)]
  dt[, fill_class := factor(paste(coverage_class, EmVar, sep = " | "), levels = names(fill_values))]
  labels <- unique(dt[, .(source_panel, EmVar, total_emvars)])
  mapped <- dt[coverage_class %in% c("Coloc + IDE", "Mapped to >=1 gene"),
               .(mapped_emvars = sum(n_emvars)), by = .(source_panel, EmVar)]
  labels <- merge(labels, mapped, by = c("source_panel", "EmVar"), all.x = TRUE)
  labels[is.na(mapped_emvars), mapped_emvars := 0L]
  labels[, label := sprintf("%s/%s\n%.1f%%", mapped_emvars, total_emvars, 100 * mapped_emvars / total_emvars)]
  p <- ggplot(dt, aes(x = EmVar, y = coverage, fill = fill_class)) +
    geom_col(width = 0.68, color = "white", linewidth = 0.25, position = position_stack(reverse = TRUE)) +
    geom_text(data = labels, aes(x = EmVar, y = 1.045, label = label), inherit.aes = FALSE, size = 3.0, lineheight = 0.9) +
    facet_wrap(~ source_panel, nrow = 1, labeller = labeller(source_panel = source_panel_labels)) +
    scale_fill_manual(values = fill_values, guide = "none", na.value = "#BDBDBD") +
    scale_y_continuous(limits = c(0, 1.12), expand = c(0, 0), breaks = seq(0, 1, by = 0.25)) +
    labs(x = NULL, y = "Proportion", title = title) +
    theme_final(12) +
    theme(axis.text.x = element_text(angle = 25, hjust = 1, vjust = 1), axis.ticks.x = element_blank(),
          panel.grid.major.x = element_blank(), panel.spacing.x = grid::unit(0.6, "lines"))
  save_plot(p, stem, 11, 4.2)
}

plot_filter_steps <- function(file_name, stem) {
  dt <- read_dt(table_dir, "Neuron_ABC", file_name)
  dt[, source_set := factor(source_set, levels = unique(source_set))]
  dt[, EmVar := factor(EmVar, levels = emvar_keep)]
  fill_levels <- as.vector(rbind(
    paste("Coloc + IDE", emvar_keep, sep = " | "),
    paste("IDE only", emvar_keep, sep = " | "),
    paste("eQTL sig only", emvar_keep, sep = " | "),
    paste("No eQTL sig", emvar_keep, sep = " | ")
  ))
  dt[, fill_class := factor(paste(coverage_class, EmVar, sep = " | "), levels = fill_levels)]
  dt[, label := sprintf("%s\n%s\n%.1f%%", coverage_class, n_emvars, 100 * coverage)]
  dt[coverage < 0.13, label := sprintf("%s\n%.1f%%", coverage_class, 100 * coverage)]
  p <- ggplot(dt, aes(x = EmVar, y = coverage, fill = fill_class)) +
    geom_col(width = 0.72, color = "white", linewidth = 0.35, position = position_stack(reverse = TRUE)) +
    geom_text(aes(label = label), position = position_stack(vjust = 0.5, reverse = TRUE),
              size = 2.65, lineheight = 0.88, color = "black") +
    facet_wrap(~ source_set, nrow = 1) +
    scale_fill_manual(values = fill_values, breaks = fill_levels, name = NULL) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.02)), breaks = seq(0, 1, by = 0.25),
                       labels = scales::number_format(accuracy = 0.01)) +
    coord_cartesian(ylim = c(0, 1), clip = "off") +
    labs(x = NULL, y = "Proportion") +
    theme_bw(base_size = 14) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank(),
      axis.text.x = element_text(angle = 20, hjust = 1, vjust = 1, color = "black", size = 11),
      axis.text.y = element_text(color = "black"),
      axis.ticks.x = element_blank(),
      strip.background = element_blank(),
      strip.text = element_text(face = "bold", size = 16),
      legend.position = "none",
      panel.spacing.x = grid::unit(1.2, "lines"),
      plot.margin = margin(t = 8, r = 10, b = 8, l = 8)
    )
  save_plot(p, stem, 14.0, 5.8)
}

source_cols <- c("MetaBrain", "meta_sc_eQTL", "ABC")
source_labels <- c(MetaBrain = "MetaBrain", meta_sc_eQTL = "meta-sc eQTL", ABC = "ABC")
source_colors <- c(MetaBrain = "#1F4E79", meta_sc_eQTL = "#74A9CF", ABC = "#2F7F6F")

read_membership <- function(path) {
  dt <- fread(path)
  for (col in source_cols) dt[, (col) := as_bool(get(col))]
  dt
}

read_intersections <- function(path) {
  dt <- fread(path)
  for (col in source_cols) dt[, (col) := as_bool(get(col))]
  dt[, combo_index := seq_len(.N)]
  dt
}

draw_upsetr_panel <- function(membership_dt, id_col, title) {
  upset_dt <- as.data.frame(membership_dt[, source_cols, with = FALSE])
  for (col in source_cols) upset_dt[[col]] <- as.integer(upset_dt[[col]])
  colnames(upset_dt) <- unname(source_labels[source_cols])

  grid.newpage()
  grid.text(
    title,
    x = unit(0.5, "npc"),
    y = unit(0.975, "npc"),
    gp = gpar(fontsize = 18, fontface = "bold")
  )
  pushViewport(viewport(y = unit(0.47, "npc"), height = unit(0.88, "npc")))
  print(UpSetR::upset(
    upset_dt,
    sets = rev(unname(source_labels[source_cols])),
    keep.order = TRUE,
    order.by = "freq",
    decreasing = TRUE,
    nintersects = NA,
    mainbar.y.label = paste0(id_col, " intersection size"),
    sets.x.label = paste0(id_col, " set size"),
    main.bar.color = "#4D4D4D",
    sets.bar.color = "#4D4D4D",
    matrix.color = "#2F7F6F",
    point.size = 3.8,
    line.size = 1.0,
    mb.ratio = c(0.62, 0.38),
    text.scale = c(1.65, 1.55, 1.45, 1.35, 1.6, 1.35)
  ))
  popViewport()
}

save_upsetr <- function(membership_dt, id_col, title, stem) {
  pdf(file.path(plot_dir, paste0(stem, ".pdf")), width = 10.9, height = 6.15, useDingbats = FALSE)
  draw_upsetr_panel(membership_dt, id_col, title)
  dev.off()
  png(file.path(plot_dir, paste0(stem, ".png")), width = 2400, height = 1350, res = 220, type = "cairo")
  draw_upsetr_panel(membership_dt, id_col, title)
  dev.off()
}

make_upset_plot <- function(intersections, membership_dt, unit_label, title) {
  set_sizes <- data.table(source = source_cols, source_label = unname(source_labels[source_cols]),
                          n = vapply(source_cols, function(x) sum(membership_dt[[x]]), integer(1)))
  set_sizes[, source_label := factor(source_label, levels = rev(unname(source_labels[source_cols])))]
  matrix_dt <- melt(intersections[, c("combo_index", source_cols), with = FALSE],
                    id.vars = "combo_index", variable.name = "source", value.name = "present")
  matrix_dt[, present := as_bool(present)]
  matrix_dt[, source_label := factor(source_labels[as.character(source)], levels = unname(source_labels[source_cols]))]
  matrix_dt[, y := as.integer(source_label)]
  line_dt <- matrix_dt[present == TRUE, .(y_min = min(y), y_max = max(y), n_present = .N), by = combo_index][n_present > 1]
  p_bar <- ggplot(intersections, aes(combo_index, n)) +
    geom_col(width = 0.72, fill = "#4D4D4D") + geom_text(aes(label = n), vjust = -0.25, size = 3.1) +
    scale_x_continuous(breaks = intersections$combo_index, labels = NULL) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.16))) +
    labs(x = NULL, y = paste0(unit_label, " intersection size"), title = title) +
    theme_final(11) + theme(panel.grid.major.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank())
  p_matrix <- ggplot(matrix_dt, aes(combo_index, y)) +
    geom_segment(data = line_dt, aes(x = combo_index, xend = combo_index, y = y_min, yend = y_max),
                 inherit.aes = FALSE, linewidth = 0.7, color = "#333333") +
    geom_point(aes(fill = source, alpha = present), shape = 21, size = 4.2, color = "#333333", stroke = 0.25) +
    scale_fill_manual(values = source_colors, guide = "none") +
    scale_alpha_manual(values = c("TRUE" = 1, "FALSE" = 0.18), guide = "none") +
    scale_x_continuous(breaks = intersections$combo_index, labels = NULL, expand = expansion(add = 0.45)) +
    scale_y_continuous(breaks = seq_along(source_cols), labels = unname(source_labels[source_cols]),
                       limits = c(0.5, length(source_cols) + 0.5)) +
    labs(x = NULL, y = NULL) + theme_final(11) +
    theme(panel.grid = element_blank(), axis.text.x = element_blank(), axis.ticks = element_blank())
  p_set <- ggplot(set_sizes, aes(source_label, n, fill = source)) +
    geom_col(width = 0.68) + geom_text(aes(label = n), hjust = -0.18, size = 3.0) + coord_flip() +
    scale_fill_manual(values = source_colors, guide = "none") + scale_y_continuous(expand = expansion(mult = c(0, 0.20))) +
    labs(x = NULL, y = "Set size") + theme_final(11) +
    theme(panel.grid.major.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank())
  (ggplot() + theme_void() + p_bar + p_set + p_matrix) +
    plot_layout(ncol = 2, widths = c(1.35, 4.2), heights = c(2.3, 1.25))
}

make_top_bar_plot <- function(rank_dt, id_col, count_col, title, y_label, n_top = 10L) {
  plot_dt <- copy(rank_dt[get(count_col) > 0][seq_len(min(.N, n_top))])
  plot_dt[, label := compact_id(get(id_col), max_chars = 22L)]
  plot_dt[, rank_y := rev(seq_len(.N))]
  plot_dt[, rank_factor := factor(rank_y, levels = sort(unique(rank_y)))]
  label_x <- max(plot_dt[[count_col]], na.rm = TRUE) * 0.015
  ggplot(plot_dt, aes(x = .data[[count_col]], y = rank_factor)) +
    geom_col(fill = "#5b7f3a", width = 0.75, orientation = "y") +
    geom_text(aes(x = label_x, label = label), hjust = 0, color = "white", fontface = "bold", size = 4.8) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.08))) +
    scale_y_discrete(breaks = NULL, expand = expansion(mult = c(0.03, 0.03))) +
    labs(title = title, x = y_label, y = NULL) +
    theme_classic(base_size = 14) +
    theme(
      plot.title = element_text(face = "bold", size = 15),
      axis.text = element_text(color = "black"),
      axis.text.x = element_text(size = 12),
      axis.title.x = element_text(size = 13),
      plot.margin = margin(t = 5, r = 5, b = 4, l = 5)
    )
}

make_hist_plot <- function(rank_dt, count_col, title, x_label) {
  hist_dt <- copy(rank_dt[get(count_col) > 0])
  summary_values <- stats::quantile(hist_dt[[count_col]], probs = c(0, 0.25, 0.5, 0.75, 1), na.rm = TRUE)
  n_items <- nrow(hist_dt)
  mean_value <- mean(hist_dt[[count_col]], na.rm = TRUE)
  summary_label <- paste(
    sprintf("n: %s", format(n_items, big.mark = ",")),
    sprintf("mean: %.2f", mean_value),
    "Five-number summary",
    sprintf("min: %s", format(summary_values[[1]], trim = TRUE)),
    sprintf("Q1: %s", format(summary_values[[2]], trim = TRUE)),
    sprintf("median: %s", format(summary_values[[3]], trim = TRUE)),
    sprintf("Q3: %s", format(summary_values[[4]], trim = TRUE)),
    sprintf("max: %s", format(summary_values[[5]], trim = TRUE)),
    sep = "\n"
  )
  ggplot(hist_dt, aes(x = .data[[count_col]])) +
    geom_histogram(binwidth = 1, boundary = 0.5, closed = "right", fill = "#7a8f5a", color = "white", linewidth = 0.25) +
    annotate(
      "label",
      x = max(hist_dt[[count_col]], na.rm = TRUE) * 0.98,
      y = Inf,
      label = summary_label,
      hjust = 1,
      vjust = 1.08,
      size = 4.8,
      label.padding = unit(0.12, "lines"),
      fill = "white",
      color = "black"
    ) +
    scale_x_continuous(breaks = scales::pretty_breaks(n = 5)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
    labs(title = title, x = x_label, y = "Count") +
    theme_classic(base_size = 14) +
    theme(
      plot.title = element_text(face = "bold", size = 15),
      axis.text = element_text(color = "black", size = 12),
      axis.title = element_text(size = 13),
      plot.margin = margin(t = 5, r = 5, b = 4, l = 5)
    )
}

plot_top10_hist <- function() {
  emvar_rank <- read_dt(table_dir, "original_abc_dashboard", "Neuron_ABC_emvar_mapped_gene_count_rank.tsv")
  gene_rank <- read_dt(table_dir, "original_abc_dashboard", "Neuron_ABC_gene_mapped_emvar_count_rank.tsv")
  p_top_emvar <- make_top_bar_plot(emvar_rank, "variant_id", "mapped_gene_count", "Top 10 emVars by mapped genes", "Mapped genes")
  p_top_gene <- make_top_bar_plot(gene_rank, "gene", "mapped_emvar_count", "Top 10 genes by mapped emVars", "Mapped emVars")
  p_hist_emvar <- make_hist_plot(emvar_rank, "mapped_gene_count", "All mapped emVars", "Mapped genes per emVar")
  p_hist_gene <- make_hist_plot(gene_rank, "mapped_emvar_count", "All mapped genes", "Mapped emVars per gene")

  stem <- "SuppFig5c_Neuron_ABC_mapping_count_top10_with_histogram_panel"
  png(file.path(plot_dir, paste0(stem, ".png")), width = 5200, height = 2200, res = 300)
  grid.newpage()
  pushViewport(viewport(layout = grid.layout(1, 4, widths = unit(c(1.25, 1.25, 1, 1), "null"))))
  print(p_top_gene, vp = viewport(layout.pos.row = 1, layout.pos.col = 1))
  print(p_hist_gene, vp = viewport(layout.pos.row = 1, layout.pos.col = 2))
  print(p_top_emvar, vp = viewport(layout.pos.row = 1, layout.pos.col = 3))
  print(p_hist_emvar, vp = viewport(layout.pos.row = 1, layout.pos.col = 4))
  dev.off()

  pdf(file.path(plot_dir, paste0(stem, ".pdf")), width = 17.33, height = 7.33, useDingbats = FALSE)
  grid.newpage()
  pushViewport(viewport(layout = grid.layout(1, 4, widths = unit(c(1.25, 1.25, 1, 1), "null"))))
  print(p_top_gene, vp = viewport(layout.pos.row = 1, layout.pos.col = 1))
  print(p_hist_gene, vp = viewport(layout.pos.row = 1, layout.pos.col = 2))
  print(p_top_emvar, vp = viewport(layout.pos.row = 1, layout.pos.col = 3))
  print(p_hist_emvar, vp = viewport(layout.pos.row = 1, layout.pos.col = 4))
  dev.off()
}

make_overlap_panel_plot <- function(variant_dt, venn_dt, eqtl_pair_count, abc_pair_count) {
  variant_dt[, has_any_shared_gene := as_bool(has_any_shared_gene)]
  variant_dt[, gene_set_jaccard := as.numeric(gene_set_jaccard)]
  variant_dt[, n_shared_genes := as.integer(n_shared_genes)]
  pie_dt <- variant_dt[, .N, by = .(class = fifelse(has_any_shared_gene, ">=1 shared gene", "No shared gene"))]
  pie_dt[, class := factor(class, levels = c(">=1 shared gene", "No shared gene"))]
  setorder(pie_dt, class)
  pie_dt[, fraction := N / sum(N)]
  pie_dt[, label := sprintf("%s\n%s (%.1f%%)", class, format(N, big.mark = ","), 100 * fraction)]

  p_pie <- ggplot(pie_dt, aes(x = "", y = fraction, fill = class)) +
    geom_col(width = 1, color = "white", linewidth = 0.4) +
    coord_polar(theta = "y") +
    geom_text(aes(label = label), position = position_stack(vjust = 0.5), size = 3.5) +
    scale_fill_manual(values = c(">=1 shared gene" = "#59a14f", "No shared gene" = "#bab0ac")) +
    labs(title = "emVars mapped by both sources", fill = NULL) +
    theme_void(base_size = 10) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5), legend.position = "none")

  venn_n <- function(region_name) {
    value <- venn_dt[region == region_name, n]
    if (length(value)) value[1] else 0L
  }
  circle_dt <- data.table(source = c("coloc eQTL", "Neuron ABC"), x0 = c(0, 1.35), y0 = c(0, 0), r = c(1, 1))
  theta <- seq(0, 2 * pi, length.out = 240)
  circle_poly <- circle_dt[, .(x = x0 + r * cos(theta), y = y0 + r * sin(theta)), by = source]
  p_venn <- ggplot() +
    geom_polygon(data = circle_poly, aes(x = x, y = y, group = source, fill = source), alpha = 0.45, color = "grey25", linewidth = 0.4) +
    annotate("text", x = -0.55, y = 0, label = sprintf("eQTL only\n%s", format(venn_n("eQTL only"), big.mark = ",")), fontface = "bold", size = 4.0) +
    annotate("text", x = 0.675, y = 0, label = sprintf("Shared\n%s", format(venn_n("Shared"), big.mark = ",")), fontface = "bold", size = 4.0) +
    annotate("text", x = 1.90, y = 0, label = sprintf("ABC only\n%s", format(venn_n("ABC only"), big.mark = ",")), fontface = "bold", size = 4.0) +
    annotate("text", x = -0.35, y = 1.15, label = sprintf("coloc eQTL\n%s pairs", format(eqtl_pair_count, big.mark = ",")), size = 3.5) +
    annotate("text", x = 1.70, y = 1.15, label = sprintf("Neuron ABC\n%s pairs", format(abc_pair_count, big.mark = ",")), size = 3.5) +
    scale_fill_manual(values = c("coloc eQTL" = "#4c78a8", "Neuron ABC" = "#b07aa1")) +
    coord_equal(xlim = c(-1.25, 2.60), ylim = c(-1.15, 1.35), expand = FALSE) +
    labs(title = "emVar-gene pair overlap", fill = NULL) +
    theme_void(base_size = 10) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5), legend.position = "none")

  jaccard_dt <- copy(variant_dt)
  setorder(jaccard_dt, -gene_set_jaccard, -n_shared_genes, eid)
  jaccard_dt[, variant_order := seq_len(.N)]
  p_jaccard <- ggplot(jaccard_dt, aes(x = variant_order, y = gene_set_jaccard)) +
    geom_col(width = 0.78, fill = "#4c78a8") +
    scale_y_continuous(labels = function(x) sprintf("%.0f%%", 100 * x), limits = c(0, 1), expand = expansion(mult = c(0, 0.02))) +
    labs(
      title = "emVar-wise gene-set Jaccard:\ncoloc eQTL vs Neuron ABC",
      x = "emVars ordered by Jaccard",
      y = "Jaccard index"
    ) +
    theme_classic(base_size = 10) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5, lineheight = 0.95),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.text.y = element_text(color = "black")
    )

  p_pie + p_venn + p_jaccard + plot_layout(widths = c(1.05, 1.25, 1.35))
}

plot_paneld <- function() {
  panel_dir <- file.path(table_dir, "eqtl_coloc_abc_panelD_full_universe")
  variant_dt <- read_dt(panel_dir, "Neuron_ABC_coloc_eqtl_abc_variant_jaccard_All_substances.tsv")
  eqtl_pairs <- unique(read_dt(panel_dir, "coloc_eqtl_panelD_pairs.tsv")[, .(eid, gene)])
  abc_pairs <- unique(read_dt(panel_dir, "neuron_abc_panelD_pairs.tsv")[, .(eid, gene)])
  venn_dt <- data.table(
    region = c("eQTL only", "Shared", "ABC only"),
    n = c(
      nrow(fsetdiff(eqtl_pairs, abc_pairs)),
      nrow(fintersect(eqtl_pairs, abc_pairs)),
      nrow(fsetdiff(abc_pairs, eqtl_pairs))
    )
  )
  p <- make_overlap_panel_plot(variant_dt, venn_dt, nrow(eqtl_pairs), nrow(abc_pairs))
  save_plot(p, "SuppFig5d_Neuron_ABC_coloc_eqtl_abc_panelD_full_universe", 12.2, 4.2)
}

plot_locus_summary <- function() {
  dt <- read_dt(table_dir, "mapped_gene_locus", "fig3_all_mapped_genes_locus_plot_source.tsv")
  locus_universe <- read_dt(table_dir, "mapped_gene_locus", "fig3_kd_locus_plot_universe.tsv")
  class_colors <- c(ABC_only = "#2C7BB6", coloc_only = "#D7191C", ABC_and_coloc = "#1A9641")
  dt[, mapping_class := factor(mapping_class, levels = c("ABC_only", "coloc_only", "ABC_and_coloc"))]
  dt[, substance := factor(substance, levels = c("alcohol", "smoking", "cannabis"))]
  dt[, point_size := log1p(n_mapped_genes)]
  locus_universe[, chr_sort := fifelse(sub("^chr", "", locus_chr) == "X", 23L, fifelse(sub("^chr", "", locus_chr) == "Y", 24L, as.integer(sub("^chr", "", locus_chr))))]
  chr_locus_layout <- locus_universe[, .(n_loci = .N), by = .(locus_chr, chr_sort)]
  setorder(chr_locus_layout, chr_sort)
  chr_locus_layout[, chr_locus_start := cumsum(shift(n_loci, fill = 0))]
  chr_locus_layout[, chr_locus_end := chr_locus_start + n_loci]
  chr_locus_layout[, chr_locus_mid := chr_locus_start + (n_loci + 1) / 2]
  chr_bands <- chr_locus_layout[, .(
    xmin = chr_locus_start + 0.5,
    xmax = chr_locus_end + 0.5,
    ymin = -Inf,
    ymax = Inf,
    band = chr_sort %% 2L
  )]
  size_limits <- range(dt$n_mapped_genes)
  size_break_candidates <- c(1, 5, 10, 20, 40)
  size_break_labels <- size_break_candidates[size_break_candidates >= size_limits[1] & size_break_candidates <= size_limits[2]]
  size_break_labels <- sort(unique(c(size_limits[1], size_break_labels, size_limits[2])))
  size_breaks <- log1p(size_break_labels)
  base_theme <- theme_classic(base_size = 10) +
    theme(
      axis.line.y = element_blank(),
      axis.ticks.y = element_blank(),
      axis.text.y = element_blank(),
      axis.title.y = element_blank(),
      axis.text.x = element_text(size = 8),
      legend.position = "top",
      legend.title = element_text(size = 8, face = "bold"),
      legend.text = element_text(size = 8),
      plot.title = element_text(face = "bold", size = 11),
      strip.background = element_rect(fill = "grey94", color = "grey80", linewidth = 0.3),
      strip.text = element_text(face = "bold")
    )
  p_facet <- ggplot(dt, aes(x = locus_plot_pos, y = mapping_class, color = mapping_class)) +
    geom_rect(data = chr_bands[band == 1L], aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), inherit.aes = FALSE, fill = "grey96", color = NA) +
    geom_point(aes(size = point_size), alpha = 0.78, stroke = 0) +
    facet_grid(substance ~ ., switch = "y") +
    scale_color_manual(values = class_colors, drop = FALSE, name = "Mapping class") +
    scale_size_continuous(
      range = c(1.6, 3.6),
      breaks = size_breaks,
      limits = log1p(size_limits),
      name = "# mapped genes\nper KD locus/class",
      labels = as.character(size_break_labels)
    ) +
    scale_x_continuous(
      breaks = chr_locus_layout$chr_locus_mid,
      labels = sub("^chr", "", chr_locus_layout$locus_chr),
      expand = expansion(mult = c(0.006, 0.006)),
      guide = guide_axis(n.dodge = 2)
    ) +
    labs(x = "KD addiction locus position (equal locus spacing)", y = NULL) +
    base_theme +
    theme(
      axis.text.y = element_text(size = 8),
      axis.ticks.y = element_blank(),
      strip.placement = "outside",
      panel.spacing.y = unit(0.15, "lines")
    )
  summary_dt <- dt[, .(mapped_genes = sum(n_mapped_genes)), by = .(substance, mapping_class)]
  p_counts <- ggplot(summary_dt, aes(x = mapped_genes, y = mapping_class, fill = mapping_class)) +
    geom_col(width = 0.68) +
    geom_text(aes(label = mapped_genes), hjust = -0.22, size = 2.8) +
    facet_grid(substance ~ .) +
    scale_fill_manual(values = class_colors, drop = FALSE) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.24))) +
    labs(x = "Mapped genes", y = NULL) +
    theme_classic(base_size = 10) +
    theme(
      legend.position = "none",
      axis.text.x = element_text(size = 8),
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      strip.background = element_blank(),
      strip.text.y = element_blank(),
      panel.spacing.y = unit(0.15, "lines"),
      plot.margin = margin(5.5, 5.5, 5.5, 1)
    )
  combined <- wrap_plots(
    p_facet + theme(plot.margin = margin(5.5, 1, 5.5, 5.5)),
    p_counts,
    nrow = 1,
    widths = c(8, 1)
  )
  stem <- "SuppFig5e_fig3_all_mapped_genes_genomewide_locus_faceted_with_counts"
  ggsave(file.path(plot_dir, paste0(stem, ".pdf")), combined, width = 14.2, height = 5.2, useDingbats = FALSE)
  ggsave(file.path(plot_dir, paste0(stem, ".png")), combined, width = 14.2, height = 5.2, dpi = 400)
}

plot_celltype_counts <- function(class_key_value, metric_value, stem, title) {
  dt <- read_dt(table_dir, "metasceqtl_heatmap", "metasceqtl_celltype_emvar_gene_counts.csv")
  dt <- dt[class_key == class_key_value & metric == metric_value]
  ct_levels <- c("Ext", "IN", "Ast", "OD", "OPC", "MG", "End")
  ct_colors <- c(
    "Ext" = "#43B18C", "IN" = "#5B7895", "Ast" = "#E96B50",
    "OD" = "#F0C45F", "OPC" = "#E8E600", "MG" = "#A8CF3A", "End" = "#13B5DE"
  )
  dt[, plot_celltype := factor(plot_celltype, levels = ct_levels)]
  p <- ggplot(dt, aes(plot_celltype, count, fill = plot_celltype)) +
    geom_col(width = 0.62, color = "white", linewidth = 0.25) +
    geom_text(aes(label = count), vjust = -0.35, size = 3.2, color = "grey15") +
    scale_fill_manual(values = ct_colors, guide = "none") +
    scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
    labs(x = NULL, y = "Count", title = title) +
    theme_classic(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold", size = 12, hjust = 0),
      axis.text.x = element_text(color = "black", size = 10),
      axis.text.y = element_text(color = "black"),
      axis.title.y = element_text(color = "black"),
      plot.margin = margin(8, 10, 8, 8)
    )
  save_plot(p, stem, 4.0, 3.0)
}

plot_class_heatmap <- function(class_key_value, stem, title) {
  file_name <- paste0("metasceqtl_", class_key_value, "_emvar_ide_gene_heatmap_major_celltype_long_source_data.csv")
  dt <- read_dt(table_dir, "metasceqtl_heatmap", file_name)
  dt[, has_ide_gene := as_bool(has_ide_gene)]
  dt[, eid := factor(eid, levels = unique(eid))]
  dt[, plot_celltype := factor(plot_celltype, levels = unique(plot_celltype))]
  p <- ggplot(dt, aes(plot_celltype, eid, fill = has_ide_gene)) +
    geom_tile(color = "white", linewidth = 0.04) +
    scale_fill_manual(values = c("TRUE" = "#2F7F6F", "FALSE" = "#F2F2F2"), labels = c("No", "Yes"), name = "IDE gene") +
    labs(x = NULL, y = NULL, title = title) +
    theme_final(8) +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), legend.position = "bottom")
  save_plot(p, stem, 7.5, 7.5)
}

plot_coverage("Neuron_ABC_eqtl_abc_emvar_mapping_coverage_1x5_source_data.tsv",
              "SuppFig5a_Neuron_ABC_eqtl_abc_emvar_mapping_coverage_1x5_stacked_bar",
              NULL)
plot_filter_steps("Neuron_ABC_eqtl_filter_steps_3panel_with_union_stacked_bar_annotated_source_data.tsv",
                  "SuppFig5a_Neuron_ABC_eqtl_filter_steps_3panel_with_union_stacked_bar_annotated")

variant_membership <- read_membership(file.path(table_dir, "Neuron_ABC", "Neuron_ABC_three_source_upset_variant_membership.tsv"))
save_upsetr(
  variant_membership,
  "emVar",
  "emVar-level overlap",
  "SuppFig5b_Neuron_ABC_three_source_upset_emVar_level_UpSetR"
)

plot_top10_hist()
plot_paneld()
for (class_key in c("enhancing", "silencing")) {
  class_label <- if (class_key == "enhancing") "Enhancing emVars" else "Silencing emVars"
  plot_class_heatmap(class_key,
                     paste0("SuppFig5g_metasceqtl_", class_key, "_emvar_ide_variant_gene_heatmap_major_celltype_composite"),
                     paste0("meta-sc eQTL IDE genes: ", class_label))
  plot_celltype_counts(class_key, "emVar",
                       paste0("SuppFig5g_metasceqtl_", class_key, "_emvar_counts_by_celltype_barplot"),
                       paste0(class_label, " emVar"))
  plot_celltype_counts(class_key, "Gene",
                       paste0("SuppFig5g_metasceqtl_", class_key, "_gene_counts_by_celltype_barplot"),
                       paste0(class_label, " Gene"))
}

manifest <- data.table(
  panel = c("SuppFig5a", "SuppFig5a", "SuppFig5b", "SuppFig5c", "SuppFig5d", rep("SuppFig5g", 6)),
  output = c(
    "SuppFig5a_Neuron_ABC_eqtl_abc_emvar_mapping_coverage_1x5_stacked_bar.{pdf,png}",
    "SuppFig5a_Neuron_ABC_eqtl_filter_steps_3panel_with_union_stacked_bar_annotated.{pdf,png}",
    "SuppFig5b_Neuron_ABC_three_source_upset_emVar_level_UpSetR.{pdf,png}",
    "SuppFig5c_Neuron_ABC_mapping_count_top10_with_histogram_panel.{pdf,png}",
    "SuppFig5d_Neuron_ABC_coloc_eqtl_abc_panelD_full_universe.{pdf,png}",
    "SuppFig5g_metasceqtl_enhancing_emvar_counts_by_celltype_barplot.{pdf,png}",
    "SuppFig5g_metasceqtl_enhancing_emvar_ide_variant_gene_heatmap_major_celltype_composite.{pdf,png}",
    "SuppFig5g_metasceqtl_enhancing_gene_counts_by_celltype_barplot.{pdf,png}",
    "SuppFig5g_metasceqtl_silencing_emvar_counts_by_celltype_barplot.{pdf,png}",
    "SuppFig5g_metasceqtl_silencing_emvar_ide_variant_gene_heatmap_major_celltype_composite.{pdf,png}",
    "SuppFig5g_metasceqtl_silencing_gene_counts_by_celltype_barplot.{pdf,png}"
  ),
  status = c(
    "redrawn_from_minimal_tables",
    "redrawn_from_minimal_tables",
    "redrawn_from_minimal_tables",
    "redrawn_from_minimal_tables_original_abc_dashboard",
    "redrawn_from_minimal_tables_panelD_universe",
    rep("redrawn_from_minimal_tables", 6)
  )
)
fwrite(manifest, file.path(plot_dir, "redraw_from_tables_manifest.tsv"), sep = "\t")
message("Wrote table-only SuppFig5 plots to: ", plot_dir)
