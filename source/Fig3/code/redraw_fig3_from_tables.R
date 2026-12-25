#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(grid)
  library(pheatmap)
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
  set_sizes <- data.table(
    source = source_cols,
    source_label = unname(source_labels[source_cols]),
    n = vapply(source_cols, function(x) sum(membership_dt[[x]]), integer(1))
  )
  set_sizes[, source_label := factor(source_label, levels = rev(unname(source_labels[source_cols])))]

  matrix_dt <- melt(intersections[, c("combo_index", source_cols), with = FALSE],
                    id.vars = "combo_index", variable.name = "source", value.name = "present")
  matrix_dt[, present := as_bool(present)]
  matrix_dt[, source_label := factor(source_labels[as.character(source)], levels = unname(source_labels[source_cols]))]
  matrix_dt[, y := as.integer(source_label)]
  line_dt <- matrix_dt[present == TRUE, .(y_min = min(y), y_max = max(y), n_present = .N), by = combo_index][n_present > 1]

  p_bar <- ggplot(intersections, aes(x = combo_index, y = n)) +
    geom_col(width = 0.72, fill = "#4D4D4D") +
    geom_text(aes(label = n), vjust = -0.25, size = 3.1) +
    scale_x_continuous(breaks = intersections$combo_index, labels = NULL) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.16))) +
    labs(x = NULL, y = paste0(unit_label, " intersection size"), title = title) +
    theme_final(11) +
    theme(panel.grid.major.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank())

  p_matrix <- ggplot(matrix_dt, aes(x = combo_index, y = y)) +
    geom_segment(data = line_dt, aes(x = combo_index, xend = combo_index, y = y_min, yend = y_max),
                 inherit.aes = FALSE, linewidth = 0.7, color = "#333333") +
    geom_point(aes(fill = source, alpha = present), shape = 21, size = 4.2, color = "#333333", stroke = 0.25) +
    scale_fill_manual(values = source_colors, guide = "none") +
    scale_alpha_manual(values = c("TRUE" = 1, "FALSE" = 0.18), guide = "none") +
    scale_x_continuous(breaks = intersections$combo_index, labels = NULL, expand = expansion(add = 0.45)) +
    scale_y_continuous(breaks = seq_along(source_cols), labels = unname(source_labels[source_cols]),
                       limits = c(0.5, length(source_cols) + 0.5)) +
    labs(x = NULL, y = NULL) +
    theme_final(11) +
    theme(panel.grid = element_blank(), axis.text.x = element_blank(), axis.ticks = element_blank())

  p_set <- ggplot(set_sizes, aes(x = source_label, y = n, fill = source)) +
    geom_col(width = 0.68) +
    geom_text(aes(label = n), hjust = -0.18, size = 3.0) +
    coord_flip() +
    scale_fill_manual(values = source_colors, guide = "none") +
    scale_y_continuous(expand = expansion(mult = c(0, 0.20))) +
    labs(x = NULL, y = "Set size") +
    theme_final(11) +
    theme(panel.grid.major.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank())

  (ggplot() + theme_void() + p_bar + p_set + p_matrix) +
    plot_layout(ncol = 2, widths = c(1.35, 4.2), heights = c(2.3, 1.25))
}

plot_go_top10 <- function(csv_name, stem, title) {
  dt <- read_dt(table_dir, "GO_eqtl_vs_abc_comparison", csv_name)
  dt[, is_placeholder := as_bool(is_placeholder)]
  dt[, facet_label := factor(facet_label, levels = unique(facet_label))]
  dt <- dt[order(facet_label, log10FDR)]
  dt[, term_panel := factor(term_panel, levels = rev(unique(term_panel)))]
  dt[, emvar_plot := factor(emvar_plot, levels = c("Enhancing emVar", "Silencing emVar", "Enh + Sil", "Enh + Sil + Other"))]
  emvar_colors <- c(
    "Enhancing emVar" = "#B724CC",
    "Silencing emVar" = "#3DB8B7",
    "Enh + Sil" = "#555555",
    "Enh + Sil + Other" = "#5B6FD6"
  )
  p <- ggplot(dt, aes(x = log10FDR, y = term_panel, fill = emvar_plot)) +
    geom_col(data = dt[is_placeholder == FALSE], width = 0.76, color = "grey30", linewidth = 0.12) +
    geom_label(
      data = dt[is_placeholder == FALSE],
      aes(label = term_short),
      x = 0.05,
      hjust = 0,
      color = "black",
      fill = "white",
      linewidth = 0,
      label.padding = grid::unit(0.055, "lines"),
      size = 1.8,
      lineheight = 0.76
    ) +
    geom_text(data = dt[is_placeholder == TRUE], aes(x = 0.05, label = term_short), hjust = 0, color = "grey35", size = 2.0) +
    facet_wrap(~ facet_label, scales = "free", ncol = 4, drop = FALSE) +
    scale_y_discrete(labels = NULL) +
    scale_x_continuous(expand = expansion(mult = c(0.01, 0.10))) +
    scale_fill_manual(values = emvar_colors, guide = "none") +
    labs(title = title, x = "-log10(FDR)", y = NULL) +
    theme_classic(base_size = 8) +
    theme(
      plot.title = element_text(face = "bold", size = 9),
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      axis.text.x = element_text(color = "black", size = 6.0),
      axis.title.x = element_text(color = "black", size = 7.5),
      axis.line.y = element_blank(),
      strip.background = element_rect(fill = "grey94", color = "grey70", linewidth = 0.35),
      strip.text = element_text(face = "bold", color = "black", size = 6.8, lineheight = 0.88),
      panel.spacing.x = grid::unit(0.55, "lines"),
      panel.spacing.y = grid::unit(0.42, "lines"),
      plot.margin = margin(t = 3, r = 5, b = 3, l = 3)
    )
  save_plot(p, stem, 10.2, 13.5)
}

plot_celltype_counts <- function(metric_value, stem, title) {
  dt <- read_dt(table_dir, "metasceqtl_heatmap", "metasceqtl_celltype_emvar_gene_counts.csv")
  dt <- dt[class_key == "all" & metric == metric_value]
  ct_levels <- c("Ext", "IN", "Ast", "OD", "OPC", "MG", "End")
  ct_colors <- c(
    "Ext" = "#43B18C", "IN" = "#5B7895", "Ast" = "#E96B50",
    "OD" = "#F0C45F", "OPC" = "#E8E600", "MG" = "#A8CF3A", "End" = "#13B5DE"
  )
  dt[, plot_celltype := factor(plot_celltype, levels = ct_levels)]
  p <- ggplot(dt, aes(x = plot_celltype, y = count, fill = plot_celltype)) +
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

split_semicolon_values <- function(x) {
  vals <- unlist(strsplit(paste(na.omit(as.character(x)), collapse = ";"), ";", fixed = TRUE))
  sort(unique(vals[nzchar(vals)]))
}

cluster_binary_rows <- function(mat_num) {
  row_ids <- sort(rownames(mat_num))
  if (length(row_ids) <= 1L) return(row_ids)
  sub_mat <- mat_num[row_ids, , drop = FALSE]
  row_dist <- dist(sub_mat, method = "binary")
  if (all(as.numeric(row_dist) == 0)) return(row_ids)
  row_ids[hclust(row_dist, method = "complete")$order]
}

cluster_rows_within_support_groups <- function(mat_num) {
  support_count <- rowSums(mat_num > 0)
  n_celltypes <- ncol(mat_num)
  support_group <- fifelse(
    support_count == n_celltypes,
    "All celltypes",
    fifelse(support_count >= 2L, ">=2 celltypes", "1 celltype")
  )
  support_group <- factor(support_group, levels = c("All celltypes", ">=2 celltypes", "1 celltype"))

  ordered_ids <- unlist(lapply(levels(support_group), function(group_name) {
    row_ids <- rownames(mat_num)[support_group == group_name]
    cluster_binary_rows(mat_num[row_ids, , drop = FALSE])
  }), use.names = FALSE)

  ordered_support_group <- support_group[match(ordered_ids, rownames(mat_num))]
  group_sizes <- as.integer(table(ordered_support_group)[levels(support_group)])
  group_sizes <- group_sizes[group_sizes > 0]
  gaps <- if (length(group_sizes) > 1L) cumsum(group_sizes)[-length(group_sizes)] else integer()

  annotation <- data.frame(
    `Celltype support` = ordered_support_group,
    `n celltypes` = support_count[match(ordered_ids, rownames(mat_num))],
    check.names = FALSE
  )
  rownames(annotation) <- ordered_ids

  list(order = ordered_ids, annotation = annotation, gaps = gaps)
}

make_variant_heatmap <- function(dt, ct_levels) {
  target_eids <- unique(dt[, .(eid, EmVar)])
  hit_summary <- dt[
    ,
    .(
      has_ide_gene = any(has_ide_gene),
      n_ide_genes = uniqueN(split_semicolon_values(ide_genes)),
      ide_genes = paste(split_semicolon_values(ide_genes), collapse = ";"),
      hit_emvar_classes = paste(split_semicolon_values(hit_emvar_classes), collapse = ";")
    ),
    by = .(eid, plot_celltype)
  ]

  grid_dt <- CJ(eid = target_eids$eid, plot_celltype = ct_levels, unique = TRUE)
  grid_dt <- merge(grid_dt, target_eids, by = "eid", all.x = TRUE)
  grid_dt <- merge(grid_dt, hit_summary, by = c("eid", "plot_celltype"), all.x = TRUE)
  grid_dt[is.na(has_ide_gene), has_ide_gene := FALSE]
  grid_dt[is.na(n_ide_genes), n_ide_genes := 0L]
  grid_dt[is.na(ide_genes), ide_genes := ""]
  grid_dt[is.na(hit_emvar_classes), hit_emvar_classes := ""]

  keep_eids <- grid_dt[, .(support_count = sum(has_ide_gene)), by = eid][support_count > 0, eid]
  grid_dt <- grid_dt[eid %in% keep_eids]
  grid_dt[, plot_celltype := factor(plot_celltype, levels = ct_levels)]

  mat <- dcast(grid_dt, eid ~ plot_celltype, value.var = "has_ide_gene")
  mat_df <- as.data.frame(mat)
  rownames(mat_df) <- mat_df$eid
  mat_df$eid <- NULL
  mat_df <- mat_df[, ct_levels, drop = FALSE]
  mat_num <- as.matrix(mat_df) * 1

  row_layout <- cluster_rows_within_support_groups(mat_num)
  mat_num <- mat_num[row_layout$order, , drop = FALSE]

  support_base_levels <- c("All celltypes", ">=2 celltypes", "1 celltype")
  support_counts <- table(row_layout$annotation[["Celltype support"]])
  support_labels <- setNames(
    sprintf("%s (n=%s)", support_base_levels, as.integer(support_counts[support_base_levels])),
    support_base_levels
  )
  support_colors <- setNames(c("#111827", "#6B7280", "#D1D5DB"), unname(support_labels))
  row_layout$annotation[["Celltype support"]] <- factor(
    unname(support_labels[as.character(row_layout$annotation[["Celltype support"]])]),
    levels = unname(support_labels)
  )

  hm <- pheatmap(
    mat_num,
    color = c("white", "#5B6FD6"),
    breaks = c(-0.01, 0.5, 1.01),
    cluster_rows = FALSE,
    cluster_cols = FALSE,
    gaps_row = row_layout$gaps,
    annotation_row = row_layout$annotation["Celltype support"],
    annotation_colors = list(`Celltype support` = support_colors),
    show_rownames = FALSE,
    show_colnames = TRUE,
    border_color = "grey90",
    fontsize = 10,
    fontsize_col = 10,
    legend_breaks = c(0, 1),
    legend_labels = c("No IDE gene", "IDE gene"),
    main = paste0("Meta sc-eQTL IDE gene support for all emVars (n=", nrow(mat_num), ")"),
    silent = TRUE
  )

  invisible(list(grid = grid_dt, heatmap = hm))
}

make_gene_heatmap_for_variant_support_group <- function(dt, ct_levels, variant_support_group_name) {
  variant_support <- dt[
    has_ide_gene == TRUE,
    .(n_variant_celltypes = uniqueN(plot_celltype)),
    by = eid
  ]
  variant_support[, variant_support_group := fifelse(
    n_variant_celltypes == length(ct_levels),
    "All celltypes variants",
    fifelse(n_variant_celltypes >= 2L, ">=2 celltypes variants", "1 celltype variants")
  )]

  selected_eids <- variant_support[variant_support_group == variant_support_group_name, eid]
  hit_rows <- dt[eid %in% selected_eids & has_ide_gene == TRUE]
  gene_hits <- hit_rows[
    ,
    .(gene_symbol = split_semicolon_values(ide_genes)),
    by = .(eid, plot_celltype, EmVar)
  ][nzchar(gene_symbol)]

  gene_summary <- gene_hits[
    ,
    .(
      has_ide_emvar = TRUE,
      n_emvars = uniqueN(eid),
      emvars = paste(sort(unique(eid)), collapse = ";"),
      emvar_classes = paste(sort(unique(EmVar)), collapse = ";")
    ),
    by = .(gene_symbol, plot_celltype)
  ]
  gene_support <- gene_hits[
    ,
    .(
      n_gene_celltypes = uniqueN(plot_celltype),
      n_group_emvars = uniqueN(eid)
    ),
    by = gene_symbol
  ]

  grid_dt <- CJ(gene_symbol = sort(unique(gene_summary$gene_symbol)), plot_celltype = ct_levels, unique = TRUE)
  grid_dt <- merge(grid_dt, gene_summary, by = c("gene_symbol", "plot_celltype"), all.x = TRUE)
  grid_dt[is.na(has_ide_emvar), has_ide_emvar := FALSE]
  grid_dt[is.na(n_emvars), n_emvars := 0L]
  grid_dt[is.na(emvars), emvars := ""]
  grid_dt[is.na(emvar_classes), emvar_classes := ""]
  grid_dt <- merge(grid_dt, gene_support, by = "gene_symbol", all.x = TRUE)
  grid_dt[, plot_celltype := factor(plot_celltype, levels = ct_levels)]

  mat <- dcast(grid_dt, gene_symbol ~ plot_celltype, value.var = "has_ide_emvar")
  mat_df <- as.data.frame(mat)
  rownames(mat_df) <- mat_df$gene_symbol
  mat_df$gene_symbol <- NULL
  mat_df <- mat_df[, ct_levels, drop = FALSE]
  mat_num <- as.matrix(mat_df) * 1

  row_order <- cluster_binary_rows(mat_num)
  mat_num <- mat_num[row_order, , drop = FALSE]

  hm <- pheatmap(
    mat_num,
    color = c("white", "#5B6FD6"),
    breaks = c(-0.01, 0.5, 1.01),
    cluster_rows = FALSE,
    cluster_cols = FALSE,
    show_rownames = FALSE,
    show_colnames = TRUE,
    border_color = "grey90",
    fontsize = 9,
    fontsize_col = 9,
    legend = FALSE,
    main = paste0(variant_support_group_name, " -> genes (n=", nrow(mat_num), ")"),
    silent = TRUE
  )

  invisible(list(grid = grid_dt, heatmap = hm, variant_support = variant_support))
}

draw_heatmap_composite <- function(path, device, variant_hm, all_gene_hm, ge2_gene_hm, one_gene_hm) {
  if (device == "pdf") {
    pdf(path, width = 9.6, height = 9.2, useDingbats = FALSE)
  } else {
    png(path, width = 9.6, height = 9.2, units = "in", res = 300, type = "cairo")
  }
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(
    nrow = 1,
    ncol = 2,
    widths = grid::unit(c(1, 1), "null")
  )))
  grid::pushViewport(grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
  grid::grid.draw(variant_hm$heatmap$gtable)
  grid::popViewport()
  grid::pushViewport(grid::viewport(
    layout.pos.row = 1,
    layout.pos.col = 2,
    layout = grid::grid.layout(nrow = 3, ncol = 1)
  ))
  grid::pushViewport(grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
  grid::grid.draw(all_gene_hm$heatmap$gtable)
  grid::popViewport()
  grid::pushViewport(grid::viewport(layout.pos.row = 2, layout.pos.col = 1))
  grid::grid.draw(ge2_gene_hm$heatmap$gtable)
  grid::popViewport()
  grid::pushViewport(grid::viewport(layout.pos.row = 3, layout.pos.col = 1))
  grid::grid.draw(one_gene_hm$heatmap$gtable)
  grid::popViewport(3)
  dev.off()
}

plot_heatmap <- function(stem, title) {
  dt <- read_dt(table_dir, "metasceqtl_heatmap", "metasceqtl_all_emvar_ide_gene_heatmap_major_celltype_long_source_data.csv")
  dt[, has_ide_gene := as_bool(has_ide_gene)]
  ct_levels_all <- c("Ext", "IN", "Ast", "OD", "OPC", "MG", "End")
  ct_levels <- ct_levels_all[ct_levels_all %in% unique(dt$plot_celltype)]

  variant_hm <- make_variant_heatmap(dt, ct_levels)
  all_gene_hm <- make_gene_heatmap_for_variant_support_group(dt, ct_levels, "All celltypes variants")
  ge2_gene_hm <- make_gene_heatmap_for_variant_support_group(dt, ct_levels, ">=2 celltypes variants")
  one_gene_hm <- make_gene_heatmap_for_variant_support_group(dt, ct_levels, "1 celltype variants")

  draw_heatmap_composite(
    file.path(plot_dir, paste0(stem, ".pdf")),
    "pdf",
    variant_hm,
    all_gene_hm,
    ge2_gene_hm,
    one_gene_hm
  )
  draw_heatmap_composite(
    file.path(plot_dir, paste0(stem, ".png")),
    "png",
    variant_hm,
    all_gene_hm,
    ge2_gene_hm,
    one_gene_hm
  )
}

gene_membership <- read_membership(file.path(table_dir, "Neuron_ABC", "Neuron_ABC_three_source_upset_gene_membership.tsv"))
save_upsetr(
  gene_membership,
  "Gene",
  "Gene-level overlap",
  "Fig3b_Neuron_ABC_three_source_upset_gene_level_UpSetR"
)

plot_go_top10("gprofiler2_gost_abc_only_4x3_GO_only_top10.csv",
              "Fig3c_gprofiler2_gost_abc_only_4x3_GO_only_top10",
              "ABC mapped genes only - substance-specific GO only, top 10")
plot_go_top10("gprofiler2_gost_eqtl_coloc_only_4x3_GO_only_top10.csv",
              "Fig3d_gprofiler2_gost_eqtl_coloc_only_4x3_GO_only_top10",
              "eQTL coloc genes only - substance-specific GO only, top 10")

plot_heatmap("Fig3f_metasceqtl_all_emvar_ide_variant_gene_heatmap_major_celltype_composite",
             "meta-sc eQTL IDE genes by cell type")
plot_celltype_counts("emVar", "Fig3f_metasceqtl_all_emvar_counts_by_celltype_barplot",
                     "All emVars emVar")
plot_celltype_counts("Gene", "Fig3f_metasceqtl_all_gene_counts_by_celltype_barplot",
                     "All emVars Gene")

manifest <- data.table(
  panel = c("Fig3b", "Fig3c", "Fig3d", "Fig3e", "Fig3f", "Fig3f", "Fig3f"),
  output = c(
    "Fig3b_Neuron_ABC_three_source_upset_gene_level_UpSetR.{pdf,png}",
    "Fig3c_gprofiler2_gost_abc_only_4x3_GO_only_top10.{pdf,png}",
    "Fig3d_gprofiler2_gost_eqtl_coloc_only_4x3_GO_only_top10.{pdf,png}",
    "Fig3e_ADD_invivo_MPRA_NCAM1_DRD2_3GWAS_eQTL_ABC_v9.pdf",
    "Fig3f_metasceqtl_all_emvar_ide_variant_gene_heatmap_major_celltype_composite.{pdf,png}",
    "Fig3f_metasceqtl_all_emvar_counts_by_celltype_barplot.{pdf,png}",
    "Fig3f_metasceqtl_all_gene_counts_by_celltype_barplot.{pdf,png}"
  ),
  status = c(rep("redrawn_from_minimal_tables", 3), "not_redrawn_locus_excluded", rep("redrawn_from_minimal_tables", 3))
)
fwrite(manifest, file.path(plot_dir, "redraw_from_tables_manifest.tsv"), sep = "\t")
message("Wrote table-only Fig3 plots to: ", plot_dir)
