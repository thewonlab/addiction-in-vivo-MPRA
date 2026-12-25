#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(IRanges)
  library(GenomeInfoDb)
  library(rtracklayer)
  library(ggplot2)
  library(universalmotif)
  library(plotgardener)
  library(grid)
})
herring_track_order <- c("Exc", "Inh", "Astro", "Oligo")
herring_cols <- c(
  Exc = "#49ad91",
  Inh = "#5b7893",
  Astro = "#e86d4f",
  Oligo = "#edc869"
)
herring_track_title <- "Herring et al. Adolescence unscaled scATAC bigWig"
herring_track_subtitle <- "5bp bins; Astro; Exc=mean(L2_3,L4,L5_6); Inh=mean(CGE_der,MGE_der); Oligo"

atac_bin_bp <- 5L
format_bp <- function(x) {
  format(as.integer(round(x)), big.mark = ",", scientific = FALSE, trim = TRUE)
}

make_logo_matrices <- function(pwm_dt, hit) {
  pwm_provider <- copy(pwm_dt[providerId == hit$providerId])
  if (!nrow(pwm_provider)) stop("PWM table is empty for providerId: ", hit$providerId)
  pwm_provider[, info := 2 + sum(ifelse(probability > 0, probability * log2(probability), 0)), by = position]
  pwm_provider[, pwm_height := probability * info]
  pwm_provider[, base := toupper(base)]

  motif_width <- max(pwm_provider$position)
  motif_variant_pos <- hit$pos - hit$motif_start + 1L
  motif_logo <- matrix(0, nrow = 4L, ncol = motif_width)
  rownames(motif_logo) <- c("A", "C", "G", "T")
  for (b in rownames(motif_logo)) {
    motif_logo[b, pwm_provider[base == b, position]] <- pwm_provider[base == b, pwm_height]
  }

  make_allele_mat <- function(allele_base) {
    mat <- motif_logo
    if (motif_variant_pos >= 1L && motif_variant_pos <= ncol(mat)) {
      mat[setdiff(rownames(mat), allele_base), motif_variant_pos] <- 0
    }
    mat
  }

  list(
    ref = make_allele_mat(toupper(as.character(hit$REF))),
    alt = make_allele_mat(toupper(as.character(hit$ALT))),
    motif_variant_pos = motif_variant_pos
  )
}

prepare_mpra_track <- function(emvar, query_chr, locus_start, locus_end) {
  mpra_cols <- c(
    "Enhancing emVar" = "#d55e00",
    "Silencing emVar" = "#0072b2",
    "Other MPRA result" = "#bdbdbd"
  )
  dt <- copy(emvar[chr == query_chr & pos >= locus_start & pos <= locus_end])
  if (!nrow(dt)) {
    return(data.table(pos = numeric(), plot_score = numeric(), mpra_class = factor(character(), levels = names(mpra_cols))))
  }
  dt[, mpra_class := fifelse(EmVar %chin% c("Enhancing emVar", "Silencing emVar"), EmVar, "Other MPRA result")]
  dt[, mpra_class := factor(mpra_class, levels = names(mpra_cols))]
  dt[, plot_score := mpra_neglog10q_sum]
  dt[is.na(plot_score), plot_score := 0]
  dt[]
}

draw_browser_locus_plot <- function(hit, group_label, window_bp, emvar, browser_data = NULL,
                                    motif_window_bp = window_bp, context_window_bp = window_bp) {
  focus_id <- hit$id
  focus_chr <- hit$chr
  focus_pos <- as.integer(hit$pos)
  window_bp <- as.integer(context_window_bp)
  motif_window_bp <- as.integer(motif_window_bp)
  window_label <- paste0(window_bp, "bp")
  motif_window_label <- paste0(motif_window_bp, "bp")
  half <- as.integer(window_bp / 2L)
  locus_start <- focus_pos - half
  locus_end <- locus_start + window_bp - 1L
  motif_half <- as.integer(motif_window_bp / 2L)
  logo_locus_start <- focus_pos - motif_half
  logo_locus_end <- logo_locus_start + motif_window_bp - 1L
  focus_frac <- (focus_pos - locus_start) / (locus_end - locus_start)
  logo_span <- logo_locus_end - logo_locus_start
  logo_plot_start <- focus_pos - focus_frac * logo_span
  logo_plot_end <- logo_plot_start + logo_span
  query_window_bp <- window_bp
  query_locus_start <- locus_start
  query_locus_end <- locus_end

  if (!is.null(browser_data$pwm)) {
    pwm_dt <- copy(browser_data$pwm[providerId == hit$providerId])
    if (!nrow(pwm_dt)) pwm_dt <- get_pwm_dt(hit$providerId, group_label)
  } else {
    pwm_dt <- get_pwm_dt(hit$providerId, group_label)
  }
  mpra_plot_dt <- prepare_mpra_track(emvar, focus_chr, locus_start, locus_end)
  if (!is.null(browser_data$atac)) {
    atac <- copy(browser_data$atac[
      variant_id == focus_id &
        window_bp == query_window_bp &
        chr == focus_chr &
        locus_start == query_locus_start &
        locus_end == query_locus_end
    ])
    if (!nrow(atac)) {
      atac <- read_herring_atac(focus_chr, locus_start, locus_end)
    }
  } else {
    atac <- read_herring_atac(focus_chr, locus_start, locus_end)
  }

  page_w <- 12
  page_h <- 10
  panel_x <- 0.78
  panel_w <- 10.9
  logo_y <- 7.05
  logo_h <- 1.55
  mpra_y <- 5.20
  mpra_h <- 0.95
  atac_y <- 0.65
  atac_h <- 3.62
  axis_col <- "#333333"
  mpra_cols <- c(
    "Enhancing emVar" = "#d55e00",
    "Silencing emVar" = "#0072b2",
    "Other MPRA result" = "#bdbdbd"
  )

  pageCreate(width = page_w, height = page_h, default.units = "inches", showGuides = FALSE)
  grid.text(
    paste0(hit$geneSymbol, " motif-disrupting ", group_label, " emVar: ", focus_id),
    x = unit(0.18, "in"), y = unit(9.78, "in"), just = c("left", "top"),
    gp = gpar(fontsize = 15)
  )
  grid.text(
    paste0("MPRA/scATAC ", window_label, " window; motif logo ", motif_window_label, " zoom; hg19 ", focus_chr, ":", format_bp(locus_start), "-", format_bp(locus_end)),
    x = unit(0.18, "in"), y = unit(9.45, "in"), just = c("left", "top"),
    gp = gpar(fontsize = 11)
  )
  locator_x <- 8.65
  locator_y <- 9.44
  locator_w <- 2.85
  zoom_frac <- min(1, motif_window_bp / window_bp)
  zoom_w <- max(0.08, locator_w * zoom_frac)
  zoom_center <- locator_x + locator_w * ((focus_pos - locus_start) / (locus_end - locus_start))
  zoom_left <- max(locator_x, min(locator_x + locator_w - zoom_w, zoom_center - zoom_w / 2))
  grid.text(
    "top panel is zoomed",
    x = unit(locator_x, "in"), y = unit(locator_y + 0.12, "in"),
    just = c("left", "bottom"), gp = gpar(fontsize = 7.5, col = "#555555")
  )
  grid.lines(
    x = unit(c(locator_x, locator_x + locator_w), "in"),
    y = unit(rep(locator_y, 2), "in"),
    gp = gpar(col = "grey55", lwd = 1.1)
  )
  grid.rect(
    x = unit(zoom_left + zoom_w / 2, "in"), y = unit(locator_y, "in"),
    width = unit(zoom_w, "in"), height = unit(0.10, "in"),
    gp = gpar(col = "#b2182b", fill = "#f4a3a8", alpha = 0.75, lwd = 0.8)
  )
  grid.text(
    paste0(motif_window_label, " in ", window_label),
    x = unit(locator_x + locator_w, "in"), y = unit(locator_y - 0.11, "in"),
    just = c("right", "top"), gp = gpar(fontsize = 7, col = "#555555")
  )
  grid.text(
    paste0(hit$geneSymbol, " REF/ALT motif logo at variant: ", hit$providerId),
    x = unit(0.18, "in"), y = unit(9.05, "in"), just = c("left", "top"),
    gp = gpar(fontsize = 12)
  )
  grid.text(
    paste0(
      focus_id, "; pctRef=", signif(hit$pctRef, 3),
      ", pctAlt=", signif(hit$pctAlt, 3),
      ", scoreRef=", signif(hit$scoreRef, 3),
      ", scoreAlt=", signif(hit$scoreAlt, 3),
      ", Alt-Ref=", signif(hit$scoreAlt - hit$scoreRef, 3),
      ", alleleDiff=", signif(hit$alleleDiff, 3)
    ),
    x = unit(0.18, "in"), y = unit(8.82, "in"), just = c("left", "top"),
    gp = gpar(fontsize = 8.5)
  )

  var_x_in <- panel_x + focus_frac * panel_w
  tick_pos <- pretty(c(locus_start, locus_end), n = 5)
  tick_pos <- tick_pos[tick_pos >= locus_start & tick_pos <= locus_end]
  logo_tick_pos <- pretty(c(logo_plot_start, logo_plot_end), n = 5)
  logo_tick_pos <- logo_tick_pos[logo_tick_pos >= logo_plot_start & logo_tick_pos <= logo_plot_end]

  logo <- make_logo_matrices(pwm_dt, hit)
  draw_logo_grob <- function(mat, y_center) {
    p_logo <- view_logo(
      mat,
      colour.scheme = c(A = "#2f7d32", C = "#1f78b4", G = "#f2a11f", T = "#c43c39"),
      min.height = 0.001,
      x.spacer = 0,
      y.spacer = 0.002,
      sort.positions = TRUE,
      sort.positions.decreasing = FALSE
    ) +
      coord_cartesian(ylim = c(0, 2.05), expand = FALSE, clip = "off") +
      theme_void() +
      theme(
        legend.position = "none",
        plot.margin = margin(0, 0, 0, 0),
        panel.background = element_rect(fill = NA, color = NA),
        plot.background = element_rect(fill = NA, color = NA)
      )

    motif_center <- hit$motif_start + (ncol(mat) - 1) / 2
    pushViewport(viewport(
      x = unit(motif_center, "native"),
      y = unit(y_center, "native"),
      width = unit(ncol(mat), "native"),
      height = unit(1.48, "native"),
      just = "center",
      clip = "on"
    ))
    grid.draw(ggplotGrob(p_logo))
    popViewport()
  }

  pushViewport(viewport(
    x = unit(panel_x, "in"), y = unit(logo_y, "in"),
    width = unit(panel_w, "in"), height = unit(logo_h, "in"),
    just = c("left", "bottom"), xscale = c(logo_plot_start, logo_plot_end), yscale = c(0, 4.35),
    clip = "off"
  ))
  grid.rect(gp = gpar(col = "grey85", fill = NA, lwd = 0.5))
  grid.lines(unit(c(logo_plot_start, logo_plot_end), "native"), unit(c(0, 0), "native"), gp = gpar(col = axis_col, lwd = 0.7))
  grid.lines(unit(c(logo_plot_start, logo_plot_end), "native"), unit(c(2.18, 2.18), "native"), gp = gpar(col = "grey85", lwd = 0.5))
  grid.text("REF", x = unit(logo_plot_start - motif_window_bp * 0.035, "native"), y = unit(3.15, "native"), just = "right", gp = gpar(fontsize = 9))
  grid.text("ALT", x = unit(logo_plot_start - motif_window_bp * 0.035, "native"), y = unit(1.05, "native"), just = "right", gp = gpar(fontsize = 9))
  grid.text("bits", x = unit(logo_plot_start - motif_window_bp * 0.020, "native"), y = unit(2.15, "native"), rot = 90, gp = gpar(fontsize = 8))
  draw_logo_grob(logo$ref, y_center = 3.02)
  draw_logo_grob(logo$alt, y_center = 0.86)
  score_x <- min(logo_plot_end - motif_window_bp * 0.02, hit$motif_end + motif_window_bp * 0.06)
  grid.text(paste0("scoreRef = ", signif(hit$scoreRef, 3)), x = unit(score_x, "native"), y = unit(3.28, "native"), just = "left", gp = gpar(fontsize = 8))
  grid.text(paste0("scoreAlt = ", signif(hit$scoreAlt, 3)), x = unit(score_x, "native"), y = unit(1.12, "native"), just = "left", gp = gpar(fontsize = 8))
  grid.text(
    paste0("Alt - Ref = ", signif(hit$scoreAlt - hit$scoreRef, 3), "; alleleDiff = ", signif(hit$alleleDiff, 3)),
    x = unit(score_x, "native"), y = unit(2.18, "native"), just = "left",
    gp = gpar(fontsize = 8, col = "#444444")
  )
  for (tp in logo_tick_pos) {
    grid.lines(unit(c(tp, tp), "native"), unit(c(-0.06, 0), "native"), gp = gpar(col = axis_col, lwd = 0.5))
    grid.text(format_bp(tp), x = unit(tp, "native"), y = unit(-0.24, "native"), gp = gpar(fontsize = 8))
  }
  popViewport()

  grid.text(
    paste0("MPRA q-value support: allelic + max active (", window_label, ")"),
    x = unit(panel_x, "in"), y = unit(mpra_y + mpra_h + 0.22, "in"),
    just = c("left", "bottom"), gp = gpar(fontsize = 11)
  )
  mpra_max <- if (nrow(mpra_plot_dt)) max(mpra_plot_dt$plot_score, na.rm = TRUE) else 1
  mpra_ylim <- c(0, mpra_max * 1.08)
  if (!is.finite(mpra_ylim[2]) || mpra_ylim[2] <= 0) mpra_ylim <- c(0, 1)
  pushViewport(viewport(
    x = unit(panel_x, "in"), y = unit(mpra_y, "in"),
    width = unit(panel_w, "in"), height = unit(mpra_h, "in"),
    just = c("left", "bottom"), xscale = c(locus_start, locus_end), yscale = mpra_ylim,
    clip = "off"
  ))
  grid.rect(gp = gpar(col = "grey85", fill = NA, lwd = 0.5))
  grid.lines(unit(c(locus_start, locus_end), "native"), unit(c(0, 0), "native"), gp = gpar(col = "grey70", lwd = 0.5))
  grid.lines(unit(c(locus_start, locus_end), "native"), unit(rep(mpra_ylim[1], 2), "native"), gp = gpar(col = axis_col, lwd = 0.7))
  mpra_ticks <- pretty(mpra_ylim, n = 3)
  mpra_ticks <- mpra_ticks[mpra_ticks >= mpra_ylim[1] & mpra_ticks <= mpra_ylim[2]]
  for (yt in mpra_ticks) {
    grid.lines(unit(c(locus_start, locus_end), "native"), unit(c(yt, yt), "native"), gp = gpar(col = "grey92", lwd = 0.35))
    grid.text(signif(yt, 2), x = unit(locus_start - window_bp * 0.015, "native"), y = unit(yt, "native"), just = "right", gp = gpar(fontsize = 7))
  }
  if (nrow(mpra_plot_dt)) {
    for (i in seq_len(nrow(mpra_plot_dt))) {
      col <- mpra_cols[as.character(mpra_plot_dt$mpra_class[i])]
      grid.lines(unit(rep(mpra_plot_dt$pos[i], 2), "native"), unit(c(0, mpra_plot_dt$plot_score[i]), "native"), gp = gpar(col = col, lwd = 1.1, alpha = 0.75))
      grid.points(unit(mpra_plot_dt$pos[i], "native"), unit(mpra_plot_dt$plot_score[i], "native"), pch = 16, size = unit(0.055, "in"), gp = gpar(col = col))
    }
  }
  grid.text("-log10 q sum", x = unit(locus_start - window_bp * 0.042, "native"), y = unit(mean(mpra_ylim), "native"), rot = 90, gp = gpar(fontsize = 8))
  popViewport()
  legend_x <- panel_x + panel_w * 0.58
  legend_y <- mpra_y + mpra_h + 0.31
  grid.text("MPRA", x = unit(legend_x, "in"), y = unit(legend_y, "in"), just = "right", gp = gpar(fontsize = 8.5))
  for (i in seq_along(mpra_cols)) {
    lx <- legend_x + 0.15 + (i - 1) * 1.45
    grid.points(unit(lx, "in"), unit(legend_y, "in"), pch = 16, size = unit(0.045, "in"), gp = gpar(col = mpra_cols[[i]]))
    grid.text(names(mpra_cols)[i], x = unit(lx + 0.16, "in"), y = unit(legend_y, "in"), just = "left", gp = gpar(fontsize = 7.5))
  }

  grid.text(
    herring_track_title,
    x = unit(panel_x, "in"), y = unit(atac_y + atac_h + 0.42, "in"),
    just = c("left", "bottom"), gp = gpar(fontsize = 11)
  )
  grid.text(
    herring_track_subtitle,
    x = unit(panel_x, "in"), y = unit(atac_y + atac_h + 0.22, "in"),
    just = c("left", "bottom"), gp = gpar(fontsize = 8.5)
  )
  pushViewport(viewport(
    x = unit(panel_x, "in"), y = unit(atac_y, "in"),
    width = unit(panel_w, "in"), height = unit(atac_h, "in"),
    just = c("left", "bottom"), xscale = c(locus_start, locus_end), yscale = c(0, 4),
    clip = "off"
  ))
  grid.rect(gp = gpar(col = "grey85", fill = NA, lwd = 0.5))
  grid.lines(unit(c(locus_start, locus_end), "native"), unit(c(0, 0), "native"), gp = gpar(col = axis_col, lwd = 0.7))
  atac_draw_order <- rev(herring_track_order)
  atac_ymax <- max(atac$score, na.rm = TRUE)
  if (!is.finite(atac_ymax) || atac_ymax <= 0) atac_ymax <- NA_real_
  for (idx in seq_along(atac_draw_order)) {
    tr <- atac_draw_order[idx]
    dt <- atac[as.character(track) == tr][order(pos)]
    base_y <- idx - 0.82
    if (!nrow(dt)) {
      grid.text(tr, x = unit(locus_start - window_bp * 0.028, "native"), y = unit(base_y + 0.32, "native"), just = "right", gp = gpar(fontsize = 7.5))
      next
    }
    y <- base_y + if (is.finite(atac_ymax)) dt$score / atac_ymax * 0.72 else rep(0, nrow(dt))
    grid.polygon(
      x = unit(c(dt$pos, rev(dt$pos)), "native"),
      y = unit(c(y, rep(base_y, length(y))), "native"),
      gp = gpar(fill = herring_cols[[tr]], col = NA, alpha = 0.78)
    )
    grid.lines(unit(dt$pos, "native"), unit(y, "native"), gp = gpar(col = herring_cols[[tr]], lwd = 0.7))
    grid.text(tr, x = unit(locus_start - window_bp * 0.028, "native"), y = unit(base_y + 0.32, "native"), just = "right", gp = gpar(fontsize = 7.5))
  }
  grid.text("unscaled signal", x = unit(locus_start - window_bp * 0.042, "native"), y = unit(2, "native"), rot = 90, gp = gpar(fontsize = 8))
  for (tp in tick_pos) {
    grid.lines(unit(c(tp, tp), "native"), unit(c(-0.05, 0), "native"), gp = gpar(col = axis_col, lwd = 0.5))
    grid.text(format_bp(tp), x = unit(tp, "native"), y = unit(-0.2, "native"), gp = gpar(fontsize = 8))
  }
  grid.text(paste0(focus_chr, " position (hg19)"), x = unit(mean(c(locus_start, locus_end)), "native"), y = unit(-0.43, "native"), gp = gpar(fontsize = 8.5))
  popViewport()

  grid.lines(
    x = unit(rep(var_x_in, 2), "in"),
    y = unit(c(atac_y, logo_y + logo_h), "in"),
    gp = gpar(col = "#222222", lty = "dashed", lwd = 0.7, alpha = 0.75)
  )
}

d=readRDS("Fig2/tables/tracks.rds")
stopifnot(nrow(d$h)==6,length(unique(d$atac$variant_id))==6)
for(i in 1:6){
 h=d$h[i]
 dest=if(h$geneSymbol %in% c("ATF3","ZN135")) "Fig2" else "SuppFig4"
 pdf(file.path(dest,"plots",paste0(h$geneSymbol,"_",h$pos,".pdf")),width=12,height=10)
 draw_browser_locus_plot(h,h$batch_group,8000L,d$emvar,d,50L,8000L)
 dev.off()
}
