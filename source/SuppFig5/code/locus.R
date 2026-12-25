library(data.table)
library(tidyverse)
library(magrittr)
library(plotgardener)
library(GenomicRanges)
library(rtracklayer)
library(dplyr)
invisible(list2env(readRDS("SuppFig5/tables/locus.rds"),.GlobalEnv))
setwd("SuppFig5/plots")
## Plotting helpers
##########################################################################################################################

# Safely calculate a Manhattan-plot y-axis maximum
get_manhattan_max <- function(p_values, minimum_max = 1) {
  scores <- -log10(p_values)

  scores <- scores[
    is.finite(scores) &
      !is.na(scores)
  ]

  if (length(scores) == 0) {
    return(minimum_max)
  }

  max(
    minimum_max,
    ceiling(max(scores))
  )
}

# Convert a genomic position to an absolute x-coordinate on the plot page.
genomic_to_page_x <- function(position) {
  startingpoint +
    ((position - mymin) / (mymax - mymin)) * hicplotsize
}

##########################################################################################################################
## Create locus plot
##########################################################################################################################

pdf(
  paste0("ADD_invivo_MPRA_", locus_name, "_3GWAS_eQTL_ABC_v9.pdf"),
  width = 10,
  height = 20
)

pageCreate(
  width = 10,
  height = 14,
  default.units = "inches",
  showGuides = FALSE
)

# Plot dimensions
hicplotsize <- 8
startingpoint <- 1
rect_height <- 2
manh_height <- 1

# Hi-C intensity range
zlim <- 40

# Genomic plotting parameters
params_a <- pgParams(
  chrom = mychr,
  chromstart = mymin,
  chromend = mymax,
  assembly = "hg38",
  just = c("left", "top"),
  default.units = "inches"
)

# Track y positions
cn_y <- startingpoint
dpw_y <- cn_y + rect_height + 0.5
cpd_y <- dpw_y + manh_height + 0.5
cannabis_y <- cpd_y + manh_height + 0.5
mpra_y <- cannabis_y + manh_height + 0.5
eqtl_y <- mpra_y + manh_height + 0.35
eqtl_height <- 1.25
abc_y <- eqtl_y + eqtl_height + 0.35
abc_height <- 1.2
genes_y <- abc_y + abc_height + 0.25
genome_y <- genes_y + 1.1

##########################################################################################################################
## Vertical dashed highlights for ABC-linked emVars
##########################################################################################################################

# Draw these before the colored eQTL rectangles so overlapping variants
# retain the eQTL color while the dashed ABC line remains visible below.
if (nrow(abc_highlights) > 0) {

  for (i in seq_len(nrow(abc_highlights))) {

    abc_x <- genomic_to_page_x(
      abc_highlights$variant_pos[[i]]
    )

    plotSegments(
      x0 = abc_x,
      x1 = abc_x,

      # Start at the bottom/top boundary of the Micro-C track,
      # consistent with the eQTL highlights
      y0 = cn_y,

      # Extend through the bottom of the ABC arch panel
      y1 = abc_y + abc_height,

      linecolor = "#CC87AF",
      lwd = 0.5,
      lty = 2,

      default.units = "inches"
    )
  }
}

##########################################################################################################################
## Vertical highlights for eQTL-linked emVars
##########################################################################################################################

# Draw highlights first so they sit behind all data tracks.
highlight_halfwidth_bp <- 2500

if (nrow(eqtl_highlights) > 0) {
  for (i in seq_len(nrow(eqtl_highlights))) {
    highlight_start <- max(
      mymin,
      eqtl_highlights$variant_pos[[i]] - highlight_halfwidth_bp
    )

    highlight_end <- min(
      mymax,
      eqtl_highlights$variant_pos[[i]] + highlight_halfwidth_bp
    )

    highlight_x1 <- genomic_to_page_x(highlight_start)
    highlight_x2 <- genomic_to_page_x(highlight_end)

    plotRect(
      x = highlight_x1,
      y = cn_y,
      width = max(highlight_x2 - highlight_x1, 0.012),
      height = (eqtl_y + eqtl_height) - cn_y,
      fill = eqtl_highlights$highlight_color[[i]],
      linecolor = NA,
      alpha = 0.16,
      just = c("left", "top"),
      default.units = "inches"
    )
  }
}

##########################################################################################################################
## Neuronal Micro-C track
##########################################################################################################################

plotHicRectangle(
  data = CN,
  params = params_a,
  zrange = c(0, zlim),
  resolution = 10000,
  x = startingpoint,
  y = cn_y,
  width = hicplotsize,
  height = rect_height,
  just = c("left", "top"),
  default.units = "inches"
)

plotText(
  label = "Neuron",
  x = startingpoint - 0.5,
  y = cn_y + rect_height / 2,
  just = "center",
  rot = 90,
  fontsize = 10,
  fontface = "bold",
  default.units = "inches"
)

##########################################################################################################################
## DPW GWAS Manhattan plot
##########################################################################################################################

dpw_max <- get_manhattan_max(GWAS_DPW$p)

GWAS_DPW_fill <- unname(
  gwas_colors[as.character(GWAS_DPW$sig)]
)

manhattanPlot_DPW <- plotManhattan(
  data = GWAS_DPW,
  params = params_a,
  assembly = "hg38",
  cex = 0.30,
  fill = GWAS_DPW_fill,
  range = c(0, dpw_max),
  sigLine = TRUE,
  x = startingpoint,
  y = dpw_y,
  width = hicplotsize,
  height = manh_height,
  just = c("left", "top"),
  default.units = "inches"
)

annoYaxis(
  plot = manhattanPlot_DPW,
  at = pretty(
    c(0, dpw_max),
    n = max(
      2,
      ceiling(dpw_max / 10) + 1
    )
  ),
  axisLine = TRUE,
  fontsize = 8
)

plotText(
  label = "DPW GWAS",
  x = 0.25,
  y = dpw_y + manh_height / 2,
  rot = 90,
  fontsize = 7,
  fontface = "bold",
  just = "center",
  default.units = "inches"
)

##########################################################################################################################
## CPD GWAS Manhattan plot
##########################################################################################################################

cpd_max <- get_manhattan_max(GWAS_CPD$p)

GWAS_CPD_fill <- unname(
  gwas_colors[as.character(GWAS_CPD$sig)]
)

manhattanPlot_CPD <- plotManhattan(
  data = GWAS_CPD,
  params = params_a,
  assembly = "hg38",
  cex = 0.30,
  fill = GWAS_CPD_fill,
  range = c(0, cpd_max),
  sigLine = TRUE,
  x = startingpoint,
  y = cpd_y,
  width = hicplotsize,
  height = manh_height,
  just = c("left", "top"),
  default.units = "inches"
)

annoYaxis(
  plot = manhattanPlot_CPD,
  at = pretty(
    c(0, cpd_max),
    n = max(
      2,
      ceiling(cpd_max / 10) + 1
    )
  ),
  axisLine = TRUE,
  fontsize = 8
)

plotText(
  label = "CPD GWAS",
  x = 0.25,
  y = cpd_y + manh_height / 2,
  rot = 90,
  fontsize = 7,
  fontface = "bold",
  just = "center",
  default.units = "inches"
)

##########################################################################################################################
## Cannabis-use GWAS Manhattan plot
##########################################################################################################################

cannabis_max <- get_manhattan_max(GWAS_CANNABIS$p)

GWAS_CANNABIS_fill <- unname(
  gwas_colors[as.character(GWAS_CANNABIS$sig)]
)

manhattanPlot_CANNABIS <- plotManhattan(
  data = GWAS_CANNABIS,
  params = params_a,
  assembly = "hg38",
  cex = 0.30,
  fill = GWAS_CANNABIS_fill,
  range = c(0, cannabis_max),
  sigLine = TRUE,
  x = startingpoint,
  y = cannabis_y,
  width = hicplotsize,
  height = manh_height,
  just = c("left", "top"),
  default.units = "inches"
)

annoYaxis(
  plot = manhattanPlot_CANNABIS,
  at = pretty(
    c(0, cannabis_max),
    n = max(
      2,
      ceiling(cannabis_max / 10) + 1
    )
  ),
  axisLine = TRUE,
  fontsize = 8
)

plotText(
  label = "Cannabis GWAS",
  x = 0.25,
  y = cannabis_y + manh_height / 2,
  rot = 90,
  fontsize = 7,
  fontface = "bold",
  just = "center",
  default.units = "inches"
)

##########################################################################################################################
## Clean MPRA plotting table
##########################################################################################################################

mpra_pg_plot <- mpra_pg %>%
  dplyr::transmute(
    chrom = as.character(chrom),
    pos = as.numeric(as.character(pos)),
    p = as.numeric(as.character(p)),
    sig = as.character(sig)
  ) %>%
  dplyr::filter(
    !is.na(chrom),
    !is.na(pos),
    is.finite(pos),
    !is.na(p),
    is.finite(p),
    p > 0,
    p <= 1
  ) %>%
  as.data.frame()

# Confirm plotgardener-compatible column types
str(mpra_pg_plot)

stopifnot(
  is.character(mpra_pg_plot$chrom),
  is.numeric(mpra_pg_plot$pos),
  is.numeric(mpra_pg_plot$p)
)

##########################################################################################################################
## MPRA Manhattan plot
##########################################################################################################################

# Calculate the MPRA y-axis maximum using only variants in the plotted window
mpra_window <- mpra_pg_plot %>%
  dplyr::filter(
    chrom == mychr,
    pos >= mymin,
    pos <= mymax
  )

mpra_max <- get_manhattan_max(mpra_window$p)

# Assign exact colors to each MPRA point
mpra_fill <- unname(
  emvar_colors[mpra_pg_plot$sig]
)

manhattanPlot_MPRA <- plotManhattan(
  data = mpra_pg_plot,
  params = params_a,
  assembly = "hg38",
  cex = 0.30,
  fill = mpra_fill,
  range = c(0, mpra_max),
  x = startingpoint,
  y = mpra_y,
  width = hicplotsize,
  height = manh_height,
  just = c("left", "top"),
  default.units = "inches"
)

annoYaxis(
  plot = manhattanPlot_MPRA,
  at = pretty(
    c(0, mpra_max),
    n = max(
      2,
      ceiling(mpra_max / 10) + 1
    )
  ),
  axisLine = TRUE,
  fontsize = 8
)

plotText(
  label = "MPRA",
  x = 0.25,
  y = mpra_y + manh_height / 2,
  rot = 90,
  fontsize = 7,
  fontface = "bold",
  just = "center",
  default.units = "inches"
)


##########################################################################################################################
## eQTL-predicted emVar-gene interaction arches
##########################################################################################################################

# Plot all eQTL arches together. Each gene has one color, so MetaBrain
# and SingleBrain links to the same gene are visually matched.
if (nrow(eqtl_arches) > 0) {
  plotPairsArches(
    data = eqtl_arches,
    params = params_a,
    fill = eqtl_arches$arch_color,
    linecolor = eqtl_arches$arch_color,
    archHeight = "arch_height",
    range = c(0, 1),
    alpha = 0.85,
    baseline = TRUE,
    baseline.color = "#9E9E9E",
    baseline.lwd = 0.7,
    x = startingpoint,
    y = eqtl_y,
    width = hicplotsize,
    height = eqtl_height,
    just = c("left", "top"),
    default.units = "inches"
  )
}

plotText(
  label = "eQTL emVar-gene",
  x = 0.25,
  y = eqtl_y + eqtl_height / 2,
  rot = 90,
  fontsize = 7,
  fontface = "bold",
  just = "center",
  default.units = "inches"
)

##########################################################################################################################
## ABC-predicted emVar-gene interaction arches
##########################################################################################################################

if (nrow(abc_arches) > 0) {

  plotPairsArches(
    data = abc_arches,
    params = params_a,

    fill = abc_arches$arch_color,
    linecolor = abc_arches$arch_color,

    archHeight = "arch_height",
    range = c(0, 1),

    alpha = 0.85,

    baseline = TRUE,
    baseline.color = "#9E9E9E",
    baseline.lwd = 0.7,

    x = startingpoint,
    y = abc_y,
    width = hicplotsize,
    height = abc_height,

    just = c("left", "top"),
    default.units = "inches"
  )
}

plotText(
  label = "ABC-predicted\nemVar-gene",
  x = 0.25,
  y = abc_y + abc_height / 2,
  rot = 90,
  fontsize = 7,
  fontface = "bold",
  just = "center",
  default.units = "inches"
)

##########################################################################################################################
## Gene annotation track and genome label
##########################################################################################################################

# Color each eQTL-linked gene using the same color assigned to its arches.
# Genes without an eQTL-linked arch remain grey.
if (length(gene_arch_colors) > 0) {

  gene_highlights <- data.frame(
    gene = names(gene_arch_colors),
    color = unname(gene_arch_colors),
    stringsAsFactors = FALSE
  )

} else {

  gene_highlights <- data.frame(
    gene = character(),
    color = character(),
    stringsAsFactors = FALSE
  )
}

# Portable GENCODE v33 gene spans, hg38. No transcript structure is inferred.
ann=read.delim('../tables/genes.tsv')
ann=ann[ann$gene_biotype=='protein_coding' | ann$hgnc_symbol %in% gene_highlights$gene,]
ann=ann[order(ann$start_position),]
xx=function(p) pmax(0,pmin(1,(p-mymin)/(mymax-mymin)))
lanes=rep(-1,6)
grid::pushViewport(grid::viewport(x=grid::unit(startingpoint,'in'),y=grid::unit(1,'npc')-grid::unit(genes_y,'in'),just=c('left','top'),width=grid::unit(hicplotsize,'in'),height=grid::unit(1.1,'in')))
for(j in seq_len(nrow(ann))){
 g=ann[j,];u=xx(g$start_position);v=xx(g$end_position);mid=(u+v)/2
 k=which.min(lanes);lanes[k]=max(v,mid+.035);y=1-(k-.4)/6
 col=as.character(gene_highlights$color[match(g$hgnc_symbol,gene_highlights$gene)])
 if(is.na(col)) col='#737373'
 grid::grid.lines(c(u,v),c(y,y),gp=grid::gpar(col=col,lwd=2))
 grid::grid.text(g$hgnc_symbol,mid,y-.062,gp=grid::gpar(fontsize=6,col=col))
}
grid::popViewport()
plotGenomeLabel(
  params = params_a,
  assembly = "hg38",
  x = startingpoint,
  y = genome_y,
  length = hicplotsize,
  scale = "Mb",
  just = c("left", "top"),
  default.units = "inches"
)


# Add vertical line at TSS of linked gene(s)
linked_gene_start <- linked_gene_start %>%
  dplyr::mutate(
    gene_start = as.numeric(gene_start),
    x_plot = startingpoint +
      ((gene_start - mymin) / (mymax - mymin)) * hicplotsize
  )

plotSegments(
  x0 = linked_gene_start$x_plot,
  x1 = linked_gene_start$x_plot,
  y0 = cn_y,
  y1 = genome_y,
  linecolor = "grey50",
  lwd = 0.6,
  lty = 2,
  default.units = "inches"
)

dev.off()
