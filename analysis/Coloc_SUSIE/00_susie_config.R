#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
})

PROJECT_DIR <- normalizePath(Sys.getenv("MPRA_COLOC_ROOT", "."), mustWork = TRUE)
ANALYSIS_DIR <- file.path(
  PROJECT_DIR,
  "analysis"
)

COLOC_DIR <- file.path(ANALYSIS_DIR, "Coloc")
COLOC_SUSIE_DIR <- file.path(ANALYSIS_DIR, "Coloc_SUSIE")

COLOC_DATA_DIR <- file.path(COLOC_DIR, "data")
COLOC_INPUT_DIR <- file.path(COLOC_DATA_DIR, "input")
COLOC_RESULT_DIR <- file.path(COLOC_DATA_DIR, "result")

SUSIE_DATA_DIR <- file.path(COLOC_SUSIE_DIR, "data")
SUSIE_INPUT_DIR <- file.path(SUSIE_DATA_DIR, "input")
SUSIE_INTERMEDIATE_DIR <- file.path(SUSIE_DATA_DIR, "intermediate")
SUSIE_RESULT_DIR <- file.path(SUSIE_DATA_DIR, "result")
SUSIE_SUMMARY_DIR <- file.path(SUSIE_DATA_DIR, "summary")
SUSIE_PLOT_DIR <- file.path(COLOC_SUSIE_DIR, "plots")
SUSIE_LOG_DIR <- file.path(COLOC_SUSIE_DIR, "logs")

G1000_PREFIX <- file.path(
  PROJECT_DIR,
  "Reference/g1000/g1000_eur"
)

CANNABIS_RAW_SUMSTATS <- file.path(PROJECT_DIR, "Reference/crossdisorder/GWAS_Data/Cannabisuse.ICC.UKB.2018/Cannabisuse_ICC_UKB_2018.txt")

COLOC_P1_DEFAULT <- 1e-4
COLOC_P2_DEFAULT <- 1e-4
COLOC_P12_DEFAULT <- 1e-5

ensure_susie_dirs <- function() {
  dirs <- c(
    SUSIE_DATA_DIR,
    SUSIE_INPUT_DIR,
    SUSIE_INTERMEDIATE_DIR,
    SUSIE_RESULT_DIR,
    SUSIE_SUMMARY_DIR,
    SUSIE_PLOT_DIR,
    SUSIE_LOG_DIR,
    file.path(SUSIE_INPUT_DIR, "ld")
  )
  for (d in dirs) dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

parse_args <- function(defaults = list()) {
  args <- commandArgs(trailingOnly = TRUE)
  out <- defaults
  if (length(args) == 0) return(out)
  i <- 1L
  while (i <= length(args)) {
    key <- args[[i]]
    if (!startsWith(key, "--")) stop("Expected --key argument, got: ", key)
    key <- sub("^--", "", key)
    if (i == length(args) || startsWith(args[[i + 1L]], "--")) {
      out[[key]] <- TRUE
      i <- i + 1L
    } else {
      out[[key]] <- args[[i + 1L]]
      i <- i + 2L
    }
  }
  out
}

safe_fread <- function(path, ...) {
  if (!file.exists(path)) stop("Missing file: ", path)
  fread(path, ...)
}

safe_read_rds <- function(path) {
  if (!file.exists(path)) stop("Missing file: ", path)
  readRDS(path)
}

message_ts <- function(...) {
  message(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ", ...)
}

is_snp_allele <- function(x) {
  toupper(as.character(x)) %in% c("A", "C", "G", "T")
}

complement_allele <- function(x) {
  x <- toupper(as.character(x))
  chartr("ACGT", "TGCA", x)
}

is_ambiguous_pair <- function(a1, a2) {
  a1 <- toupper(as.character(a1))
  a2 <- toupper(as.character(a2))
  (a1 == "A" & a2 == "T") |
    (a1 == "T" & a2 == "A") |
    (a1 == "C" & a2 == "G") |
    (a1 == "G" & a2 == "C")
}

harmonize_to_eqtl <- function(eqtl_eff, eqtl_other, gwas_eff, gwas_other) {
  ee <- toupper(as.character(eqtl_eff))
  eo <- toupper(as.character(eqtl_other))
  ge <- toupper(as.character(gwas_eff))
  go <- toupper(as.character(gwas_other))

  valid <- is_snp_allele(ee) & is_snp_allele(eo) & is_snp_allele(ge) & is_snp_allele(go)
  nonamb <- !is_ambiguous_pair(ee, eo) & !is_ambiguous_pair(ge, go)

  same <- ee == ge & eo == go
  reverse <- ee == go & eo == ge
  comp_same <- complement_allele(ee) == ge & complement_allele(eo) == go
  comp_reverse <- complement_allele(ee) == go & complement_allele(eo) == ge

  keep <- valid & nonamb & (same | reverse | comp_same | comp_reverse)
  flip <- reverse | comp_reverse
  data.table(
    keep = keep,
    flip = flip,
    allele_case = fifelse(
      same,
      "same",
      fifelse(reverse, "reverse", fifelse(comp_same, "comp_same", fifelse(comp_reverse, "comp_reverse", "drop")))
    ),
    ambiguous = !nonamb
  )
}
