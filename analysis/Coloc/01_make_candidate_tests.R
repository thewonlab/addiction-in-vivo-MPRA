#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
})

cmd <- commandArgs(FALSE)
file_arg <- sub("^--file=", "", cmd[grep("^--file=", cmd)][1])
if (is.na(file_arg)) file_arg <- cmd[match("-f", cmd) + 1L]
script_dir <- dirname(normalizePath(file_arg))
source(file.path(script_dir, "00_coloc_config.R"))

args <- parse_args(list(
  metabrain_overlap = METABRAIN_OVERLAP,
  metasceqtl_overlap = METASCEQTL_OVERLAP,
  out = file.path(COLOC_INPUT_DIR, "candidate_coloc_tests.tsv"),
  metabrain_fdr = "0.05",
  metasceqtl_fdr = "0.05",
  require_ide = "TRUE",
  emvar_keep = "Enhancing emVar,Silencing emVar,Other emVar,Non-emVar"
))

ensure_coloc_dirs()

require_ide <- as.logical(args$require_ide)
emvar_keep <- trimws(strsplit(args$emvar_keep, ",", fixed = TRUE)[[1]])

add_emvar_counts <- function(dt) {
  dt[, .(
    n_overlap_rows = .N,
    n_unique_eqtl_snps = uniqueN(eqtl_snp),
    n_enhancing_emvar_rows = sum(emVar == "Enhancing emVar", na.rm = TRUE),
    n_silencing_emvar_rows = sum(emVar == "Silencing emVar", na.rm = TRUE),
    n_other_emvar_rows = sum(emVar == "Other emVar", na.rm = TRUE),
    n_non_emvar_rows = sum(emVar == "Non-emVar", na.rm = TRUE)
  ), by = .(source, trait, celltype, chr, gene_id, gene_symbol)]
}

make_metabrain_tests <- function(path, fdr_cutoff) {
  message_ts("Reading MetaBrain overlap: ", path)
  dt <- safe_fread(path)
  needed <- c("chr", "SNPChrPos", "rsid", "gene", "FDR", "eid", "emVar", "IDE")
  missing <- setdiff(needed, names(dt))
  if (length(missing)) stop("MetaBrain overlap missing columns: ", paste(missing, collapse = ", "))

  dt[, substance := parse_substance(eid)]
  dt <- dt[substance %in% TRAITS]
  dt[, FDR := as.numeric(FDR)]
  dt <- dt[is.finite(FDR) & FDR < fdr_cutoff]
  dt <- dt[emVar %in% emvar_keep]
  if (isTRUE(require_ide)) dt <- dt[IDE == TRUE]
  dt <- dt[!is.na(gene) & gene != ""]
  dt[, chr := clean_chr(chr)]
  dt[, `:=`(
    source = "metabrain",
    trait = substance,
    celltype = NA_character_,
    gene_id = gene,
    gene_symbol = gene,
    eqtl_snp = rsid
  )]

  add_emvar_counts(dt)
}

make_metasceqtl_tests <- function(path, fdr_cutoff) {
  message_ts("Reading metaSceQTL overlap: ", path)
  dt <- safe_fread(path)
  needed <- c("chr", "pos", "variant_id", "feature", "gene_symbol", "celltype", "Random_FDR", "eid", "emVar", "IDE_fixed_direction")
  missing <- setdiff(needed, names(dt))
  if (length(missing)) stop("metaSceQTL overlap missing columns: ", paste(missing, collapse = ", "))

  dt[, substance := parse_substance(eid)]
  dt <- dt[substance %in% TRAITS]
  dt[, Random_FDR := as.numeric(Random_FDR)]
  dt <- dt[is.finite(Random_FDR) & Random_FDR < fdr_cutoff]
  dt <- dt[emVar %in% emvar_keep]
  if (isTRUE(require_ide)) dt <- dt[IDE_fixed_direction == TRUE]
  dt <- dt[!is.na(feature) & feature != "" & !is.na(gene_symbol) & gene_symbol != ""]
  dt[, chr := clean_chr(chr)]
  dt[, `:=`(
    source = "metasceqtl",
    trait = substance,
    gene_id = feature,
    eqtl_snp = variant_id
  )]

  add_emvar_counts(dt)
}

tests <- rbindlist(list(
  make_metabrain_tests(args$metabrain_overlap, as.numeric(args$metabrain_fdr)),
  make_metasceqtl_tests(args$metasceqtl_overlap, as.numeric(args$metasceqtl_fdr))
), fill = TRUE)

setorder(tests, source, trait, celltype, chr, gene_symbol, gene_id)
tests[, test_id := .I]
setcolorder(tests, c("test_id", setdiff(names(tests), "test_id")))

fwrite(tests, args$out, sep = "\t")
summary <- tests[, .(n_tests = .N, n_genes = uniqueN(gene_symbol)), by = .(source, trait)]
summary_path <- file.path(COLOC_SUMMARY_DIR, "candidate_coloc_tests_summary.tsv")
fwrite(summary, summary_path, sep = "\t")

filter_summary <- data.table(
  require_ide = require_ide,
  emvar_keep = paste(emvar_keep, collapse = ";"),
  metabrain_fdr = as.numeric(args$metabrain_fdr),
  metasceqtl_fdr = as.numeric(args$metasceqtl_fdr),
  n_tests = nrow(tests),
  n_gene_symbols = uniqueN(tests$gene_symbol),
  n_gene_ids = uniqueN(tests$gene_id)
)
filter_summary_path <- file.path(COLOC_SUMMARY_DIR, "candidate_coloc_tests_filter_summary.tsv")
fwrite(filter_summary, filter_summary_path, sep = "\t")

message_ts("Wrote candidate tests: ", args$out)
message_ts("Wrote summary: ", summary_path)
message_ts("Wrote filter summary: ", filter_summary_path)
print(summary)
