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
  result_dir = COLOC_RESULT_DIR,
  summary_out = file.path(COLOC_RESULT_DIR, "coloc_summary.tsv"),
  snp_out = file.path(COLOC_RESULT_DIR, "coloc_snp_level.tsv"),
  failure_out = file.path(COLOC_RESULT_DIR, "coloc_failures.tsv"),
  run_summary_out = file.path(COLOC_SUMMARY_DIR, "coloc_run_summary.tsv")
))

read_many <- function(pattern) {
  files <- sort(list.files(args$result_dir, pattern = pattern, full.names = TRUE))
  if (length(files) == 0) return(data.table())
  rbindlist(lapply(files, fread), fill = TRUE)
}

summary_dt <- read_many("^coloc\\..*\\.summary\\.tsv$")
snp_dt <- read_many("^coloc\\..*\\.snp_level\\.tsv$")
failure_dt <- read_many("^coloc\\..*\\.failures\\.tsv$")

if (nrow(snp_dt)) {
  setnames(snp_dt, "pos_eqtl", "pos_eqtl_hg38", skip_absent = TRUE)
  setnames(snp_dt, "pos_gwas", "pos_gwas_hg19", skip_absent = TRUE)
}

if (nrow(summary_dt)) {
  setorder(summary_dt, trait, eqtl_source, celltype, chr, gene_symbol, -PP.H4.abf)
  fwrite(summary_dt, args$summary_out, sep = "\t")
}
if (nrow(snp_dt)) {
  setorder(snp_dt, trait, eqtl_source, celltype, gene_symbol, -SNP.PP.H4)
  fwrite(snp_dt, args$snp_out, sep = "\t")
}
if (nrow(failure_dt)) {
  setorder(failure_dt, trait, eqtl_source, celltype, chr, gene_symbol)
  fwrite(failure_dt, args$failure_out, sep = "\t")
}

run_summary <- rbindlist(list(
  if (nrow(summary_dt)) {
    summary_dt[, .(
      n_ok = .N,
      n_pph4_ge_0p5 = sum(PP.H4.abf >= 0.5, na.rm = TRUE),
      n_pph4_ge_0p8 = sum(PP.H4.abf >= 0.8, na.rm = TRUE)
    ), by = .(trait, eqtl_source)]
  },
  if (nrow(failure_dt)) {
    failure_dt[, .(n_fail = .N), by = .(trait, eqtl_source)]
  }
), fill = TRUE)

if (nrow(run_summary)) {
  run_summary <- run_summary[, lapply(.SD, function(x) {
    if (is.numeric(x)) sum(x, na.rm = TRUE) else x[1]
  }), by = .(trait, eqtl_source)]
  fwrite(run_summary, args$run_summary_out, sep = "\t")
}

message_ts("Combined summary rows: ", nrow(summary_dt))
message_ts("Combined SNP rows: ", nrow(snp_dt))
message_ts("Combined failure rows: ", nrow(failure_dt))
message_ts("Wrote: ", args$summary_out)
message_ts("Wrote: ", args$snp_out)
message_ts("Wrote: ", args$failure_out)
message_ts("Wrote: ", args$run_summary_out)
