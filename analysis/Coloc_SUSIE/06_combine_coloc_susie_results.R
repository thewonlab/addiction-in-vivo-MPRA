#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
})

cmd <- commandArgs(FALSE)
file_arg <- sub("^--file=", "", cmd[grep("^--file=", cmd)][1])
if (is.na(file_arg)) file_arg <- cmd[match("-f", cmd) + 1L]
script_dir <- dirname(normalizePath(file_arg))
source(file.path(script_dir, "00_susie_config.R"))

args <- parse_args(list(
  chunk_dir = file.path(SUSIE_RESULT_DIR, "chunks"),
  out_prefix = file.path(SUSIE_RESULT_DIR, "coloc_susie")
))

ensure_susie_dirs()

combine_kind <- function(kind) {
  files <- list.files(args$chunk_dir, pattern = paste0("^coloc_susie\\..*\\.", kind, "\\.tsv$"), full.names = TRUE)
  files <- files[file.info(files)$size > 0]
  if (!length(files)) return(data.table())
  chunks <- lapply(files, function(path) {
    dt <- safe_fread(path)
    if (ncol(dt) == 0L) return(NULL)
    dt
  })
  chunks <- Filter(Negate(is.null), chunks)
  if (!length(chunks)) return(data.table())
  rbindlist(chunks, fill = TRUE)
}

gene <- combine_kind("gene_level")
signal <- combine_kind("signal_level")
qc <- combine_kind("qc")
failures <- combine_kind("failures")

if (nrow(gene) && "test_id" %in% names(gene)) setorder(gene, test_id)
if (nrow(signal) && all(c("test_id", "PP.H4.abf") %in% names(signal))) setorder(signal, test_id, -PP.H4.abf)
if (nrow(qc) && "test_id" %in% names(qc)) setorder(qc, test_id)
if (nrow(failures) && "test_id" %in% names(failures)) setorder(failures, test_id)

fwrite(gene, paste0(args$out_prefix, "_gene_level.tsv"), sep = "\t")
fwrite(signal, paste0(args$out_prefix, "_signal_level.tsv"), sep = "\t")
fwrite(qc, paste0(args$out_prefix, "_qc.tsv"), sep = "\t")
fwrite(failures, paste0(args$out_prefix, "_failures.tsv"), sep = "\t")

if (nrow(gene)) {
  pass_gene <- gene[coloc_susie_pass == TRUE]
  fwrite(pass_gene, file.path(SUSIE_SUMMARY_DIR, "coloc_susie_gene_level_pass_PP0.8.tsv"), sep = "\t")

  by_source <- gene[, .(
    n_tests = .N,
    n_pass = sum(coloc_susie_pass == TRUE, na.rm = TRUE),
    max_PP_H4 = max(max_PP.H4.abf, na.rm = TRUE)
  ), by = .(eqtl_source, trait)]
  fwrite(by_source, file.path(SUSIE_SUMMARY_DIR, "coloc_susie_gene_level_pass_summary_by_source_trait.tsv"), sep = "\t")
}

if (nrow(signal)) {
  pass_signal <- signal[signal_pair_pass == TRUE]
  fwrite(pass_signal, file.path(SUSIE_SUMMARY_DIR, "coloc_susie_signal_level_pass_PP0.8.tsv"), sep = "\t")
}

message_ts("Wrote combined gene-level: ", paste0(args$out_prefix, "_gene_level.tsv"))
message_ts("Wrote combined signal-level: ", paste0(args$out_prefix, "_signal_level.tsv"))
message_ts("Wrote combined QC: ", paste0(args$out_prefix, "_qc.tsv"))
message_ts("Wrote combined failures: ", paste0(args$out_prefix, "_failures.tsv"))
message_ts("Rows: gene=", nrow(gene), ", signal=", nrow(signal), ", qc=", nrow(qc), ", failures=", nrow(failures))
