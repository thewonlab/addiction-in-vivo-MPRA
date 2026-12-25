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
  input = METABRAIN_FULL,
  out_dir = file.path(COLOC_INPUT_DIR, "metabrain_by_chr")
))

ensure_coloc_dirs()
dir.create(args$out_dir, recursive = TRUE, showWarnings = FALSE)

message_ts("Loading MetaBrain full eQTL: ", args$input)
env <- new.env()
load(args$input, envir = env)
if (!exists("meta", envir = env)) stop("Expected object `meta` in ", args$input)

dt <- as.data.table(get("meta", envir = env))
setnames(
  dt,
  old = c("Meta-Beta", "Meta-SE"),
  new = c("Meta_Beta", "Meta_SE"),
  skip_absent = TRUE
)
needed <- c("chr", "SNPChrPos", "rsid", "RefAllele", "AltAllele", "AlleleAssessed", "HGNCName", "PValue", "Meta_Beta", "Meta_SE", "FDR")
missing <- setdiff(needed, names(dt))
if (length(missing)) stop("MetaBrain full eQTL missing columns: ", paste(missing, collapse = ", "))

dt <- dt[
  !is.na(rsid) & rsid != "" &
    is_snp_allele(RefAllele) &
    is_snp_allele(AltAllele) &
    is_snp_allele(AlleleAssessed)
]
dt[, `:=`(
  chr = clean_chr(chr),
  pos = as.integer(SNPChrPos),
  snp = rsid,
  gene_symbol = HGNCName,
  effect_allele = toupper(AlleleAssessed),
  ref = toupper(RefAllele),
  alt = toupper(AltAllele),
  beta = as.numeric(Meta_Beta),
  se = as.numeric(Meta_SE),
  pvalue = as.numeric(PValue),
  fdr = as.numeric(FDR)
)]
dt[, other_allele := fifelse(effect_allele == ref, alt, fifelse(effect_allele == alt, ref, NA_character_))]
dt <- dt[
  !is.na(other_allele) &
    is.finite(beta) &
    is.finite(se) &
    se > 0
]
dt[, varbeta := se^2]

keep_cols <- c(
  "chr", "pos", "snp", "gene_symbol", "effect_allele", "other_allele",
  "beta", "se", "varbeta", "pvalue", "fdr"
)
dt <- unique(dt[, ..keep_cols], by = c("chr", "snp", "gene_symbol"))

summary_rows <- list()
for (chr_i in sort(unique(dt$chr))) {
  out <- dt[chr == chr_i]
  out_path <- file.path(args$out_dir, paste0("metabrain.chr", chr_i, ".rds"))
  saveRDS(out, out_path, compress = "xz")
  summary_rows[[length(summary_rows) + 1L]] <- data.table(
    chr = chr_i,
    rows = nrow(out),
    genes = uniqueN(out$gene_symbol),
    output = out_path
  )
}

summary <- rbindlist(summary_rows)
summary_path <- file.path(COLOC_SUMMARY_DIR, "metabrain_by_chr_prepare_summary.tsv")
fwrite(summary, summary_path, sep = "\t")
message_ts("Wrote MetaBrain by-chromosome summary: ", summary_path)
print(summary[, .(rows = sum(rows), chromosomes = .N)])
