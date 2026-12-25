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
  tests = file.path(COLOC_INPUT_DIR, "candidate_coloc_tests.tsv"),
  input_glob = METASCEQTL_GLOB,
  out_dir = file.path(COLOC_INPUT_DIR, "metasceqtl_by_celltype")
))

ensure_coloc_dirs()
dir.create(args$out_dir, recursive = TRUE, showWarnings = FALSE)

tests <- safe_fread(args$tests)
tests <- tests[source == "metasceqtl"]
if (nrow(tests) == 0) stop("No metaSceQTL tests found in ", args$tests)

features_by_celltype <- tests[, .(features = list(unique(gene_id))), by = celltype]
files <- sort(Sys.glob(args$input_glob))
if (length(files) == 0) stop("No metaSceQTL files matched: ", args$input_glob)

celltype_from_file <- function(path) {
  base <- basename(path)
  sub("_eqtl_full_assoc\\.tsv\\.gz$", "", base)
}

summary_rows <- list()

for (path in files) {
  ct <- celltype_from_file(path)
  if (!ct %in% features_by_celltype$celltype) next

  keep_features <- features_by_celltype[celltype == ct, features][[1]]
  message_ts("Reading metaSceQTL celltype: ", ct, " | candidate genes=", length(keep_features))

  dt <- safe_fread(path)
  needed <- c(
    "feature", "variant_id", "chr", "pos", "ref", "alt", "Allele",
    "fixed_beta", "fixed_sd", "fixed_z", "Fixed_P", "Fixed_FDR",
    "Random_Z", "Random_P", "Random_FDR"
  )
  missing <- setdiff(needed, names(dt))
  if (length(missing)) stop("metaSceQTL file missing columns in ", path, ": ", paste(missing, collapse = ", "))

  dt <- dt[feature %in% keep_features]
  if (nrow(dt) == 0) next

  dt <- dt[
    !is.na(variant_id) & variant_id != "" &
      is_snp_allele(ref) &
      is_snp_allele(alt) &
      is_snp_allele(Allele)
  ]
  dt[, `:=`(
    celltype = ct,
    chr = clean_chr(chr),
    pos = as.integer(pos),
    snp = variant_id,
    gene_id = feature,
    effect_allele = toupper(Allele),
    ref = toupper(ref),
    alt = toupper(alt),
    beta = as.numeric(fixed_beta),
    se = as.numeric(fixed_sd),
    z = as.numeric(fixed_z),
    pvalue = as.numeric(Fixed_P),
    fdr = as.numeric(Fixed_FDR),
    random_z = as.numeric(Random_Z),
    random_p = as.numeric(Random_P),
    random_fdr = as.numeric(Random_FDR)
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
    "celltype", "chr", "pos", "snp", "gene_id", "effect_allele", "other_allele",
    "beta", "se", "varbeta", "z", "pvalue", "fdr", "random_z", "random_p", "random_fdr"
  )
  dt <- unique(dt[, ..keep_cols], by = c("celltype", "chr", "snp", "gene_id"))

  out_path <- file.path(args$out_dir, paste0(ct, ".candidate_eqtl.rds"))
  saveRDS(dt, out_path, compress = "xz")
  summary_rows[[length(summary_rows) + 1L]] <- data.table(
    celltype = ct,
    rows = nrow(dt),
    genes = uniqueN(dt$gene_id),
    output = out_path
  )
}

summary <- rbindlist(summary_rows, fill = TRUE)
summary_path <- file.path(COLOC_SUMMARY_DIR, "metasceqtl_candidate_prepare_summary.tsv")
fwrite(summary, summary_path, sep = "\t")
message_ts("Wrote metaSceQTL candidate summary: ", summary_path)
print(summary)
