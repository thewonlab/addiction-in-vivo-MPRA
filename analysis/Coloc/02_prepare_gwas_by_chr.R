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
  out_dir = file.path(COLOC_INPUT_DIR, "gwas_by_chr"),
  bim = G1000_BIM,
  trait = "all",
  compress = "xz"
))

ensure_coloc_dirs()
dir.create(args$out_dir, recursive = TRUE, showWarnings = FALSE)

message_ts("Reading BIM for chromosome/position annotation: ", args$bim)
bim <- safe_fread(
  args$bim,
  col.names = c("CHR", "SNP", "CM", "POS", "BIM_A1", "BIM_A2"),
  colClasses = c("character", "character", "numeric", "integer", "character", "character")
)
bim <- unique(bim[, .(SNP, CHR = clean_chr(CHR), POS)], by = "SNP")

selected_traits <- names(GWAS_FUSION)
if (!identical(args$trait, "all")) {
  selected_traits <- strsplit(args$trait, ",", fixed = TRUE)[[1]]
  missing_traits <- setdiff(selected_traits, names(GWAS_FUSION))
  if (length(missing_traits)) stop("Unknown trait(s): ", paste(missing_traits, collapse = ", "))
}

summary_rows <- list()

for (trait in selected_traits) {
  path <- GWAS_FUSION[[trait]]
  message_ts("Reading GWAS: ", trait, " | ", path)
  gwas <- safe_fread(path)
  needed <- c("SNP", "A1", "A2", "Z", "BETA", "SE", "P", "N")
  missing <- setdiff(needed, names(gwas))
  if (length(missing)) stop("GWAS file missing columns for ", trait, ": ", paste(missing, collapse = ", "))

  gwas <- gwas[
    !is.na(SNP) & SNP != "" &
      is_snp_allele(A1) & is_snp_allele(A2) &
      is.finite(as.numeric(BETA)) &
      is.finite(as.numeric(SE)) &
      as.numeric(SE) > 0
  ]
  gwas[, `:=`(
    A1 = toupper(A1),
    A2 = toupper(A2),
    BETA = as.numeric(BETA),
    SE = as.numeric(SE),
    Z = as.numeric(Z),
    P = as.numeric(P),
    N = as.numeric(N),
    varbeta = as.numeric(SE)^2
  )]

  if (identical(trait, "cannabis") && anyNA(gwas$N)) {
    if (!"original_snp" %in% names(gwas)) {
      stop("Cannabis GWAS N recovery requires original_snp column in: ", path)
    }
    message_ts("Recovering cannabis GWAS N from raw summary stats: ", CANNABIS_RAW_SUMSTATS)
    cannabis_n <- safe_fread(CANNABIS_RAW_SUMSTATS, select = c("SNP", "N"))
    cannabis_n <- unique(cannabis_n[, .(original_snp = SNP, raw_N = as.numeric(N))], by = "original_snp")
    gwas <- merge(gwas, cannabis_n, by = "original_snp", all.x = TRUE, sort = FALSE)
    gwas[is.na(N) & is.finite(raw_N), N := raw_N]
    gwas[, raw_N := NULL]
  }

  gwas <- unique(gwas, by = "SNP")
  gwas <- merge(gwas, bim, by = "SNP", all.x = TRUE, sort = FALSE)
  gwas <- gwas[!is.na(CHR) & !is.na(POS)]

  for (chr in sort(unique(gwas$CHR))) {
    out <- gwas[CHR == chr]
    out_path <- file.path(args$out_dir, paste0(trait, ".chr", chr, ".rds"))
    saveRDS(out, out_path, compress = args$compress)
    summary_rows[[length(summary_rows) + 1L]] <- data.table(
      trait = trait,
      chr = chr,
      rows = nrow(out),
      output = out_path
    )
  }
}

summary <- rbindlist(summary_rows)
summary_path <- file.path(COLOC_SUMMARY_DIR, "gwas_by_chr_prepare_summary.tsv")
fwrite(summary, summary_path, sep = "\t")
message_ts("Wrote GWAS by-chromosome summary: ", summary_path)
print(summary[, .(rows = sum(rows)), by = trait])
