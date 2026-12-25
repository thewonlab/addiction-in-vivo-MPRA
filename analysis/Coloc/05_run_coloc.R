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
  source = "all",
  trait = "all",
  start = "1",
  end = NA_character_,
  min_shared_snps = as.character(MIN_SHARED_SNPS_DEFAULT),
  p1 = as.character(COLOC_P1_DEFAULT),
  p2 = as.character(COLOC_P2_DEFAULT),
  p12 = as.character(COLOC_P12_DEFAULT),
  out_prefix = file.path(COLOC_RESULT_DIR, "coloc")
))

ensure_coloc_dirs()

if (!requireNamespace("coloc", quietly = TRUE)) {
  stop("R package `coloc` is required. Install/load it before running this script.")
}

min_shared <- as.integer(args$min_shared_snps)
p1 <- as.numeric(args$p1)
p2 <- as.numeric(args$p2)
p12 <- as.numeric(args$p12)

tests <- safe_fread(args$tests)
if (!identical(args$source, "all")) tests <- tests[source == args$source]
if (!identical(args$trait, "all")) tests <- tests[trait == args$trait]

start_i <- as.integer(args$start)
end_i <- if (is.na(args$end)) nrow(tests) else as.integer(args$end)
if (nrow(tests) == 0) stop("No tests selected.")
tests <- tests[seq.int(start_i, min(end_i, nrow(tests)))]

gwas_cache <- new.env(parent = emptyenv())
eqtl_cache <- new.env(parent = emptyenv())

get_gwas <- function(trait, chr) {
  key <- paste(trait, chr, sep = "|")
  if (!exists(key, envir = gwas_cache, inherits = FALSE)) {
    path <- file.path(COLOC_INPUT_DIR, "gwas_by_chr", paste0(trait, ".chr", chr, ".rds"))
    assign(key, safe_read_rds(path), envir = gwas_cache)
  }
  get(key, envir = gwas_cache, inherits = FALSE)
}

get_eqtl <- function(test) {
  source_name <- test$source[[1]]
  chr <- test$chr[[1]]
  if (identical(source_name, "metabrain")) {
    key <- paste(source_name, chr, sep = "|")
    if (!exists(key, envir = eqtl_cache, inherits = FALSE)) {
      path <- file.path(COLOC_INPUT_DIR, "metabrain_by_chr", paste0("metabrain.chr", chr, ".rds"))
      assign(key, safe_read_rds(path), envir = eqtl_cache)
    }
    dt <- get(key, envir = eqtl_cache, inherits = FALSE)
    return(dt[gene_symbol == test$gene_symbol[[1]]])
  }

  if (identical(source_name, "metasceqtl")) {
    ct <- test$celltype[[1]]
    key <- paste(source_name, ct, sep = "|")
    if (!exists(key, envir = eqtl_cache, inherits = FALSE)) {
      path <- file.path(COLOC_INPUT_DIR, "metasceqtl_by_celltype", paste0(ct, ".candidate_eqtl.rds"))
      assign(key, safe_read_rds(path), envir = eqtl_cache)
    }
    dt <- get(key, envir = eqtl_cache, inherits = FALSE)
    return(dt[chr == test$chr[[1]] & gene_id == test$gene_id[[1]]])
  }

  stop("Unknown eQTL source: ", source_name)
}

run_one <- function(test) {
  base <- data.table(
    test_id = test$test_id,
    trait = test$trait,
    eqtl_source = test$source,
    celltype = test$celltype,
    chr = test$chr,
    gene_id = test$gene_id,
    gene_symbol = test$gene_symbol
  )

  out_fail <- function(reason, n_eqtl = NA_integer_, n_gwas = NA_integer_, n_shared = NA_integer_) {
    cbind(base, data.table(
      status = "fail",
      reason = reason,
      n_eqtl_snps = n_eqtl,
      n_gwas_snps = n_gwas,
      n_shared_snps = n_shared
    ))
  }

  eqtl <- tryCatch(get_eqtl(test), error = function(e) e)
  if (inherits(eqtl, "error")) return(list(summary = NULL, snp = NULL, failure = out_fail(conditionMessage(eqtl))))
  if (nrow(eqtl) == 0) return(list(summary = NULL, snp = NULL, failure = out_fail("no_eqtl_rows", 0L, NA_integer_, 0L)))

  gwas <- tryCatch(get_gwas(test$trait[[1]], test$chr[[1]]), error = function(e) e)
  if (inherits(gwas, "error")) return(list(summary = NULL, snp = NULL, failure = out_fail(conditionMessage(gwas), nrow(eqtl))))
  if (nrow(gwas) == 0) return(list(summary = NULL, snp = NULL, failure = out_fail("no_gwas_rows", nrow(eqtl), 0L, 0L)))

  setnames(eqtl, "snp", "SNP", skip_absent = TRUE)
  merged <- merge(
    eqtl,
    gwas,
    by = "SNP",
    suffixes = c(".eqtl", ".gwas"),
    allow.cartesian = FALSE
  )
  if (nrow(merged) < min_shared) {
    return(list(summary = NULL, snp = NULL, failure = out_fail("too_few_shared_snps", nrow(eqtl), nrow(gwas), nrow(merged))))
  }

  h <- harmonize_to_eqtl(
    merged$effect_allele,
    merged$other_allele,
    merged$A1,
    merged$A2
  )
  merged <- merged[h$keep]
  if (nrow(merged) < min_shared) {
    return(list(summary = NULL, snp = NULL, failure = out_fail("too_few_harmonized_snps", nrow(eqtl), nrow(gwas), nrow(merged))))
  }
  merged[, gwas_beta_harmonized := BETA]
  merged[h$flip[h$keep] == TRUE, gwas_beta_harmonized := -gwas_beta_harmonized]

  merged <- merged[
    is.finite(beta) &
      is.finite(varbeta.eqtl) &
      varbeta.eqtl > 0 &
      is.finite(gwas_beta_harmonized) &
      is.finite(varbeta.gwas) &
      varbeta.gwas > 0
  ]
  merged <- unique(merged, by = "SNP")
  if (nrow(merged) < min_shared) {
    return(list(summary = NULL, snp = NULL, failure = out_fail("too_few_finite_snps", nrow(eqtl), nrow(gwas), nrow(merged))))
  }

  d1 <- list(
    beta = merged$beta,
    varbeta = merged$varbeta.eqtl,
    snp = merged$SNP,
    type = "quant",
    sdY = 1
  )
  d2 <- list(
    beta = merged$gwas_beta_harmonized,
    varbeta = merged$varbeta.gwas,
    snp = merged$SNP,
    type = "quant",
    sdY = 1
  )

  res <- tryCatch(
    suppressWarnings(suppressMessages(coloc::coloc.abf(d1, d2, p1 = p1, p2 = p2, p12 = p12))),
    error = function(e) e
  )
  if (inherits(res, "error")) {
    return(list(summary = NULL, snp = NULL, failure = out_fail(paste0("coloc_error: ", conditionMessage(res)), nrow(eqtl), nrow(gwas), nrow(merged))))
  }

  sm <- as.list(res$summary)
  summary <- cbind(base, data.table(
    status = "ok",
    reason = NA_character_,
    n_eqtl_snps = nrow(eqtl),
    n_gwas_snps = nrow(gwas),
    n_shared_snps = nrow(merged),
    nsnps = as.integer(sm$nsnps),
    PP.H0.abf = as.numeric(sm$PP.H0.abf),
    PP.H1.abf = as.numeric(sm$PP.H1.abf),
    PP.H2.abf = as.numeric(sm$PP.H2.abf),
    PP.H3.abf = as.numeric(sm$PP.H3.abf),
    PP.H4.abf = as.numeric(sm$PP.H4.abf)
  ))

  snp <- as.data.table(res$results)
  snp[, `:=`(
    test_id = test$test_id,
    trait = test$trait,
    eqtl_source = test$source,
    celltype = test$celltype,
    gene_id = test$gene_id,
    gene_symbol = test$gene_symbol
  )]
  snp <- merge(
    snp,
    merged[, .(
      snp = SNP,
      chr = chr,
      pos_eqtl_hg38 = pos,
      pos_gwas_hg19 = POS,
      eqtl_beta = beta,
      eqtl_se = se,
      eqtl_p = pvalue,
      gwas_beta = gwas_beta_harmonized,
      gwas_se = SE,
      gwas_p = P
    )],
    by = "snp",
    all.x = TRUE
  )

  list(summary = summary, snp = snp, failure = NULL)
}

summary_list <- list()
snp_list <- list()
failure_list <- list()

message_ts("Running coloc tests: ", nrow(tests))
for (i in seq_len(nrow(tests))) {
  test <- tests[i]
  ans <- run_one(test)
  if (!is.null(ans$summary)) summary_list[[length(summary_list) + 1L]] <- ans$summary
  if (!is.null(ans$snp)) snp_list[[length(snp_list) + 1L]] <- ans$snp
  if (!is.null(ans$failure)) failure_list[[length(failure_list) + 1L]] <- ans$failure
  if (i %% 100 == 0) message_ts("Completed ", i, " / ", nrow(tests))
}

tag <- paste0(
  args$source, ".",
  args$trait, ".",
  start_i, "_", min(end_i, start_i + nrow(tests) - 1L)
)

summary_out <- paste0(args$out_prefix, ".", tag, ".summary.tsv")
snp_out <- paste0(args$out_prefix, ".", tag, ".snp_level.tsv")
failure_out <- paste0(args$out_prefix, ".", tag, ".failures.tsv")

summary_dt <- if (length(summary_list)) rbindlist(summary_list, fill = TRUE) else data.table()
snp_dt <- if (length(snp_list)) rbindlist(snp_list, fill = TRUE) else data.table()
failure_dt <- if (length(failure_list)) {
  rbindlist(failure_list, fill = TRUE)
} else {
  data.table(
    test_id = integer(),
    trait = character(),
    eqtl_source = character(),
    celltype = character(),
    chr = character(),
    gene_id = character(),
    gene_symbol = character(),
    status = character(),
    reason = character(),
    n_eqtl_snps = integer(),
    n_gwas_snps = integer(),
    n_shared_snps = integer()
  )
}

fwrite(summary_dt, summary_out, sep = "\t")
fwrite(snp_dt, snp_out, sep = "\t")
fwrite(failure_dt, failure_out, sep = "\t")

message_ts("Wrote summary: ", summary_out)
message_ts("Wrote SNP-level results: ", snp_out)
message_ts("Wrote failures: ", failure_out)
