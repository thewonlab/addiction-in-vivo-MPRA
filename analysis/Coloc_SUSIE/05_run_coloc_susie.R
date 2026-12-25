#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
})

cmd <- commandArgs(FALSE)
file_arg <- sub("^--file=", "", cmd[grep("^--file=", cmd)][1])
if (is.na(file_arg)) file_arg <- cmd[match("-f", cmd) + 1L]
script_dir <- dirname(normalizePath(file_arg))
source(file.path(script_dir, "00_susie_config.R"))

if (!requireNamespace("coloc", quietly = TRUE)) stop("R package `coloc` is required.")
if (!requireNamespace("susieR", quietly = TRUE)) stop("R package `susieR` is required.")

args <- parse_args(list(
  tests = file.path(COLOC_INPUT_DIR, "candidate_coloc_tests.tsv"),
  source = "all",
  trait = "all",
  start = "1",
  end = NA_character_,
  min_shared_snps = "50",
  h4_threshold = "0.8",
  p1 = as.character(COLOC_P1_DEFAULT),
  p2 = as.character(COLOC_P2_DEFAULT),
  p12 = as.character(COLOC_P12_DEFAULT),
  L = "10",
  max_test_elapsed = "7200",
  plink = "plink",
  bfile = G1000_PREFIX,
  out_prefix = file.path(SUSIE_RESULT_DIR, "chunks", "coloc_susie")
))

ensure_susie_dirs()
dir.create(dirname(args$out_prefix), recursive = TRUE, showWarnings = FALSE)

min_shared <- as.integer(args$min_shared_snps)
h4_threshold <- as.numeric(args$h4_threshold)
p1 <- as.numeric(args$p1)
p2 <- as.numeric(args$p2)
p12 <- as.numeric(args$p12)
L <- as.integer(args$L)
max_test_elapsed <- as.numeric(args$max_test_elapsed)

plink_path <- Sys.which(args$plink)
if (plink_path == "") {
  if (file.exists(args$plink) && file.access(args$plink, mode = 1) == 0) {
    plink_path <- args$plink
  } else {
    stop("PLINK executable not found. Provide --plink /path/to/plink or load a module before running.")
  }
}
for (ext in c(".bed", ".bim", ".fam")) {
  if (!file.exists(paste0(args$bfile, ext))) stop("Missing PLINK file: ", paste0(args$bfile, ext))
}

tests <- safe_fread(args$tests)
if (!identical(args$source, "all")) tests <- tests[source == args$source]
if (!identical(args$trait, "all")) tests <- tests[trait == args$trait]
if (nrow(tests) == 0) stop("No tests selected.")

start_i <- as.integer(args$start)
end_i <- if (is.na(args$end)) nrow(tests) else as.integer(args$end)
tests <- tests[seq.int(start_i, min(end_i, nrow(tests)))]

gwas_cache <- new.env(parent = emptyenv())
eqtl_cache <- new.env(parent = emptyenv())
metabrain_n_cache <- new.env(parent = emptyenv())

required_signal_cols <- c("PP.H3.abf", "PP.H4.abf")

empty_gene_dt <- function() {
  data.table(
    test_id = integer(),
    trait = character(),
    eqtl_source = character(),
    celltype = character(),
    chr = integer(),
    gene_id = character(),
    gene_symbol = character(),
    status = character(),
    reason = character(),
    n_eqtl_snps = integer(),
    n_gwas_snps = integer(),
    n_shared_by_rsid = integer(),
    n_harmonized_snps = integer(),
    n_snps_in_ld = integer(),
    n_susie_signal_pairs = integer(),
    n_h4_pairs_ge_threshold = integer(),
    max_PP.H4.abf = numeric(),
    coloc_susie_pass = logical(),
    h4_threshold = numeric(),
    best_hit1 = character(),
    best_hit2 = character(),
    best_idx1 = integer(),
    best_idx2 = integer(),
    best_PP.H3.abf = numeric(),
    best_PP.H4.abf = numeric(),
    eqtl_N_used = integer(),
    gwas_N_used = integer(),
    eqtl_N_min = numeric(),
    eqtl_N_median = numeric(),
    eqtl_N_max = numeric(),
    eqtl_N_missing = integer(),
    gwas_N_min = numeric(),
    gwas_N_median = numeric(),
    gwas_N_max = numeric(),
    gwas_N_missing = integer(),
    eqtl_N_source = character()
  )
}

empty_signal_dt <- function() {
  data.table(
    test_id = integer(),
    trait = character(),
    eqtl_source = character(),
    celltype = character(),
    chr = integer(),
    gene_id = character(),
    gene_symbol = character(),
    nsnps = integer(),
    hit1 = character(),
    hit2 = character(),
    PP.H0.abf = numeric(),
    PP.H1.abf = numeric(),
    PP.H2.abf = numeric(),
    PP.H3.abf = numeric(),
    PP.H4.abf = numeric(),
    idx1 = integer(),
    idx2 = integer(),
    n_snps = integer(),
    eqtl_N_used = integer(),
    gwas_N_used = integer(),
    eqtl_N_min = numeric(),
    eqtl_N_median = numeric(),
    eqtl_N_max = numeric(),
    eqtl_N_missing = integer(),
    gwas_N_min = numeric(),
    gwas_N_median = numeric(),
    gwas_N_max = numeric(),
    gwas_N_missing = integer(),
    h4_threshold = numeric(),
    signal_pair_pass = logical()
  )
}

empty_qc_dt <- function() {
  data.table(
    test_id = integer(),
    trait = character(),
    eqtl_source = character(),
    celltype = character(),
    chr = integer(),
    gene_id = character(),
    gene_symbol = character(),
    n_shared_by_rsid = integer(),
    n_ambiguous_dropped = integer(),
    n_flip = integer(),
    n_no_flip = integer(),
    eqtl_N_min = numeric(),
    eqtl_N_median = numeric(),
    eqtl_N_max = numeric(),
    eqtl_N_missing = integer(),
    gwas_N_min = numeric(),
    gwas_N_median = numeric(),
    gwas_N_max = numeric(),
    gwas_N_missing = integer(),
    n_sumstats_snps = integer(),
    n_unique_sumstats_snps = integer(),
    n_snps_in_bim_ld = integer(),
    n_snps_missing_from_ld = integer(),
    n_snps_ld_reordered = integer(),
    n_ld_allele_same = integer(),
    n_ld_allele_opposite = integer(),
    n_ld_allele_comp_same = integer(),
    n_ld_allele_comp_opposite = integer(),
    n_ld_allele_no_match = integer(),
    n_beta_flipped_to_ld_a1 = integer(),
    max_abs_symmetry_diff = numeric(),
    min_diag = numeric(),
    max_diag = numeric(),
    min_eigenvalue = numeric(),
    ld_near_psd = logical(),
    ld_cache_hit = logical()
  )
}

empty_failure_dt <- function() {
  data.table(
    test_id = integer(),
    trait = character(),
    eqtl_source = character(),
    celltype = character(),
    chr = integer(),
    gene_id = character(),
    gene_symbol = character(),
    status = character(),
    reason = character(),
    n_eqtl_snps = integer(),
    n_gwas_snps = integer(),
    n_shared_by_rsid = integer(),
    n_harmonized_snps = integer()
  )
}

unexpected_failure <- function(test, err) {
  data.table(
    test_id = test$test_id,
    trait = test$trait,
    eqtl_source = test$source,
    celltype = test$celltype,
    chr = test$chr,
    gene_id = test$gene_id,
    gene_symbol = test$gene_symbol,
    status = "fail",
    reason = paste0("unexpected_error: ", conditionMessage(err)),
    n_eqtl_snps = NA_integer_,
    n_gwas_snps = NA_integer_,
    n_shared_by_rsid = NA_integer_,
    n_harmonized_snps = NA_integer_
  )
}

extract_rsid_from_metabrain <- function(x) {
  sub("^.*:(rs[^:]+):.*$", "\\1", as.character(x))
}

sum_semicolon_numbers <- function(x) {
  vapply(strsplit(as.character(x), ";", fixed = TRUE), function(z) {
    z <- suppressWarnings(as.numeric(z[z != "-"]))
    if (length(z) == 0 || all(is.na(z))) return(NA_real_)
    sum(z, na.rm = TRUE)
  }, numeric(1))
}

get_gwas <- function(trait, chr) {
  key <- paste(trait, chr, sep = "|")
  if (!exists(key, envir = gwas_cache, inherits = FALSE)) {
    path <- file.path(COLOC_INPUT_DIR, "gwas_by_chr", paste0(trait, ".chr", chr, ".rds"))
    gwas <- safe_read_rds(path)
    if (identical(trait, "cannabis") && (!"N" %in% names(gwas) || anyNA(gwas$N))) {
      if (!"original_snp" %in% names(gwas)) {
        stop("Cannabis GWAS N recovery requires original_snp column in: ", path)
      }
      if (!file.exists(CANNABIS_RAW_SUMSTATS)) {
        stop("Missing cannabis raw summary stats for N recovery: ", CANNABIS_RAW_SUMSTATS)
      }
      message_ts("Recovering cannabis GWAS N from raw summary stats: ", CANNABIS_RAW_SUMSTATS)
      cannabis_n <- safe_fread(CANNABIS_RAW_SUMSTATS, select = c("SNP", "N"))
      cannabis_n <- unique(cannabis_n[, .(original_snp = SNP, raw_N = as.numeric(N))], by = "original_snp")
      gwas <- merge(gwas, cannabis_n, by = "original_snp", all.x = TRUE, sort = FALSE)
      if (!"N" %in% names(gwas)) gwas[, N := NA_real_]
      gwas[is.na(N) & is.finite(raw_N), N := raw_N]
      gwas[, raw_N := NULL]
    }
    assign(key, gwas, envir = gwas_cache)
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

get_metabrain_n <- function(chr, gene_symbol) {
  key <- paste(chr, gene_symbol, sep = "|")
  if (!exists(key, envir = metabrain_n_cache, inherits = FALSE)) {
    path <- file.path(file.path(PROJECT_DIR, "Reference/eQTL/metabrain"), paste0("2020-05-26-Cortex-EUR-", chr, "-biogenformat.txt.gz"))
    raw <- safe_fread(path, select = c("SNPName", "HGNCName", "DatasetsNrSamples"))
    raw <- raw[HGNCName == gene_symbol]
    raw[, `:=`(
      snp = extract_rsid_from_metabrain(SNPName),
      eqtl_N = sum_semicolon_numbers(DatasetsNrSamples)
    )]
    assign(key, raw[, .(snp, eqtl_N)], envir = metabrain_n_cache)
  }
  get(key, envir = metabrain_n_cache, inherits = FALSE)
}

get_eqtl_n <- function(test, merged) {
  if (identical(test$source[[1]], "metabrain")) {
    n_dt <- get_metabrain_n(test$chr[[1]], test$gene_symbol[[1]])
    return(list(N = n_dt$eqtl_N[match(merged$SNP, n_dt$snp)], source = "metabrain_DatasetsNrSamples"))
  }
  if (identical(test$source[[1]], "metasceqtl")) {
    return(list(N = rep(983, nrow(merged)), source = "singlebrain_README_total_EUR_donors"))
  }
  list(N = rep(NA_real_, nrow(merged)), source = "missing")
}

n_summary <- function(x) {
  finite_x <- x[is.finite(x)]
  data.table(
    min = if (length(finite_x)) min(finite_x) else NA_real_,
    median = if (length(finite_x)) median(finite_x) else NA_real_,
    max = if (length(finite_x)) max(finite_x) else NA_real_,
    missing = sum(!is.finite(x))
  )
}

median_n_used <- function(x) {
  finite_x <- x[is.finite(x)]
  if (!length(finite_x)) return(NA_integer_)
  as.integer(round(median(finite_x)))
}

make_ld_bundle <- function(sumstats, out_prefix) {
  snps <- unique(sumstats[, .(snp)])
  extract_path <- paste0(out_prefix, ".snplist")
  expected_snps <- snps$snp

  read_bim_order <- function() {
    bim <- safe_fread(
      paste0(args$bfile, ".bim"),
      col.names = c("CHR", "SNP", "CM", "POS", "A1", "A2"),
      colClasses = c("character", "character", "numeric", "integer", "character", "character")
    )
    bim[SNP %chin% expected_snps, .(SNP, ld_a1 = toupper(A1), ld_a2 = toupper(A2))]
  }

  finalize_ld <- function(ld, bim_dt, cache_hit) {
    bim_order <- bim_dt$SNP
    if (nrow(ld) != length(bim_order)) {
      stop("LD dimension does not match extracted BIM SNP count: ", nrow(ld), " vs ", length(bim_order))
    }

    rownames(ld) <- bim_order
    colnames(ld) <- bim_order

    missing_from_ld <- setdiff(sumstats$snp, bim_order)
    sumstats_ld <- sumstats[snp %chin% bim_order]
    idx <- match(sumstats_ld$snp, bim_order)
    ld <- ld[idx, idx, drop = FALSE]
    rownames(ld) <- sumstats_ld$snp
    colnames(ld) <- sumstats_ld$snp

    bim_match <- bim_dt[match(sumstats_ld$snp, SNP)]
    sumstats_ld[, `:=`(
      ld_a1 = bim_match$ld_a1,
      ld_a2 = bim_match$ld_a2
    )]
    sumstats_ld[, ld_allele_case := fifelse(
      toupper(effect_allele) == ld_a1 & toupper(other_allele) == ld_a2,
      "same",
      fifelse(
        toupper(effect_allele) == ld_a2 & toupper(other_allele) == ld_a1,
        "opposite",
        fifelse(
          complement_allele(effect_allele) == ld_a1 & complement_allele(other_allele) == ld_a2,
          "comp_same",
          fifelse(
            complement_allele(effect_allele) == ld_a2 & complement_allele(other_allele) == ld_a1,
            "comp_opposite",
            "no_match"
          )
        )
      )
    )]

    keep_ld_alleles <- sumstats_ld$ld_allele_case != "no_match"
    if (!all(keep_ld_alleles)) {
      sumstats_ld <- sumstats_ld[keep_ld_alleles]
      ld <- ld[keep_ld_alleles, keep_ld_alleles, drop = FALSE]
    }
    flip_to_ld_a1 <- sumstats_ld$ld_allele_case %in% c("opposite", "comp_opposite")
    if (any(flip_to_ld_a1)) {
      sumstats_ld[flip_to_ld_a1, `:=`(
        eqtl_beta = -eqtl_beta,
        gwas_beta = -gwas_beta
      )]
    }

    diag_vals <- diag(ld)
    sym_diff <- max(abs(ld - t(ld)), na.rm = TRUE)
    eig_min <- suppressWarnings(min(eigen(ld, symmetric = TRUE, only.values = TRUE)$values, na.rm = TRUE))
    ld_qc <- data.table(
      n_sumstats_snps = nrow(sumstats),
      n_unique_sumstats_snps = uniqueN(sumstats$snp),
      n_snps_in_bim_ld = length(bim_order),
      n_snps_missing_from_ld = length(missing_from_ld),
      n_snps_ld_reordered = nrow(ld),
      n_ld_allele_same = sum(sumstats_ld$ld_allele_case == "same", na.rm = TRUE),
      n_ld_allele_opposite = sum(sumstats_ld$ld_allele_case == "opposite", na.rm = TRUE),
      n_ld_allele_comp_same = sum(sumstats_ld$ld_allele_case == "comp_same", na.rm = TRUE),
      n_ld_allele_comp_opposite = sum(sumstats_ld$ld_allele_case == "comp_opposite", na.rm = TRUE),
      n_ld_allele_no_match = sum(!keep_ld_alleles, na.rm = TRUE),
      n_beta_flipped_to_ld_a1 = sum(flip_to_ld_a1, na.rm = TRUE),
      max_abs_symmetry_diff = sym_diff,
      min_diag = min(diag_vals, na.rm = TRUE),
      max_diag = max(diag_vals, na.rm = TRUE),
      min_eigenvalue = eig_min,
      ld_near_psd = eig_min > -1e-4,
      ld_cache_hit = cache_hit
    )

    list(sumstats = sumstats_ld, ld = ld, ld_qc = ld_qc, missing_from_ld = missing_from_ld)
  }

  ld_path <- paste0(out_prefix, ".ld")
  fwrite(snps, extract_path, col.names = FALSE, sep = "\t")

  cmd_args <- c(
    "--bfile", args$bfile,
    "--extract", extract_path,
    "--r", "square",
    "--out", out_prefix
  )
  status <- system2(plink_path, cmd_args, stdout = TRUE, stderr = TRUE)
  exit_status <- attr(status, "status")
  if (!is.null(exit_status) && exit_status != 0L) {
    stop("PLINK failed: ", paste(status, collapse = " "))
  }

  if (!file.exists(ld_path)) stop("Expected PLINK LD output missing: ", ld_path)
  ld <- as.matrix(fread(ld_path, header = FALSE))
  mode(ld) <- "numeric"

  finalize_ld(ld, read_bim_order(), FALSE)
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

  out_fail <- function(reason, n_eqtl = NA_integer_, n_gwas = NA_integer_, n_shared = NA_integer_, n_harmonized = NA_integer_) {
    cbind(base, data.table(
      status = "fail",
      reason = reason,
      n_eqtl_snps = n_eqtl,
      n_gwas_snps = n_gwas,
      n_shared_by_rsid = n_shared,
      n_harmonized_snps = n_harmonized
    ))
  }

  eqtl <- tryCatch(get_eqtl(test), error = function(e) e)
  if (inherits(eqtl, "error")) return(list(gene = NULL, signal = NULL, qc = NULL, failure = out_fail(conditionMessage(eqtl))))
  if (nrow(eqtl) == 0) return(list(gene = NULL, signal = NULL, qc = NULL, failure = out_fail("no_eqtl_rows", 0L, NA_integer_, 0L, 0L)))

  gwas <- tryCatch(get_gwas(test$trait[[1]], test$chr[[1]]), error = function(e) e)
  if (inherits(gwas, "error")) return(list(gene = NULL, signal = NULL, qc = NULL, failure = out_fail(conditionMessage(gwas), nrow(eqtl))))
  if (nrow(gwas) == 0) return(list(gene = NULL, signal = NULL, qc = NULL, failure = out_fail("no_gwas_rows", nrow(eqtl), 0L, 0L, 0L)))

  setnames(eqtl, "snp", "SNP", skip_absent = TRUE)
  merged <- merge(eqtl, gwas, by = "SNP", suffixes = c(".eqtl", ".gwas"), allow.cartesian = FALSE)
  n_shared <- nrow(merged)
  if (n_shared < min_shared) {
    return(list(gene = NULL, signal = NULL, qc = NULL, failure = out_fail("too_few_shared_snps", nrow(eqtl), nrow(gwas), n_shared, 0L)))
  }

  h <- harmonize_to_eqtl(merged$effect_allele, merged$other_allele, merged$A1, merged$A2)
  n_ambiguous <- sum(h$ambiguous, na.rm = TRUE)
  n_flip <- sum(h$keep & h$flip, na.rm = TRUE)
  n_no_flip <- sum(h$keep & !h$flip, na.rm = TRUE)
  merged <- merged[h$keep]
  if (nrow(merged) < min_shared) {
    return(list(gene = NULL, signal = NULL, qc = NULL, failure = out_fail("too_few_harmonized_snps", nrow(eqtl), nrow(gwas), n_shared, nrow(merged))))
  }
  merged[, gwas_beta_harmonized := BETA]
  merged[h$flip[h$keep] == TRUE, gwas_beta_harmonized := -gwas_beta_harmonized]

  n_info <- tryCatch(get_eqtl_n(test, merged), error = function(e) e)
  if (inherits(n_info, "error")) {
    return(list(gene = NULL, signal = NULL, qc = NULL, failure = out_fail(paste0("eqtl_N_error: ", conditionMessage(n_info)), nrow(eqtl), nrow(gwas), n_shared, nrow(merged))))
  }
  merged[, eqtl_N := n_info$N]

  merged <- merged[
    is.finite(beta) & is.finite(varbeta.eqtl) & varbeta.eqtl > 0 &
      is.finite(gwas_beta_harmonized) & is.finite(varbeta.gwas) & varbeta.gwas > 0
  ]
  merged <- unique(merged, by = "SNP")
  if (nrow(merged) < min_shared) {
    return(list(gene = NULL, signal = NULL, qc = NULL, failure = out_fail("too_few_finite_beta_varbeta_snps", nrow(eqtl), nrow(gwas), n_shared, nrow(merged))))
  }

  sumstats <- merged[, .(
    snp = SNP,
    chr = chr,
    pos_eqtl = pos,
    pos_gwas = POS,
    effect_allele = effect_allele,
    other_allele = other_allele,
    eqtl_beta = beta,
    eqtl_varbeta = varbeta.eqtl,
    gwas_beta = gwas_beta_harmonized,
    gwas_varbeta = varbeta.gwas,
    eqtl_N = eqtl_N,
    gwas_N = N
  )]

  ld_prefix <- file.path(
    SUSIE_INTERMEDIATE_DIR,
    "ld_tmp",
    paste0("test", test$test_id[[1]])
  )
  dir.create(dirname(ld_prefix), recursive = TRUE, showWarnings = FALSE)
  bundle <- tryCatch(make_ld_bundle(sumstats, ld_prefix), error = function(e) e)
  if (inherits(bundle, "error")) {
    return(list(gene = NULL, signal = NULL, qc = NULL, failure = out_fail(paste0("ld_error: ", conditionMessage(bundle)), nrow(eqtl), nrow(gwas), n_shared, nrow(merged))))
  }
  sumstats <- as.data.table(bundle$sumstats)
  R <- bundle$ld
  if (nrow(sumstats) < min_shared) {
    return(list(gene = NULL, signal = NULL, qc = NULL, failure = out_fail("too_few_snps_after_ld", nrow(eqtl), nrow(gwas), n_shared, nrow(sumstats))))
  }

  eqtl_n_qc <- n_summary(sumstats$eqtl_N)
  gwas_n_qc <- n_summary(sumstats$gwas_N)
  eqtl_N_used <- median_n_used(sumstats$eqtl_N)
  gwas_N_used <- median_n_used(sumstats$gwas_N)
  if (!is.finite(eqtl_N_used) || !is.finite(gwas_N_used)) {
    return(list(gene = NULL, signal = NULL, qc = NULL, failure = out_fail("missing_all_N_for_susie", nrow(eqtl), nrow(gwas), n_shared, nrow(sumstats))))
  }

  d1 <- list(
    beta = sumstats$eqtl_beta,
    varbeta = sumstats$eqtl_varbeta,
    snp = sumstats$snp,
    LD = R,
    N = eqtl_N_used,
    type = "quant",
    sdY = 1
  )
  d2 <- list(
    beta = sumstats$gwas_beta,
    varbeta = sumstats$gwas_varbeta,
    snp = sumstats$snp,
    LD = R,
    N = gwas_N_used,
    type = "quant",
    sdY = 1
  )

  res <- tryCatch({
    s1 <- coloc::runsusie(d1, susie.args = list(L = L))
    s2 <- coloc::runsusie(d2, susie.args = list(L = L))
    coloc::coloc.susie(s1, s2, p1 = p1, p2 = p2, p12 = p12)
  }, error = function(e) e)
  if (inherits(res, "error")) {
    return(list(gene = NULL, signal = NULL, qc = NULL, failure = out_fail(paste0("coloc_susie_error: ", conditionMessage(res)), nrow(eqtl), nrow(gwas), n_shared, nrow(sumstats))))
  }

  signal <- as.data.table(res$summary)
  missing_signal_cols <- setdiff(required_signal_cols, names(signal))
  if (length(missing_signal_cols) || nrow(signal) == 0L) {
    reason <- paste0(
      "coloc_susie_no_signal_posterior_columns: ",
      if (length(missing_signal_cols)) paste(missing_signal_cols, collapse = ",") else "empty_summary"
    )
    return(list(gene = NULL, signal = NULL, qc = NULL, failure = out_fail(reason, nrow(eqtl), nrow(gwas), n_shared, nrow(sumstats))))
  }

  signal[, `:=`(
    test_id = test$test_id,
    trait = test$trait,
    eqtl_source = test$source,
    celltype = test$celltype,
    chr = test$chr,
    gene_id = test$gene_id,
    gene_symbol = test$gene_symbol,
    n_snps = nrow(sumstats),
    eqtl_N_used = eqtl_N_used,
    gwas_N_used = gwas_N_used,
    eqtl_N_min = eqtl_n_qc$min,
    eqtl_N_median = eqtl_n_qc$median,
    eqtl_N_max = eqtl_n_qc$max,
    eqtl_N_missing = eqtl_n_qc$missing,
    gwas_N_min = gwas_n_qc$min,
    gwas_N_median = gwas_n_qc$median,
    gwas_N_max = gwas_n_qc$max,
    gwas_N_missing = gwas_n_qc$missing,
    h4_threshold = h4_threshold,
    signal_pair_pass = PP.H4.abf >= h4_threshold
  )]
  setcolorder(signal, c(
    "test_id", "trait", "eqtl_source", "celltype", "chr", "gene_id", "gene_symbol",
    setdiff(names(signal), c("test_id", "trait", "eqtl_source", "celltype", "chr", "gene_id", "gene_symbol"))
  ))

  max_h4 <- if (nrow(signal)) max(signal$PP.H4.abf, na.rm = TRUE) else NA_real_
  best <- if (nrow(signal)) signal[which.max(PP.H4.abf)] else data.table()
  gene <- cbind(base, data.table(
    status = "ok",
    reason = NA_character_,
    n_eqtl_snps = nrow(eqtl),
    n_gwas_snps = nrow(gwas),
    n_shared_by_rsid = n_shared,
    n_harmonized_snps = nrow(merged),
    n_snps_in_ld = nrow(sumstats),
    n_susie_signal_pairs = nrow(signal),
    n_h4_pairs_ge_threshold = sum(signal$PP.H4.abf >= h4_threshold, na.rm = TRUE),
    max_PP.H4.abf = max_h4,
    coloc_susie_pass = isTRUE(max_h4 >= h4_threshold),
    h4_threshold = h4_threshold,
    best_hit1 = if (nrow(best)) best$hit1 else NA_character_,
    best_hit2 = if (nrow(best)) best$hit2 else NA_character_,
    best_idx1 = if (nrow(best)) best$idx1 else NA_integer_,
    best_idx2 = if (nrow(best)) best$idx2 else NA_integer_,
    best_PP.H3.abf = if (nrow(best)) best$PP.H3.abf else NA_real_,
    best_PP.H4.abf = if (nrow(best)) best$PP.H4.abf else NA_real_,
    eqtl_N_used = eqtl_N_used,
    gwas_N_used = gwas_N_used,
    eqtl_N_min = eqtl_n_qc$min,
    eqtl_N_median = eqtl_n_qc$median,
    eqtl_N_max = eqtl_n_qc$max,
    eqtl_N_missing = eqtl_n_qc$missing,
    gwas_N_min = gwas_n_qc$min,
    gwas_N_median = gwas_n_qc$median,
    gwas_N_max = gwas_n_qc$max,
    gwas_N_missing = gwas_n_qc$missing,
    eqtl_N_source = n_info$source
  ))

  qc <- cbind(base, data.table(
    n_shared_by_rsid = n_shared,
    n_ambiguous_dropped = n_ambiguous,
    n_flip = n_flip,
    n_no_flip = n_no_flip,
    eqtl_N_min = eqtl_n_qc$min,
    eqtl_N_median = eqtl_n_qc$median,
    eqtl_N_max = eqtl_n_qc$max,
    eqtl_N_missing = eqtl_n_qc$missing,
    gwas_N_min = gwas_n_qc$min,
    gwas_N_median = gwas_n_qc$median,
    gwas_N_max = gwas_n_qc$max,
    gwas_N_missing = gwas_n_qc$missing
  ), bundle$ld_qc)

  list(gene = gene, signal = signal, qc = qc, failure = NULL)
}

run_one_with_timeout <- function(test) {
  if (!is.finite(max_test_elapsed) || max_test_elapsed <= 0) {
    return(run_one(test))
  }
  setTimeLimit(elapsed = max_test_elapsed, transient = TRUE)
  on.exit(setTimeLimit(cpu = Inf, elapsed = Inf, transient = FALSE), add = TRUE)
  run_one(test)
}

gene_list <- list()
signal_list <- list()
qc_list <- list()
failure_list <- list()

message_ts("Running coloc-SuSiE tests: ", nrow(tests))
for (i in seq_len(nrow(tests))) {
  ans <- tryCatch(run_one_with_timeout(tests[i]), error = function(e) {
    list(gene = NULL, signal = NULL, qc = NULL, failure = unexpected_failure(tests[i], e))
  })
  if (!is.null(ans$gene)) gene_list[[length(gene_list) + 1L]] <- ans$gene
  if (!is.null(ans$signal)) signal_list[[length(signal_list) + 1L]] <- ans$signal
  if (!is.null(ans$qc)) qc_list[[length(qc_list) + 1L]] <- ans$qc
  if (!is.null(ans$failure)) failure_list[[length(failure_list) + 1L]] <- ans$failure
  if (i %% 10 == 0) message_ts("Completed ", i, " / ", nrow(tests))
}

tag <- paste0(
  args$source, ".",
  args$trait, ".",
  start_i, "_", min(end_i, start_i + nrow(tests) - 1L)
)

gene_out <- paste0(args$out_prefix, ".", tag, ".gene_level.tsv")
signal_out <- paste0(args$out_prefix, ".", tag, ".signal_level.tsv")
qc_out <- paste0(args$out_prefix, ".", tag, ".qc.tsv")
failure_out <- paste0(args$out_prefix, ".", tag, ".failures.tsv")

gene_dt <- if (length(gene_list)) rbindlist(gene_list, fill = TRUE) else empty_gene_dt()
signal_dt <- if (length(signal_list)) rbindlist(signal_list, fill = TRUE) else empty_signal_dt()
qc_dt <- if (length(qc_list)) rbindlist(qc_list, fill = TRUE) else empty_qc_dt()
failure_dt <- if (length(failure_list)) rbindlist(failure_list, fill = TRUE) else empty_failure_dt()

fwrite(gene_dt, gene_out, sep = "\t")
fwrite(signal_dt, signal_out, sep = "\t")
fwrite(qc_dt, qc_out, sep = "\t")
fwrite(failure_dt, failure_out, sep = "\t")

message_ts("Wrote gene-level results: ", gene_out)
message_ts("Wrote signal-level results: ", signal_out)
message_ts("Wrote QC: ", qc_out)
message_ts("Wrote failures: ", failure_out)
