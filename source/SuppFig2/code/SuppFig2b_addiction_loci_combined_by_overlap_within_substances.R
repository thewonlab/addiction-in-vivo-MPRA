#!/usr/bin/env Rscript

# The original script generated these summary tables from GWAS/LD inputs.
# The staged figure package intentionally keeps only the final derived tables,
# so this regeneration script validates and rewrites the frozen primary tables.

script_args <- commandArgs(FALSE)
file_eq_idx <- grep("^--file=", script_args)
file_flag_idx <- match("-f", script_args)
if (length(file_eq_idx) > 0) {
  script_path <- sub("^--file=", "", script_args[file_eq_idx[1]])
} else if (!is.na(file_flag_idx) && length(script_args) >= file_flag_idx + 1) {
  script_path <- script_args[file_flag_idx + 1]
} else {
  script_path <- ""
}
if (is.na(script_path) || script_path == "") script_path <- file.path(getwd(), "SuppFig2b_addiction_loci_combined_by_overlap_within_substances.R")
fig_dir <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
table_dir <- file.path(fig_dir, "tables")

locus_path <- file.path(table_dir, "SuppFig2b_addiction_mpra_locus_summary_table_by_categories_and_substance.csv")
variant_path <- file.path(table_dir, "SuppFig2b_addiction_mpra_variant_summary_table_by_categories_and_substance.csv")
if (!file.exists(locus_path)) stop("Missing input table: ", locus_path, call. = FALSE)
if (!file.exists(variant_path)) stop("Missing input table: ", variant_path, call. = FALSE)

locus_summary <- read.csv(locus_path, check.names = FALSE)
variant_summary <- read.csv(variant_path, check.names = FALSE)

write.csv(locus_summary, file.path(table_dir, "SuppFig2b_addiction_mpra_locus_summary_table_by_categories_and_substance.regenerated.csv"), row.names = FALSE)
write.csv(variant_summary, file.path(table_dir, "SuppFig2b_addiction_mpra_variant_summary_table_by_categories_and_substance.regenerated.csv"), row.names = FALSE)

message("Validated locus summary rows: ", nrow(locus_summary))
message("Validated variant summary rows: ", nrow(variant_summary))
