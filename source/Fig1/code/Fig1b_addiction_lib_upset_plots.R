#!/usr/bin/env Rscript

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
if (is.na(script_path) || script_path == "") script_path <- file.path(getwd(), "Fig1b_addiction_lib_upset_plots.R")

fig_dir <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
table_path <- file.path(fig_dir, "tables", "Fig1b_pooling_scheme_3_emvar_summary_all_tested.csv")
out_pdf <- file.path(fig_dir, "plots", "Fig1b_Addiction_mpra_upset_plot_variant_level_afterQC.regenerated.pdf")

if (!file.exists(table_path)) stop("Missing input table: ", table_path, call. = FALSE)

mpra_csv <- read.csv(table_path, check.names = FALSE)
eid_list <- strsplit(mpra_csv$eid, "_|:|\\|")
possible_traits <- c("alcohol", "smoking", "cannabis")
traits_per_seq <- lapply(eid_list, function(x) intersect(possible_traits, x))
all_traits <- possible_traits[possible_traits %in% unique(unlist(traits_per_seq))]

membership_matrix <- matrix(
  FALSE,
  nrow = length(eid_list),
  ncol = length(all_traits),
  dimnames = list(NULL, all_traits)
)
for (trait in all_traits) {
  membership_matrix[vapply(traits_per_seq, function(traits) trait %in% traits, logical(1)), trait] <- TRUE
}
membership_df <- as.data.frame(membership_matrix)

library(UpSetR)
pdf(out_pdf,height=8,width=10)
print(upset(as.data.frame(membership_matrix*1L),sets=all_traits,order.by="freq"))
dev.off()
