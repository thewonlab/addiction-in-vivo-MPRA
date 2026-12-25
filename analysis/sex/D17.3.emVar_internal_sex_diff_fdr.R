#############################################
# emVar-internal sex-difference FDR #########
#############################################
library(dplyr)
library(stringr)
library(argparse)

parser <- ArgumentParser()
parser$add_argument("--prefix", default = "pooling_scheme_3", help = "Prefix for output files")
parser$add_argument(
  "--mpralm_dir",
  default = "mpralm",
  help = "Path to the mpralm result directory"
)
parser$add_argument(
  "--sex_dir",
  default = NULL,
  help = "Path to Sex_Specificity result directory; defaults to <mpralm_dir>/Sex_Specificity"
)
parser$add_argument(
  "--output_dir",
  default = NULL,
  help = "Output directory; defaults to <sex_dir>/emvar_internal_sex_diff_fdr"
)
args <- parser$parse_args()

prefix <- args$prefix
mpralm_dir <- args$mpralm_dir
sex_dir <- ifelse(is.null(args$sex_dir), file.path(mpralm_dir, "Sex_Specificity"), args$sex_dir)
output_dir <- ifelse(is.null(args$output_dir), file.path(sex_dir, "emvar_internal_sex_diff_fdr"), args$output_dir)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

read_required_csv <- function(path) {
  if (!file.exists(path)) {
    stop("Required file does not exist: ", path)
  }
  read.csv(path, check.names = FALSE)
}

fdr_by_family <- function(p, family) {
  out <- rep(NA_real_, length(p))
  for (fam in sort(unique(family[!is.na(family)]))) {
    idx <- which(family == fam & !is.na(p))
    out[idx] <- p.adjust(p[idx], method = "BH")
  }
  out
}

simes_p <- function(p) {
  p <- sort(p[!is.na(p)])
  m <- length(p)
  if (m == 0) {
    return(NA_real_)
  }
  min(1, min(m * p / seq_len(m)))
}

specific_call <- function(focal, other, focal_label) {
  emvar_levels <- c("Enhancing emVar", "Silencing emVar", "Other emVar")
  case_when(
    focal %in% emvar_levels & !(other %in% emvar_levels) ~ paste0(focal_label, "_only_emvar"),
    focal == other & focal %in% emvar_levels ~ paste0("both_", str_replace_all(tolower(focal), "[^a-z0-9]+", "_")),
    focal %in% emvar_levels & other %in% emvar_levels & focal != other ~ "both_emvar_discordant_direction",
    focal == "Non-emVar" & other == "Non-emVar" ~ "both_non_emvar",
    TRUE ~ "not_specific_or_no_decision"
  )
}

total_emvar <- read_required_csv(file.path(mpralm_dir, paste0(prefix, "_EmVar_summary.csv")))
male_emvar <- read_required_csv(file.path(sex_dir, paste0(prefix, "_Male_EmVar_summary.csv")))
female_emvar <- read_required_csv(file.path(sex_dir, paste0(prefix, "_Female_EmVar_summary.csv")))
allele_interaction <- read_required_csv(file.path(sex_dir, paste0(prefix, "_mpra_allele_sex_interaction.csv")))
active_interaction <- read_required_csv(file.path(sex_dir, paste0(prefix, "_mpra_active_sex_interaction.csv")))

stage1_emvar <- total_emvar %>%
  filter(EmVar %in% c("Enhancing emVar", "Silencing emVar")) %>%
  transmute(
    eid,
    stage1_EmVar = EmVar,
    stage1_EmVar_rule = EmVar_rule,
    stage1_Sig_allelic = Sig_allelic,
    stage1_Sig_active_concensus = Sig_active_concensus,
    stage1_logFC_allelic = logFC_allelic,
    stage1_pVal_allelic = pVal_allelic,
    stage1_FDR_allelic = FDR_allelic
  )

male_summary <- male_emvar %>%
  transmute(
    eid,
    Male_EmVar = EmVar,
    Male_Sig_allelic = Sig_allelic,
    Male_Sig_active_concensus = Sig_active_concensus,
    Male_logFC_allelic = logFC_allelic,
    Male_pVal_allelic = pVal_allelic,
    Male_FDR_allelic = FDR_allelic,
    Male_logFC_active_A1 = logFC_active_A1,
    Male_logFC_active_A2 = logFC_active_A2,
    Male_FDR_active_A1 = FDR_active_A1,
    Male_FDR_active_A2 = FDR_active_A2
  )

female_summary <- female_emvar %>%
  transmute(
    eid,
    Female_EmVar = EmVar,
    Female_Sig_allelic = Sig_allelic,
    Female_Sig_active_concensus = Sig_active_concensus,
    Female_logFC_allelic = logFC_allelic,
    Female_pVal_allelic = pVal_allelic,
    Female_FDR_allelic = FDR_allelic,
    Female_logFC_active_A1 = logFC_active_A1,
    Female_logFC_active_A2 = logFC_active_A2,
    Female_FDR_active_A1 = FDR_active_A1,
    Female_FDR_active_A2 = FDR_active_A2
  )

active_by_eid <- active_interaction %>%
  filter(!is.na(eid)) %>%
  mutate(p_for_order = ifelse(is.na(pVal_active_sex_interaction), Inf, pVal_active_sex_interaction)) %>%
  group_by(eid) %>%
  summarise(
    active_sex_interaction_p_simes = simes_p(pVal_active_sex_interaction),
    active_sex_interaction_p_min = suppressWarnings(min(pVal_active_sex_interaction, na.rm = TRUE)),
    active_sex_interaction_min_target = target[which.min(p_for_order)],
    active_sex_interaction_min_element = Element[which.min(p_for_order)],
    active_sex_interaction_logFC_at_min = logFC_active_sex_interaction[which.min(p_for_order)],
    n_active_sex_tests = sum(!is.na(pVal_active_sex_interaction)),
    .groups = "drop"
  ) %>%
  mutate(
    active_sex_interaction_p_min = ifelse(is.infinite(active_sex_interaction_p_min), NA_real_, active_sex_interaction_p_min)
  )

verification <- stage1_emvar %>%
  left_join(male_summary, by = "eid") %>%
  left_join(female_summary, by = "eid") %>%
  left_join(
    allele_interaction %>%
      transmute(
        eid,
        allele_sex_interaction_logFC = logFC_allele_sex_interaction,
        allele_sex_interaction_p = pVal_allele_sex_interaction,
        allele_sex_interaction_global_FDR = FDR_allele_sex_interaction
      ),
    by = "eid"
  ) %>%
  left_join(active_by_eid, by = "eid") %>%
  mutate(
    emvar_family = case_when(
      stage1_EmVar == "Enhancing emVar" ~ "enhancing_emvar",
      stage1_EmVar == "Silencing emVar" ~ "silencing_emvar",
      TRUE ~ NA_character_
    ),
    allele_sex_interaction_family_FDR = fdr_by_family(allele_sex_interaction_p, emvar_family),
    active_sex_interaction_simes_family_FDR = fdr_by_family(active_sex_interaction_p_simes, emvar_family),
    delta_logFC_allelic_male_minus_female = Male_logFC_allelic - Female_logFC_allelic,
    Male_best_active_logFC_for_stage1_direction = if_else(
      stage1_EmVar == "Enhancing emVar",
      pmax(Male_logFC_active_A1, Male_logFC_active_A2, na.rm = TRUE),
      pmin(Male_logFC_active_A1, Male_logFC_active_A2, na.rm = TRUE)
    ),
    Female_best_active_logFC_for_stage1_direction = if_else(
      stage1_EmVar == "Enhancing emVar",
      pmax(Female_logFC_active_A1, Female_logFC_active_A2, na.rm = TRUE),
      pmin(Female_logFC_active_A1, Female_logFC_active_A2, na.rm = TRUE)
    ),
    Male_best_active_logFC_for_stage1_direction = ifelse(is.infinite(Male_best_active_logFC_for_stage1_direction), NA_real_, Male_best_active_logFC_for_stage1_direction),
    Female_best_active_logFC_for_stage1_direction = ifelse(is.infinite(Female_best_active_logFC_for_stage1_direction), NA_real_, Female_best_active_logFC_for_stage1_direction),
    delta_best_active_logFC_male_minus_female = Male_best_active_logFC_for_stage1_direction - Female_best_active_logFC_for_stage1_direction,
    sex_stratified_call_pattern = case_when(
      Male_EmVar %in% c("Enhancing emVar", "Silencing emVar", "Other emVar") &
        !(Female_EmVar %in% c("Enhancing emVar", "Silencing emVar", "Other emVar")) ~ "male_only_emvar",
      Female_EmVar %in% c("Enhancing emVar", "Silencing emVar", "Other emVar") &
        !(Male_EmVar %in% c("Enhancing emVar", "Silencing emVar", "Other emVar")) ~ "female_only_emvar",
      Male_EmVar == Female_EmVar & Male_EmVar %in% c("Enhancing emVar", "Silencing emVar", "Other emVar") ~ "both_same_emvar",
      Male_EmVar %in% c("Enhancing emVar", "Silencing emVar", "Other emVar") &
        Female_EmVar %in% c("Enhancing emVar", "Silencing emVar", "Other emVar") &
        Male_EmVar != Female_EmVar ~ "both_emvar_discordant_direction",
      TRUE ~ "not_specific_or_no_decision"
    ),
    sex_diff_support_tier = case_when(
      allele_sex_interaction_family_FDR < 0.1 & active_sex_interaction_simes_family_FDR < 0.1 ~ "both_component_family_FDR_lt_0.1",
      allele_sex_interaction_family_FDR < 0.1 ~ "allele_family_FDR_lt_0.1",
      active_sex_interaction_simes_family_FDR < 0.1 ~ "active_family_FDR_lt_0.1",
      allele_sex_interaction_p < 0.05 | active_sex_interaction_p_simes < 0.05 ~ "nominal_component_p_lt_0.05",
      TRUE ~ "no_nominal_interaction_support"
    )
  ) %>%
  arrange(emvar_family, allele_sex_interaction_family_FDR, active_sex_interaction_simes_family_FDR)

verification %>%
  write.csv(
    file = file.path(output_dir, paste0(prefix, "_emvar_internal_sex_diff_fdr.csv")),
    row.names = FALSE
  )

count_summary <- bind_rows(
  verification %>%
    group_by(emvar_family) %>%
    summarise(
      metric = "tested_emvars",
      n = n(),
      .groups = "drop"
    ),
  verification %>%
    group_by(emvar_family) %>%
    summarise(
      metric = "allele_sex_family_FDR_lt_0.1",
      n = sum(allele_sex_interaction_family_FDR < 0.1, na.rm = TRUE),
      .groups = "drop"
    ),
  verification %>%
    group_by(emvar_family) %>%
    summarise(
      metric = "active_sex_simes_family_FDR_lt_0.1",
      n = sum(active_sex_interaction_simes_family_FDR < 0.1, na.rm = TRUE),
      .groups = "drop"
    ),
  verification %>%
    group_by(emvar_family) %>%
    summarise(
      metric = "either_component_family_FDR_lt_0.1",
      n = sum(allele_sex_interaction_family_FDR < 0.1 | active_sex_interaction_simes_family_FDR < 0.1, na.rm = TRUE),
      .groups = "drop"
    ),
  verification %>%
    group_by(emvar_family) %>%
    summarise(
      metric = "nominal_component_p_lt_0.05",
      n = sum(allele_sex_interaction_p < 0.05 | active_sex_interaction_p_simes < 0.05, na.rm = TRUE),
      .groups = "drop"
    )
)

count_summary %>%
  write.csv(
    file = file.path(output_dir, paste0(prefix, "_emvar_internal_sex_diff_fdr_count_summary.csv")),
    row.names = FALSE
  )

call_pattern_summary <- verification %>%
  dplyr::count(emvar_family, sex_stratified_call_pattern, sex_diff_support_tier, name = "n")

call_pattern_summary %>%
  write.csv(
    file = file.path(output_dir, paste0(prefix, "_emvar_internal_sex_diff_fdr_call_pattern_summary.csv")),
    row.names = FALSE
  )

top_hits <- verification %>%
  group_by(emvar_family) %>%
  arrange(allele_sex_interaction_family_FDR, active_sex_interaction_simes_family_FDR) %>%
  slice_head(n = 50) %>%
  ungroup()

top_hits %>%
  write.csv(
    file = file.path(output_dir, paste0(prefix, "_emvar_internal_sex_diff_fdr_top50_by_family.csv")),
    row.names = FALSE
  )

message("Wrote: ", file.path(output_dir, paste0(prefix, "_emvar_internal_sex_diff_fdr.csv")))
message("Wrote: ", file.path(output_dir, paste0(prefix, "_emvar_internal_sex_diff_fdr_count_summary.csv")))
