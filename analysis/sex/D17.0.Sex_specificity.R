#############################################
# 0. setup ##################################
#############################################
library(dplyr)
library(mpra)
library(stringr)
library(lme4)
library(lmerTest)
library(parallel)
library(argparse)

parser <- ArgumentParser()
parser$add_argument("--input_file", required = TRUE, help = "Path to the input MPRA data file")
parser$add_argument("--prefix", required = TRUE, help = "Prefix for output files")
parser$add_argument("--config_json", required = TRUE, help = "Path to the JSON configuration file")
parser$add_argument("--output_dir", required = TRUE, help = "Path to the output results directory")
parser$add_argument("--num_cores", type = "integer", default = 1, help = "Accepted for compatibility with C02; not used")
args <- parser$parse_args()

input_file <- args$input_file
prefix <- args$prefix
output_dir <- args$output_dir
nc <- args$num_cores
config_json <- jsonlite::fromJSON(args$config_json)
thre_active <- config_json$thresholds$mpralm$logfc_thre_active
thre_allelic <- config_json$thresholds$mpralm$logfc_thre_allelic

dir.create(file.path(output_dir, "mpralm", "Sex_Specificity"), recursive = TRUE, showWarnings = FALSE)

rna_mat <- read.csv(file.path(input_file, paste0(prefix, "_RNA.csv")), row.names = 1)
dna_mat <- read.csv(file.path(input_file, paste0(prefix, "_DNA.csv")), row.names = 1)
meta_mat <- read.csv(file.path(input_file, paste0(prefix, "_meta.csv")), row.names = 1)

rna_mat[rna_mat == 0] <- NA
dna_mat[dna_mat == 0] <- NA

#############################################
# 1. Variant parsing ########################
#############################################
parse_oligo_meta <- function(oligo) {
  variant_match <- str_match(oligo, "^(.*:([ACGTN]+):([ACGTN]+))_([ACGTN]+)$")

  data.frame(oligo = oligo, stringsAsFactors = FALSE) %>%
    mutate(
      Class = case_when(
        str_detect(oligo, "^chr") ~ "variant",
        str_detect(oligo, "Scramble") ~ "negative_control",
        TRUE ~ "positive_control"
      ),
      vid = if_else(Class == "variant", variant_match[, 2], NA_character_),
      A1_allele = if_else(Class == "variant", variant_match[, 3], NA_character_),
      A2_allele = if_else(Class == "variant", variant_match[, 4], NA_character_),
      observed_allele = if_else(Class == "variant", variant_match[, 5], NA_character_),
      Element = case_when(
        Class != "variant" ~ NA_character_,
        observed_allele == A1_allele ~ "A1",
        observed_allele == A2_allele ~ "A2",
        TRUE ~ NA_character_
      ),
      parse_status = case_when(
        Class != "variant" ~ Class,
        is.na(vid) ~ "variant_id_parse_failed",
        is.na(Element) ~ "observed_allele_not_A1_or_A2",
        TRUE ~ "parsed_variant"
      )
    )
}

build_allelic_pair_map <- function(meta) {
  meta2 <- meta %>%
    filter(Class == "variant", !is.na(vid), Element %in% c("A1", "A2")) %>%
    select(oligo, vid, Element, A1_allele, A2_allele, observed_allele)

  pair_diagnostics <- meta2 %>%
    distinct(vid, Element, oligo) %>%
    dplyr::count(vid, Element) %>%
    tidyr::pivot_wider(names_from = Element, values_from = n, values_fill = 0) %>%
    mutate(
      allelic_pair_status = case_when(
        A1 == 1 & A2 == 1 ~ "paired_A1_A2_for_allelic",
        A1 == 0 | A2 == 0 ~ "missing_A1_or_A2",
        A1 > 1 | A2 > 1 ~ "duplicate_A1_or_A2",
        TRUE ~ "unpaired_for_allelic"
      )
    )

  keep_vid <- pair_diagnostics %>%
    filter(allelic_pair_status == "paired_A1_A2_for_allelic") %>%
    pull(vid)

  meta2 <- meta2 %>% filter(vid %in% keep_vid)

  A1_map <- meta2 %>% filter(Element == "A1") %>% distinct(vid, oligo, A1_allele, A2_allele)
  A2_map <- meta2 %>% filter(Element == "A2") %>% distinct(vid, oligo, A1_allele, A2_allele)

  pair_map <- inner_join(A1_map, A2_map, by = "vid", suffix = c("_A1", "_A2")) %>%
    transmute(
      vid,
      A1_allele = A1_allele_A1,
      A2_allele = A2_allele_A1,
      oligo_A1 = oligo_A1,
      oligo_A2 = oligo_A2,
      allelic_pair_status = "paired_A1_A2_for_allelic"
    )

  attr(pair_map, "pair_diagnostics") <- pair_diagnostics
  pair_map
}

allelic_matrix <- function(mat, pair_map) {
  stopifnot(all(pair_map$oligo_A1 %in% rownames(mat)))
  stopifnot(all(pair_map$oligo_A2 %in% rownames(mat)))

  A1_mat <- mat[pair_map$oligo_A1, , drop = FALSE]
  A2_mat <- mat[pair_map$oligo_A2, , drop = FALSE]

  rownames(A1_mat) <- pair_map$vid
  rownames(A2_mat) <- pair_map$vid

  colnames(A1_mat) <- paste0(colnames(A1_mat), "_A1")
  colnames(A2_mat) <- paste0(colnames(A2_mat), "_A2")

  cbind(A1_mat, A2_mat)
}

get_all_coef_tables <- function(tr, design, number = Inf, adjust = "BH") {
  coef_names <- colnames(design)
  stopifnot(!is.null(coef_names))

  out_list <- lapply(seq_along(coef_names), function(j) {
    tt <- limma::topTable(tr, coef = j, number = number, sort.by = "none")
    tt <- tibble::rownames_to_column(as.data.frame(tt), var = "id")
    tt$term <- coef_names[j]
    tt
  })

  bind_rows(out_list) %>%
    group_by(term) %>%
    mutate(FDR = p.adjust(P.Value, method = adjust)) %>%
    ungroup()
}

var_meta <- parse_oligo_meta(rownames(rna_mat))
allelic_pair_map <- build_allelic_pair_map(var_meta)

attr(allelic_pair_map, "pair_diagnostics") %>%
  write.csv(
    file = file.path(output_dir, "mpralm", "Sex_Specificity", paste0(prefix, "_sex_specific_allelic_pair_diagnostics.csv")),
    row.names = FALSE
  )

allelic_pair_map %>%
  write.csv(
    file = file.path(output_dir, "mpralm", "Sex_Specificity", paste0(prefix, "_sex_specific_allelic_pair_map.csv")),
    row.names = FALSE
  )

#############################################
# 2. Allele * Sex interaction analysis ######
#############################################
rna_allelic <- allelic_matrix(rna_mat, allelic_pair_map)
dna_allelic <- allelic_matrix(dna_mat, allelic_pair_map)

variant_id <- rownames(rna_allelic)
n_samples <- ncol(rna_mat)
allelic_predictor <- factor(rep(c("A1", "A2"), each = n_samples), levels = c("A1", "A2"))
sex_predictor <- factor(rep(meta_mat$Sex, 2))
rin_predictor <- rep(meta_mat$RIN, 2)
batch_predictor <- factor(rep(meta_mat$batch, 2))
replicates <- rep(colnames(rna_mat), 2)

design_allele_sex <- model.matrix(
  ~ allelic_predictor * sex_predictor + rin_predictor + batch_predictor
)

colnames(rna_allelic) <- NULL
colnames(dna_allelic) <- NULL

mpra_set <- MPRASet(DNA = as.matrix(dna_allelic), RNA = as.matrix(rna_allelic), eid = variant_id)

tr <- mpralm(
  object = mpra_set,
  design = design_allele_sex,
  aggregate = "none",
  normalize = TRUE,
  block = replicates,
  model_type = "corr_groups"
)

all_coef_df <- get_all_coef_tables(tr, design_allele_sex, number = Inf)

all_coef_df %>%
  select(id, term, logFC, AveExpr, t, P.Value, adj.P.Val, FDR, B) %>%
  write.csv(
    file = file.path(output_dir, "mpralm", "Sex_Specificity", paste0(prefix, "_mpra_allele_sex_interaction_all_coef.csv")),
    row.names = FALSE
  )

interaction_terms <- colnames(design_allele_sex)[
  str_detect(colnames(design_allele_sex), "^allelic_predictorA2:sex_predictor")
]

if (length(interaction_terms) == 0) {
  stop("No Allele * Sex interaction coefficient was found in the design matrix.")
}

interaction_df <- all_coef_df %>%
  filter(term %in% interaction_terms) %>%
  mutate(
    Sig_allele_sex_interaction = if_else(
      FDR < 0.05 & abs(logFC) > log2(thre_allelic),
      "MPRA allele-by-sex interaction",
      if_else(P.Value > 0.05, "MPRA no allele-by-sex interaction", "Allele-by-sex no decision")
    )
  ) %>%
  transmute(
    eid = id,
    term,
    logFC_allele_sex_interaction = logFC,
    AveExpr_allele_sex_interaction = AveExpr,
    t_allele_sex_interaction = t,
    pVal_allele_sex_interaction = P.Value,
    FDR_allele_sex_interaction = FDR,
    B_allele_sex_interaction = B,
    Sig_allele_sex_interaction
  )

interaction_df %>%
  left_join(
    allelic_pair_map %>%
      select(eid = vid, A1_allele, A2_allele, oligo_A1, oligo_A2, allelic_pair_status),
    by = "eid"
  ) %>%
  write.csv(
    file = file.path(output_dir, "mpralm", "Sex_Specificity", paste0(prefix, "_mpra_allele_sex_interaction.csv")),
    row.names = FALSE
  )

write.csv(
  data.frame(
    term = colnames(design_allele_sex),
    column_index = seq_along(colnames(design_allele_sex)),
    stringsAsFactors = FALSE
  ),
  file = file.path(output_dir, "mpralm", "Sex_Specificity", paste0(prefix, "_mpra_allele_sex_interaction_design_terms.csv")),
  row.names = FALSE
)

#############################################
# 3. Active * Sex interaction analysis ######
#############################################
negative_id <- var_meta %>% filter(Class == "negative_control") %>% pull(oligo)
logRD_mat <- log2(rna_mat / dna_mat)
neg_ctrl_median <- apply(logRD_mat[negative_id, ], 2, function(x) median(x, na.rm = TRUE))
target_list <- var_meta %>% filter(Class == "variant") %>% pull(oligo)

formula_active_sex <- as.formula("expr ~ group * Sex + RIN + batch + (1|replicate)")

one_target_active_sex <- function(target) {
  tryCatch({
    rd_vector <- t(logRD_mat[target, ]) %>% as.data.frame()

    df <- data.frame(
      expr_target = rd_vector,
      expr_control = neg_ctrl_median,
      check.names = FALSE
    )
    colnames(df) <- c("expr_target", "expr_control")
    df <- merge(df, meta_mat, by.x = "row.names", by.y = "row.names")
    df <- df[!is.na(df$expr_target) & !is.na(df$expr_control), ]

    df_long <- rbind(
      transform(df, expr = expr_target, group = "target"),
      transform(df, expr = expr_control, group = "control")
    )
    df_long$group <- factor(df_long$group, levels = c("control", "target"))
    colnames(df_long)[1] <- "replicate"

    fit <- lmer(formula_active_sex, data = df_long)
    s <- summary(fit)$coefficients
    interaction_terms <- rownames(s)[str_detect(rownames(s), "^grouptarget:Sex")]

    if (length(interaction_terms) == 0) {
      return(data.frame(
        target = target,
        term = NA_character_,
        beta = NA_real_,
        p_value = NA_real_,
        stringsAsFactors = FALSE
      ))
    }

    data.frame(
      target = target,
      term = interaction_terms,
      beta = s[interaction_terms, "Estimate"],
      p_value = s[interaction_terms, "Pr(>|t|)"],
      stringsAsFactors = FALSE
    )
  }, error = function(e) {
    data.frame(
      target = target,
      term = NA_character_,
      beta = NA_real_,
      p_value = NA_real_,
      stringsAsFactors = FALSE
    )
  })
}

res_list <- mclapply(target_list, one_target_active_sex, mc.cores = nc)
active_sex_interaction <- bind_rows(res_list) %>%
  group_by(term) %>%
  mutate(FDR = p.adjust(p_value, method = "BH")) %>%
  ungroup() %>%
  mutate(
    Sig_active_sex_interaction = if_else(
      FDR < 0.05 & abs(beta) > log2(thre_active),
      "MPRA active-by-sex interaction",
      if_else(p_value > 0.05, "MPRA no active-by-sex interaction", "Active-by-sex no decision")
    )
  ) %>%
  left_join(
    parse_oligo_meta(target_list) %>%
      select(
        target = oligo,
        eid = vid,
        A1_allele,
        A2_allele,
        observed_allele,
        Element,
        parse_status
      ),
    by = "target"
  ) %>%
  transmute(
    target,
    eid,
    Element,
    A1_allele,
    A2_allele,
    observed_allele,
    term,
    logFC_active_sex_interaction = beta,
    pVal_active_sex_interaction = p_value,
    FDR_active_sex_interaction = FDR,
    Sig_active_sex_interaction,
    parse_status
  )

active_sex_interaction %>%
  write.csv(
    file = file.path(output_dir, "mpralm", "Sex_Specificity", paste0(prefix, "_mpra_active_sex_interaction.csv")),
    row.names = FALSE
  )

#############################################
# 4. Interaction count summary ##############
#############################################
sex_interaction_count_summary <- bind_rows(
  interaction_df %>%
    transmute(
      analysis = "allelic",
      term,
      id = eid,
      significant = Sig_allele_sex_interaction == "MPRA allele-by-sex interaction"
    ),
  active_sex_interaction %>%
    transmute(
      analysis = "active",
      term,
      id = target,
      significant = Sig_active_sex_interaction == "MPRA active-by-sex interaction"
    )
) %>%
  group_by(analysis, term) %>%
  summarise(
    num_tested = sum(!is.na(id)),
    num_significant = sum(significant, na.rm = TRUE),
    .groups = "drop"
  )

sex_interaction_count_summary %>%
  write.csv(
    file = file.path(output_dir, "mpralm", "Sex_Specificity", paste0(prefix, "_mpra_sex_interaction_count_summary.csv")),
    row.names = FALSE
  )

#############################################
# 5. No-batch sensitivity analysis ##########
#############################################
design_allele_sex_nobatch <- model.matrix(
  ~ allelic_predictor * sex_predictor + rin_predictor
)

tr_nobatch <- mpralm(
  object = mpra_set,
  design = design_allele_sex_nobatch,
  aggregate = "none",
  normalize = TRUE,
  block = replicates,
  model_type = "corr_groups"
)

all_coef_df_nobatch <- get_all_coef_tables(tr_nobatch, design_allele_sex_nobatch, number = Inf)

all_coef_df_nobatch %>%
  select(id, term, logFC, AveExpr, t, P.Value, adj.P.Val, FDR, B) %>%
  write.csv(
    file = file.path(output_dir, "mpralm", "Sex_Specificity", paste0(prefix, "_mpra_allele_sex_interaction_nobatch_all_coef.csv")),
    row.names = FALSE
  )

interaction_terms_nobatch <- colnames(design_allele_sex_nobatch)[
  str_detect(colnames(design_allele_sex_nobatch), "^allelic_predictorA2:sex_predictor")
]

if (length(interaction_terms_nobatch) == 0) {
  stop("No no-batch Allele * Sex interaction coefficient was found in the design matrix.")
}

interaction_df_nobatch <- all_coef_df_nobatch %>%
  filter(term %in% interaction_terms_nobatch) %>%
  mutate(
    Sig_allele_sex_interaction = if_else(
      FDR < 0.05 & abs(logFC) > log2(thre_allelic),
      "MPRA allele-by-sex interaction",
      if_else(P.Value > 0.05, "MPRA no allele-by-sex interaction", "Allele-by-sex no decision")
    )
  ) %>%
  transmute(
    eid = id,
    term,
    logFC_allele_sex_interaction = logFC,
    AveExpr_allele_sex_interaction = AveExpr,
    t_allele_sex_interaction = t,
    pVal_allele_sex_interaction = P.Value,
    FDR_allele_sex_interaction = FDR,
    B_allele_sex_interaction = B,
    Sig_allele_sex_interaction
  )

interaction_df_nobatch %>%
  left_join(
    allelic_pair_map %>%
      select(eid = vid, A1_allele, A2_allele, oligo_A1, oligo_A2, allelic_pair_status),
    by = "eid"
  ) %>%
  write.csv(
    file = file.path(output_dir, "mpralm", "Sex_Specificity", paste0(prefix, "_mpra_allele_sex_interaction_nobatch.csv")),
    row.names = FALSE
  )

formula_active_sex_nobatch <- as.formula("expr ~ group * Sex + RIN + (1|replicate)")

one_target_active_sex_nobatch <- function(target) {
  tryCatch({
    rd_vector <- t(logRD_mat[target, ]) %>% as.data.frame()

    df <- data.frame(
      expr_target = rd_vector,
      expr_control = neg_ctrl_median,
      check.names = FALSE
    )
    colnames(df) <- c("expr_target", "expr_control")
    df <- merge(df, meta_mat, by.x = "row.names", by.y = "row.names")
    df <- df[!is.na(df$expr_target) & !is.na(df$expr_control), ]

    df_long <- rbind(
      transform(df, expr = expr_target, group = "target"),
      transform(df, expr = expr_control, group = "control")
    )
    df_long$group <- factor(df_long$group, levels = c("control", "target"))
    colnames(df_long)[1] <- "replicate"

    fit <- lmer(formula_active_sex_nobatch, data = df_long)
    s <- summary(fit)$coefficients
    interaction_terms <- rownames(s)[str_detect(rownames(s), "^grouptarget:Sex")]

    if (length(interaction_terms) == 0) {
      return(data.frame(
        target = target,
        term = NA_character_,
        beta = NA_real_,
        p_value = NA_real_,
        stringsAsFactors = FALSE
      ))
    }

    data.frame(
      target = target,
      term = interaction_terms,
      beta = s[interaction_terms, "Estimate"],
      p_value = s[interaction_terms, "Pr(>|t|)"],
      stringsAsFactors = FALSE
    )
  }, error = function(e) {
    data.frame(
      target = target,
      term = NA_character_,
      beta = NA_real_,
      p_value = NA_real_,
      stringsAsFactors = FALSE
    )
  })
}

res_list_nobatch <- mclapply(target_list, one_target_active_sex_nobatch, mc.cores = nc)
active_sex_interaction_nobatch <- bind_rows(res_list_nobatch) %>%
  group_by(term) %>%
  mutate(FDR = p.adjust(p_value, method = "BH")) %>%
  ungroup() %>%
  mutate(
    Sig_active_sex_interaction = if_else(
      FDR < 0.05 & abs(beta) > log2(thre_active),
      "MPRA active-by-sex interaction",
      if_else(p_value > 0.05, "MPRA no active-by-sex interaction", "Active-by-sex no decision")
    )
  ) %>%
  left_join(
    parse_oligo_meta(target_list) %>%
      select(
        target = oligo,
        eid = vid,
        A1_allele,
        A2_allele,
        observed_allele,
        Element,
        parse_status
      ),
    by = "target"
  ) %>%
  transmute(
    target,
    eid,
    Element,
    A1_allele,
    A2_allele,
    observed_allele,
    term,
    logFC_active_sex_interaction = beta,
    pVal_active_sex_interaction = p_value,
    FDR_active_sex_interaction = FDR,
    Sig_active_sex_interaction,
    parse_status
  )

active_sex_interaction_nobatch %>%
  write.csv(
    file = file.path(output_dir, "mpralm", "Sex_Specificity", paste0(prefix, "_mpra_active_sex_interaction_nobatch.csv")),
    row.names = FALSE
  )

sex_interaction_count_summary_nobatch <- bind_rows(
  interaction_df_nobatch %>%
    transmute(
      analysis = "allelic",
      term,
      id = eid,
      significant = Sig_allele_sex_interaction == "MPRA allele-by-sex interaction"
    ),
  active_sex_interaction_nobatch %>%
    transmute(
      analysis = "active",
      term,
      id = target,
      significant = Sig_active_sex_interaction == "MPRA active-by-sex interaction"
    )
) %>%
  group_by(analysis, term) %>%
  summarise(
    num_tested = sum(!is.na(id)),
    num_significant = sum(significant, na.rm = TRUE),
    .groups = "drop"
  )

sex_interaction_count_summary_nobatch %>%
  write.csv(
    file = file.path(output_dir, "mpralm", "Sex_Specificity", paste0(prefix, "_mpra_sex_interaction_count_summary_nobatch.csv")),
    row.names = FALSE
  )

sex_interaction_count_summary %>%
  mutate(model = "with_batch") %>%
  bind_rows(sex_interaction_count_summary_nobatch %>% mutate(model = "without_batch")) %>%
  select(model, analysis, term, num_tested, num_significant) %>%
  write.csv(
    file = file.path(output_dir, "mpralm", "Sex_Specificity", paste0(prefix, "_mpra_sex_interaction_count_summary_batch_sensitivity.csv")),
    row.names = FALSE
  )

#############################################
# 6. Sex-stratified EmVar analysis ##########
#############################################
safe_label <- function(x) {
  gsub("[^A-Za-z0-9]+", "_", x)
}

sex_label_map <- function(x) {
  dplyr::case_when(
    grepl("^[Ff]", x) ~ "Female",
    grepl("^[Mm]", x) ~ "Male",
    TRUE ~ safe_label(x)
  )
}

sex_stratified_emvar <- function(sex_value) {
  sex_label <- sex_label_map(sex_value)
  sample_keep <- rownames(meta_mat)[meta_mat$Sex == sex_value]
  meta_sex <- meta_mat[sample_keep, , drop = FALSE]
  rna_sex <- rna_mat[, sample_keep, drop = FALSE]
  dna_sex <- dna_mat[, sample_keep, drop = FALSE]

  rna_allelic_sex <- allelic_matrix(rna_sex, allelic_pair_map)
  dna_allelic_sex <- allelic_matrix(dna_sex, allelic_pair_map)

  variant_id <- rownames(rna_allelic_sex)
  n_samples <- ncol(rna_sex)
  allelic_predictor <- factor(rep(c("A1", "A2"), each = n_samples), levels = c("A1", "A2"))
  rin_predictor <- rep(meta_sex$RIN, 2)
  batch_predictor <- factor(rep(meta_sex$batch, 2))
  replicates <- rep(colnames(rna_sex), 2)
  design_allelic_sex <- model.matrix(~ allelic_predictor + rin_predictor + batch_predictor)

  colnames(rna_allelic_sex) <- NULL
  colnames(dna_allelic_sex) <- NULL

  mpra_set_sex <- MPRASet(
    DNA = as.matrix(dna_allelic_sex),
    RNA = as.matrix(rna_allelic_sex),
    eid = variant_id
  )

  tr_sex <- mpralm(
    object = mpra_set_sex,
    design = design_allelic_sex,
    aggregate = "none",
    normalize = TRUE,
    block = replicates,
    model_type = "corr_groups"
  )

  mpra_variant <- limma::topTable(tr_sex, coef = 2, number = Inf, sort.by = "none")
  mpra_variant$fdr <- p.adjust(mpra_variant$P.Value, "BH")
  mpra_variant$Sig_allelic <- ifelse(
    (mpra_variant$fdr < 0.05) & (abs(mpra_variant$logFC) > log2(thre_allelic)),
    "MPRA allelic",
    ifelse(mpra_variant$P.Value > 0.05, "MPRA non-allelic", "Allelic no decision")
  )

  colnames(mpra_variant) <- c(
    "logFC_allelic", "AveExpr_allelic", "t_allelic", "pVal_allelic",
    "FDR_allelic", "B_allelic", "fdr_mpralm", "Sig_allelic"
  )

  mpra_variant <- tibble::rownames_to_column(as.data.frame(mpra_variant), var = "eid")

  mpra_variant %>%
    write.csv(
      file = file.path(output_dir, "mpralm", "Sex_Specificity", paste0(prefix, "_", sex_label, "_mpra_variant.csv")),
      row.names = FALSE
    )

  negative_id <- var_meta %>% filter(Class == "negative_control") %>% pull(oligo)
  logRD_mat_sex <- log2(rna_sex / dna_sex)
  neg_ctrl_median <- apply(logRD_mat_sex[negative_id, ], 2, function(x) median(x, na.rm = TRUE))
  target_list <- var_meta %>% filter(Class == "variant") %>% pull(oligo)
  formula_active <- as.formula("expr ~ group + RIN + batch + (1|replicate)")

  one_target <- function(target) {
    tryCatch({
      rd_vector <- t(logRD_mat_sex[target, ]) %>% as.data.frame()

      df <- data.frame(
        expr_target = rd_vector,
        expr_control = neg_ctrl_median,
        check.names = FALSE
      )
      colnames(df) <- c("expr_target", "expr_control")
      df <- merge(df, meta_sex, by.x = "row.names", by.y = "row.names")
      df <- df[!is.na(df$expr_target) & !is.na(df$expr_control), ]

      df_long <- rbind(
        transform(df, expr = expr_target, group = "target"),
        transform(df, expr = expr_control, group = "control")
      )
      df_long$group <- factor(df_long$group, levels = c("control", "target"))
      colnames(df_long)[1] <- "replicate"

      fit <- lmer(formula_active, data = df_long)
      s <- summary(fit)$coefficients

      data.frame(
        target = target,
        beta = s["grouptarget", "Estimate"],
        p_value = s["grouptarget", "Pr(>|t|)"],
        stringsAsFactors = FALSE
      )
    }, error = function(e) {
      data.frame(target = target, beta = NA_real_, p_value = NA_real_, stringsAsFactors = FALSE)
    })
  }

  res_list <- mclapply(target_list, one_target, mc.cores = nc)
  mpra_element <- bind_rows(res_list)
  mpra_element$FDR <- p.adjust(mpra_element$p_value, method = "BH")
  mpra_element$Sig_active <- ifelse(
    (mpra_element$FDR < 0.05) & (mpra_element$beta > log2(thre_active)),
    "Enhancing CRE",
    ifelse(
      (mpra_element$FDR < 0.05) & (mpra_element$beta < log2(1 / thre_active)),
      "Silencing CRE",
      ifelse((mpra_element$p_value > 0.05), "Non-active CRE", "nodecision")
    )
  )
  colnames(mpra_element) <- c("target", "logFC_active", "pVal_active", "FDR_active", "Sig_active")

  mpra_element %>%
    write.csv(
      file = file.path(output_dir, "mpralm", "Sex_Specificity", paste0(prefix, "_", sex_label, "_mpra_element.csv")),
      row.names = FALSE
    )

  mpra_element <- mpra_element %>%
    left_join(
      parse_oligo_meta(mpra_element$target) %>%
        select(
          target = oligo,
          vid,
          A1_allele,
          A2_allele,
          observed_allele,
          Element,
          parse_status
        ),
      by = "target"
    )

  mpra_element_arranged <- merge(
    mpra_element %>% filter(Element == "A1"),
    mpra_element %>% filter(Element == "A2"),
    by = "vid",
    suffixes = c("_A1", "_A2")
  ) %>%
    inner_join(allelic_pair_map %>% select(vid), by = "vid") %>%
    mutate(
      num_active = (Sig_active_A1 == "Enhancing CRE") + (Sig_active_A2 == "Enhancing CRE"),
      num_repressive = (Sig_active_A1 == "Silencing CRE") + (Sig_active_A2 == "Silencing CRE"),
      num_non_active = (Sig_active_A1 == "Non-active CRE") + (Sig_active_A2 == "Non-active CRE"),
      Sig_active_concensus = case_when(
        (num_active >= 1) & (num_repressive == 0) ~ "Enhancing CRE",
        (num_active == 0) & (num_repressive >= 1) ~ "Silencing CRE",
        (num_active >= 1) & (num_repressive >= 1) ~ "Other CRE",
        num_non_active >= 1 ~ "Non-active CRE",
        TRUE ~ "No decision"
      )
    ) %>%
    select(
      vid, target_A1, target_A2,
      A1_allele = A1_allele_A1,
      A2_allele = A2_allele_A1,
      logFC_active_A1, pVal_active_A1, FDR_active_A1, Sig_active_A1,
      logFC_active_A2, pVal_active_A2, FDR_active_A2, Sig_active_A2,
      num_active, num_repressive, num_non_active, Sig_active_concensus
    )

  mpra_element_arranged %>%
    write.csv(
      file = file.path(output_dir, "mpralm", "Sex_Specificity", paste0(prefix, "_", sex_label, "_mpra_element_concensus.csv")),
      row.names = FALSE
    )

  EmVar_summary <- mpra_variant %>%
    dplyr::rename(vid = eid) %>%
    inner_join(mpra_element_arranged, by = "vid") %>%
    left_join(
      allelic_pair_map %>%
        select(vid, oligo_A1, oligo_A2, allelic_pair_status),
      by = "vid"
    ) %>%
    mutate(
      Sex_stratum = sex_value,
      EmVar_rule = case_when(
        Sig_allelic == "MPRA allelic" & Sig_active_concensus == "Enhancing CRE" ~ "allelic_and_enhancing_cre",
        Sig_allelic == "MPRA allelic" & Sig_active_concensus == "Silencing CRE" ~ "allelic_and_silencing_cre",
        Sig_allelic == "MPRA allelic" & Sig_active_concensus == "Other CRE" ~ "allelic_and_mixed_active_state",
        Sig_allelic == "MPRA non-allelic" & Sig_active_concensus == "Non-active CRE" ~ "non_allelic_and_non_active",
        TRUE ~ "insufficient_or_conflicting_evidence"
      ),
      EmVar = case_when(
        EmVar_rule == "allelic_and_enhancing_cre" ~ "Enhancing emVar",
        EmVar_rule == "allelic_and_silencing_cre" ~ "Silencing emVar",
        EmVar_rule == "allelic_and_mixed_active_state" ~ "Other emVar",
        EmVar_rule == "non_allelic_and_non_active" ~ "Non-emVar",
        TRUE ~ "No decision"
      )
    ) %>%
    dplyr::rename(eid = vid) %>%
    select(
      Sex_stratum, eid, oligo_A1, oligo_A2, target_A1, target_A2,
      A1_allele, A2_allele, allelic_pair_status,
      logFC_allelic, pVal_allelic, FDR_allelic, Sig_allelic,
      logFC_active_A1, pVal_active_A1, FDR_active_A1, Sig_active_A1,
      logFC_active_A2, pVal_active_A2, FDR_active_A2, Sig_active_A2,
      num_active, num_repressive, num_non_active, Sig_active_concensus,
      EmVar_rule, EmVar
    )

  EmVar_summary %>%
    write.csv(
      file = file.path(output_dir, "mpralm", "Sex_Specificity", paste0(prefix, "_", sex_label, "_EmVar_summary.csv")),
      row.names = FALSE
    )

  EmVar_summary %>%
    dplyr::count(Sex_stratum, Sig_allelic, Sig_active_concensus, EmVar_rule, EmVar, name = "n") %>%
    write.csv(
      file = file.path(output_dir, "mpralm", "Sex_Specificity", paste0(prefix, "_", sex_label, "_EmVar_decision_trace.csv")),
      row.names = FALSE
    )

  EmVar_summary
}

sex_values <- sort(unique(meta_mat$Sex))
sex_stratified_results <- lapply(sex_values, sex_stratified_emvar)
names(sex_stratified_results) <- safe_label(sex_values)

sex_stratified_emvar_summary <- bind_rows(sex_stratified_results)

sex_stratified_emvar_summary %>%
  write.csv(
    file = file.path(output_dir, "mpralm", "Sex_Specificity", paste0(prefix, "_sex_stratified_EmVar_summary.csv")),
    row.names = FALSE
  )

sex_stratified_emvar_summary %>%
  dplyr::count(Sex_stratum, EmVar, name = "n") %>%
  write.csv(
    file = file.path(output_dir, "mpralm", "Sex_Specificity", paste0(prefix, "_sex_stratified_EmVar_counts.csv")),
    row.names = FALSE
  )

sex_emvar_wide <- sex_stratified_emvar_summary %>%
  mutate(Sex_label = sex_label_map(Sex_stratum)) %>%
  select(Sex_label, eid, Sig_allelic, Sig_active_concensus, EmVar_rule, EmVar) %>%
  tidyr::pivot_wider(
    names_from = Sex_label,
    values_from = c(Sig_allelic, Sig_active_concensus, EmVar_rule, EmVar),
    names_glue = "{.value}_{Sex_label}"
  )

sex_emvar_wide %>%
  write.csv(
    file = file.path(output_dir, "mpralm", "Sex_Specificity", paste0(prefix, "_sex_stratified_EmVar_comparison.csv")),
    row.names = FALSE
  )

emvar_cols <- grep("^EmVar_[^r]", colnames(sex_emvar_wide), value = TRUE)
if (length(emvar_cols) >= 2) {
  sex_emvar_comparison_counts <- sex_emvar_wide %>%
    dplyr::count(
      !!rlang::sym(emvar_cols[1]),
      !!rlang::sym(emvar_cols[2]),
      name = "n"
    )

  sex_emvar_comparison_counts %>%
    write.csv(
      file = file.path(output_dir, "mpralm", "Sex_Specificity", paste0(prefix, "_sex_stratified_EmVar_comparison_counts.csv")),
      row.names = FALSE
    )
}

#############################################
# End #######################################
#############################################
