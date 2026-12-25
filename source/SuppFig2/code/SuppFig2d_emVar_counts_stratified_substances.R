suppressPackageStartupMessages({
  library(ggplot2);library(dplyr);library(tidyr);library(stringr);library(forcats)
  library(scales)
})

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
if (is.na(script_path) || script_path == "") script_path <- file.path(getwd(), "SuppFig2d_emVar_counts_stratified_substances.R")
fig_dir <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
table_dir <- file.path(fig_dir, "tables")
plot_dir <- file.path(fig_dir, "plots")

emvar_summary <- read.csv(file.path(table_dir, "SuppFig2d_pooling_scheme_3_EmVar_summary.csv"), check.names = FALSE)
emvar_summary <- emvar_summary %>%
  mutate(
    alcohol = str_detect(eid, "alcohol"),
    smoking = str_detect(eid, "smoking"),
    cannabis = str_detect(eid, "cannabis")
  ) %>%
  filter(!EmVar %in% c("Non-emVar", "No decision"))

summary_long <- emvar_summary %>%
  pivot_longer(
    cols = c(alcohol, smoking, cannabis),
    names_to = "substance",
    values_to = "present"
  ) %>%
  filter(present == TRUE)

summary_long$substance <- factor(summary_long$substance, levels = c("alcohol", "smoking", "cannabis"))
summary_long$EmVar <- factor(summary_long$EmVar, levels = c("Other emVar", "Enhancing emVar", "Silencing emVar"))

emvar_colors <- c(
  "Enhancing emVar" = "#b724cc",
  "Silencing emVar" = "#2fbdba",
  "Other emVar" = "#ad4914"
)

counts <- summary_long %>%
  group_by(substance, EmVar) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(substance) %>%
  mutate(prop = n / sum(n))

write.csv(counts, file.path(table_dir, "SuppFig2d_emVar_counts_stratified_substances.regenerated.csv"), row.names = FALSE)

pdf(file.path(plot_dir, "SuppFig2d_emVar_counts_stratified_substances.regenerated.pdf"), height = 8, width = 12)
ggplot(counts, aes(x = substance, y = n, fill = EmVar)) +
  geom_col(color = "black", linewidth = 0.2) +
  scale_fill_manual(values = emvar_colors) +
  theme_classic(base_size = 14) +
  labs(
    x = "Substance",
    y = "Number of emVars",
    fill = "emVar class",
    title = "Counts of emVar types by substance"
  )
dev.off()
