###############################################################################
#  FIGURE 3 PANELS C & D: Total Bacterial and Fungal PLFA Biomass
#  -------------------------------------------------------------------------
#  Two boxplots of total bacterial (Panel C) and fungal (Panel D) PLFA
#  biomass (pmol/g soil) under Average and Reduced precipitation treatments
#  at T0 (March 12) and T1 (April 13), 2020.
#
#  Bacterial PLFA = gram_neg + gram_pos + Anaerobe + Actinomycetes
#  Fungal PLFA    = AM_fungi + Fungi
#
#  Statistical analysis: two-way mixed-effects ANOVA with Plot as random
#  intercept (lmerTest). Model selection between original and log-transformed
#  response based on Shapiro-Wilk normality, with Levene's test as tiebreaker.
#  Six samples with zero fungal PLFA handled by adding a small constant
#  (half of minimum non-zero value) prior to log transformation.
#
#  Key results:
#    Bacteria: P_water = 0.759, P_time = 0.059, P_water x time = 0.910
#    Fungi:    P_water = 0.698, P_time = 0.383, P_water x time = 0.661
#
#  Inputs:  ./data/250904_CAT_processed.csv
#           ./data/PLFA_sample_sheet_Sep2025.xlsx
#  Output:  ./figures/Fig3C_PLFA_Bacteria.svg
#           ./figures/Fig3D_PLFA_Fungi.svg
#
#  DATA FILES: Download from Zenodo [DOI] and place in a /data folder at the
#  repo root, or update the file paths below to match your local structure.
#  See README.md for full instructions.
###############################################################################

library(tidyverse)
library(readxl)
library(lmerTest)
library(emmeans)
library(car)

###############################################################################
# SECTION 1: LOAD AND PREPARE DATA
###############################################################################

plfa_data   <- read.csv("./data/250904_CAT_processed.csv")
sample_info <- read_excel("./data/PLFA_sample_sheet_Sep2025.xlsx")

data_combined <- plfa_data %>%
  left_join(sample_info, by = c("sample" = "sampleID")) %>%
  mutate(
    water = case_when(
      water == "Half" ~ "Reduced",
      water == "Full" ~ "Average",
      TRUE ~ water
    ),
    harvest = case_when(
      harvest == "T0" ~ "Mar 12",
      harvest == "T1" ~ "Apr 13",
      TRUE ~ harvest
    ),
    water   = factor(water),
    harvest = factor(harvest, levels = c("Mar 12", "Apr 13")),
    plot    = factor(plot)
  ) %>%
  mutate(
    total_bacteria = gram_neg + gram_pos + Anaerobe + Actinomycetes,
    total_fungi    = AM_fungi + Fungi
  )

###############################################################################
# SECTION 2: SHARED BOXPLOT FUNCTION
#  p_water, p_time, p_interaction: p-values for annotation (run stats first)
###############################################################################

plfa_boxplot <- function(data, y_var, y_label, y_max,
                         p_water, p_time, p_interaction) {
  ggplot(data, aes(x = harvest, y = .data[[y_var]], fill = water)) +
    geom_boxplot(
      position      = position_dodge(width = 0.8),
      alpha         = 0.7,
      outlier.shape = 21,
      outlier.size  = 2,
      outlier.fill  = "black",
      outlier.color = "black"
    ) +
    geom_point(
      position = position_dodge(width = 0.8),
      color    = "black",
      size     = 2,
      alpha    = 0.8
    ) +

    # P-value annotations
    annotate("text", x = 0.6, y = y_max * 0.97,
             label = paste0("P[water] == ", p_water), parse = TRUE,
             size = 3.5, fontface = "bold", hjust = 0) +
    annotate("text", x = 0.6, y = y_max * 0.90,
             label = paste0("P[time] == ", p_time), parse = TRUE,
             size = 3.5, fontface = "bold", hjust = 0) +
    annotate("text", x = 0.6, y = y_max * 0.83,
             label = paste0("P[water %*% time] == ", p_interaction),
             parse = TRUE, size = 3.5, fontface = "italic", hjust = 0) +

    scale_fill_viridis_d(name = "Water") +
    labs(x = "Timepoint", y = y_label) +
    coord_cartesian(ylim = c(0, y_max)) +
    theme_gray() +
    theme(
      axis.title      = element_text(size = 11, face = "bold"),
      axis.text       = element_text(size = 10),
      legend.position = "none"
    )
}

###############################################################################
# SECTION 3: SHARED MIXED ANOVA FUNCTION
#  log_constant: added before log transformation to handle zeros (fungi only).
#                Set to 0 for bacteria (no zeros present).
###############################################################################

run_plfa_anova <- function(data, response_var, log_constant = 0) {

  log_var      <- paste0(response_var, "_log")
  data[[log_var]] <- log(data[[response_var]] + log_constant)

  formula_orig <- as.formula(paste(response_var, "~ water * harvest + (1 | plot)"))
  formula_log  <- as.formula(paste(log_var,      "~ water * harvest + (1 | plot)"))

  m_orig <- lmer(formula_orig, data = data)
  m_log  <- lmer(formula_log,  data = data)

  shap_orig <- shapiro.test(residuals(m_orig))
  shap_log  <- shapiro.test(residuals(m_log))
  cat("Normality (original): p =", round(shap_orig$p.value, 4), "\n")
  cat("Normality (log):      p =", round(shap_log$p.value,  4), "\n")

  lev_orig <- leveneTest(as.formula(paste(response_var, "~ water * harvest")), data = data)
  lev_log  <- leveneTest(as.formula(paste(log_var,      "~ water * harvest")), data = data)
  cat("Levene's (original):  p =", round(lev_orig[["Pr(>F)"]][1], 4), "\n")
  cat("Levene's (log):       p =", round(lev_log[["Pr(>F)"]][1],  4), "\n\n")

  if (shap_log$p.value > shap_orig$p.value & shap_log$p.value > 0.05) {
    use_log <- TRUE
    cat("-> Using LOG-TRANSFORMED data (better normality)\n\n")
  } else if (shap_orig$p.value > 0.05) {
    use_log <- FALSE
    cat("-> Using ORIGINAL data (assumptions adequate)\n\n")
  } else if (lev_log[["Pr(>F)"]][1] > lev_orig[["Pr(>F)"]][1]) {
    use_log <- TRUE
    cat("-> Using LOG-TRANSFORMED data (better variance homogeneity)\n\n")
  } else {
    use_log <- TRUE
    cat("-> Using LOG-TRANSFORMED data (default when both normality tests poor)\n\n")
  }

  final_model <- if (use_log) m_log else m_orig

  cat("=== ANOVA TABLE (Type III, Satterthwaite df) ===\n")
  anova_tbl <- anova(final_model, type = 3)
  print(anova_tbl)

  interaction_p <- anova_tbl["water:harvest", "Pr(>F)"]

  if (!is.na(interaction_p) && interaction_p < 0.05) {
    cat("\nSignificant interaction — comparing treatments at each harvest:\n\n")
    emm <- emmeans(final_model, ~ water | harvest)
    if (use_log) {
      cat("Pairwise differences (log scale):\n")
      print(pairs(emm, adjust = "bonferroni"))
      cat("\nRatios (back-transformed):\n")
      print(pairs(emm, type = "response", adjust = "bonferroni"))
      cat("\nEstimated marginal means (back-transformed):\n")
      print(emmeans(final_model, ~ water * harvest, type = "response"))
    } else {
      print(pairs(emm, adjust = "bonferroni"))
      print(emmeans(final_model, ~ water * harvest))
    }
  } else {
    cat("\nNo significant interaction — testing main effects:\n\n")
    emm_water   <- emmeans(final_model, ~ water)
    emm_harvest <- emmeans(final_model, ~ harvest)
    if (use_log) {
      cat("Water main effect (log scale):\n")
      print(pairs(emm_water, adjust = "bonferroni"))
      cat("\nBack-transformed Water means:\n")
      print(emmeans(final_model, ~ water, type = "response"))
      cat("\nHarvest main effect (log scale):\n")
      print(pairs(emm_harvest, adjust = "bonferroni"))
      cat("\nBack-transformed Harvest means:\n")
      print(emmeans(final_model, ~ harvest, type = "response"))
    } else {
      cat("Water main effect:\n")
      print(pairs(emm_water, adjust = "bonferroni"))
      cat("\nHarvest main effect:\n")
      print(pairs(emm_harvest, adjust = "bonferroni"))
    }
  }

  cat("\n=== DESCRIPTIVE STATISTICS (original scale) ===\n")
  data %>%
    group_by(water, harvest) %>%
    summarise(
      n    = n(),
      mean = round(mean(.data[[response_var]], na.rm = TRUE), 1),
      sd   = round(sd(.data[[response_var]],   na.rm = TRUE), 1),
      .groups = "drop"
    ) %>%
    print()

  # Return ANOVA table for figure annotation
  invisible(anova_tbl)
}

###############################################################################
# SECTION 4: BACTERIA — STATS THEN FIGURE (PANEL C)
###############################################################################

cat("=== TOTAL BACTERIAL PLFA (Fig. 3C) ===\n")
anova_bact <- run_plfa_anova(data_combined, "total_bacteria", log_constant = 0)

p_bacteria <- plfa_boxplot(
  data_combined, "total_bacteria",
  "Total Bacterial PLFA (pmol/g soil)",
  y_max         = 150000,
  p_water       = round(anova_bact["water",         "Pr(>F)"], 3),
  p_time        = round(anova_bact["harvest",        "Pr(>F)"], 3),
  p_interaction = round(anova_bact["water:harvest",  "Pr(>F)"], 3)
)

ggsave("./figures/Fig3C_PLFA_Bacteria.svg", p_bacteria,
       width = 3, height = 3, device = "svg")
cat("Saved: ./figures/Fig3C_PLFA_Bacteria.svg\n")

###############################################################################
# SECTION 5: FUNGI — STATS THEN FIGURE (PANEL D)
#  Six samples with zero fungal PLFA — log constant added before transformation.
###############################################################################

cat("\n=== TOTAL FUNGAL PLFA (Fig. 3D) ===\n")

min_nonzero  <- min(data_combined$total_fungi[data_combined$total_fungi > 0])
log_constant <- min_nonzero / 2
cat("Zeros in total_fungi:", sum(data_combined$total_fungi == 0), "\n")
cat("Log constant applied:", round(log_constant, 4),
    "(half of minimum non-zero value)\n\n")

anova_fung <- run_plfa_anova(data_combined, "total_fungi",
                             log_constant = log_constant)

p_fungi <- plfa_boxplot(
  data_combined, "total_fungi",
  "Total Fungal PLFA (pmol/g soil)",
  y_max         = 20000,
  p_water       = round(anova_fung["water",        "Pr(>F)"], 3),
  p_time        = round(anova_fung["harvest",       "Pr(>F)"], 3),
  p_interaction = round(anova_fung["water:harvest", "Pr(>F)"], 3)
)

ggsave("./figures/Fig3D_PLFA_Fungi.svg", p_fungi,
       width = 3, height = 3, device = "svg")
cat("Saved: ./figures/Fig3D_PLFA_Fungi.svg\n")
