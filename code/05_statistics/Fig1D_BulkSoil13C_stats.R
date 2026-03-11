###############################################################################
#  BULK SOIL 13C STATISTICS — Mixed Two-Way ANOVA
#  -------------------------------------------------------------------------
#  Tests effects of Water treatment, Harvest timepoint, and their interaction
#  on bulk rhizosphere soil atom % 13C using a linear mixed-effects model.
#  Only 13C-labeled samples are included (unlabeled 12C controls excluded).
#
#  Random effect: Plot — accounts for repeated sampling of the same plots
#  across timepoints. Plot IDs are unique across treatments.
#
#  Model selection: original vs. log-transformed response based on normality
#  of residuals (Shapiro-Wilk), with Levene's test as tiebreaker.
#
#  Post-hoc comparisons use emmeans with Bonferroni correction.
#  Values reported in manuscript text and Methods.
#
#  Input:  ./data/rhizo_influ_soil_irms.txt
#  Run after Fig1D_BulkSoil13C.R, or re-run data loading section independently.
#
#  DATA FILES: Download from Zenodo [DOI] and place in a /data folder at the
#  repo root, or update the file paths below to match your local structure.
#  See README.md for full instructions.
###############################################################################

library(tidyverse)
library(car)
library(emmeans)
library(lme4)
library(lmerTest)

###############################################################################
# SECTION 1: LOAD AND PREPARE DATA
#  (can be skipped if running immediately after Fig1D_BulkSoil13C.R)
###############################################################################

bulk_soil <- read.table("./data/rhizo_influ_soil_irms.txt",
                        sep = "\t", header = TRUE, row.names = 1)

# 13C labeled samples only — unlabeled controls excluded from statistical analysis
soil_2020 <- bulk_soil %>%
  filter(Labeling == "L4", Isotope == "C13") %>%
  mutate(
    Treatment = case_when(
      Treatment == "H" ~ "Reduced",
      Treatment == "F" ~ "Average",
      TRUE ~ Treatment
    ),
    Harvest = case_when(
      Harvest == "T0" ~ "Mar 12",
      Harvest == "T1" ~ "Apr 13",
      TRUE ~ Harvest
    )
  ) %>%
  mutate(
    Treatment = factor(Treatment),
    Harvest   = factor(Harvest, levels = c("Mar 12", "Apr 13")),
    Plot      = factor(Plot)
  )

soil_2020$atm_pct_13C_log <- log(soil_2020$atm_pct_13C)

###############################################################################
# SECTION 2: FIT MIXED MODELS (ORIGINAL AND LOG SCALE)
#  Random effect: Plot — unique per physical plot, accounts for
#  repeated sampling across timepoints.
###############################################################################

m_orig <- lmer(atm_pct_13C     ~ Treatment * Harvest + (1 | Plot), data = soil_2020)
m_log  <- lmer(atm_pct_13C_log ~ Treatment * Harvest + (1 | Plot), data = soil_2020)

###############################################################################
# SECTION 3: ASSUMPTION CHECKS
###############################################################################

shap_orig <- shapiro.test(residuals(m_orig))
shap_log  <- shapiro.test(residuals(m_log))
cat("Normality (Shapiro-Wilk) — original scale: p =", round(shap_orig$p.value, 4), "\n")
cat("Normality (Shapiro-Wilk) — log scale:      p =", round(shap_log$p.value,  4), "\n")

lev_orig <- leveneTest(atm_pct_13C     ~ Treatment * Harvest, data = soil_2020)
lev_log  <- leveneTest(atm_pct_13C_log ~ Treatment * Harvest, data = soil_2020)
cat("Levene's test — original scale: p =", round(lev_orig[["Pr(>F)"]][1], 4), "\n")
cat("Levene's test — log scale:      p =", round(lev_log[["Pr(>F)"]][1],  4), "\n\n")

###############################################################################
# SECTION 4: MODEL SELECTION
###############################################################################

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
  cat("-> Using LOG-TRANSFORMED data (default when both normality tests are poor)\n\n")
}

final_model  <- if (use_log) m_log  else m_orig
response_var <- if (use_log) "atm_pct_13C_log" else "atm_pct_13C"

###############################################################################
# SECTION 5: ANOVA TABLE AND POST-HOC COMPARISONS
###############################################################################

cat("=== ANOVA TABLE (Type III, Satterthwaite df) ===\n")
anova_tbl <- anova(final_model, type = 3)
print(anova_tbl)

cat("\nResidual normality check on final model:\n")
print(shapiro.test(residuals(final_model)))

interaction_p <- anova_tbl["Treatment:Harvest", "Pr(>F)"]

if (!is.na(interaction_p) && interaction_p < 0.05) {
  cat("\nSignificant interaction — comparing treatments at each harvest timepoint:\n\n")
  emm <- emmeans(final_model, ~ Treatment | Harvest)

  if (use_log) {
    cat("Pairwise differences (log scale):\n")
    print(pairs(emm, adjust = "bonferroni"))
    cat("\nRatios (back-transformed to original scale):\n")
    print(pairs(emm, type = "response", adjust = "bonferroni"))
    cat("\nEstimated marginal means (back-transformed):\n")
    print(emmeans(final_model, ~ Treatment * Harvest, type = "response"))
  } else {
    print(pairs(emm, adjust = "bonferroni"))
    cat("\nEstimated marginal means:\n")
    print(emmeans(final_model, ~ Treatment * Harvest))
  }

} else {
  cat("\nNo significant interaction — testing main effects:\n\n")
  emm_treat <- emmeans(final_model, ~ Treatment)
  emm_harv  <- emmeans(final_model, ~ Harvest)

  if (use_log) {
    cat("Treatment main effect (log scale):\n")
    print(pairs(emm_treat, adjust = "bonferroni"))
    cat("\nBack-transformed Treatment means:\n")
    print(emmeans(final_model, ~ Treatment, type = "response"))

    cat("\nHarvest main effect (log scale):\n")
    print(pairs(emm_harv, adjust = "bonferroni"))
    cat("\nBack-transformed Harvest means:\n")
    print(emmeans(final_model, ~ Harvest, type = "response"))
  } else {
    cat("Treatment main effect:\n")
    print(pairs(emm_treat, adjust = "bonferroni"))
    cat("\nHarvest main effect:\n")
    print(pairs(emm_harv, adjust = "bonferroni"))
  }
}

###############################################################################
# SECTION 6: DESCRIPTIVE STATISTICS (original scale)
###############################################################################

cat("\n=== DESCRIPTIVE STATISTICS (original scale) ===\n")
soil_2020 %>%
  group_by(Treatment, Harvest) %>%
  summarise(
    n    = n(),
    mean = round(mean(atm_pct_13C, na.rm = TRUE), 4),
    sd   = round(sd(atm_pct_13C,   na.rm = TRUE), 4),
    .groups = "drop"
  ) %>%
  print()
