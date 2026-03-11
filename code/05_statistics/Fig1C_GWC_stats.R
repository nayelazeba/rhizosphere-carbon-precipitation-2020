###############################################################################
#  GWC STATISTICS — Mixed Two-Way ANOVA
#  -------------------------------------------------------------------------
#  Tests effects of Water treatment, Harvest timepoint, and their interaction
#  on gravimetric water content (GWC) using a linear mixed-effects model with
#  Plot nested within Water as a random effect.
#
#  Model selection: original vs. log-transformed GWC based on normality of
#  residuals (Shapiro-Wilk), with Levene's test used as a tiebreaker for
#  homogeneity of variance.
#
#  Post-hoc comparisons use emmeans with Bonferroni correction.
#  Values reported in manuscript text and Methods.
#
#  Input:  ./data/GWC_long.txt
#  Run after Fig1C_GWC.R, or re-run data loading section below independently.
#
#  DATA FILES: Download from Zenodo [DOI] and place in a /data folder at the
#  repo root, or update the file paths below to match your local structure.
#  See README.md for full instructions.
###############################################################################

library(tidyverse)
library(car)       # Levene's test
library(emmeans)
library(lme4)
library(lmerTest)  # Satterthwaite p-values for fixed effects

###############################################################################
# SECTION 1: LOAD AND PREPARE DATA
#  (can be skipped if running immediately after Fig1C_GWC.R)
###############################################################################

gwc <- read.table("./data/GWC_long.txt", sep = "\t", header = TRUE, row.names = 1)

gwc_2020 <- gwc %>%
  filter(Labeling == "L4") %>%
  filter(!is.na(GWC)) %>%
  mutate(
    Water = case_when(
      Water == "half" ~ "Reduced",
      Water == "full" ~ "Average",
      TRUE ~ Water
    ),
    Harvest = case_when(
      Harvest == "T0" ~ "Mar 12",
      Harvest == "T1" ~ "Apr 13",
      TRUE ~ Harvest
    )
  ) %>%
  mutate(
    Water   = factor(Water),
    Harvest = factor(Harvest, levels = c("Mar 12", "Apr 13")),
    Plot    = factor(Plot)
  )

###############################################################################
# SECTION 2: FIT MIXED MODELS (ORIGINAL AND LOG SCALE)
#  Random effect: Plot nested within Water (Water:Plot) accounts for
#  repeated sampling of the same plots across timepoints.
###############################################################################

gwc_2020$GWC_log <- log(gwc_2020$GWC)

m_orig <- lmer(GWC     ~ Water * Harvest + (1 | Water:Plot), data = gwc_2020)
m_log  <- lmer(GWC_log ~ Water * Harvest + (1 | Water:Plot), data = gwc_2020)

###############################################################################
# SECTION 3: ASSUMPTION CHECKS
#  Normality: Shapiro-Wilk on model residuals
#  Homogeneity of variance: Levene's test on fixed-effect cells
###############################################################################

shap_orig <- shapiro.test(residuals(m_orig))
shap_log  <- shapiro.test(residuals(m_log))
cat("Normality (Shapiro-Wilk) — original scale: p =", round(shap_orig$p.value, 4), "\n")
cat("Normality (Shapiro-Wilk) — log scale:      p =", round(shap_log$p.value,  4), "\n")

lev_orig <- leveneTest(GWC     ~ Water * Harvest, data = gwc_2020)
lev_log  <- leveneTest(GWC_log ~ Water * Harvest, data = gwc_2020)
cat("Levene's test — original scale: p =", round(lev_orig[["Pr(>F)"]][1], 4), "\n")
cat("Levene's test — log scale:      p =", round(lev_log[["Pr(>F)"]][1],  4), "\n\n")

###############################################################################
# SECTION 4: MODEL SELECTION
#  Priority: normality first, variance homogeneity as tiebreaker.
#  Log transformation selected if it improves normality (p > 0.05).
###############################################################################

if (shap_log$p.value > shap_orig$p.value & shap_log$p.value > 0.05) {
  use_log <- TRUE
  cat("-> Using LOG-TRANSFORMED data (better normality)\n\n")
} else if (shap_orig$p.value > 0.05) {
  use_log <- FALSE
  cat("-> Using ORIGINAL data (assumptions adequate)\n\n")
} else if (lev_log[["Pr(>F)"]][1] > lev_orig[["Pr(>F)"]][1]) {
  use_log <- TRUE
  cat("-> Using LOG-TRANSFORMED data (improves variance homogeneity)\n\n")
} else {
  use_log <- TRUE
  cat("-> Using LOG-TRANSFORMED data (default when both normality tests are poor)\n\n")
}

final_model  <- if (use_log) m_log  else m_orig
response_var <- if (use_log) "GWC_log" else "GWC"

###############################################################################
# SECTION 5: ANOVA TABLE AND POST-HOC COMPARISONS
###############################################################################

cat("=== ANOVA TABLE (Type III, Satterthwaite df) ===\n")
anova_tbl <- anova(final_model, type = 3)
print(anova_tbl)

cat("\nResidual normality check on final model:\n")
print(shapiro.test(residuals(final_model)))

interaction_p <- anova_tbl["Water:Harvest", "Pr(>F)"]

# Post-hoc comparisons (Bonferroni corrected)
if (!is.na(interaction_p) && interaction_p < 0.05) {
  cat("\nSignificant interaction — comparing Water treatments at each Harvest timepoint:\n\n")
  emm <- emmeans(final_model, ~ Water | Harvest)

  if (use_log) {
    cat("Pairwise differences (log scale):\n")
    print(pairs(emm, adjust = "bonferroni"))
    cat("\nRatios (back-transformed to original scale):\n")
    print(pairs(emm, type = "response", adjust = "bonferroni"))
    cat("\nEstimated marginal means (back-transformed):\n")
    print(emmeans(final_model, ~ Water * Harvest, type = "response"))
  } else {
    print(pairs(emm, adjust = "bonferroni"))
    cat("\nEstimated marginal means:\n")
    print(emmeans(final_model, ~ Water * Harvest))
  }

} else {
  cat("\nNo significant interaction — examining main effects:\n\n")
  emm_water   <- emmeans(final_model, ~ Water)
  emm_harvest <- emmeans(final_model, ~ Harvest)

  if (use_log) {
    cat("Water main effect (log scale):\n")
    print(pairs(emm_water, adjust = "bonferroni"))
    cat("\nBack-transformed Water means:\n")
    print(emmeans(final_model, ~ Water, type = "response"))

    cat("\nHarvest main effect (log scale):\n")
    print(pairs(emm_harvest, adjust = "bonferroni"))
    cat("\nBack-transformed Harvest means:\n")
    print(emmeans(final_model, ~ Harvest, type = "response"))
  } else {
    cat("Water main effect:\n")
    print(pairs(emm_water, adjust = "bonferroni"))
    cat("\nHarvest main effect:\n")
    print(pairs(emm_harvest, adjust = "bonferroni"))
  }
}

###############################################################################
# SECTION 6: DESCRIPTIVE STATISTICS (original scale)
###############################################################################

cat("\n=== DESCRIPTIVE STATISTICS (original scale) ===\n")
gwc_2020 %>%
  group_by(Water, Harvest) %>%
  summarise(
    n    = n(),
    mean = round(mean(GWC), 4),
    sd   = round(sd(GWC),   4),
    .groups = "drop"
  ) %>%
  print()
