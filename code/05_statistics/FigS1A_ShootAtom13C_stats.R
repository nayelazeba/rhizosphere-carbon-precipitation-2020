###############################################################################
#  FIGURE S1 PANEL A: Statistical Analysis — Atom % 13C in Aboveground Biomass
#  -------------------------------------------------------------------------
#  Two-way mixed-effects ANOVA testing effects of precipitation treatment
#  (Treatment), sampling timepoint (Harvest), and their interaction on
#  atom % 13C in aboveground biomass.
#
#  Statistical analyses performed on 13C-labeled samples only
#  (Average: n = 5, Reduced: n = 6). Unlabeled 12C controls excluded.
#
#  Plot is included as a random intercept. Response variable is
#  natural-log-transformed (better normality vs original scale).
#  Satterthwaite's method used for denominator degrees of freedom (lmerTest).
#  When interaction is non-significant (p > 0.05), main effects examined
#  using estimated marginal means (emmeans) with Bonferroni correction.
#
#  Key results:
#    Treatment (Water):    F1,9 = 4.21, p = 0.070
#    Harvest (Time):       p < 0.001
#    Treatment x Harvest:  p = 0.564
#
#  Requires: shoot_13c from FigS1A_ShootAtom13C.R
#
#  References:
#    Kuznetsova A et al. (2017). lmerTest. J Stat Softw 82.
#    Lenth RV (2025). emmeans R package.
#    Fox J & Weisberg S (2019). car. Sage.
###############################################################################

library(tidyverse)
library(lmerTest)
library(emmeans)
library(car)

###############################################################################
# SECTION 1: PREPARE DATA
###############################################################################

shoot_13c$atm_pct_13C_log <- log(shoot_13c$atm_pct_13C)

###############################################################################
# SECTION 2: FIT MIXED MODELS AND CHECK ASSUMPTIONS
###############################################################################

m_orig <- lmer(atm_pct_13C     ~ Treatment * Harvest + (1 | Plot), data = shoot_13c)
m_log  <- lmer(atm_pct_13C_log ~ Treatment * Harvest + (1 | Plot), data = shoot_13c)

# Normality of residuals
shap_orig <- shapiro.test(residuals(m_orig))
shap_log  <- shapiro.test(residuals(m_log))
cat("Shapiro-Wilk - original: p =", round(shap_orig$p.value, 4),
    "| log: p =",                    round(shap_log$p.value,  4), "\n")

# Homogeneity of variance
lev_orig <- leveneTest(atm_pct_13C     ~ Treatment * Harvest, data = shoot_13c)
lev_log  <- leveneTest(atm_pct_13C_log ~ Treatment * Harvest, data = shoot_13c)
cat("Levene's - original: p =", round(lev_orig[["Pr(>F)"]][1], 4),
    "| log: p =",                round(lev_log[["Pr(>F)"]][1],  4), "\n\n")

# Select scale using automated criterion
if (shap_log$p.value > shap_orig$p.value && shap_log$p.value > 0.05) {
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
  cat("-> Using LOG-TRANSFORMED data (default for isotope data with poor normality)\n\n")
}

final_model <- if (use_log) m_log else m_orig

###############################################################################
# SECTION 3: ANOVA TABLE
###############################################################################

anova_tbl     <- anova(final_model, type = 3)
interaction_p <- anova_tbl["Treatment:Harvest", "Pr(>F)"]
print(anova_tbl)

###############################################################################
# SECTION 4: POST-HOC COMPARISONS
###############################################################################

if (!is.na(interaction_p) && interaction_p < 0.05) {
  cat("\nSignificant interaction - comparing treatments within each harvest:\n\n")
  emm <- emmeans(final_model, ~ Treatment | Harvest)

  if (use_log) {
    cat("Pairwise contrasts (log scale):\n")
    print(pairs(emm, adjust = "bonferroni"))
    cat("\nBack-transformed ratios (original scale):\n")
    print(pairs(emm, type = "response", adjust = "bonferroni"))
    cat("\nEstimated means (back-transformed):\n")
    print(emmeans(final_model, ~ Treatment * Harvest, type = "response"))
  } else {
    print(pairs(emm, adjust = "bonferroni"))
    cat("\nEstimated means:\n")
    print(emmeans(final_model, ~ Treatment * Harvest))
  }
} else {
  cat("\nNo significant interaction - testing main effects:\n\n")
  cat("Treatment effect:\n")
  print(pairs(emmeans(final_model, ~ Treatment), adjust = "bonferroni"))
  cat("\nHarvest effect:\n")
  print(pairs(emmeans(final_model, ~ Harvest), adjust = "bonferroni"))
}

###############################################################################
# SECTION 5: DESCRIPTIVE STATISTICS
###############################################################################

cat("\n=== Descriptive statistics (original scale) ===\n")
shoot_13c %>%
  group_by(Treatment, Harvest) %>%
  summarise(
    n    = n(),
    mean = round(mean(atm_pct_13C, na.rm = TRUE), 4),
    sd   = round(sd(atm_pct_13C,   na.rm = TRUE), 4),
    .groups = "drop"
  ) %>%
  print()
