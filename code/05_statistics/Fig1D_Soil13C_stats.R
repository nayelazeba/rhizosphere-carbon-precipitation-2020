###############################################################################
#  FIGURE 1 PANEL D: Statistical Analysis — Surrounding Soil atom % 13C
#  -------------------------------------------------------------------------
#  Two-way mixed-effects ANOVA testing effects of precipitation treatment
#  (Water), sampling timepoint (Harvest), and their interaction on atom %
#  13C in surrounding rhizosphere soil.
#
#  Statistical analyses performed on 13C-labeled samples only (n = 5 Average,
#  n = 6 Reduced). Unlabeled 12C control samples excluded.
#
#  Plot is included as a random intercept. Response variable is
#  natural-log-transformed (better normality vs original scale).
#  Satterthwaite's method used for denominator degrees of freedom (lmerTest).
#  When interaction is non-significant (p > 0.05), main effects examined
#  using estimated marginal means (emmeans) with Bonferroni correction.
#
#  Key results:
#    Water:          F1,9 = 4.12, p = 0.073
#    Harvest:        p = 0.585
#    Water x Harvest: p = 0.218
#
#  Requires: soil_2020 from Fig1D_Soil13C.R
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

soil_2020 <- soil_2020 %>%
  mutate(
    Treatment = factor(Treatment),
    Harvest   = factor(Harvest),
    Plot      = factor(Plot)
  )

# Log-transform response variable
soil_2020$atm_pct_13C_log <- log(soil_2020$atm_pct_13C)

###############################################################################
# SECTION 2: FIT MIXED MODELS AND CHECK ASSUMPTIONS
###############################################################################

m_orig <- lmer(atm_pct_13C ~ Treatment * Harvest + (1 | Plot),
               data = soil_2020)
m_log  <- lmer(atm_pct_13C_log ~ Treatment * Harvest + (1 | Plot),
               data = soil_2020)

# Normality of residuals
shap_orig <- shapiro.test(residuals(m_orig))
shap_log  <- shapiro.test(residuals(m_log))
cat("Normality (original): p =", round(shap_orig$p.value, 4), "\n")
cat("Normality (log):      p =", round(shap_log$p.value,  4), "\n")

# Homogeneity of variance
lev_orig <- leveneTest(atm_pct_13C ~ Treatment * Harvest, data = soil_2020)
lev_log  <- leveneTest(atm_pct_13C_log ~ Treatment * Harvest, data = soil_2020)
cat("Levene's (original):  p =", round(lev_orig[["Pr(>F)"]][1], 4), "\n")
cat("Levene's (log):       p =", round(lev_log[["Pr(>F)"]][1],  4), "\n\n")

# Select scale using automated criterion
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

final_model <- if (use_log) m_log else m_orig

###############################################################################
# SECTION 3: ANOVA TABLE
###############################################################################

anova_tbl <- anova(final_model, type = 3)
print(anova_tbl)

###############################################################################
# SECTION 4: MAIN EFFECTS
#  Interaction not significant (p = 0.218) — examine main effects with
#  Bonferroni correction via emmeans.
###############################################################################

interaction_p <- anova_tbl["Treatment:Harvest", "Pr(>F)"]

if (!is.na(interaction_p) && interaction_p < 0.05) {
  cat("\nSignificant interaction — comparing treatments at each harvest:\n\n")
  emm <- emmeans(final_model, ~ Treatment | Harvest)
  cat("Differences on log scale:\n")
  print(pairs(emm, adjust = "bonferroni"))
  cat("\nBack-transformed means (original scale):\n")
  print(emmeans(final_model, ~ Treatment * Harvest, type = "response"))
} else {
  cat("\nNo significant interaction — examining main effects:\n\n")
  emm_treat <- emmeans(final_model, ~ Treatment)
  emm_harv  <- emmeans(final_model, ~ Harvest)
  cat("Treatment effect:\n")
  print(pairs(emm_treat, adjust = "bonferroni"))
  cat("\nHarvest effect:\n")
  print(pairs(emm_harv, adjust = "bonferroni"))
}

###############################################################################
# SECTION 5: DESCRIPTIVE STATISTICS
###############################################################################

cat("\n=== Descriptive statistics (original scale) ===\n")
soil_2020 %>%
  group_by(Treatment, Harvest) %>%
  summarise(
    n    = n(),
    mean = round(mean(atm_pct_13C, na.rm = TRUE), 4),
    sd   = round(sd(atm_pct_13C,   na.rm = TRUE), 4),
    .groups = "drop"
  ) %>%
  print()
