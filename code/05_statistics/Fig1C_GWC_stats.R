###############################################################################
#  FIGURE 1 PANEL C: Statistical Analysis — Gravimetric Water Content
#  -------------------------------------------------------------------------
#  Two-way mixed-effects ANOVA testing effects of precipitation treatment
#  (Water), sampling timepoint (Harvest), and their interaction on gravimetric
#  water content (GWC).
#
#  Plot is included as a random intercept. Response variable is
#  natural-log-transformed (better normality vs original scale).
#  Satterthwaite's method used for denominator degrees of freedom (lmerTest).
#  Post-hoc comparisons use Bonferroni correction via emmeans.
#
#  Key results:
#    Water x Harvest interaction: F1,17.8 = 28.23, p < 0.001
#    Post-hoc Mar 12: ns (p = 0.887)
#    Post-hoc Apr 13: p < 0.001
#
#  Requires: gwc_2020 from Fig1C_GWC.R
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

gwc_2020 <- gwc_2020 %>%
  mutate(
    Water   = factor(Water),
    Harvest = factor(Harvest),
    Plot    = factor(Plot)
  )

# Log-transform response variable
gwc_2020$GWC_log <- log(gwc_2020$GWC)

###############################################################################
# SECTION 2: FIT MIXED MODELS AND CHECK ASSUMPTIONS
###############################################################################

m_orig <- lmer(GWC ~ Water * Harvest + (1 | Plot), data = gwc_2020)
m_log  <- lmer(GWC_log ~ Water * Harvest + (1 | Plot), data = gwc_2020)

# Normality of residuals
shap_orig <- shapiro.test(residuals(m_orig))
shap_log  <- shapiro.test(residuals(m_log))
cat("Normality (original): p =", round(shap_orig$p.value, 4), "\n")
cat("Normality (log):      p =", round(shap_log$p.value,  4), "\n")

# Homogeneity of variance
lev_orig <- leveneTest(GWC ~ Water * Harvest, data = gwc_2020)
lev_log  <- leveneTest(GWC_log ~ Water * Harvest, data = gwc_2020)
cat("Levene's (original):  p =", round(lev_orig[["Pr(>F)"]][1], 4), "\n")
cat("Levene's (log):       p =", round(lev_log[["Pr(>F)"]][1],  4), "\n\n")

# Select scale: log preferred (better normality)
final_model <- m_log

###############################################################################
# SECTION 3: ANOVA TABLE
###############################################################################

anova_tbl <- anova(final_model, type = 3)
print(anova_tbl)

###############################################################################
# SECTION 4: POST-HOC COMPARISONS
#  Significant interaction (p < 0.001) — compare Water treatments at each
#  Harvest timepoint with Bonferroni correction.
###############################################################################

interaction_p <- anova_tbl["Water:Harvest", "Pr(>F)"]

if (!is.na(interaction_p) && interaction_p < 0.05) {
  cat("\nSignificant interaction — comparing Water treatments at each Harvest:\n\n")
  emm <- emmeans(final_model, ~ Water | Harvest)

  cat("Differences on log scale:\n")
  print(pairs(emm, adjust = "bonferroni"))

  cat("\nBack-transformed means (original scale):\n")
  print(emmeans(final_model, ~ Water * Harvest, type = "response"))
}

###############################################################################
# SECTION 5: DESCRIPTIVE STATISTICS
###############################################################################

cat("\n=== Descriptive statistics (original scale) ===\n")
gwc_2020 %>%
  group_by(Water, Harvest) %>%
  summarise(
    n    = n(),
    mean = round(mean(GWC), 4),
    sd   = round(sd(GWC),   4),
    .groups = "drop"
  ) %>%
  print()
