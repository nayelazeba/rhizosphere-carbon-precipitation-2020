###############################################################################
#  FIGURE 1 PANELS A & B: Statistical Analysis
#  -------------------------------------------------------------------------
#  Linear mixed-effects models with AR(1) correlation structure for:
#    Panel A: Volumetric water content (theta_v)
#    Panel B: Matric potential (|psi|, log scale)
#
#  Models test effects of precipitation treatment (Water), time (Days_scaled),
#  and their interaction on daily plot-level means.
#
#  AR(1) correlation structure accounts for temporal autocorrelation in daily
#  measurements (Phi ~ 0.95 for both variables). Plot is included as a random
#  intercept. Time is included as a scaled continuous variable (days since
#  start of season). Response variables are log10-transformed prior to
#  analysis; treatment means are reported on the original scale.
#
#  Key results:
#    VWC:  P_water = 0.002 (t14 = -3.83), P_water*time = 0.716 (ns)
#    PSI:  P_water = 0.002 (t14 =  3.90), P_water*time = 0.796 (ns)
#
#  Requires: objects from Fig1_VWC_MatricPotential.R
#    daily_by_plot_all_params — daily plot-level VWC, Kr, psi
#
#  References:
#    Pinheiro J, Bates D, R Core Team (2023). nlme: Linear and Nonlinear
#    Mixed Effects Models. R package version 3.1-164.
###############################################################################

library(tidyverse)
library(nlme)

###############################################################################
# SECTION 1: PREPARE MODEL DATA
#  Log10-transform response variables and scale time variable.
#  Arrange by Plot and Date for AR(1) structure (required by nlme).
###############################################################################

lme_data_full <- daily_by_plot_all_params %>%
  mutate(
    Water       = factor(Water, levels = c("Average", "Reduced")),
    Plot        = factor(Plot),
    Days_scaled = scale(as.numeric(Date - min(Date)))[, 1],
    Date_num    = as.numeric(Date - min(Date)),  # numeric time for AR(1)
    psi_log     = log10(abs(psi_daily) + 0.1),
    vwc_log     = log10(VWC_daily)
  ) %>%
  arrange(Plot, Date)

###############################################################################
# SECTION 2: FIT AR(1) LINEAR MIXED-EFFECTS MODELS
#  AR(1) correlation structure specified via corAR1(form = ~Date_num | Plot).
#  Models fitted with ML for LRT comparison; switched to REML for final
#  parameter estimates if needed.
#
#  na.action = na.omit required because psi_log has some NA values from
#  matric potential calculations at very low VWC.
###############################################################################

# --- VWC model ---
vwc_model_ar1 <- lme(
  vwc_log ~ Water * Days_scaled,
  random      = ~ 1 | Plot,
  correlation = corAR1(form = ~ Date_num | Plot),
  data        = lme_data_full,
  method      = "ML",
  na.action   = na.omit
)

# --- Matric potential model ---
psi_model_ar1 <- lme(
  psi_log ~ Water * Days_scaled,
  random      = ~ 1 | Plot,
  correlation = corAR1(form = ~ Date_num | Plot),
  data        = lme_data_full,
  method      = "ML",
  na.action   = na.omit
)

###############################################################################
# SECTION 3: COMPARE AR(1) VS NO AR(1) USING LRT
#  Both models show dramatically better fit with AR(1) (p < 0.0001),
#  confirming strong temporal autocorrelation (Phi ~ 0.95).
###############################################################################

# No-AR(1) versions for comparison
vwc_no_ar1 <- lme(
  vwc_log ~ Water * Days_scaled,
  random    = ~ 1 | Plot,
  data      = lme_data_full,
  method    = "ML",
  na.action = na.omit
)

psi_no_ar1 <- lme(
  psi_log ~ Water * Days_scaled,
  random    = ~ 1 | Plot,
  data      = lme_data_full,
  method    = "ML",
  na.action = na.omit
)

cat("=== AR(1) vs no AR(1): VWC ===\n")
print(anova(vwc_no_ar1, vwc_model_ar1))

cat("\n=== AR(1) vs no AR(1): PSI ===\n")
print(anova(psi_no_ar1, psi_model_ar1))

###############################################################################
# SECTION 4: MODEL SUMMARIES
#  Key fixed effects: Water (treatment), Days_scaled (time), interaction.
#  AR(1) parameter Phi reported for both models.
###############################################################################

cat("\n=== VWC Model Summary ===\n")
print(summary(vwc_model_ar1))

cat("\n=== PSI Model Summary ===\n")
print(summary(psi_model_ar1))

###############################################################################
# SECTION 5: ASSUMPTION DIAGNOSTICS
#  ACF of normalized residuals — should show no autocorrelation after AR(1).
#  Residuals vs fitted — assess homoscedasticity.
#  Random effects Q-Q — assess normality of plot-level intercepts.
###############################################################################

# ACF of normalized residuals (should fall within confidence bands)
acf(residuals(vwc_model_ar1, type = "normalized"),
    main = "VWC AR(1) normalized residuals")

acf(residuals(psi_model_ar1, type = "normalized"),
    main = "PSI AR(1) normalized residuals")

# Residuals vs fitted
plot(vwc_model_ar1, main = "VWC residuals vs fitted")
plot(psi_model_ar1, main = "PSI residuals vs fitted")

# Random effects normality
qqnorm(ranef(vwc_model_ar1)$`(Intercept)`,
       main = "VWC random effects Q-Q")
qqline(ranef(vwc_model_ar1)$`(Intercept)`)

qqnorm(ranef(psi_model_ar1)$`(Intercept)`,
       main = "PSI random effects Q-Q")
qqline(ranef(psi_model_ar1)$`(Intercept)`)

###############################################################################
# SECTION 6: SEASONAL SUMMARY STATISTICS
#  Back-transformed treatment means for reporting in manuscript text.
#  VWC: 20% lower under Reduced (0.189 vs 0.235 m3/m3)
#  PSI: -1164 vs -369 kPa (more than threefold difference)
###############################################################################

# Full season averages by plot then treatment
seasonal_averages <- daily_by_plot_all_params %>%
  group_by(Plot, Water) %>%
  summarise(
    VWC_mean = mean(VWC_daily,  na.rm = TRUE),
    psi_mean = mean(psi_daily,  na.rm = TRUE),
    n_days   = n(),
    .groups  = "drop"
  )

cat("\n=== Seasonal treatment means (original scale) ===\n")
seasonal_averages %>%
  group_by(Water) %>%
  summarise(
    VWC_mean   = round(mean(VWC_mean), 3),
    VWC_se     = round(sd(VWC_mean) / sqrt(n()), 3),
    psi_mean   = round(mean(psi_mean), 1),
    psi_se     = round(sd(psi_mean) / sqrt(n()), 1),
    n_plots    = n(),
    .groups    = "drop"
  ) %>%
  print()
