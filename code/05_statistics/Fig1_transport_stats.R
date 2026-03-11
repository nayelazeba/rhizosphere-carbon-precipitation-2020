###############################################################################
#  TRANSPORT MODELING STATISTICS — Seasonal and Labeling Period Averages
#  -------------------------------------------------------------------------
#  Computes seasonal and labeling-period (T0-T1) treatment averages for VWC,
#  matric potential (psi), and relative hydraulic conductivity (Kr).
#  Fits linear mixed-effects models to test water treatment effects.
#
#  These values are reported in the manuscript text and supplement.
#  Run AFTER Fig1_VWC_MatricPotential.R (requires daily_by_plot_all_params).
#
#  Input:  daily_by_plot_all_params (produced by Fig1_VWC_MatricPotential.R)
#  Output: printed summaries (reported in manuscript text)
###############################################################################

library(lme4)
library(lmerTest)
library(performance)

###############################################################################
# SECTION 1: SEASONAL AVERAGES (full Nov 2019 - Apr 2020 season)
###############################################################################

seasonal_averages <- daily_by_plot_all_params %>%
  group_by(Plot, Water) %>%
  summarise(
    VWC_seasonal_mean = mean(VWC_daily,  na.rm = TRUE),
    Kr_seasonal_mean  = mean(Kr_daily,   na.rm = TRUE),
    psi_seasonal_mean = mean(psi_daily,  na.rm = TRUE),
    n_days = n(),
    .groups = "drop"
  )

seasonal_summary <- seasonal_averages %>%
  group_by(Water) %>%
  summarise(
    VWC_mean  = mean(VWC_seasonal_mean),
    VWC_se    = sd(VWC_seasonal_mean) / sqrt(n()),
    Kr_mean   = mean(Kr_seasonal_mean),
    Kr_se     = sd(Kr_seasonal_mean) / sqrt(n()),
    psi_mean  = mean(psi_seasonal_mean),
    psi_se    = sd(psi_seasonal_mean) / sqrt(n()),
    n_plots   = n()
  )

print("=== SEASONAL AVERAGES (full season) ===")
print(seasonal_summary)

###############################################################################
# SECTION 2: LABELING PERIOD AVERAGES (T0 March 12 to T1 April 13)
###############################################################################

labeling_period_data <- daily_by_plot_all_params %>%
  filter(Date >= as.Date("2020-03-03") & Date <= as.Date("2020-04-13"))

labeling_averages <- labeling_period_data %>%
  group_by(Plot, Water) %>%
  summarise(
    VWC_labeling_mean = mean(VWC_daily,  na.rm = TRUE),
    Kr_labeling_mean  = mean(Kr_daily,   na.rm = TRUE),
    psi_labeling_mean = mean(psi_daily,  na.rm = TRUE),
    n_days = n(),
    .groups = "drop"
  )

labeling_summary <- labeling_averages %>%
  group_by(Water) %>%
  summarise(
    VWC_mean  = mean(VWC_labeling_mean),
    VWC_se    = sd(VWC_labeling_mean) / sqrt(n()),
    Kr_mean   = mean(Kr_labeling_mean),
    Kr_se     = sd(Kr_labeling_mean) / sqrt(n()),
    psi_mean  = mean(psi_labeling_mean),
    psi_se    = sd(psi_labeling_mean) / sqrt(n()),
    n_plots   = n()
  )

print("=== LABELING PERIOD AVERAGES (Mar 3 - Apr 13) ===")
print(labeling_summary)

###############################################################################
# SECTION 3: LINEAR MIXED-EFFECTS MODELS
#  Response variables log-transformed to meet normality assumptions.
#  Random effect: Plot (repeated measures over time).
#  Fixed effects: Water treatment * Days (scaled).
###############################################################################

lme_data <- daily_by_plot_all_params %>%
  mutate(
    Water       = factor(Water, levels = c("Average", "Reduced")),
    Plot        = factor(Plot),
    Days_scaled = scale(as.numeric(Date - min(Date)))[, 1],
    psi_log     = log10(abs(psi_daily) + 0.1),
    vwc_log     = log10(VWC_daily)
  )

# --- VWC model ---
vwc_model <- lmer(vwc_log ~ Water * Days_scaled + (1 | Plot), data = lme_data)
print("=== VWC MODEL SUMMARY ===")
print(summary(vwc_model))
cat("Residual normality (Shapiro-Wilk):\n")
print(shapiro.test(residuals(vwc_model)))
cat("ICC:", round(icc(vwc_model)$ICC_adjusted, 3), "\n")

# --- Matric potential model ---
psi_model <- lmer(psi_log ~ Water * Days_scaled + (1 | Plot), data = lme_data)
print("=== MATRIC POTENTIAL MODEL SUMMARY ===")
print(summary(psi_model))
cat("Residual normality (Shapiro-Wilk):\n")
print(shapiro.test(residuals(psi_model)))
cat("ICC:", round(icc(psi_model)$ICC_adjusted, 3), "\n")

# --- Test significance of Water × Time interaction ---
vwc_no_int <- lmer(vwc_log ~ Water + Days_scaled + (1 | Plot), data = lme_data)
psi_no_int <- lmer(psi_log ~ Water + Days_scaled + (1 | Plot), data = lme_data)

vwc_int_test <- anova(vwc_no_int, vwc_model)
psi_int_test <- anova(psi_no_int, psi_model)

# --- Summary table ---
vwc_coef <- fixef(vwc_model)
psi_coef <- fixef(psi_model)

model_summary <- data.frame(
  Variable = c("VWC (log10)", "Matric Potential (log10 |kPa|)"),
  Water_Effect   = c(vwc_coef["WaterReduced"],          psi_coef["WaterReduced"]),
  Water_p        = c(summary(vwc_model)$coefficients["WaterReduced",    "Pr(>|t|)"],
                     summary(psi_model)$coefficients["WaterReduced",    "Pr(>|t|)"]),
  Time_Effect    = c(vwc_coef["Days_scaled"],            psi_coef["Days_scaled"]),
  Time_p         = c(summary(vwc_model)$coefficients["Days_scaled",     "Pr(>|t|)"],
                     summary(psi_model)$coefficients["Days_scaled",     "Pr(>|t|)"]),
  Interaction_p  = c(vwc_int_test$`Pr(>Chisq)`[2],     psi_int_test$`Pr(>Chisq)`[2]),
  ICC            = c(icc(vwc_model)$ICC_adjusted,        icc(psi_model)$ICC_adjusted)
) %>%
  mutate(across(where(is.numeric), ~ round(., 4)))

print("=== MODEL SUMMARY TABLE ===")
print(model_summary)
