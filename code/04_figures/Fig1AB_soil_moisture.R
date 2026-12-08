###############################################################################
# Figure 1A-B: Soil volumetric water content (A) and matric potential (B)
#              under average and reduced precipitation, 2019-2020 season
#
# Also produces the numbers reported in Results section 3.1:
#   - season-averaged VWC and matric potential per treatment (Step 9)
#   - linear mixed-effects models with AR(1) errors for VWC and matric
#     potential: t, df and p for the precipitation effect (Step 10)
#
# Input : data/cki_vwc_derep.txt   
# Output: figures/fig1AB_vwc_psi.svg
#
###############################################################################

library(tidyverse)  
library(patchwork)   # stacks panels A and B
library(nlme)        # mixed-effects models with AR(1) errors


###############################################################################
# STEP 1. Read the soil moisture sensor data
###############################################################################
# One row per sensor reading, starting February 2018. Columns used below:
#   TimeStamp : date-time of the reading
#   Plot      : plot ID
#   Water     : precipitation treatment, "full" or "half"
#   VWC       : volumetric water content (m3/m3)
# EpochTime and Row are not used. Readings from all sensors in a plot are
# averaged together in Step 5.

vwc_raw <- read.table("data/cki_vwc_derep.txt", header = TRUE, sep = "\t")

# Rename treatments to the names used in the manuscript and add a Date column
vwc_raw <- vwc_raw %>%
  mutate(
    Date  = as.Date(TimeStamp),
    Water = case_when(
      tolower(Water) == "full" ~ "Average",
      tolower(Water) == "half" ~ "Reduced",
      TRUE ~ Water
    )
  )


###############################################################################
# STEP 2. Keep the 2019-2020 growing season
###############################################################################
# Readings from 1 Nov 2019 onward, through the end of the record.

vwc_season <- vwc_raw %>%
  filter(Date >= as.Date("2019-11-01"))


###############################################################################
# STEP 3. Van Genuchten water retention parameters
###############################################################################
# Fitted to water retention curves measured on soil from three plots
# (p1, p9, p13). Each daily VWC value is converted with all three curves
# and the results are averaged (Step 6).
#   theta_r : residual water content (m3/m3)
#   theta_s : saturated water content (m3/m3)
#   alpha   : inverse air-entry pressure (1/cm H2O)
#   n       : pore-size distribution parameter (unitless)
#   m       : 1 - 1/n (Mualem constraint)

vg_params <- tibble(
  curve   = c("p1",   "p9",   "p13"),
  theta_r = c(0,      0,      0),
  theta_s = c(0.459,  0.455,  0.428),
  alpha   = c(0.0135, 0.0260, 0.00409),
  n       = c(1.23,   1.21,   1.25)
) %>%
  mutate(m = 1 - 1 / n)


###############################################################################
# STEP 4. Remove sensor readings above saturation
###############################################################################
# Readings wetter than the highest saturated water content (theta_s = 0.459)
# are physically unrealistic and are treated as sensor artefacts.
# (This filter also drops rows where VWC is missing.)

upper_bound <- max(vg_params$theta_s)

vwc_filtered <- vwc_season %>%
  filter(VWC <= upper_bound)

n_removed <- nrow(vwc_season) - nrow(vwc_filtered)
cat("Readings removed (VWC >", upper_bound, "or missing):", n_removed,
    "of", nrow(vwc_season),
    sprintf("(%.2f%%)\n", 100 * n_removed / nrow(vwc_season)))


###############################################################################
# STEP 5. Average readings to one value per plot per day
###############################################################################

daily_plot <- vwc_filtered %>%
  group_by(Plot, Date, Water) %>%
  summarise(VWC_daily = mean(VWC, na.rm = TRUE), .groups = "drop")


###############################################################################
# STEP 6. Convert daily VWC to matric potential (psi)
###############################################################################
# For each plot-day, psi is calculated with each of the three retention
# curves, and the three values are averaged.
#
#   Effective saturation:  Se  = (theta - theta_r) / (theta_s - theta_r)
#                          (floored at 0.001 to avoid dividing by zero)
#   Matric potential:      psi = -(1/alpha) * (Se^(-1/m) - 1)^(1/n)   [cm H2O]
#                          divided by 10.2 to convert cm H2O to kPa
#
# Note: when a plot-day's VWC is above a curve's theta_s, Se > 1 and that
# curve returns NaN. The three-curve average is then NaN, and that plot-day
# is left out of the psi means and the psi model below. The count is
# printed so it is visible.

daily_plot_by_curve <- daily_plot %>%
  cross_join(vg_params) %>%          # 3 rows per plot-day, one per curve
  mutate(
    Se      = pmax(0.001, (VWC_daily - theta_r) / (theta_s - theta_r)),
    psi_kPa = -(1 / alpha) * (Se^(-1 / m) - 1)^(1 / n) / 10.2
  )

daily_plot <- daily_plot_by_curve %>%
  group_by(Plot, Date, Water) %>%
  summarise(
    VWC_daily = first(VWC_daily),
    psi_daily = mean(psi_kPa),       # NaN if any curve is NaN
    .groups = "drop"
  )

cat("Plot-days with undefined psi (VWC above a curve's theta_s):",
    sum(is.na(daily_plot$psi_daily)), "of", nrow(daily_plot), "\n")


###############################################################################
# STEP 7. Treatment means and standard errors for each day
###############################################################################
# Mean +/- SE across plots within each treatment, for each day.

daily_treatment <- daily_plot %>%
  group_by(Date, Water) %>%
  summarise(
    n_plots  = n(),
    VWC_mean = mean(VWC_daily, na.rm = TRUE),
    VWC_se   = sd(VWC_daily, na.rm = TRUE) / sqrt(n()),
    psi_mean = mean(psi_daily, na.rm = TRUE),
    psi_se   = sd(psi_daily, na.rm = TRUE) / sqrt(n()),
    .groups  = "drop"
  ) %>%
  mutate(
    # Panel B plots |psi| on a log scale. psi is negative, so the
    # lower ribbon edge comes from (mean + SE) and the upper edge from
    # (mean - SE).
    psi_abs_mean  = pmax(abs(psi_mean), 0.001),
    psi_abs_lower = pmax(abs(psi_mean + psi_se), 0.001),
    psi_abs_upper = pmax(abs(psi_mean - psi_se), 0.001)
  )


###############################################################################
# STEP 8. Plot Figure 1A-B
###############################################################################

# Shaded periods (fill colours)
shade_blue <- "#A6CEE3"   # 3 Mar - 11 Mar 2020: labeling start to first harvest
shade_gray <- "#D9D9D9"   # 11 Mar - 14 Apr 2020: first to second harvest

# Harvest timepoint labels
label_t0 <- "★\nMar 12"   # star + date
label_t1 <- "★\nApr 13"

# --- Panel A: volumetric water content ---------------------------------------
panel_A <- ggplot(daily_treatment,
                  aes(x = Date, y = VWC_mean, color = Water)) +
  annotate("rect",
           xmin = as.Date("2020-03-03"), xmax = as.Date("2020-03-11"),
           ymin = -Inf, ymax = Inf, alpha = 0.6, fill = shade_blue) +
  annotate("rect",
           xmin = as.Date("2020-03-11"), xmax = as.Date("2020-04-14"),
           ymin = -Inf, ymax = Inf, alpha = 0.6, fill = shade_gray) +
  geom_ribbon(aes(ymin = VWC_mean - VWC_se, ymax = VWC_mean + VWC_se,
                  fill = Water),
              alpha = 0.4, color = NA) +
  geom_line(linewidth = 1) +
  annotate("text", x = as.Date("2020-03-12"), y = 0.45, label = label_t0,
           size = 3, fontface = "bold", vjust = 1.1, hjust = 0.5) +
  annotate("text", x = as.Date("2020-04-13"), y = 0.45, label = label_t1,
           size = 3, fontface = "bold", vjust = 1.1, hjust = 0.5) +
  scale_color_viridis_d(name = "Water") +
  scale_fill_viridis_d(name = "Water") +
  scale_x_date(date_breaks = "1 month", date_labels = "%b %d") +
  labs(y = expression(bold(theta[v]) ~ bold("(m"^3*"/m"^3*")"))) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "top",
        axis.title.x    = element_blank(),
        axis.text.x     = element_blank(),
        axis.ticks.x    = element_blank(),
        plot.margin     = margin(t = 5, r = 20, b = 0, l = 10))

# --- Panel B: |matric potential|, log scale ----------------------------------
panel_B <- ggplot(daily_treatment,
                  aes(x = Date, y = psi_abs_mean, color = Water)) +
  annotate("rect",
           xmin = as.Date("2020-03-03"), xmax = as.Date("2020-03-11"),
           ymin = 1, ymax = 10000, alpha = 0.6, fill = shade_blue) +
  annotate("rect",
           xmin = as.Date("2020-03-11"), xmax = as.Date("2020-04-14"),
           ymin = 1, ymax = 10000, alpha = 0.6, fill = shade_gray) +
  geom_ribbon(aes(ymin = psi_abs_lower, ymax = psi_abs_upper, fill = Water),
              alpha = 0.4, color = NA) +
  geom_line(linewidth = 1) +
  annotate("text", x = as.Date("2020-03-12"), y = 10, label = label_t0,
           size = 3, fontface = "bold", vjust = 0.5, hjust = 0.5) +
  annotate("text", x = as.Date("2020-04-13"), y = 10, label = label_t1,
           size = 3, fontface = "bold", vjust = 0.5, hjust = 0.5) +
  scale_color_viridis_d() +
  scale_fill_viridis_d() +
  scale_y_log10(breaks = c(1, 10, 100, 1000),
                labels = scales::label_number(accuracy = 1, big.mark = ","),
                limits = c(1, 10000),
                expand = c(0, 0)) +
  scale_x_date(date_breaks = "1 month", date_labels = "%b %d") +
  labs(x = "Date",
       y = expression(bold("|"*psi*"| (kPa, log scale)"))) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "none",
        axis.title.x    = element_text(face = "bold"),
        plot.margin     = margin(t = 0, r = 20, b = 5, l = 10))

# --- Stack A over B and save -------------------------------------------------
fig1AB <- panel_A / plot_spacer() / panel_B +
  plot_layout(heights = c(1, 0.1, 1))

dir.create("figures", showWarnings = FALSE)
ggsave("figures/fig1AB_vwc_psi.svg", fig1AB,
       width = 6.25, height = 4, device = "svg")


###############################################################################
# STEP 9. Season-averaged VWC and psi for each treatment
###############################################################################
# Average each plot over the whole season, then average plots within each
# treatment. Reported in Results 3.1 ("20% lower" VWC; psi of the two
# treatments in kPa).

season_plot_means <- daily_plot %>%
  group_by(Plot, Water) %>%
  summarise(
    VWC_season = mean(VWC_daily, na.rm = TRUE),
    psi_season = mean(psi_daily, na.rm = TRUE),
    .groups = "drop"
  )

season_treatment_means <- season_plot_means %>%
  group_by(Water) %>%
  summarise(
    n_plots  = n(),
    VWC_mean = mean(VWC_season),
    VWC_se   = sd(VWC_season) / sqrt(n()),
    psi_mean = mean(psi_season),
    psi_se   = sd(psi_season) / sqrt(n()),
    .groups  = "drop"
  )

vwc_avg <- season_treatment_means$VWC_mean[season_treatment_means$Water == "Average"]
vwc_red <- season_treatment_means$VWC_mean[season_treatment_means$Water == "Reduced"]
psi_avg <- season_treatment_means$psi_mean[season_treatment_means$Water == "Average"]
psi_red <- season_treatment_means$psi_mean[season_treatment_means$Water == "Reduced"]

cat("\n===== Season-averaged VWC and psi (Results 3.1) =====\n")
print(season_treatment_means)
cat(sprintf("VWC under reduced precipitation: %.0f%% lower than average\n",
            100 * (1 - vwc_red / vwc_avg)))
cat(sprintf("psi: %.0f kPa (average) vs %.0f kPa (reduced); %.2f-fold\n",
            psi_avg, psi_red, psi_red / psi_avg))


###############################################################################
# STEP 10. Mixed-effects models: precipitation effect on VWC and psi
###############################################################################
# Response    : log10(VWC) and log10(|psi| + 0.1), per plot per day
# Fixed       : Water treatment x time (days since start, standardized)
# Random      : intercept for each plot
# Correlation : AR(1) between consecutive days within a plot
# Fitted by maximum likelihood.

model_data <- daily_plot %>%
  mutate(
    Water       = factor(Water, levels = c("Average", "Reduced")),
    Plot        = factor(Plot),
    Date_num    = as.numeric(Date - min(Date)),               # days since start
    Days_scaled = (Date_num - mean(Date_num)) / sd(Date_num), # standardized
    vwc_log     = log10(VWC_daily),
    psi_log     = log10(abs(psi_daily) + 0.1)
  ) %>%
  arrange(Plot, Date)   # nlme needs rows in time order within each plot

# --- VWC ---------------------------------------------------------------------
vwc_model <- lme(vwc_log ~ Water * Days_scaled,
                 random      = ~ 1 | Plot,
                 correlation = corAR1(form = ~ Date_num | Plot),
                 data        = model_data,
                 method      = "ML",
                 na.action   = na.omit)

# --- Matric potential --------------------------------------------------------
psi_model <- lme(psi_log ~ Water * Days_scaled,
                 random      = ~ 1 | Plot,
                 correlation = corAR1(form = ~ Date_num | Plot),
                 data        = model_data,
                 method      = "ML",
                 na.action   = na.omit)

# --- Results -----------------------------------------------------------------
# The precipitation effect reported in Results 3.1 (t, df, p) is the
# "WaterReduced" row: the treatment difference at mid-season (time is
# centered). P_water in Fig. 1A-B is the p value of this row.

cat("\n===== VWC model: fixed effects =====\n")
print(summary(vwc_model)$tTable)

cat("\n===== psi model: fixed effects =====\n")
print(summary(psi_model)$tTable)

vwc_water <- summary(vwc_model)$tTable["WaterReduced", ]
psi_water <- summary(psi_model)$tTable["WaterReduced", ]
cat(sprintf("\nVWC precipitation effect: t(%d) = %.2f, p = %.3f\n",
            vwc_water[["DF"]], vwc_water[["t-value"]], vwc_water[["p-value"]]))
cat(sprintf("psi precipitation effect: t(%d) = %.2f, p = %.3f\n",
            psi_water[["DF"]], psi_water[["t-value"]], psi_water[["p-value"]]))

sessionInfo()
