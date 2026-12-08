###############################################################################
# Figure 5D: Solute transport under reduced vs average precipitation
#
# Estimates three solute transport terms from daily soil water content:
#   1. Molecular diffusion        (Millington-Quirk)
#   2. Relative pore water velocity (Kr / theta)
#   3. Hydrodynamic dispersion      (dispersivity x Kr / theta)
# and plots the Reduced / Average ratio of each, for the full season and for
# the 13C labeling period. Also produces the numbers reported in Results
# section 3.4: percent reductions (Step 9) and Welch t-tests (Step 11).
#
# Input : data/cki_vwc_derep.txt  
# Output: figures/fig5D_transport_ratios.svg
#
#
# Steps 1-5 are identical to Steps 1-5 of code/fig1AB_soil_moisture.R.
###############################################################################

library(tidyverse) 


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
# STEP 6. Relative hydraulic conductivity (Kr) from daily VWC
###############################################################################
# For each plot-day, Kr is calculated with each of the three retention
# curves (van Genuchten-Mualem), and the three values are averaged.
#
#   Effective saturation:  Se = (theta - theta_r) / (theta_s - theta_r)
#                          (floored at 0.001 to avoid dividing by zero)
#   Relative conductivity: Kr = Se^0.5 * (1 - (1 - Se^(1/m))^m)^2
#
# Note: when a plot-day's VWC is above a curve's theta_s, Se > 1 and that
# curve returns NaN. The three-curve average is then NaN, and that plot-day
# drops out of the velocity and dispersion means. The count is printed.

daily_plot_by_curve <- daily_plot %>%
  cross_join(vg_params) %>%          # 3 rows per plot-day, one per curve
  mutate(
    Se = pmax(0.001, (VWC_daily - theta_r) / (theta_s - theta_r)),
    Kr = Se^0.5 * (1 - (1 - Se^(1 / m))^m)^2
  )

daily_plot <- daily_plot_by_curve %>%
  group_by(Plot, Date, Water) %>%
  summarise(
    VWC_daily = first(VWC_daily),
    Kr_daily  = mean(Kr),            # NaN if any curve is NaN
    .groups = "drop"
  )

cat("Plot-days with undefined Kr (VWC above a curve's theta_s):",
    sum(is.na(daily_plot$Kr_daily)), "of", nrow(daily_plot), "\n")


###############################################################################
# STEP 7. Three transport terms for each plot-day
###############################################################################

D0           <- 0.864   # diffusion coefficient in free water (cm2/day)
bulk_density <- 1.4     # g/cm3
particle_density <- 2.65  # g/cm3
porosity     <- 1 - bulk_density / particle_density
dispersivity <- 2.0     # lambda (cm)

daily_plot <- daily_plot %>%
  mutate(
    # 1. Molecular diffusion, Millington-Quirk (cm2/day)
    Diffusion  = D0 * VWC_daily^(10 / 3) / porosity^2,
    # 2. Relative pore water velocity
    Velocity   = Kr_daily / VWC_daily,
    # 3. Hydrodynamic dispersion
    Dispersion = dispersivity * Kr_daily / VWC_daily
  )


###############################################################################
# STEP 8. Treatment mean for each day
###############################################################################

daily_treatment <- daily_plot %>%
  group_by(Date, Water) %>%
  summarise(
    Diffusion  = mean(Diffusion,  na.rm = TRUE),
    Velocity   = mean(Velocity,   na.rm = TRUE),
    Dispersion = mean(Dispersion, na.rm = TRUE),
    .groups = "drop"
  )


###############################################################################
# STEP 9. Reduced / Average ratios for each period
###############################################################################
# Full season    : all days from Step 2
# Labeling period: 3 Mar - 13 Apr 2020 (13CO2 labeling start to final harvest)
# Each period value is the mean of the daily treatment means in that period.

labeling_start <- as.Date("2020-03-03")
labeling_end   <- as.Date("2020-04-13")

daily_full     <- daily_treatment %>%
  mutate(Period = "Full Season")
daily_labeling <- daily_treatment %>%
  filter(Date >= labeling_start, Date <= labeling_end) %>%
  mutate(Period = "Labeling Period")

period_means <- bind_rows(daily_full, daily_labeling) %>%
  group_by(Period, Water) %>%
  summarise(
    Diffusion  = mean(Diffusion,  na.rm = TRUE),
    Velocity   = mean(Velocity,   na.rm = TRUE),
    Dispersion = mean(Dispersion, na.rm = TRUE),
    .groups = "drop"
  )

ratios <- period_means %>%
  pivot_longer(c(Diffusion, Velocity, Dispersion),
               names_to = "Mechanism", values_to = "value") %>%
  pivot_wider(names_from = Water, values_from = value) %>%
  mutate(
    Ratio             = Reduced / Average,
    Percent_reduction = (1 - Ratio) * 100,
    Mechanism = recode(Mechanism,
                       Diffusion  = "Diffusion",
                       Velocity   = "Avg. pore water velocity",
                       Dispersion = "Hydrodynamic dispersion"),
    Mechanism = factor(Mechanism,
                       levels = c("Diffusion",
                                  "Avg. pore water velocity",
                                  "Hydrodynamic dispersion")),
    Period    = factor(Period, levels = c("Full Season", "Labeling Period"))
  )

cat("\n===== Reduced / Average ratios (bar heights in Fig. 5D;",
    "Percent_reduction is reported in Results 3.4) =====\n")
print(ratios %>% select(Period, Mechanism, Average, Reduced,
                        Ratio, Percent_reduction))


###############################################################################
# STEP 10. Plot Figure 5D
###############################################################################

fig5D <- ggplot(ratios, aes(x = Mechanism, y = Ratio, fill = Period)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7, alpha = 0.8) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "red",
             linewidth = 1) +
  geom_text(aes(label = sprintf("%.2f", Ratio)),
            position = position_dodge(width = 0.8),
            vjust = -0.5, size = 3.5) +
  scale_fill_manual(values = c("Full Season"     = "black",
                               "Labeling Period" = "gray")) +
  labs(y = "Ratio (Reduced/Average)",
       x = "Transport Mechanism") +
  ylim(0, 1.3) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "top",
        legend.title    = element_blank(),
        axis.title      = element_text(face = "bold"))

dir.create("figures", showWarnings = FALSE)
ggsave("figures/fig5D_transport_ratios.svg", fig5D,
       width = 6.5, height = 2.5)


###############################################################################
# STEP 11. Welch t-tests on plot-level means (P values in Fig. 5D)
###############################################################################
# Each plot is one replicate: average each plot's daily values over the
# period, then compare treatments with a Welch two-sample t-test.
# Velocity and dispersion are log-transformed (they span orders of magnitude).

plot_means_full <- daily_plot %>%
  group_by(Plot, Water) %>%
  summarise(
    Diffusion  = mean(Diffusion,  na.rm = TRUE),
    Velocity   = mean(Velocity,   na.rm = TRUE),
    Dispersion = mean(Dispersion, na.rm = TRUE),
    .groups = "drop"
  )

plot_means_labeling <- daily_plot %>%
  filter(Date >= labeling_start, Date <= labeling_end) %>%
  group_by(Plot, Water) %>%
  summarise(
    Diffusion  = mean(Diffusion,  na.rm = TRUE),
    Velocity   = mean(Velocity,   na.rm = TRUE),
    Dispersion = mean(Dispersion, na.rm = TRUE),
    .groups = "drop"
  )

# Full season
t_full_diffusion  <- t.test(Diffusion       ~ Water, data = plot_means_full)
t_full_velocity   <- t.test(log(Velocity)   ~ Water, data = plot_means_full)
t_full_dispersion <- t.test(log(Dispersion) ~ Water, data = plot_means_full)

# Labeling period
t_lab_diffusion   <- t.test(Diffusion       ~ Water, data = plot_means_labeling)
t_lab_velocity    <- t.test(log(Velocity)   ~ Water, data = plot_means_labeling)
t_lab_dispersion  <- t.test(log(Dispersion) ~ Water, data = plot_means_labeling)

t_results <- tibble(
  Period    = rep(c("Full Season", "Labeling Period"), each = 3),
  Mechanism = rep(c("Diffusion", "Avg. pore water velocity",
                    "Hydrodynamic dispersion"), times = 2),
  test      = list(t_full_diffusion, t_full_velocity, t_full_dispersion,
                   t_lab_diffusion,  t_lab_velocity,  t_lab_dispersion)
) %>%
  mutate(
    t  = map_dbl(test, ~ unname(.x$statistic)),
    df = map_dbl(test, ~ unname(.x$parameter)),
    p  = map_dbl(test, ~ .x$p.value)
  ) %>%
  select(-test)

cat("\n===== Welch t-tests, Reduced vs Average",
    "(Results 3.4; P values in Fig. 5D) =====\n")
print(t_results)

cat("\nPlots per treatment:\n")
print(count(plot_means_full, Water))

sessionInfo()
