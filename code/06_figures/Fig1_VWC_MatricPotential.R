###############################################################################
#  FIGURE 1 PANELS A & B: Volumetric Water Content and Matric Potential
#  -------------------------------------------------------------------------
#  Panel A: Daily mean volumetric water content (theta_v) under Average and
#           Reduced precipitation treatments across the 2020 growing season
#           (November 2019 - April 2020).
#  Panel B: Daily mean matric potential (|psi|, log scale) under Average and
#           Reduced precipitation treatments.
#
#  Sampling timepoints marked:
#    T0 = March 12, 2020
#    T1 = April 13, 2020
#
#  Statistical analysis: see Fig1_Stats_VWC_PSI.R
#  (AR(1) linear mixed-effects models via nlme; P_water = 0.002 for both)
#
#  Input:  ./data/cki_vwc_derep.txt
#  Output: ./figures/Fig1AB_VWC_MatricPotential.svg
#
#  DATA FILES: Download from Zenodo [DOI] and place in a /data folder at the
#  repo root, or update the file paths below to match your local structure.
#  See README.md for full instructions.
#
#  Van Genuchten (1980) parameters fitted to pressure plate data from three
#  representative plots (P1, P9, P13) by J. Yu.
#  Mualem-van Genuchten model used for relative hydraulic conductivity (Kr)
#  and matric potential (psi) calculations.
###############################################################################

library(tidyverse)
library(lubridate)
library(patchwork)
library(scales)

###############################################################################
# SECTION 1: LOAD AND PREPARE VWC DATA
###############################################################################

cki_vwc <- read.table("./data/cki_vwc_derep.txt",
                      header = TRUE, sep = "\t")

# Recode treatment labels
cki_vwc <- cki_vwc %>%
  mutate(
    Water = case_when(
      Water == "half" ~ "Reduced",
      Water == "full" ~ "Average",
      TRUE ~ Water
    ),
    Date = as.Date(TimeStamp)
  )

# Filter to 2020 growing season (Nov 1, 2019 onward)
cki_vwc_2020 <- cki_vwc %>%
  filter(Date >= as.Date("2019-11-01"))

###############################################################################
# SECTION 2: VAN GENUCHTEN PARAMETERS
#  Soil water retention curve parameters fitted to pressure plate data from
#  three representative plots (P1, P9, P13) using the van Genuchten (1980)
#  model. Parameters provided by J. Yu.
#  m = 1 - 1/n (Mualem constraint)
###############################################################################

vg_parms <- tribble(
  ~plot_id, ~curve_id, ~theta_r, ~theta_s, ~alpha,   ~n,    ~curve_start, ~curve_end,
  "p1",     "rep1",    0,        0.459,    0.0135,  1.23,   0.3744,       0.0253,
  "p9",     "rep2",    0,        0.455,    0.0260,  1.21,   0.3232,       0.0255,
  "p13",    "rep3",    0,        0.428,    0.00409, 1.25,   0.4044,       0.0453,
) %>%
  mutate(m = 1 - 1 / n)

###############################################################################
# SECTION 3: FILTER UNREALISTIC VWC VALUES
#  Remove values above the maximum saturation point (theta_s = 0.459) as
#  sensor artifacts. These represent 1.56% of total records.
#  No lower bound applied.
###############################################################################

upper_bound <- max(vg_parms$theta_s)  # 0.459 cm3/cm3

cki_vwc_filt <- cki_vwc_2020 %>%
  filter(VWC <= upper_bound)

###############################################################################
# SECTION 4: AGGREGATE TO DAILY PLOT-LEVEL MEANS
###############################################################################

daily_by_plot_vwc <- cki_vwc_filt %>%
  group_by(Plot, Date, Water) %>%
  summarise(VWC_daily = mean(VWC, na.rm = TRUE), .groups = "drop")

###############################################################################
# SECTION 5: CALCULATE MATRIC POTENTIAL (psi) AND RELATIVE HYDRAULIC
#            CONDUCTIVITY (Kr) FROM VAN GENUCHTEN-MUALEM EQUATIONS
#
#  For each daily plot-mean VWC, psi and Kr are calculated using each of the
#  three retention curves (P1, P9, P13) and averaged.
#
#  Equations:
#    Se  = (theta - theta_r) / (theta_s - theta_r)   [effective saturation]
#    Kr  = Se^0.5 * (1 - (1 - Se^(1/m))^m)^2         [Mualem-van Genuchten]
#    psi = -(1/alpha) * (Se^(-1/m) - 1)^(1/n) / 10.2 [kPa, converted from
#                                                       cm H2O via /10.2]
###############################################################################

daily_by_plot_all_params <- daily_by_plot_vwc %>%
  mutate(
    # Effective saturation (Se) — clamped to 0.001 to avoid log(0) errors
    Se_P1  = pmax(0.001, (VWC_daily - vg_parms$theta_r[1]) / (vg_parms$theta_s[1] - vg_parms$theta_r[1])),
    Se_P9  = pmax(0.001, (VWC_daily - vg_parms$theta_r[2]) / (vg_parms$theta_s[2] - vg_parms$theta_r[2])),
    Se_P13 = pmax(0.001, (VWC_daily - vg_parms$theta_r[3]) / (vg_parms$theta_s[3] - vg_parms$theta_r[3])),

    # Relative hydraulic conductivity (Kr) — averaged across three curves
    Kr_P1   = Se_P1^0.5  * (1 - (1 - Se_P1^(1/vg_parms$m[1]))^vg_parms$m[1])^2,
    Kr_P9   = Se_P9^0.5  * (1 - (1 - Se_P9^(1/vg_parms$m[2]))^vg_parms$m[2])^2,
    Kr_P13  = Se_P13^0.5 * (1 - (1 - Se_P13^(1/vg_parms$m[3]))^vg_parms$m[3])^2,
    Kr_daily = (Kr_P1 + Kr_P9 + Kr_P13) / 3,

    # Matric potential (psi, kPa) — averaged across three curves
    psi_P1   = (-(1/vg_parms$alpha[1]) * ((Se_P1^(-1/vg_parms$m[1])  - 1)^(1/vg_parms$n[1])))  / 10.2,
    psi_P9   = (-(1/vg_parms$alpha[2]) * ((Se_P9^(-1/vg_parms$m[2])  - 1)^(1/vg_parms$n[2])))  / 10.2,
    psi_P13  = (-(1/vg_parms$alpha[3]) * ((Se_P13^(-1/vg_parms$m[3]) - 1)^(1/vg_parms$n[3])))  / 10.2,
    psi_daily = (psi_P1 + psi_P9 + psi_P13) / 3
  )

###############################################################################
# SECTION 6: TREATMENT-LEVEL DAILY SUMMARY (mean +/- SE across plots)
###############################################################################

daily_summary_full <- daily_by_plot_all_params %>%
  group_by(Date, Water) %>%
  summarise(
    n_plots  = n(),
    VWC_mean = mean(VWC_daily,  na.rm = TRUE),
    VWC_se   = sd(VWC_daily,    na.rm = TRUE) / sqrt(n()),
    Kr_mean  = mean(Kr_daily,   na.rm = TRUE),
    Kr_se    = sd(Kr_daily,     na.rm = TRUE) / sqrt(n()),
    psi_mean = mean(psi_daily,  na.rm = TRUE),
    psi_se   = sd(psi_daily,    na.rm = TRUE) / sqrt(n()),
    .groups  = "drop"
  ) %>%
  mutate(
    psi_lower   = psi_mean - psi_se,
    psi_upper   = psi_mean + psi_se,
    # Absolute value bounds for log-scale plot
    # (more negative psi = drier; abs(lower) > abs(upper) in magnitude)
    psi_abs_min = abs(psi_upper),
    psi_abs_max = abs(psi_lower)
  )

###############################################################################
# SECTION 7: FIGURE 1 PANELS A AND B
###############################################################################

# Sampling timepoint labels
lab_t0 <- "★\nMar 12"
lab_t1 <- "★\nApr 13"

# Background shading colors
shade_pre <- "#A6CEE3"  # Blue  = labeling period (March 3-11)
shade_lab <- "#D9D9D9"  # Gray  = post-labeling period (March 11 - April 13)

# --- Panel A: Volumetric Water Content ---
p_vwc <- ggplot(daily_summary_full,
                aes(x = Date, y = VWC_mean, color = Water, fill = Water)) +

  # Background shading
  annotate("rect", xmin = as.Date("2020-03-03"), xmax = as.Date("2020-03-11"),
           ymin = -Inf, ymax = Inf, alpha = 0.6, fill = shade_pre) +
  annotate("rect", xmin = as.Date("2020-03-11"), xmax = as.Date("2020-04-14"),
           ymin = -Inf, ymax = Inf, alpha = 0.6, fill = shade_lab) +

  # Mean +/- SE ribbon and line
  geom_ribbon(aes(ymin = VWC_mean - VWC_se, ymax = VWC_mean + VWC_se),
              alpha = 0.4, color = NA) +
  geom_line(linewidth = 1) +

  # Sampling timepoint annotations
  annotate("text", x = as.Date("2020-03-12"), y = 0.45,
           label = lab_t0, size = 3, fontface = "bold",
           vjust = 1.1, hjust = 0.5) +
  annotate("text", x = as.Date("2020-04-13"), y = 0.45,
           label = lab_t1, size = 3, fontface = "bold",
           vjust = 1.1, hjust = 0.5) +

  # P-value annotation (from AR(1) LME; see Fig1_Stats_VWC_PSI.R)
  annotate("text", x = as.Date("2019-12-01"), y = 0.38,
           label = "P[water] == 0.002", parse = TRUE,
           size = 3.5, fontface = "bold", hjust = 0) +

  scale_color_viridis_d(name = "Water") +
  scale_fill_viridis_d(name = "Water") +
  scale_x_date(date_breaks = "1 month", date_labels = "%b %d") +
  labs(y = expression(bold(theta[v]) ~ bold("(m"^3*"/m"^3*")"))) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position  = "top",
    axis.title.x     = element_blank(),
    axis.text.x      = element_blank(),
    axis.ticks.x     = element_blank(),
    plot.margin      = margin(t = 5, r = 20, b = 0, l = 10)
  )

# --- Panel B: Matric Potential (absolute value, log scale) ---
p_psi_log <- ggplot(daily_summary_full,
                    aes(x = Date, y = pmax(abs(psi_mean), 0.001),
                        color = Water, fill = Water)) +

  # Background shading (explicit y limits to avoid log(0) errors)
  annotate("rect", xmin = as.Date("2020-03-03"), xmax = as.Date("2020-03-11"),
           ymin = 1, ymax = 10000, alpha = 0.6, fill = shade_pre) +
  annotate("rect", xmin = as.Date("2020-03-11"), xmax = as.Date("2020-04-14"),
           ymin = 1, ymax = 10000, alpha = 0.6, fill = shade_lab) +

  # Mean +/- SE ribbon (absolute values for log scale)
  geom_ribbon(aes(ymin = pmax(0.001, psi_abs_min),
                  ymax = pmax(0.001, psi_abs_max)),
              alpha = 0.4, color = NA) +
  geom_line(linewidth = 1) +

  # Sampling timepoint annotations
  annotate("text", x = as.Date("2020-03-12"), y = 10,
           label = lab_t0, size = 3, fontface = "bold",
           vjust = 0.5, hjust = 0.5) +
  annotate("text", x = as.Date("2020-04-13"), y = 10,
           label = lab_t1, size = 3, fontface = "bold",
           vjust = 0.5, hjust = 0.5) +

  # P-value annotation (from AR(1) LME; see Fig1_Stats_VWC_PSI.R)
  annotate("text", x = as.Date("2019-12-01"), y = 5000,
           label = "P[water] == 0.002", parse = TRUE,
           size = 3.5, fontface = "bold", hjust = 0) +

  scale_color_viridis_d(name = "Water") +
  scale_fill_viridis_d(name = "Water") +
  scale_y_log10(
    breaks = c(1, 10, 100, 1000),
    labels = label_number(accuracy = 1, big.mark = ","),
    limits = c(1, 10000),
    expand = c(0, 0)
  ) +
  scale_x_date(date_breaks = "1 month", date_labels = "%b %d") +
  labs(
    x = "Date",
    y = expression(bold("|"*psi*"| (kPa, log scale)"))
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "none",
    axis.title.x    = element_text(face = "bold"),
    plot.margin     = margin(t = 0, r = 20, b = 5, l = 10)
  )

# --- Combine panels and save ---
combined_plot <- p_vwc / plot_spacer() / p_psi_log +
  plot_layout(heights = c(1, 0.1, 1))

ggsave("./figures/Fig1AB_VWC_MatricPotential.svg", combined_plot,
       width = 6.25, height = 4, device = "svg")

cat("Saved: ./figures/Fig1AB_VWC_MatricPotential.svg\n")
