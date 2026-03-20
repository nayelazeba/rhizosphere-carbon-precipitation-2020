###############################################################################
#  FIGURE 1 PANEL E: Transport Mechanism Ratios (Reduced / Average)
#  -------------------------------------------------------------------------
#  Calculates and plots the ratio of three solute transport mechanisms under
#  Reduced vs. Average precipitation for two periods:
#    - Full Season:     November 2019 - April 2020
#    - Labeling and sampling period: March 3 - April 13, 2020
#
#  Transport mechanisms modeled following Hillel et al. (1975):
#    1. Molecular diffusion       — D0 * (theta^(10/3)) / porosity^2
#                                   (Millington-Quirk tortuosity model)
#    2. Average pore water velocity — Kr / theta
#                                   (Darcy-Buckingham, unit hydraulic gradient)
#    3. Hydrodynamic dispersion   — lambda * (Kr / theta)
#
#  This is a simplified model that does not parameterize biochemical sinks
#  or extracellular polymeric substances; see Supplementary Text B for
#  model assumptions and limitations.
#
#  Statistical tests: Welch's two-sample t-test on plot-level labeling period
#  means (n = 8 Average, n = 7 Reduced plots).
#  Diffusion: t12.5 = 1.77, p = 0.101
#  Pore velocity / Dispersion: t10.0 = 1.59, p = 0.142
#  Pore velocity and dispersion log-transformed prior to testing.
#
#  Van Genuchten parameters: see VanGenuchten_ParameterFitting.R
#
#  Input:  ./data/cki_vwc_derep.txt
#  Output: ./figures/Fig1E_TransportRatios.svg
#
#  DATA FILES: Download from Zenodo [DOI] and place in a /data folder at the
#  repo root, or update the file paths below to match your local structure.
#  See README.md for full instructions.
###############################################################################

library(tidyverse)
library(lubridate)

###############################################################################
# SECTION 1: LOAD AND PREPARE VWC DATA
###############################################################################

cki_vwc <- read.table("./data/cki_vwc_derep.txt",
                      header = TRUE, sep = "\t") %>%
  mutate(
    Date  = as.Date(TimeStamp),
    Water = case_when(
      Water %in% c("full", "Full", "FULL") ~ "Average",
      Water %in% c("half", "Half", "HALF") ~ "Reduced",
      TRUE ~ Water
    )
  )

# Filter to 2020 growing season (Nov 1, 2019 onward)
cki_vwc_2020 <- cki_vwc %>%
  filter(Date >= as.Date("2019-11-01"))

###############################################################################
# SECTION 2: VAN GENUCHTEN PARAMETERS
#  Fitted to pressure plate data from plots P1, P9, P13.
#  See VanGenuchten_ParameterFitting.R for fitting procedure.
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
# SECTION 3: FILTER VWC TO PHYSICAL BOUNDS
#  Remove values above maximum saturation (theta_s = 0.459 m3/m3) as
#  sensor artifacts (1.56% of records). No lower bound applied.
###############################################################################

upper_bound <- max(vg_parms$theta_s)    # 0.459 m3/m3

cki_vwc_filt <- cki_vwc_2020 %>%
  filter(VWC <= upper_bound)

# Aggregate to daily plot-level means
daily_by_plot_vwc <- cki_vwc_filt %>%
  group_by(Plot, Date, Water) %>%
  summarise(VWC_daily = mean(VWC, na.rm = TRUE), .groups = "drop")

###############################################################################
# SECTION 4: PHYSICAL CONSTANTS FOR TRANSPORT CALCULATIONS
#  D0           = molecular diffusion coefficient in free water (cm2/day)
#                 assumed for small organic solutes typical of root exudates
#  bulk_density = mean soil bulk density (g/cm3)
#  porosity     = 1 - BD/particle_density (particle density = 2.65 g/cm3)
#  lambda       = dispersivity (cm); assumed 2 cm for plot scale
###############################################################################

D0           <- 0.864
bulk_density <- 1.4
porosity     <- 1 - (bulk_density / 2.65)
lambda       <- 2.0

###############################################################################
# SECTION 5: CALCULATE TRANSPORT PARAMETERS PER PLOT PER DAY
#  Kr averaged across three van Genuchten retention curves (P1, P9, P13).
#  Se clamped to 0.001 minimum to avoid log(0) in Kr calculation.
#  Unit hydraulic gradient assumed (dPsi/dr = 1) for relative comparison.
###############################################################################

daily_by_plot_all_params <- daily_by_plot_vwc %>%
  mutate(
    # Effective saturation (Se) for each retention curve
    Se_P1  = pmax(0.001, (VWC_daily - vg_parms$theta_r[1]) / (vg_parms$theta_s[1] - vg_parms$theta_r[1])),
    Se_P9  = pmax(0.001, (VWC_daily - vg_parms$theta_r[2]) / (vg_parms$theta_s[2] - vg_parms$theta_r[2])),
    Se_P13 = pmax(0.001, (VWC_daily - vg_parms$theta_r[3]) / (vg_parms$theta_s[3] - vg_parms$theta_r[3])),

    # Relative hydraulic conductivity (Kr) — Mualem-van Genuchten
    Kr_P1  = Se_P1^0.5  * (1 - (1 - Se_P1^(1/vg_parms$m[1]))^vg_parms$m[1])^2,
    Kr_P9  = Se_P9^0.5  * (1 - (1 - Se_P9^(1/vg_parms$m[2]))^vg_parms$m[2])^2,
    Kr_P13 = Se_P13^0.5 * (1 - (1 - Se_P13^(1/vg_parms$m[3]))^vg_parms$m[3])^2,
    Kr_plot = (Kr_P1 + Kr_P9 + Kr_P13) / 3,

    # Molecular diffusion (cm2/day) — Millington-Quirk tortuosity model
    Diffusion_plot  = D0 * (VWC_daily^(10/3)) / (porosity^2),

    # Average pore water velocity (dimensionless, Kr/theta)
    Velocity_plot   = Kr_plot / VWC_daily,

    # Hydrodynamic dispersion (cm) — lambda * pore velocity
    Dispersion_plot = lambda * (Kr_plot / VWC_daily)
  )

###############################################################################
# SECTION 6: TREATMENT-LEVEL DAILY SUMMARIES
###############################################################################

daily_transport_full <- daily_by_plot_all_params %>%
  group_by(Date, Water) %>%
  summarise(
    n_plots            = n(),
    Diffusion_mean     = mean(Diffusion_plot,  na.rm = TRUE),
    Diffusion_se       = sd(Diffusion_plot,    na.rm = TRUE) / sqrt(n()),
    Pore_Velocity_mean = mean(Velocity_plot,   na.rm = TRUE),
    Pore_Velocity_se   = sd(Velocity_plot,     na.rm = TRUE) / sqrt(n()),
    Dispersion_mean    = mean(Dispersion_plot,  na.rm = TRUE),
    Dispersion_se      = sd(Dispersion_plot,   na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

# Labeling and sampling period subset (March 3 to April 13)
daily_transport_labeling <- daily_transport_full %>%
  filter(Date >= as.Date("2020-03-03") & Date <= as.Date("2020-04-13"))

###############################################################################
# SECTION 7: CALCULATE REDUCED/AVERAGE RATIOS FOR BOTH PERIODS
###############################################################################

calculate_ratios <- function(data, period_name) {
  summary <- data %>%
    group_by(Water) %>%
    summarise(
      Diffusion     = mean(Diffusion_mean,     na.rm = TRUE),
      Pore_Velocity = mean(Pore_Velocity_mean, na.rm = TRUE),
      Dispersion    = mean(Dispersion_mean,    na.rm = TRUE),
      .groups = "drop"
    )

  data.frame(
    Period    = period_name,
    Mechanism = c("Diffusion", "Avg. pore water velocity", "Hydrodynamic dispersion"),
    Reduced   = c(
      summary$Diffusion[summary$Water     == "Reduced"],
      summary$Pore_Velocity[summary$Water == "Reduced"],
      summary$Dispersion[summary$Water    == "Reduced"]
    ),
    Average   = c(
      summary$Diffusion[summary$Water     == "Average"],
      summary$Pore_Velocity[summary$Water == "Average"],
      summary$Dispersion[summary$Water    == "Average"]
    )
  ) %>%
    mutate(
      Ratio             = Reduced / Average,
      Percent_reduction = (1 - Ratio) * 100
    )
}

all_ratios <- bind_rows(
  calculate_ratios(daily_transport_full,     "Full Season"),
  calculate_ratios(daily_transport_labeling, "Labeling Period")
)

cat("=== TRANSPORT RATIOS (Reduced / Average) ===\n")
print(all_ratios %>%
        select(Period, Mechanism, Ratio, Percent_reduction) %>%
        mutate(
          Ratio             = round(Ratio, 3),
          Percent_reduction = round(Percent_reduction, 1)
        ))

###############################################################################
# SECTION 8: STATISTICAL TESTS
#  Welch's two-sample t-test on plot-level labeling period means.
#  n = 8 Average plots, n = 7 Reduced plots.
#  Pore velocity and dispersion log-transformed prior to testing (right-skewed).
#  Note: reductions are 32-40% but do not reach significance at this sample
#  size — consistent with a simplified model (see Supplementary Text B).
###############################################################################

labeling_plot_means <- daily_by_plot_all_params %>%
  filter(Date >= as.Date("2020-03-03") & Date <= as.Date("2020-04-13")) %>%
  group_by(Plot, Water) %>%
  summarise(
    Diffusion     = mean(Diffusion_plot,  na.rm = TRUE),
    Pore_Velocity = mean(Velocity_plot,   na.rm = TRUE),
    Dispersion    = mean(Dispersion_plot, na.rm = TRUE),
    .groups = "drop"
  )

# Confirm sample sizes
cat("\n=== SAMPLE SIZES ===\n")
labeling_plot_means %>%
  group_by(Water) %>%
  summarise(n = n(), plots = paste(sort(Plot), collapse = ", ")) %>%
  print()

# Welch's t-tests
set.seed(42)
tests <- list(
  Diffusion     = t.test(Diffusion          ~ Water, data = labeling_plot_means),
  Pore_Velocity = t.test(log(Pore_Velocity) ~ Water, data = labeling_plot_means),
  Dispersion    = t.test(log(Dispersion)    ~ Water, data = labeling_plot_means)
)

cat("\n=== WELCH'S T-TEST RESULTS (labeling period plot means) ===\n")
for (name in names(tests)) {
  sig <- ifelse(tests[[name]]$p.value < 0.001, "***",
         ifelse(tests[[name]]$p.value < 0.01,  "**",
         ifelse(tests[[name]]$p.value < 0.05,  "*", "ns")))
  cat(sprintf("%-20s: t = %5.2f, df = %4.1f, p = %.4f %s\n",
              name,
              tests[[name]]$statistic,
              tests[[name]]$parameter,
              tests[[name]]$p.value,
              sig))
}

###############################################################################
# SECTION 9: FIGURE 1E — GROUPED RATIO BAR PLOT
#  P-values from Welch's t-tests shown above each bar pair.
#  Diffusion: p = 0.101; Pore velocity / Dispersion: p = 0.142
###############################################################################

# Add p-values to ratio table for annotation
p_vals <- data.frame(
  Mechanism = c("Diffusion", "Avg. pore water velocity", "Hydrodynamic dispersion"),
  p_label   = c("P = 0.101", "P = 0.142", "P = 0.142")
)

plot_ratios <- all_ratios %>%
  mutate(
    Mechanism = factor(Mechanism,
                       levels = c("Diffusion",
                                  "Avg. pore water velocity",
                                  "Hydrodynamic dispersion")),
    Period = factor(Period, levels = c("Full Season", "Labeling Period"))
  ) %>%
  left_join(p_vals, by = "Mechanism")

p_ratios <- ggplot(plot_ratios,
                   aes(x = Mechanism, y = Ratio, fill = Period)) +
  geom_col(position = position_dodge(width = 0.8),
           width = 0.7, alpha = 0.8) +
  geom_hline(yintercept = 1, linetype = "dashed",
             color = "red", linewidth = 1) +
  geom_text(aes(label = sprintf("%.2f", Ratio)),
            position = position_dodge(width = 0.8),
            vjust = -0.5, size = 3.5) +
  # P-value annotations above each mechanism group
  geom_text(data = p_vals,
            aes(x = Mechanism, y = 1.20, label = p_label),
            inherit.aes = FALSE,
            size = 3, color = "gray30") +
  scale_fill_manual(values = c("Full Season"     = "black",
                               "Labeling Period" = "gray")) +
  labs(
    y = "Ratio (Reduced / Average)",
    x = "Transport Mechanism"
  ) +
  ylim(0, 1.3) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "top",
    legend.title    = element_blank(),
    axis.title      = element_text(face = "bold")
  )

ggsave("./figures/Fig1E_TransportRatios.svg", p_ratios,
       width = 6.5, height = 2.5, device = "svg")

cat("Saved: ./figures/Fig1E_TransportRatios.svg\n")
