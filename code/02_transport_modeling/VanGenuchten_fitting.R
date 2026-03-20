###############################################################################
#  VAN GENUCHTEN PARAMETER FITTING
#  -------------------------------------------------------------------------
#  Fits van Genuchten (1980) soil water retention curves to pressure plate
#  data from three plots at Hopland Research and Extension Center, CA.
#  Fitted parameters (theta_r, theta_s, alpha, n) are used downstream in:
#    - Fig1_VWC_MatricPotential.R  (daily psi and Kr from EC-5 sensor data)
#    - Fig1E_TransportModeling.R   (rhizodeposit transport capacity modeling)
#
#  Model: theta(h) = theta_r + (theta_s - theta_r) / (1 + (alpha*h)^n)^m
#  where m = 1 - 1/n (Mualem constraint)
#
#  A saturation pseudo-point is added at h = 1 cm H2O using porosity
#  estimated from bulk density (theta_s = 1 - BD/2.65).
#
#  Input:  ./data/water_release_cki.csv
#  Output: ./data/vg_parameters_fitted.csv
#          ./figures/VanGenuchten_RetentionCurves.svg
#
#  DATA FILES: Download from Zenodo [DOI] and place in a /data folder at the
#  repo root, or update the file paths below to match your local structure.
#  See README.md for full instructions.
###############################################################################

library(tidyverse)
library(minpack.lm)

###############################################################################
# SECTION 1: VAN GENUCHTEN MODEL FUNCTION
#  h     = matric potential head (cm H2O, positive)
#  thr   = residual water content (m3/m3)
#  ths   = saturated water content (m3/m3)
#  alpha = air-entry scaling parameter (1/cm)
#  n     = pore size distribution index (dimensionless, n > 1)
###############################################################################

vg_fun <- function(h, thr, ths, alpha, n) {
  m     <- 1 - 1/n
  theta <- thr + (ths - thr) / ((1 + (alpha * h)^n)^m)
  return(theta)
}

###############################################################################
# SECTION 2: LOAD AND PREPROCESS PRESSURE PLATE DATA
###############################################################################

df <- read.csv("./data/water_release_cki.csv")

# Convert pressure from MPa to cm H2O (1 MPa = 10197.16 cm H2O)
df_clean <- df %>%
  mutate(Pressure_cm = abs(Pressure_Mpa) * 10197.16)

###############################################################################
# SECTION 3: ADD SATURATION PSEUDO-POINT
#  Pressure plate measurements begin at > 0 pressure, so saturation is not
#  directly measured. A pseudo-point at h = 1 cm H2O is added using porosity
#  estimated from bulk density (BD): theta_s = 1 - BD/particle_density
#  Particle density assumed = 2.65 g/cm3 (standard mineral soil).
###############################################################################

df_augmented <- df_clean %>%
  mutate(Porosity = 1 - (BDENS / 2.65)) %>%
  group_by(Plot) %>%
  group_modify(~ {
    sat_row <- data.frame(
      Pressure_cm  = 1,
      VWC          = first(.x$Porosity),
      BDENS        = first(.x$BDENS),
      Pressure_Mpa = 0
    )
    bind_rows(sat_row, .x)
  }) %>%
  ungroup()

###############################################################################
# SECTION 4: FIT VAN GENUCHTEN MODEL PER PLOT
#  Uses Levenberg-Marquardt nonlinear least squares (nlsLM) for robust
#  convergence. Parameter bounds constrained to physically meaningful ranges.
###############################################################################

rep_parameters <- df_augmented %>%
  group_by(Plot) %>%
  group_modify(~ {
    fit <- nlsLM(
      VWC ~ vg_fun(Pressure_cm, thr, ths, alpha, n),
      data    = .x,
      start   = list(thr = 0.02, ths = 0.45, alpha = 0.01, n = 1.2),
      lower   = c(thr = 0,   ths = 0.3, alpha = 0.00001, n = 1.01),
      upper   = c(thr = 0.1, ths = 0.6, alpha = 0.5,     n = 3.00),
      control = nls.lm.control(maxiter = 1000)
    )
    coefs <- summary(fit)$coefficients
    data.frame(
      term     = rownames(coefs),
      estimate = coefs[, "Estimate"]
    )
  })

# Pivot to wide format and add m = 1 - 1/n
plot_params <- rep_parameters %>%
  pivot_wider(names_from = term, values_from = estimate) %>%
  mutate(m = 1 - 1/n)

cat("=== Fitted Van Genuchten Parameters ===\n")
print(plot_params)

# Save fitted parameters for use in downstream scripts
write.csv(plot_params, "./data/vg_parameters_fitted.csv", row.names = FALSE)
cat("Saved: ./data/vg_parameters_fitted.csv\n")

###############################################################################
# SECTION 5: PLOT RETENTION CURVES WITH RAW DATA
###############################################################################

# Generate smooth curves from fitted parameters
curve_data <- plot_params %>%
  expand_grid(Pressure_cm = 10^seq(0, 6.5, length.out = 300)) %>%
  mutate(pred_VWC = vg_fun(Pressure_cm, thr, ths, alpha, n))

p_retention <- ggplot() +
  # Fitted model curves
  geom_line(data  = curve_data,
            aes(x = Pressure_cm, y = pred_VWC, color = factor(Plot)),
            linewidth = 1) +
  # Raw pressure plate measurements
  geom_point(data = df_clean,
             aes(x = Pressure_cm, y = VWC, color = factor(Plot)),
             size = 2.5) +
  # Saturation pseudo-points (hollow circles)
  geom_point(data  = filter(df_augmented, Pressure_cm == 1),
             aes(x = Pressure_cm, y = VWC, color = factor(Plot)),
             shape = 1, size = 4, stroke = 1.2) +
  scale_x_log10(
    breaks = 10^c(0:6),
    labels = scales::trans_format("log10", scales::math_format(10^.x))
  ) +
  labs(
    x       = "Matric suction (cm H\u2082O, log scale)",
    y       = expression(Volumetric ~ water ~ content ~ (m^3*"/"*m^3)),
    color   = "Plot",
    caption = "Hollow circles = saturation pseudo-points estimated from bulk density"
  ) +
  theme_bw(base_size = 12)

print(p_retention)

ggsave("./figures/VanGenuchten_RetentionCurves.svg", p_retention,
       width = 6, height = 4, device = "svg")

cat("Saved: ./figures/VanGenuchten_RetentionCurves.svg\n")
