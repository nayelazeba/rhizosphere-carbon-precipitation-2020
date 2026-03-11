# =============================================================================
# Fig. S1A — Atom % ¹³C in aboveground biomass under precipitation treatments
#
# Description: Visualizes and statistically tests atom % ¹³C in aboveground
#              biomass at two sampling timepoints (Mar 12, Apr 13) under average
#              and reduced precipitation treatments. Unlabeled (12C) controls
#              are shown in gray for reference but excluded from statistical
#              analyses. Automatically selects between original and
#              log-transformed response based on assumption testing
#              (Shapiro-Wilk, Levene's).
#
# Data:   Download from Zenodo [https://doi.org/XXXXXXXXXX] and place in ./data/
#          Required file: irms/abvgnd_irms.txt
# Output: ./figures/figS1A_shoot_atom_pct_13C.svg
# =============================================================================

library(tidyverse)
library(car)
library(emmeans)
library(lme4)
library(lmerTest)

# -----------------------------------------------------------------------------
# Load and prepare data
# -----------------------------------------------------------------------------

shoot <- read.table(
  file   = "./irms/abvgnd_irms.txt",
  sep    = "\t",
  header = TRUE
)

# Unlabeled (12C) controls — shown in figure for background reference only
shoot_12c <- shoot %>%
  filter(Isotope == "C12" & Labeling == "L4") %>%
  mutate(
    Treatment = "Unlabeled",
    Harvest   = case_when(
      Harvest == "T0" ~ "Mar 12",
      Harvest == "T1" ~ "Apr 13",
      TRUE ~ Harvest
    )
  )

# 13C-labeled samples — used for figure and statistical analyses
shoot_13c <- shoot %>%
  filter(Labeling == "L4", Isotope == "C13") %>%
  mutate(
    Treatment = case_when(
      Treatment == "H" ~ "Reduced",
      Treatment == "F" ~ "Average",
      TRUE ~ Treatment
    ),
    Harvest = case_when(
      Harvest == "T0" ~ "Mar 12",
      Harvest == "T1" ~ "Apr 13",
      TRUE ~ Harvest
    ),
    Treatment = factor(Treatment, levels = c("Average", "Reduced")),
    Harvest   = factor(Harvest,   levels = c("Mar 12", "Apr 13")),
    Plot      = factor(Plot)
  )

# Combined dataset for figure (controls + labeled)
shoot_combined <- bind_rows(shoot_13c, shoot_12c) %>%
  mutate(
    Treatment = factor(Treatment, levels = c("Unlabeled", "Average", "Reduced")),
    Harvest   = factor(Harvest,   levels = c("Mar 12", "Apr 13"))
  )

# -----------------------------------------------------------------------------
# Figure (unlabeled controls shown in gray)
# -----------------------------------------------------------------------------

fig_shoot_13c <- ggplot(
  shoot_combined,
  aes(x = Harvest, y = atm_pct_13C, fill = Treatment)
) +
  geom_boxplot(
    outlier.shape = NA,
    alpha         = 0.7,
    width         = 0.6,
    position      = position_dodge(width = 0.8)
  ) +
  geom_point(
    position = position_dodge(width = 0.8),
    size     = 2,
    alpha    = 0.5
  ) +
  scale_fill_manual(values = c(
    "Unlabeled" = "gray80",
    "Average"   = "#440154FF",  # Viridis dark purple
    "Reduced"   = "#FDE725FF"   # Viridis yellow
  )) +
  labs(
    x    = "Timepoint",
    y    = expression(bold("Above-ground atom %"^13*"C")),
    fill = "Water"
  ) +
  theme_gray(base_size = 13) +
  theme(
    axis.title      = element_text(face = "bold"),
    legend.position = "top"
  )

fig_shoot_13c

ggsave(
  "./figures/figS1A_shoot_atom_pct_13C.svg",
  fig_shoot_13c,
  width  = 4,
  height = 4,
  dpi    = 300
)

# -----------------------------------------------------------------------------
# Statistical analysis - mixed-effects model with assumption testing
# (13C-labeled samples only)
# -----------------------------------------------------------------------------

shoot_13c$atm_pct_13C_log <- log(shoot_13c$atm_pct_13C)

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
cat("Levene's test - original: p =", round(lev_orig[["Pr(>F)"]][1], 4),
    "| log: p =",                     round(lev_log[["Pr(>F)"]][1],  4), "\n\n")

# Select scale: prefer log if it improves normality; fall back to log as default
# when neither passes, since atom % 13C values are typically right-skewed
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

# ANOVA table (Type III)
anova_tbl     <- anova(final_model, type = 3)
interaction_p <- anova_tbl["Treatment:Harvest", "Pr(>F)"]
print(anova_tbl)

# -----------------------------------------------------------------------------
# Post-hoc comparisons
# -----------------------------------------------------------------------------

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

# -----------------------------------------------------------------------------
# Descriptive statistics (original scale)
# -----------------------------------------------------------------------------

cat("\n--- Descriptive statistics (original scale) ---\n")
shoot_13c %>%
  group_by(Treatment, Harvest) %>%
  summarise(
    n    = n(),
    mean = round(mean(atm_pct_13C, na.rm = TRUE), 4),
    sd   = round(sd(atm_pct_13C,   na.rm = TRUE), 4),
    .groups = "drop"
  ) %>%
  print()
