# =============================================================================
# Fig. S1C — Above-ground shoot biomass under precipitation treatments
# 
# Description: Visualizes and statistically tests above-ground biomass
#              at two sampling timepoints (Mar 12, Apr 13) under average
#              and reduced precipitation treatments. Automatically selects
#              between original and log-transformed response based on
#              assumption testing (Shapiro-Wilk, Levene's test).
#
# Data:   Download from Zenodo [https://doi.org/XXXXXXXXXX] and place in ./data/
#          Required file: plant_data/plant_biomass.txt
# Output: ./figures/figS1C_shoot_biomass.svg
#
# Author: Nayela Zeba
# Date:   2026
# =============================================================================

library(tidyverse)
library(car)
library(emmeans)
library(lme4)
library(lmerTest)

# -----------------------------------------------------------------------------
# Load and prepare data
# -----------------------------------------------------------------------------

shoot_biomass <- read.table(
  file   = "./plant_data/plant_biomass.txt",
  sep    = "\t",
  header = TRUE
)

shoot_bio_l4 <- shoot_biomass %>%
  filter(Labeling == "L4") %>%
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
    Harvest    = factor(Harvest,    levels = c("Mar 12", "Apr 13")),
    Treatment  = factor(Treatment,  levels = c("Average", "Reduced")),
    Plot       = factor(Plot)
  )

# -----------------------------------------------------------------------------
# Figure
# -----------------------------------------------------------------------------

fig_shoot_biomass <- ggplot(
  shoot_bio_l4,
  aes(x = Harvest, y = Abvgnd_Biomass_wt_g, fill = Treatment)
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
  scale_fill_viridis_d(option = "D") +
  labs(
    x    = "Timepoint",
    y    = "Above-ground biomass (g)",
    fill = "Water"
  ) +
  theme_gray(base_size = 13) +
  theme(
    strip.text     = element_text(face = "bold"),
    axis.title     = element_text(face = "bold"),
    legend.position = "none"
  )

fig_shoot_biomass

ggsave(
  "./figures/figS1C_shoot_biomass.svg",
  fig_shoot_biomass,
  width  = 3,
  height = 3,
  dpi    = 300
)

# -----------------------------------------------------------------------------
# Statistical analysis — mixed-effects model with assumption testing
# -----------------------------------------------------------------------------

shoot_bio_l4$Abvgnd_Biomass_wt_g_log <- log(shoot_bio_l4$Abvgnd_Biomass_wt_g)

m_orig <- lmer(Abvgnd_Biomass_wt_g     ~ Treatment * Harvest + (1 | Plot), data = shoot_bio_l4)
m_log  <- lmer(Abvgnd_Biomass_wt_g_log ~ Treatment * Harvest + (1 | Plot), data = shoot_bio_l4)

# Normality of residuals
shap_orig <- shapiro.test(residuals(m_orig))
shap_log  <- shapiro.test(residuals(m_log))
cat("Shapiro-Wilk — original: p =", round(shap_orig$p.value, 4),
    "| log: p =",                    round(shap_log$p.value,  4), "\n")

# Homogeneity of variance
lev_orig <- leveneTest(Abvgnd_Biomass_wt_g     ~ Treatment * Harvest, data = shoot_bio_l4)
lev_log  <- leveneTest(Abvgnd_Biomass_wt_g_log ~ Treatment * Harvest, data = shoot_bio_l4)
cat("Levene's test — original: p =", round(lev_orig[["Pr(>F)"]][1], 4),
    "| log: p =",                     round(lev_log[["Pr(>F)"]][1],  4), "\n\n")

# Select scale: prefer log if it improves normality; fall back to log as default
# when neither passes, since log is more conservative for skewed biomass data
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
  cat("-> Using LOG-TRANSFORMED data (default for biomass with poor normality)\n\n")
}

final_model <- if (use_log) m_log else m_orig

# ANOVA table (Type III)
anova_tbl      <- anova(final_model, type = 3)
interaction_p  <- anova_tbl["Treatment:Harvest", "Pr(>F)"]
print(anova_tbl)

# -----------------------------------------------------------------------------
# Post-hoc comparisons
# -----------------------------------------------------------------------------

if (!is.na(interaction_p) && interaction_p < 0.05) {
  cat("\nSignificant interaction — comparing treatments within each harvest:\n\n")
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
  cat("\nNo significant interaction — testing main effects:\n\n")
  cat("Treatment effect:\n")
  print(pairs(emmeans(final_model, ~ Treatment), adjust = "bonferroni"))
  cat("\nHarvest effect:\n")
  print(pairs(emmeans(final_model, ~ Harvest), adjust = "bonferroni"))
}

# -----------------------------------------------------------------------------
# Descriptive statistics (original scale)
# -----------------------------------------------------------------------------

cat("\n--- Descriptive statistics (original scale) ---\n")
shoot_bio_l4 %>%
  group_by(Treatment, Harvest) %>%
  summarise(
    n    = n(),
    mean = round(mean(Abvgnd_Biomass_wt_g, na.rm = TRUE), 4),
    sd   = round(sd(Abvgnd_Biomass_wt_g,   na.rm = TRUE), 4),
    .groups = "drop"
  ) %>%
  print()
