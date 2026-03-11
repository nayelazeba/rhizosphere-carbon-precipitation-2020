# =============================================================================
# Fig. S1D — Grass height across the 2019-2020 growing season
#
# Description: Visualizes and statistically tests grass height across
#              multiple timepoints under average and reduced precipitation
#              treatments. Date treated as a categorical factor to enable
#              post-hoc comparisons at specific growth stages.
#              Automatically selects between original and log-transformed
#              response based on assumption testing (Shapiro-Wilk,
#              Levene's test).
#
# Data:   Download from Zenodo [https://doi.org/XXXXXXXXXX] and place in ./data/
#          Required file: plant_data/plant_height.txt
# Output: ./figures/figS1D_grass_height.svg
#
# Author: Nayela Zeba
# Date:   2026
# =============================================================================

library(tidyverse)
library(lubridate)
library(car)
library(emmeans)
library(lme4)
library(lmerTest)

# -----------------------------------------------------------------------------
# Load and prepare data
# -----------------------------------------------------------------------------

height_raw <- read.table(
  file   = "./plant_data/plant_height.txt",
  sep    = "\t",
  header = TRUE
)

height <- height_raw %>%
  mutate(
    Date = as.Date(Date, format = "%m/%d/%y")
  ) %>%
  arrange(Date) %>%
  mutate(
    # Formatted label preserving chronological order as a factor
    Date_Label  = factor(format(Date, "%b %d\n'%y"), levels = unique(format(Date, "%b %d\n'%y"))),
    Date_Factor = factor(Date),
    Treatment   = case_when(
      Treatment == "F" ~ "Average",
      Treatment == "H" ~ "Reduced",
      TRUE ~ Treatment
    ),
    Treatment = factor(Treatment, levels = c("Average", "Reduced")),
    Plot      = factor(Plot)
  )

# -----------------------------------------------------------------------------
# Figure
# -----------------------------------------------------------------------------

fig_height <- ggplot(
  height,
  aes(x = Date_Label, y = H_cm, fill = Treatment)
) +
  geom_boxplot(
    position      = position_dodge(width = 0.8),
    width         = 0.7,
    alpha         = 0.6,
    outlier.shape = NA
  ) +
  geom_point(
    position    = position_dodge(width = 0.8),
    size        = 1,
    alpha       = 0.6,
    show.legend = FALSE
  ) +
  scale_fill_viridis_d(option = "D", name = "Water") +
  labs(
    x = "Date",
    y = "Grass height (cm)"
  ) +
  theme_gray(base_size = 14) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position  = "none",
    axis.title       = element_text(face = "bold"),
    axis.text.x      = element_text(angle = 45, hjust = 1)
  )

fig_height

ggsave(
  "./figures/figS1D_grass_height.svg",
  fig_height,
  width  = 6,
  height = 3,
  dpi    = 300
)

# -----------------------------------------------------------------------------
# Statistical analysis — mixed-effects model with assumption testing
# -----------------------------------------------------------------------------

# Date treated as categorical to test treatment effects at specific growth stages
height$H_cm_log <- log(height$H_cm)

m_orig <- lmer(H_cm     ~ Treatment * Date_Factor + (1 | Plot), data = height)
m_log  <- lmer(H_cm_log ~ Treatment * Date_Factor + (1 | Plot), data = height)

# Normality of residuals
shap_orig <- shapiro.test(residuals(m_orig))
shap_log  <- shapiro.test(residuals(m_log))
cat("Shapiro-Wilk — original: p =", round(shap_orig$p.value, 4),
    "| log: p =",                    round(shap_log$p.value,  4), "\n")

# Homogeneity of variance (tested against full interaction)
lev_orig <- leveneTest(residuals(m_orig) ~ Treatment * Date_Factor, data = height)
lev_log  <- leveneTest(residuals(m_log)  ~ Treatment * Date_Factor, data = height)
cat("Levene's test — original: p =", round(lev_orig[["Pr(>F)"]][1], 4),
    "| log: p =",                     round(lev_log[["Pr(>F)"]][1],  4), "\n\n")

# Select scale: prefer log if it improves normality; fall back to log as default
# when neither passes, since height data is often right-skewed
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
  cat("-> Using LOG-TRANSFORMED data (default for height data with poor normality)\n\n")
}

final_model <- if (use_log) m_log else m_orig

# ANOVA table (Type III)
anova_tbl     <- anova(final_model, type = 3)
interaction_p <- anova_tbl["Treatment:Date_Factor", "Pr(>F)"]
print(anova_tbl)

# -----------------------------------------------------------------------------
# Post-hoc comparisons
# -----------------------------------------------------------------------------

if (!is.na(interaction_p) && interaction_p < 0.05) {
  cat("\nSignificant interaction — comparing treatments at each date:\n\n")
  emm <- emmeans(final_model, ~ Treatment | Date_Factor)

  if (use_log) {
    cat("Pairwise contrasts (log scale):\n")
    print(pairs(emm, adjust = "bonferroni"))
    cat("\nBack-transformed ratios (original scale):\n")
    print(pairs(emm, type = "response", adjust = "bonferroni"))
    cat("\nEstimated means (back-transformed):\n")
    print(emmeans(final_model, ~ Treatment * Date_Factor, type = "response"))
  } else {
    print(pairs(emm, adjust = "bonferroni"))
    cat("\nEstimated means:\n")
    print(emmeans(final_model, ~ Treatment * Date_Factor))
  }
} else {
  cat("\nNo significant interaction — testing main effects:\n\n")
  cat("Treatment effect:\n")
  print(pairs(emmeans(final_model, ~ Treatment), adjust = "bonferroni"))
  cat("\nDate effect:\n")
  print(pairs(emmeans(final_model, ~ Date_Factor), adjust = "bonferroni"))
}

# -----------------------------------------------------------------------------
# Descriptive statistics (original scale)
# -----------------------------------------------------------------------------

cat("\n--- Descriptive statistics (original scale) ---\n")
height %>%
  group_by(Treatment, Date_Label) %>%
  summarise(
    n    = n(),
    mean = round(mean(H_cm, na.rm = TRUE), 4),
    sd   = round(sd(H_cm,   na.rm = TRUE), 4),
    .groups = "drop"
  ) %>%
  print()
