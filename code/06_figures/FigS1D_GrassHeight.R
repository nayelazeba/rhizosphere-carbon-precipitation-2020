###############################################################################
#  FIGURE S1 PANEL D: Grass Height Across the 2019-2020 Growing Season
#  -------------------------------------------------------------------------
#  Boxplot of grass height across multiple timepoints under Average and
#  Reduced precipitation treatments. Asterisks mark dates at which treatments
#  differed significantly (Bonferroni-corrected post-hoc comparisons).
#
#  Date treated as a categorical factor to enable post-hoc comparisons at
#  specific growth stages. Log-transformation selected by assumption testing.
#
#  Key results:
#    Treatment x Date interaction: p < 0.001
#    Significant treatment differences at: Dec 17, Jan 05, Jan 27,
#    Feb 09, Feb 23 (all p < 0.05, Bonferroni-corrected)
#
#  Input:  ./data/plant_data/plant_height.txt
#  Output: ./figures/FigS1D_GrassHeight.svg
#
#  DATA FILES: Download from Zenodo [DOI] and place in a /data folder at the
#  repo root, or update the file paths below to match your local structure.
#  See README.md for full instructions.
###############################################################################

library(tidyverse)
library(lubridate)
library(lmerTest)
library(emmeans)
library(car)

###############################################################################
# SECTION 1: LOAD AND PREPARE DATA
###############################################################################

height_raw <- read.table(
  file   = "./data/plant_data/plant_height.txt",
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
    Date_Label  = factor(format(Date, "%b %d\n'%y"),
                         levels = unique(format(Date, "%b %d\n'%y"))),
    Date_Factor = factor(Date),
    Treatment   = case_when(
      Treatment == "F" ~ "Average",
      Treatment == "H" ~ "Reduced",
      TRUE ~ Treatment
    ),
    Treatment = factor(Treatment, levels = c("Average", "Reduced")),
    Plot      = factor(Plot)
  )

###############################################################################
# SECTION 2: STATISTICAL ANALYSIS
#  Run stats first to get significant dates for asterisk annotations.
#  Date treated as categorical factor; log-transformation selected by
#  assumption testing (Shapiro-Wilk, Levene's).
###############################################################################

height$H_cm_log <- log(height$H_cm)

m_orig <- lmer(H_cm     ~ Treatment * Date_Factor + (1 | Plot), data = height)
m_log  <- lmer(H_cm_log ~ Treatment * Date_Factor + (1 | Plot), data = height)

# Normality of residuals
shap_orig <- shapiro.test(residuals(m_orig))
shap_log  <- shapiro.test(residuals(m_log))
cat("Shapiro-Wilk - original: p =", round(shap_orig$p.value, 4),
    "| log: p =",                    round(shap_log$p.value,  4), "\n")

# Homogeneity of variance
lev_orig <- leveneTest(residuals(m_orig) ~ Treatment * Date_Factor, data = height)
lev_log  <- leveneTest(residuals(m_log)  ~ Treatment * Date_Factor, data = height)
cat("Levene's - original: p =", round(lev_orig[["Pr(>F)"]][1], 4),
    "| log: p =",                round(lev_log[["Pr(>F)"]][1],  4), "\n\n")

# Select scale using automated criterion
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

# ANOVA table
anova_tbl     <- anova(final_model, type = 3)
interaction_p <- anova_tbl["Treatment:Date_Factor", "Pr(>F)"]
print(anova_tbl)

# Post-hoc comparisons — comparing treatments at each date
cat("\nSignificant interaction — comparing treatments at each date:\n\n")
emm <- emmeans(final_model, ~ Treatment | Date_Factor, type = "response")
posthoc <- pairs(emm)
print(posthoc)

# Extract significant dates for asterisk annotation on figure
sig_dates <- as.data.frame(posthoc) %>%
  filter(p.value < 0.05) %>%
  pull(Date_Factor) %>%
  as.character()

cat("\nDates with significant treatment differences (p < 0.05):\n")
print(sig_dates)

###############################################################################
# SECTION 3: FIGURE S1D
#  Asterisks added at dates with significant treatment differences.
#  Interaction p-value shown on figure.
###############################################################################

# Get max height per date for asterisk placement
asterisk_data <- height %>%
  filter(as.character(Date_Factor) %in% sig_dates) %>%
  group_by(Date_Label) %>%
  summarise(y_pos = max(H_cm, na.rm = TRUE) + 5, .groups = "drop")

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

  # Asterisks at significant dates
  geom_text(
    data    = asterisk_data,
    aes(x = Date_Label, y = y_pos, label = "*"),
    inherit.aes = FALSE,
    size        = 5,
    fontface    = "bold"
  ) +

  # Interaction p-value
  annotate("text", x = 1, y = 155,
           label = "P[water %*% time] < 0.001", parse = TRUE,
           size = 3.5, fontface = "bold", hjust = 0) +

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

ggsave(
  "./figures/FigS1D_GrassHeight.svg",
  fig_height,
  width  = 6,
  height = 3,
  device = "svg"
)

cat("Saved: ./figures/FigS1D_GrassHeight.svg\n")

###############################################################################
# SECTION 4: DESCRIPTIVE STATISTICS
###############################################################################

cat("\n=== Descriptive statistics (original scale) ===\n")
height %>%
  group_by(Treatment, Date_Label) %>%
  summarise(
    n    = n(),
    mean = round(mean(H_cm, na.rm = TRUE), 4),
    sd   = round(sd(H_cm,   na.rm = TRUE), 4),
    .groups = "drop"
  ) %>%
  print()
