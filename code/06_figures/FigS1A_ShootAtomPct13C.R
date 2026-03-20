###############################################################################
#  FIGURE S1 PANEL A: Atom % 13C in Aboveground Biomass
#  -------------------------------------------------------------------------
#  Boxplot of atom % 13C in aboveground biomass under Average and Reduced
#  precipitation treatments at T0 (March 12) and T1 (April 13), 2020.
#  Unlabeled 12C control samples shown in gray for reference only.
#
#  Statistical analyses performed on 13C-labeled samples only
#  (Average: n = 5, Reduced: n = 6).
#
#  Statistical analysis: see FigS1A_Stats_ShootAtom13C.R
#  (two-way mixed-effects ANOVA; P_water = 0.070, P_time < 0.001,
#  P_water x time = 0.564)
#
#  Input:  ./data/irms/abvgnd_irms.txt
#  Output: ./figures/FigS1A_ShootAtom13C.svg
#
#  DATA FILES: Download from Zenodo [DOI] and place in a /data folder at the
#  repo root, or update the file paths below to match your local structure.
#  See README.md for full instructions.
###############################################################################

library(tidyverse)

###############################################################################
# SECTION 1: LOAD AND PREPARE DATA
###############################################################################

shoot <- read.table(
  file   = "./data/irms/abvgnd_irms.txt",
  sep    = "\t",
  header = TRUE
)

# Unlabeled 12C controls — shown for background reference, excluded from stats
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

###############################################################################
# SECTION 2: FIGURE S1A
#  P-values from two-way mixed-effects ANOVA on 13C-labeled samples only.
#  See FigS1A_Stats_ShootAtom13C.R for full statistical output.
###############################################################################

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

  # P-value annotations (from lmerTest ANOVA; see FigS1A_Stats_ShootAtom13C.R)
  annotate("text", x = 0.6, y = 12.5,
           label = "P[water] == 0.070", parse = TRUE,
           size = 3.5, fontface = "bold", hjust = 0) +
  annotate("text", x = 0.6, y = 11.5,
           label = "P[time] < 0.001", parse = TRUE,
           size = 3.5, fontface = "bold", hjust = 0) +
  annotate("text", x = 0.6, y = 10.5,
           label = "P[water %*% time] == 0.564", parse = TRUE,
           size = 3.5, fontface = "italic", hjust = 0) +

  scale_fill_manual(values = c(
    "Unlabeled" = "gray80",
    "Average"   = "#440154FF",
    "Reduced"   = "#FDE725FF"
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

ggsave(
  "./figures/FigS1A_ShootAtom13C.svg",
  fig_shoot_13c,
  width  = 4,
  height = 4,
  device = "svg"
)

cat("Saved: ./figures/FigS1A_ShootAtom13C.svg\n")
