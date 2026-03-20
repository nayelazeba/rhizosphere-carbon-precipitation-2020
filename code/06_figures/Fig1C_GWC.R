###############################################################################
#  FIGURE 1 PANEL C: Gravimetric Water Content at Sampling Timepoints
#  -------------------------------------------------------------------------
#  Boxplot of gravimetric water content (GWC) under Average and Reduced
#  precipitation treatments at T0 (March 12) and T1 (April 13), 2020.
#
#  Statistical analysis: see Fig1C_Stats_GWC.R
#  (two-way mixed-effects ANOVA with Bonferroni-corrected post-hoc comparisons;
#  precipitation x time: F1,17.8 = 28.23, p < 0.001; ns at Mar 12,
#  p < 0.001 at Apr 13)
#
#  Input:  ./data/GWC_long.txt
#  Output: ./figures/Fig1C_GWC.svg
#
#  DATA FILES: Download from Zenodo [DOI] and place in a /data folder at the
#  repo root, or update the file paths below to match your local structure.
#  See README.md for full instructions.
###############################################################################

library(tidyverse)

###############################################################################
# SECTION 1: LOAD AND PREPARE GWC DATA
###############################################################################

gwc <- read.table("./data/GWC_long.txt", sep = "\t", header = TRUE, row.names = 1)

# Filter to 2020 labeling experiment (L4), recode treatment and timepoint labels
gwc_2020 <- gwc %>%
  filter(Labeling == "L4") %>%
  filter(!is.na(GWC)) %>%
  mutate(
    Water = case_when(
      Water == "half" ~ "Reduced",
      Water == "full" ~ "Average",
      TRUE ~ Water
    ),
    Harvest = case_when(
      Harvest == "T0" ~ "Mar 12",
      Harvest == "T1" ~ "Apr 13",
      TRUE ~ Harvest
    )
  ) %>%
  mutate(Harvest = factor(Harvest, levels = c("Mar 12", "Apr 13")))

###############################################################################
# SECTION 2: FIGURE 1C — GWC BOXPLOT
#  Significance annotations from Bonferroni-corrected post-hoc emmeans:
#    Mar 12: ns (p = 0.887)
#    Apr 13: p < 0.001
#  Overall interaction: P_water x time < 0.001
###############################################################################

gwc_p <- ggplot(gwc_2020, aes(x = Harvest, y = GWC, fill = Water)) +
  geom_boxplot(
    position = position_dodge(width = 0.8),
    width     = 0.6,
    alpha     = 0.7
  ) +
  geom_point(
    position = position_dodge(width = 0.8),
    size     = 2,
    alpha    = 0.5
  ) +

  # Significance brackets — Mar 12 (ns) and Apr 13 (p < 0.001)
  # Bracket y positions approximate; adjust to match your data range
  annotate("segment", x = 0.8, xend = 1.2, y = 0.205, yend = 0.205) +
  annotate("segment", x = 0.8, xend = 0.8, y = 0.200, yend = 0.205) +
  annotate("segment", x = 1.2, xend = 1.2, y = 0.200, yend = 0.205) +
  annotate("text", x = 1.0, y = 0.210, label = "ns", size = 3.5) +

  annotate("segment", x = 1.8, xend = 2.2, y = 0.205, yend = 0.205) +
  annotate("segment", x = 1.8, xend = 1.8, y = 0.200, yend = 0.205) +
  annotate("segment", x = 2.2, xend = 2.2, y = 0.200, yend = 0.205) +
  annotate("text", x = 2.0, y = 0.210, label = "P < 0.001", size = 3.5) +

  # Overall interaction p-value
  annotate("text", x = 0.6, y = 0.200,
           label = "P[water %*% time] < 0.001", parse = TRUE,
           size = 3.5, fontface = "bold", hjust = 0) +

  scale_fill_viridis_d() +
  labs(
    x    = "Timepoint",
    y    = expression(bold(atop("Gravimetric Water Content", "(g g"^-1*" dry soil)"))),
    fill = "Water"
  ) +
  theme_gray() +
  theme(
    legend.position = "none",
    axis.title      = element_text(face = "bold"),
    plot.title      = element_text(hjust = 0.5)
  )

ggsave("./figures/Fig1C_GWC.svg", gwc_p,
       width = 3, height = 3, device = "svg")

cat("Saved: ./figures/Fig1C_GWC.svg\n")
