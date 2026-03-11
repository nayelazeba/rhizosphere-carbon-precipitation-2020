###############################################################################
#  FIGURE 1 PANEL C: Gravimetric Water Content at Sampling Timepoints
#  -------------------------------------------------------------------------
#  Boxplot of gravimetric water content (GWC) under Average and Reduced
#  precipitation treatments at T0 (March 12) and T1 (April 13), 2020.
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
  scale_fill_viridis_d() +
  labs(
    x    = "Timepoint",
    y    = expression(bold(atop("Gravimetric Water Content", "(g g"^-1*" dry soil)"))),
    fill = "Treatment"
  ) +
  theme_gray() +
  theme(
    legend.position = "none",
    axis.title      = element_text(face = "bold"),
    plot.title      = element_text(hjust = 0.5)
  )

ggsave("./figures/Fig1C_GWC.svg", gwc_p,
       width = 3, height = 2.5, device = "svg")
