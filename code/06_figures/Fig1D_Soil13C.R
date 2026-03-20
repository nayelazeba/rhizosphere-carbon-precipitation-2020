###############################################################################
#  FIGURE 1 PANEL D: Surrounding Soil atom % 13C at Sampling Timepoints
#  -------------------------------------------------------------------------
#  Boxplot of atom % 13C in surrounding rhizosphere soil under Average and
#  Reduced precipitation treatments at T0 (March 12) and T1 (April 13), 2020.
#  Unlabeled 12C control samples shown in gray for reference only.
#
#  Statistical analysis: see Fig1D_Stats_Soil13C.R
#  (two-way mixed-effects ANOVA; P_water = 0.073, P_water x time = 0.218)
#
#  Input:  ./data/rhizo_influ_soil_irms.txt
#  Output: ./figures/Fig1D_Soil13C.svg
#
#  DATA FILES: Download from Zenodo [DOI] and place in a /data folder at the
#  repo root, or update the file paths below to match your local structure.
#  See README.md for full instructions.
###############################################################################

library(tidyverse)

###############################################################################
# SECTION 1: LOAD AND PREPARE DATA
###############################################################################

soil <- read.table("./data/rhizo_influ_soil_irms.txt",
                        sep = "\t", header = TRUE, row.names = 1)

# Unlabeled 12C control samples (for visual reference only — excluded from stats)
soil_12c <- soil %>%
  filter(Isotope == "C12" & Labeling == "L4") %>%
  mutate(
    Treatment = "Unlabeled",
    Harvest = case_when(
      Harvest == "T0" ~ "Mar 12",
      Harvest == "T1" ~ "Apr 13",
      TRUE ~ Harvest
    )
  )

# 13C labeled samples — main dataset (n = 5 Average, n = 6 Reduced)
soil_2020 <- soil %>%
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
    )
  )

# Combine 13C and unlabeled control for plotting
soil_combined <- bind_rows(soil_2020, soil_12c) %>%
  mutate(
    Treatment = factor(Treatment, levels = c("Unlabeled", "Average", "Reduced")),
    Harvest   = factor(Harvest,   levels = c("Mar 12", "Apr 13"))
  )

###############################################################################
# SECTION 2: FIGURE 1D — SURROUNDING SOIL 13C BOXPLOT
#  Colors: gray for unlabeled controls; viridis endpoints for treatments
#  (matching treatment colors used throughout the manuscript).
#  P-values from two-way mixed-effects ANOVA (see Fig1D_Stats_Soil13C.R).
###############################################################################

soil13c_p <- ggplot(soil_combined,
                    aes(x = Harvest, y = atm_pct_13C, fill = Treatment)) +
  geom_boxplot(
    position      = position_dodge(width = 0.8),
    width         = 0.6,
    alpha         = 0.7,
    outlier.shape = NA   # individual points shown via geom_point below
  ) +
  geom_point(
    position = position_dodge(width = 0.8),
    size     = 2,
    alpha    = 0.5
  ) +

  # P-value annotations (from two-way mixed-effects ANOVA on 13C samples only)
  annotate("text", x = 0.6, y = 1.47,
           label = "P[water] == 0.073", parse = TRUE,
           size = 3.5, fontface = "bold", hjust = 0) +
  annotate("text", x = 0.6, y = 1.43,
           label = "P[water %*% time] == 0.218", parse = TRUE,
           size = 3.5, fontface = "italic", hjust = 0) +

  scale_fill_manual(values = c(
    "Unlabeled" = "gray80",
    "Average"   = "#440154FF",  # viridis dark purple
    "Reduced"   = "#FDE725FF"   # viridis yellow
  )) +
  labs(
    x    = "Timepoint",
    y    = expression(bold("Surrounding soil atom %"^{13}*"C")),
    fill = "Water"
  ) +
  theme_gray() +
  theme(
    legend.position = "none",
    axis.title      = element_text(face = "bold")
  )

ggsave("./figures/Fig1D_Soil13C.svg", soil13c_p,
       width = 3, height = 2.5, device = "svg")

cat("Saved: ./figures/Fig1D_BulkSoil13C.svg\n")
