###############################################################################
#  FIGURE 1 PANEL D: Bulk Soil atom % 13C at Sampling Timepoints
#  -------------------------------------------------------------------------
#  Boxplot of atom % 13C in bulk rhizosphere soil under Average and Reduced
#  precipitation treatments at T0 (March 12) and T1 (April 13), 2020.
#  Unlabeled 12C control samples shown in gray for reference.
#
#  Input:  ./data/rhizo_influ_soil_irms.txt
#  Output: ./figures/Fig1D_BulkSoil13C.svg
#
#  DATA FILES: Download from Zenodo [DOI] and place in a /data folder at the
#  repo root, or update the file paths below to match your local structure.
#  See README.md for full instructions.
###############################################################################

library(tidyverse)

###############################################################################
# SECTION 1: LOAD AND PREPARE DATA
###############################################################################

bulk_soil <- read.table("./data/rhizo_influ_soil_irms.txt",
                        sep = "\t", header = TRUE, row.names = 1)

# Unlabeled 12C control samples (for visual reference only — not included in stats)
soil_12c <- bulk_soil %>%
  filter(Isotope == "C12" & Labeling == "L4") %>%
  mutate(
    Treatment = "Unlabeled",
    Harvest = case_when(
      Harvest == "T0" ~ "Mar 12",
      Harvest == "T1" ~ "Apr 13",
      TRUE ~ Harvest
    )
  )

# 13C labeled samples — main dataset
soil_2020 <- bulk_soil %>%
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
# SECTION 2: FIGURE 1D — BULK SOIL 13C BOXPLOT
#  Colors: gray for unlabeled controls; viridis endpoints for treatments
#  (matching treatment colors used throughout the manuscript).
###############################################################################

soil13c_p <- ggplot(soil_combined,
                    aes(x = Harvest, y = atm_pct_13C, fill = Treatment)) +
  geom_boxplot(
    position     = position_dodge(width = 0.8),
    width        = 0.6,
    alpha        = 0.7,
    outlier.shape = NA   # individual points shown via geom_point below
  ) +
  geom_point(
    position = position_dodge(width = 0.8),
    size     = 2,
    alpha    = 0.5
  ) +
  scale_fill_manual(values = c(
    "Unlabeled" = "gray80",
    "Average"   = "#440154FF",  # viridis dark purple
    "Reduced"   = "#FDE725FF"   # viridis yellow
  )) +
  labs(
    x    = "Timepoint",
    y    = expression(bold("Surrounding soil atom %"^{13}*"C")),
    fill = "Treatment"
  ) +
  theme_gray() +
  theme(
    legend.position = "none",
    axis.title      = element_text(face = "bold")
  )

ggsave("./figures/Fig1D_BulkSoil13C.svg", soil13c_p,
       width = 3, height = 2.5, device = "svg")
