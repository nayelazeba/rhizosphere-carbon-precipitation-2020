###############################################################################
#  FIGURE 2A: 13C-Enriched ASV Counts by Timepoint and Treatment
#  -------------------------------------------------------------------------
#  Two side-by-side bar plots showing the number of 13C-enriched ASVs
#  under Average and Reduced precipitation at T0 (March 12) and T1 (April 13)
#  for bacteria (16S) and fungi (ITS).
#
#  An ASV is considered enriched if mean_resampled_EAF > 0.
#
#  Inputs:  ./data/eaf_allASV_16S.csv
#           ./data/eaf_allASV_ITS.csv
#  Output:  ./figures/Fig2A_IncorporatorCounts.svg
#
#  DATA FILES: Download from Zenodo [DOI] and place in a /data folder at the
#  repo root, or update the file paths below to match your local structure.
#  See README.md for full instructions.
###############################################################################

library(tidyverse)
library(patchwork)
library(viridis)

###############################################################################
# SECTION 1: HELPER FUNCTION — LOAD AND PREPARE EAF DATA
###############################################################################

load_eaf <- function(path) {
  read.csv(path, row.names = 1) %>%
    mutate(
      Water = case_when(
        Water == "Half" ~ "Reduced",
        Water == "Full" ~ "Average",
        TRUE ~ Water
      ),
      Harvest = case_when(
        Harvest == "T0" ~ "Mar 12",
        Harvest == "T1" ~ "Apr 13",
        TRUE ~ Harvest
      ),
      Harvest = factor(Harvest, levels = c("Mar 12", "Apr 13"))
    ) %>%
    filter(mean_resampled_EAF > 0)  # keep enriched ASVs only
}

###############################################################################
# SECTION 2: LOAD DATA
###############################################################################

pos_16s <- load_eaf("./data/eaf_allASV_16S.csv")
pos_its <- load_eaf("./data/eaf_allASV_ITS.csv")

###############################################################################
# SECTION 3: SUMMARISE ASV COUNTS PER TREATMENT AND TIMEPOINT
###############################################################################

summary_16s <- pos_16s %>%
  group_by(Harvest, Water) %>%
  summarise(num_ASVs = n(), .groups = "drop")

summary_its <- pos_its %>%
  group_by(Harvest, Water) %>%
  summarise(num_ASVs = n(), .groups = "drop")

###############################################################################
# SECTION 4: FIGURE 2A — BAR PLOTS
###############################################################################

bar_theme <- list(
  theme_gray(base_size = 14),
  theme(
    legend.position = "none",
    axis.title      = element_text(face = "bold")
  ),
  scale_fill_viridis_d(option = "D"),
  labs(x = "Timepoint", fill = "Treatment")
)

# Panel A1: Bacteria (16S)
p_16s <- ggplot(summary_16s, aes(x = Harvest, y = num_ASVs, fill = Water)) +
  geom_col(position = "dodge") +
  labs(y = "Bacterial ASV count") +
  bar_theme

# Panel A2: Fungi (ITS)
p_its <- ggplot(summary_its, aes(x = Harvest, y = num_ASVs, fill = Water)) +
  geom_col(position = "dodge") +
  labs(y = "Fungal ASV count") +
  bar_theme

# Combine side by side
fig2a <- p_16s + p_its

ggsave("./figures/Fig2A_IncorporatorCounts.svg", fig2a,
       width = 6, height = 3, device = "svg")
