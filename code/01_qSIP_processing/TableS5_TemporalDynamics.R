###############################################################################
#  TABLE S5: Temporal Dynamics of 13C-Enriched ASVs
#  -------------------------------------------------------------------------
#  Computes counts of early-exclusive, late-exclusive, persistent, and total
#  enriched ASVs for each treatment and kingdom, as reported in Table S5.
#
#  Rows: All (pooled), Reduced, Average
#  Columns: Total unique, Total Early (T0), Total Late (T1),
#            Both timepoints, Early exclusive, Late exclusive,
#            Ratio (Late/Early exclusive)
#
#  Inputs:  ./data/qSIP/eaf_allASV_16S.csv
#           ./data/qSIP/eaf_allASV_ITS.csv
#  Output:  ./tables/TableS5_temporal_dynamics.csv
#
#  DATA FILES: Download from Zenodo [DOI] and place in a /data folder at the
#  repo root, or update the file paths below to match your local structure.
#  See README.md for full instructions.
###############################################################################

library(tidyverse)

dir.create("./tables", showWarnings = FALSE)

###############################################################################
# SECTION 1: LOAD DATA
###############################################################################

load_eaf <- function(path, kingdom) {
  read.csv(path) %>%
    mutate(
      Kingdom = kingdom,
      Water = case_when(
        Water == "Half" ~ "Reduced",
        Water == "Full" ~ "Average",
        TRUE ~ Water
      ),
      Harvest = case_when(
        Harvest == "T0" ~ "Mar 12",
        Harvest == "T1" ~ "Apr 13",
        TRUE ~ Harvest
      )
    ) %>%
    filter(mean_resampled_EAF > 0)
}

pos_16s <- load_eaf("./data/qSIP/eaf_allASV_16S.csv", "Bacteria")
pos_its <- load_eaf("./data/qSIP/eaf_allASV_ITS.csv", "Fungi")
pos_all <- bind_rows(pos_16s, pos_its)

###############################################################################
# SECTION 2: FUNCTION TO COMPUTE EXCLUSIVE INCORPORATOR COUNTS
#  treatment_filter: "All", "Reduced", or "Average"
#  For "All": pool ASVs across both treatments before computing exclusivity.
###############################################################################

compute_temporal_counts <- function(data, treatment_filter, kingdom_label) {
  if (treatment_filter == "All") {
    subset <- data %>% filter(Kingdom == kingdom_label)
  } else {
    subset <- data %>% filter(Kingdom == kingdom_label, Water == treatment_filter)
  }

  asv_T0   <- subset %>% filter(Harvest == "Mar 12") %>% pull(feature_id) %>% unique()
  asv_T1   <- subset %>% filter(Harvest == "Apr 13") %>% pull(feature_id) %>% unique()
  asv_both       <- intersect(asv_T0, asv_T1)
  asv_early_excl <- setdiff(asv_T0, asv_T1)
  asv_late_excl  <- setdiff(asv_T1, asv_T0)
  asv_total      <- union(asv_T0, asv_T1)

  tibble(
    Treatment        = treatment_filter,
    Kingdom          = kingdom_label,
    Total_unique     = length(asv_total),
    Total_early      = length(asv_T0),
    Total_late       = length(asv_T1),
    Both_timepoints  = length(asv_both),
    Early_exclusive  = length(asv_early_excl),
    Late_exclusive   = length(asv_late_excl),
    Ratio_late_early = round(length(asv_late_excl) / length(asv_early_excl), 1)
  )
}

###############################################################################
# SECTION 3: COMPUTE AND SAVE TABLE S5
###############################################################################

treatments <- c("All", "Reduced", "Average")
kingdoms   <- c("Bacteria", "Fungi")

table_s5 <- expand_grid(treatment = treatments, kingdom = kingdoms) %>%
  pmap_dfr(~ compute_temporal_counts(pos_all, ..1, ..2)) %>%
  mutate(Treatment = factor(Treatment, levels = c("All", "Reduced", "Average"))) %>%
  arrange(Treatment, Kingdom)

cat("=== TABLE S5: Temporal Dynamics of 13C-Enriched ASVs ===\n")
print(table_s5)

write.csv(table_s5, "./tables/TableS5_temporal_dynamics.csv", row.names = FALSE)
cat("Saved: ./tables/TableS5_temporal_dynamics.csv\n")
