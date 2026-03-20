###############################################################################
#  SUPPLEMENTARY DATA 1: 13C-Enriched ASV Categories and EAF Values
#  -------------------------------------------------------------------------
#  Builds a comprehensive ASV-level table of all 13C-enriched taxa identified
#  by qSIP across precipitation treatments and sampling timepoints.
#
#  One row per ASV per treatment. 13C incorporators defined as mean
#  resampled EAF > 0, consistent with the manuscript definition (Methods,
#  Fig. 2A/B caption).
#
#  Category definitions (consistent with Fig. 2A/B terminology):
#    Persistent      — enriched at both T0 and T1 within the treatment
#    Exclusive Early — enriched at T0 only
#    Exclusive Late  — enriched at T1 only
#
#  Columns:
#    feature_id              — ASV identifier
#    Treatment               — Reduced or Average precipitation
#    Domain                  — Bacteria or Fungi
#    Phylum-Genus            — taxonomy from EAF CSV
#    T0_enriched, T1_enriched — logical flags for enrichment at each timepoint
#    Category                — temporal enrichment category (see above)
#    mean_EAF_T0/T1          — mean resampled EAF at each timepoint (NA if not
#                              enriched at that timepoint in this treatment)
#    lower_EAF_T0/T1         — lower 90% CI bound (included for reader use;
#                              not the criterion used to define incorporators;
#                              see Methods and Tables S3-S4 for comparison with
#                              lower CI > 0 criterion)
#    upper_EAF_T0/T1         — upper 90% CI bound
#
#  Inputs:
#    ./data/qSIP/eaf_allASV_16S.csv
#    ./data/qSIP/eaf_allASV_ITS.csv
#  Output:
#    ./supplementary/SupplementaryData1_ASV_Categories.csv
#
#  DATA FILES: Download from Zenodo [DOI]. See README.md for full instructions.
###############################################################################

library(tidyverse)

dir.create("./supplementary", showWarnings = FALSE)

###############################################################################
# SECTION 1: LOAD DATA
###############################################################################

eaf_16s <- read.csv("./data/qSIP/eaf_allASV_16S.csv")
eaf_its <- read.csv("./data/qSIP/eaf_allASV_ITS.csv")

###############################################################################
# SECTION 2: CATEGORIZATION FUNCTION
#  Builds the ASV category table for one Domain.
#
#  Parameters:
#    eaf_df       — EAF data frame (bacteria or fungi)
#    domain_label — "Bacteria" or "Fungi"
###############################################################################

categorize_asvs <- function(eaf_df, domain_label) {

  # Enriched ASV sets per treatment x timepoint
  # Criterion: mean resampled EAF > 0 (consistent with manuscript definition)
  pos <- eaf_df %>% filter(mean_resampled_EAF > 0)

  enr_T0H <- pos %>% filter(Harvest == "T0", Water == "Half") %>% pull(feature_id)
  enr_T1H <- pos %>% filter(Harvest == "T1", Water == "Half") %>% pull(feature_id)
  enr_T0F <- pos %>% filter(Harvest == "T0", Water == "Full") %>% pull(feature_id)
  enr_T1F <- pos %>% filter(Harvest == "T1", Water == "Full") %>% pull(feature_id)

  all_asvs <- unique(c(enr_T0H, enr_T1H, enr_T0F, enr_T1F))

  # Build one row per ASV per treatment, retaining only ASVs enriched in
  # that treatment at at least one timepoint.
  # Category labels match Fig. 2A/B terminology:
  #   Persistent      = enriched at both timepoints
  #   Exclusive Early = enriched at T0 (March 12) only
  #   Exclusive Late  = enriched at T1 (April 13) only
  results <- bind_rows(

    data.frame(feature_id = all_asvs) %>%
      mutate(
        Treatment   = "Reduced",
        T0_enriched = feature_id %in% enr_T0H,
        T1_enriched = feature_id %in% enr_T1H
      ) %>%
      filter(T0_enriched | T1_enriched) %>%
      mutate(Category = case_when(
        T0_enriched & T1_enriched  ~ "Persistent",
        T0_enriched & !T1_enriched ~ "Exclusive Early",
        !T0_enriched & T1_enriched ~ "Exclusive Late"
      )),

    data.frame(feature_id = all_asvs) %>%
      mutate(
        Treatment   = "Average",
        T0_enriched = feature_id %in% enr_T0F,
        T1_enriched = feature_id %in% enr_T1F
      ) %>%
      filter(T0_enriched | T1_enriched) %>%
      mutate(Category = case_when(
        T0_enriched & T1_enriched  ~ "Persistent",
        T0_enriched & !T1_enriched ~ "Exclusive Early",
        !T0_enriched & T1_enriched ~ "Exclusive Late"
      ))
  )

  # Extract EAF summary stats (mean + 90% CI) per treatment x timepoint
  # CI bounds are included for reader use and are not the enrichment criterion
  extract_eaf <- function(water_val, harvest_val, treatment_label,
                          mean_col, lower_col, upper_col) {
    eaf_df %>%
      filter(Water == water_val, Harvest == harvest_val) %>%
      select(feature_id, mean_resampled_EAF, lower, upper) %>%
      rename(
        !!mean_col  := mean_resampled_EAF,
        !!lower_col := lower,
        !!upper_col := upper
      ) %>%
      mutate(Treatment = treatment_label)
  }

  eaf_T0_reduced <- extract_eaf("Half", "T0", "Reduced",
                                "mean_EAF_T0", "lower_EAF_T0", "upper_EAF_T0")
  eaf_T1_reduced <- extract_eaf("Half", "T1", "Reduced",
                                "mean_EAF_T1", "lower_EAF_T1", "upper_EAF_T1")
  eaf_T0_average <- extract_eaf("Full", "T0", "Average",
                                "mean_EAF_T0", "lower_EAF_T0", "upper_EAF_T0")
  eaf_T1_average <- extract_eaf("Full", "T1", "Average",
                                "mean_EAF_T1", "lower_EAF_T1", "upper_EAF_T1")

  # Join T0 and T1 EAF stats
  results <- results %>%
    left_join(
      bind_rows(eaf_T0_reduced, eaf_T0_average),
      by = c("feature_id", "Treatment")
    ) %>%
    left_join(
      bind_rows(eaf_T1_reduced, eaf_T1_average),
      by = c("feature_id", "Treatment")
    )

  # Taxonomy: take from whichever timepoint is available
  tax_cols <- c("feature_id", "Phylum", "Class", "Order", "Family", "Genus")
  tax <- eaf_df %>%
    select(any_of(tax_cols)) %>%
    distinct(feature_id, .keep_all = TRUE)

  results %>%
    left_join(tax, by = "feature_id") %>%
    mutate(Domain = domain_label) %>%
    select(
      feature_id, Treatment, Domain,
      Phylum, Class, Order, Family, Genus,
      T0_enriched, T1_enriched, Category,
      mean_EAF_T0, lower_EAF_T0, upper_EAF_T0,
      mean_EAF_T1, lower_EAF_T1, upper_EAF_T1
    ) %>%
    arrange(Treatment, Category, Phylum, Order)
}

###############################################################################
# SECTION 3: RUN AND SAVE
###############################################################################

table_16s <- categorize_asvs(eaf_16s, "Bacteria")
table_its <- categorize_asvs(eaf_its, "Fungi")

supp_data1 <- bind_rows(table_16s, table_its)

write.csv(supp_data1,
          "./supplementary/SupplementaryData1_ASV_Categories.csv",
          row.names = FALSE)
cat("Saved: ./supplementary/SupplementaryData1_ASV_Categories.csv\n")
cat("Total rows:", nrow(supp_data1), "\n")

# Verification against Table S5
cat("\nVerification (ASV counts by Treatment x Domain x Category):\n")
supp_data1 %>%
  group_by(Treatment, Domain, Category) %>%
  summarise(n = n(), .groups = "drop") %>%
  arrange(Treatment, Domain, Category) %>%
  print()
