###############################################################################
#  TABLES S6 & S7: ASV and Read Retention for Network Construction
#  -------------------------------------------------------------------------
#  For each treatment x timepoint combination, reports the number of
#  13C-enriched ASVs used in network construction and their representation
#  in unfractionated community DNA (as % of ASVs and % of reads).
#
#  Table S6: 16S (Bacteria)
#  Table S7: ITS (Fungi)
#
#  Inputs:  ./data/eaf_allASV_16S.csv
#           ./data/eaf_allASV_ITS.csv
#           ./data/ps.cki.L4.16S.051325   (phyloseq object)
#           ./data/ps.cki.L4.ITS.051325   (phyloseq object)
#
#  DATA FILES: Download from Zenodo [DOI] and place in a /data folder at the
#  repo root, or update the file paths below to match your local structure.
#  See README.md for full instructions.
###############################################################################

library(tidyverse)
library(phyloseq)

###############################################################################
# SECTION 1: LOAD PHYLOSEQ OBJECTS AND FILTER TO UNFRACTIONATED SAMPLES
###############################################################################

ps_16s <- readRDS("./data/ps.cki.L4.16S.051325") %>%
  subset_samples(AverageDensity == "NA") %>%
  subset_taxa(Domain == "Bacteria" &
              Family != "Mitochondria" &
              Class  != "Chloroplast")

ps_its <- readRDS("./data/ps.cki.L4.ITS.051325") %>%
  subset_samples(AverageDensity == "NA")

###############################################################################
# SECTION 2: LOAD EAF DATA AND FILTER TO ENRICHED ASVs
###############################################################################

load_eaf_enriched <- function(path) {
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
      )
    ) %>%
    filter(mean_resampled_EAF > 0)
}

eaf_16s <- load_eaf_enriched("./data/eaf_allASV_16S.csv")
eaf_its <- load_eaf_enriched("./data/eaf_allASV_ITS.csv")

###############################################################################
# SECTION 3: FUNCTION TO COMPUTE ASV AND READ RETENTION PER TREATMENT/TIMEPOINT
#  Compares enriched ASVs used in network construction against the full
#  unfractionated community to assess representativeness.
###############################################################################

compute_retention <- function(ps_unfrac, eaf_data,
                              water_label, harvest_label,
                              water_code, harvest_code) {

  # Unfractionated community for this treatment x timepoint
  ps_sub <- subset_samples(ps_unfrac,
                           Harvest == harvest_code & Water == water_code)
  ps_sub <- prune_taxa(taxa_sums(ps_sub) > 0, ps_sub)

  # Enriched ASVs for this treatment x timepoint
  enriched_ids <- eaf_data %>%
    filter(Water == water_label, Harvest == harvest_label) %>%
    pull(feature_id) %>%
    unique()

  # Subset unfractionated phyloseq to enriched ASVs only
  ps_enriched <- prune_taxa(enriched_ids, ps_sub)

  n_samples      <- nsamples(ps_sub)
  asv_kept       <- ntaxa(ps_enriched)
  asv_total      <- ntaxa(ps_sub)
  pct_asv        <- round(100 * asv_kept / asv_total, 2)
  reads_kept     <- sum(otu_table(ps_enriched))
  reads_total    <- sum(otu_table(ps_sub))
  pct_reads      <- round(100 * reads_kept / reads_total, 2)

  tibble(
    Treatment         = water_label,
    Timepoint         = harvest_label,
    n                 = n_samples,
    ASVs              = asv_kept,
    Pct_ASVs_unfrac   = pct_asv,
    Total_reads       = reads_kept,
    Pct_reads_unfrac  = pct_reads
  )
}

###############################################################################
# SECTION 4: COMPUTE TABLES S6 AND S7
###############################################################################

combos <- list(
  list(water_label = "Average", harvest_label = "Mar 12",
       water_code  = "F",       harvest_code  = "T0"),
  list(water_label = "Average", harvest_label = "Apr 13",
       water_code  = "F",       harvest_code  = "T1"),
  list(water_label = "Reduced", harvest_label = "Mar 12",
       water_code  = "H",       harvest_code  = "T0"),
  list(water_label = "Reduced", harvest_label = "Apr 13",
       water_code  = "H",       harvest_code  = "T1")
)

# Table S6: 16S
table_s6 <- map_dfr(combos, ~ compute_retention(
  ps_16s, eaf_16s,
  .x$water_label, .x$harvest_label,
  .x$water_code,  .x$harvest_code
))

# Table S7: ITS
table_s7 <- map_dfr(combos, ~ compute_retention(
  ps_its, eaf_its,
  .x$water_label, .x$harvest_label,
  .x$water_code,  .x$harvest_code
))

cat("=== TABLE S6: 16S ASV and Read Retention for Network Construction ===\n")
print(table_s6)

cat("\n=== TABLE S7: ITS ASV and Read Retention for Network Construction ===\n")
print(table_s7)
