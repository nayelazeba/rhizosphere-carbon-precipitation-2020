###############################################################################
#  SUPPLEMENTARY TABLES S1 -- S4: Sequencing Summary Statistics
#  -------------------------------------------------------------------------
#  Generates read and ASV count summaries from phyloseq objects for:
#    S1: 16S unfractionated DNA reads and ASVs by treatment x timepoint
#    S2: ITS unfractionated DNA reads and ASVs by treatment x timepoint
#    S3: 16S SIP-fractionated DNA reads, ASVs, SIP ASVs, and enriched ASVs
#    S4: ITS SIP-fractionated DNA reads, ASVs, SIP ASVs, and enriched ASVs
#
#  Column definitions:
#    n                — number of biological replicates (unique plots) per group
#    Total reads      — sum of all reads across samples in the group
#    ASVs             — unique ASVs detected (abundance > 0) across the group
#    Fractions        — total density fractions sequenced (S3/S4 only)
#    SIP ASVs         — all ASVs passing qSIP replicate/fraction filter
#                       (all rows in EAF CSV regardless of EAF value)
#    Enriched_meanEAF — SIP ASVs with mean resampled EAF > 0 (manuscript
#                       criterion used in all downstream analyses)
#    Enriched_lowerCI — SIP ASVs with lower 90% CI > 0 (shown for reference)
#
#  Unfractionated vs fractionated samples distinguished by AverageDensity:
#    Unfractionated: AverageDensity == "NA" (string, as stored in phyloseq)
#    Fractionated:   AverageDensity is a numeric density value
#
#  Inputs:
#    ./data/ps.cki.L4.16S.051325      — 16S phyloseq object
#    ./data/ps.cki.L4.ITS.051325      — ITS phyloseq object
#    ./data/qSIP/eaf_allASV_16S.csv   — qSIP EAF output for bacteria
#    ./data/qSIP/eaf_allASV_ITS.csv   — qSIP EAF output for fungi
#
#  Outputs:
#    ./tables/TableS1_16S_unfrac.csv
#    ./tables/TableS2_ITS_unfrac.csv
#    ./tables/TableS3_16S_frac.csv
#    ./tables/TableS4_ITS_frac.csv
#
#  DATA FILES: Download from Zenodo [DOI] and place in a /data folder at the
#  repo root, or update the file paths below to match your local structure.
#  See README.md for full instructions.
###############################################################################

library(phyloseq)
library(tidyverse)

dir.create("./tables", showWarnings = FALSE)

###############################################################################
# SECTION 1: SHARED HELPER FUNCTIONS
###############################################################################

# Extract OTU table from a phyloseq object as a long-format data frame,
# filtered to non-zero observations, with sample metadata joined.
ps_to_long <- function(ps) {
  otu_long <- otu_table(ps) %>%
    { if (taxa_are_rows(ps)) t(.) else . } %>%
    as.data.frame() %>%
    rownames_to_column("SampleID") %>%
    pivot_longer(cols = -SampleID, names_to = "ASV", values_to = "abundance") %>%
    filter(abundance > 0)

  sample_meta <- data.frame(sample_data(ps)) %>%
    rownames_to_column("SampleID") %>%
    select(SampleID, Water, Harvest)

  left_join(otu_long, sample_meta, by = "SampleID")
}

# Summarise reads and ASVs by treatment x timepoint from a long OTU table.
summarise_reads_asvs <- function(otu_long) {
  otu_long %>%
    group_by(Water, Harvest) %>%
    summarise(
      n           = n_distinct(SampleID),
      Total_reads = sum(abundance),
      ASVs        = n_distinct(ASV),
      .groups     = "drop"
    )
}

###############################################################################
# SECTION 2: LOAD PHYLOSEQ OBJECTS
###############################################################################

# 16S: remove chloroplasts and mitochondria
ps_16s <- readRDS("./data/ps.cki.L4.16S.051325") %>%
  subset_taxa(
    Domain == "Bacteria" &
    Family != "Mitochondria" &
    Class  != "Chloroplast"
  )
cat("16S taxa after filtering:", ntaxa(ps_16s), "\n")

# ITS: no additional taxonomic filtering needed
ps_its <- readRDS("./data/ps.cki.L4.ITS.051325")
cat("ITS taxa:", ntaxa(ps_its), "\n")

###############################################################################
# SECTION 3: SEPARATE UNFRACTIONATED AND FRACTIONATED SAMPLES
#  AverageDensity == "NA" (stored as string) identifies unfractionated samples.
#  This is consistent with the filtering used in all other analysis scripts.
###############################################################################

unfrac_16s <- subset_samples(ps_16s, AverageDensity == "NA")
frac_16s   <- subset_samples(ps_16s, AverageDensity != "NA")

unfrac_its <- subset_samples(ps_its, AverageDensity == "NA")
frac_its   <- subset_samples(ps_its, AverageDensity != "NA")

cat("16S unfractionated samples:", nsamples(unfrac_16s),
    "| fractionated:", nsamples(frac_16s), "\n")
cat("ITS unfractionated samples:", nsamples(unfrac_its),
    "| fractionated:", nsamples(frac_its), "\n")

###############################################################################
# SECTION 4: TABLES S1 AND S2 — UNFRACTIONATED DNA
###############################################################################

table_s1 <- summarise_reads_asvs(ps_to_long(unfrac_16s))
table_s2 <- summarise_reads_asvs(ps_to_long(unfrac_its))

cat("\n--- Table S1: 16S Unfractionated ---\n"); print(table_s1)
cat("\n--- Table S2: ITS Unfractionated ---\n"); print(table_s2)

write.csv(table_s1, "./tables/TableS1_16S_unfrac.csv", row.names = FALSE)
write.csv(table_s2, "./tables/TableS2_ITS_unfrac.csv", row.names = FALSE)

###############################################################################
# SECTION 5: TABLES S3 AND S4 — SIP-FRACTIONATED DNA
#  Three additional columns beyond reads/ASVs:
#    Fractions:     total density fractions sequenced per group
#    SIP_ASVs:         all ASVs passing qSIP replicate/fraction filtering
#                      (all rows in EAF CSV, regardless of EAF value)
#    Enriched_meanEAF: SIP ASVs with mean resampled EAF > 0 (manuscript criterion)
#    Enriched_lowerCI: SIP ASVs with lower 90% CI > 0 (shown for reference only)
###############################################################################

# Load qSIP EAF outputs (written by qSIP_Analysis_16S.R / qSIP_Analysis_ITS.R)
eaf_16s <- read.csv("./data/qSIP/eaf_allASV_16S.csv")
eaf_its <- read.csv("./data/qSIP/eaf_allASV_ITS.csv")

# Count fractions per group: number of fractionated samples per Water x Harvest
count_fractions <- function(frac_ps) {
  data.frame(sample_data(frac_ps)) %>%
    rownames_to_column("SampleID") %>%
    group_by(Water, Harvest) %>%
    summarise(Fractions = n(), .groups = "drop")
}

# Count SIP ASVs and enriched ASVs from EAF output per Water x Harvest
#   SIP_ASVs:           all ASVs that passed qSIP replicate/fraction filtering
#   Enriched_meanEAF:   SIP ASVs with mean resampled EAF > 0 (manuscript criterion)
#   Enriched_lowerCI:   SIP ASVs with lower 90% CI > 0 (shown for reference only)
count_qsip_asvs <- function(eaf_df) {
  eaf_df %>%
    group_by(Water, Harvest) %>%
    summarise(
      SIP_ASVs         = n_distinct(feature_id),
      Enriched_meanEAF = n_distinct(feature_id[mean_resampled_EAF > 0]),
      Enriched_lowerCI = n_distinct(feature_id[lower > 0]),
      .groups = "drop"
    )
}

# Combine reads/ASVs + fractions + SIP counts
build_frac_table <- function(frac_ps, eaf_df) {
  reads_asvs <- summarise_reads_asvs(ps_to_long(frac_ps))
  fractions  <- count_fractions(frac_ps)
  qsip_asvs  <- count_qsip_asvs(eaf_df)

  reads_asvs %>%
    left_join(fractions, by = c("Water", "Harvest")) %>%
    left_join(qsip_asvs, by = c("Water", "Harvest")) %>%
    select(Water, Harvest, n, Fractions, Total_reads, ASVs,
           SIP_ASVs, Enriched_meanEAF, Enriched_lowerCI)
}

table_s3 <- build_frac_table(frac_16s, eaf_16s)
table_s4 <- build_frac_table(frac_its, eaf_its)

cat("\n--- Table S3: 16S Fractionated ---\n"); print(table_s3)
cat("\n--- Table S4: ITS Fractionated ---\n"); print(table_s4)

write.csv(table_s3, "./tables/TableS3_16S_frac.csv", row.names = FALSE)
write.csv(table_s4, "./tables/TableS4_ITS_frac.csv", row.names = FALSE)

cat("\nAll tables written to ./tables/\n")
