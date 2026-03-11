###############################################################################
#  SUPPLEMENTARY TABLES S1 -- S4: Sequencing Summary Statistics
#  -------------------------------------------------------------------------
#  Generates read and ASV count summaries from phyloseq objects for:
#    S1: 16S unfractionated DNA reads and ASVs by treatment × timepoint
#    S2: ITS unfractionated DNA reads and ASVs by treatment × timepoint
#    S3: 16S SIP-fractionated DNA reads, ASVs, SIP ASVs, and enriched ASVs
#    S4: ITS SIP-fractionated DNA reads, ASVs, SIP ASVs, and enriched ASVs
#
#  Column definitions:
#    n             — number of biological replicates (unique plots) per group
#    Total reads   — sum of all reads across samples in the group
#    ASVs          — unique ASVs detected (abundance > 0) across the group
#    Fractions     — total density fractions sequenced (S3/S4 only)
#    SIP ASVs      — ASVs passing qSIP detection criteria (all rows in EAF CSV)
#    Enriched ASVs — SIP ASVs with lower 90% CI > 0 (i.e. mean EAF > 0 and
#                    lower > 0; these are the ¹³C incorporators reported in
#                    the manuscript)
#
#  Inputs:
#    ./16S/ps.cki.L4.16S.051325   — 16S phyloseq object (fractionated + unfrac)
#    ./ITS/ps.cki.L4.ITS.051325   — ITS phyloseq object (fractionated + unfrac)
#    ./qSIP/eaf_allASV_16S.csv    — qSIP EAF output for bacteria
#    ./qSIP/eaf_allASV_ITS.csv    — qSIP EAF output for fungi
#
#  Outputs (printed to console and written to CSV):
#    ./tables/TableS1_16S_unfrac.csv
#    ./tables/TableS2_ITS_unfrac.csv
#    ./tables/TableS3_16S_frac.csv
#    ./tables/TableS4_ITS_frac.csv
#
#  DATA FILES: Download from Zenodo [DOI] and place in the directories above.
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

# Summarise reads and ASVs by treatment × timepoint from a long OTU table.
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
ps_16s <- readRDS("./16S/ps.cki.L4.16S.051325") %>%
  subset_taxa(
    Domain == "Bacteria" &
    Family != "Mitochondria" &
    Class  != "Chloroplast"
  )
cat("16S taxa after filtering:", ntaxa(ps_16s), "\n")

# ITS: no additional taxonomic filtering needed
ps_its <- readRDS("./ITS/ps.cki.L4.ITS.051325")
cat("ITS taxa:", ntaxa(ps_its), "\n")

###############################################################################
# SECTION 3: SEPARATE UNFRACTIONATED AND FRACTIONATED SAMPLES
#  Unfractionated samples: Description matches "RH" followed by digits only
#  Fractionated samples:   AverageDensity is numeric (not NA)
###############################################################################

unfrac_16s <- subset_samples(ps_16s, grepl("^RH[0-9]+$", sample_data(ps_16s)$Description))
frac_16s   <- subset_samples(ps_16s, !is.na(suppressWarnings(
               as.numeric(sample_data(ps_16s)$AverageDensity))))

unfrac_its <- subset_samples(ps_its, grepl("^RH[0-9]+$", sample_data(ps_its)$Description))
frac_its   <- subset_samples(ps_its, !is.na(suppressWarnings(
               as.numeric(sample_data(ps_its)$AverageDensity))))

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
#    Fractions:     total density fractions sequenced per group, derived from
#                   the number of fractionated samples (each biological replicate
#                   contributes multiple fractions captured in the phyloseq object)
#    SIP_ASVs:      all ASVs in the EAF CSV (passed qSIP detection criteria:
#                   present in >= 4 replicates and >= 3 fractions per replicate)
#    Enriched_ASVs: SIP ASVs with lower 90% CI > 0 (the ¹³C incorporators)
###############################################################################

# Load qSIP EAF outputs
eaf_16s <- read.csv("./qSIP/eaf_allASV_16S.csv", row.names = 1)
eaf_its <- read.csv("./qSIP/eaf_allASV_ITS.csv", row.names = 1)

# Count fractions per group: number of fractionated samples per Water × Harvest
# (each row in sample_data of frac_ps is one fraction from one replicate)
count_fractions <- function(frac_ps) {
  data.frame(sample_data(frac_ps)) %>%
    rownames_to_column("SampleID") %>%
    group_by(Water, Harvest) %>%
    summarise(Fractions = n(), .groups = "drop")
}

# Count SIP ASVs and enriched ASVs from EAF output per Water × Harvest
count_qsip_asvs <- function(eaf_df) {
  eaf_df %>%
    group_by(Water, Harvest) %>%
    summarise(
      SIP_ASVs      = n_distinct(feature_id),                        # all detected
      Enriched_ASVs = n_distinct(feature_id[lower > 0]),             # ¹³C incorporators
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
    select(Water, Harvest, n, Fractions, Total_reads, ASVs, SIP_ASVs, Enriched_ASVs)
}

table_s3 <- build_frac_table(frac_16s, eaf_16s)
table_s4 <- build_frac_table(frac_its, eaf_its)

cat("\n--- Table S3: 16S Fractionated ---\n"); print(table_s3)
cat("\n--- Table S4: ITS Fractionated ---\n"); print(table_s4)

write.csv(table_s3, "./tables/TableS3_16S_frac.csv", row.names = FALSE)
write.csv(table_s4, "./tables/TableS4_ITS_frac.csv", row.names = FALSE)

cat("\nAll tables written to ./tables/\n")
