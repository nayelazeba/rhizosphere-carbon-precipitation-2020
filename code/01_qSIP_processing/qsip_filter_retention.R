###############################################################################
# qSIP filter retention: share of ASVs and reads that were SIP-testable
#
# For each marker x precipitation treatment x timepoint:
#   ASVs in fractions = ASVs with > 0 reads summed over that group's SIP
#                       fractions (Table S2, "SIP fractions", Total ASVs)
#   testable ASVs     = ASVs that passed the qSIP filter (rows of the EAF
#                       table; Table S3, "SIP testable ASVs")
#   % ASVs            = testable / ASVs in fractions
#   % reads           = reads of testable ASVs / all reads, summed over the
#                       group's SIP fractions
#
# Produces:
#   - Methods 2.4: "This filtering retained 4-6% of 16S ASVs (41-57% of
#     reads) and 1-3% of ITS2 ASVs (49-57% of reads)" (Step 5)
#
# Inputs:  data/ps.cki.L4.16S.051325       phyloseq object (16S ASVs)
#          data/ps.cki.L4.ITS.051325       phyloseq object (ITS2 ASVs)
#          data/eaf_16S_corrected_taxa.rds qSIP output, 16S (qsip_16S.R)
#          data/eaf_ITS.rds                qSIP output, ITS2 (qsip_ITS.R)
#          data/sample_df.csv              one row per SIP density fraction
#          data/source_df.csv              one row per DNA sample
# Outputs: printed tables only
#
###############################################################################

library(tidyverse)   
library(phyloseq)    # ASV tables
library(qSIP2)       # loaded so readRDS() restores the qSIP output objects
                     # (install from https://github.com/jeffkimbrel/qSIP2)


###############################################################################
# STEP 1. ASV tables (same taxa as used in qSIP)
###############################################################################
# 16S: bacteria only, mitochondria and chloroplasts removed (as in
# qsip_16S.R). ITS2: no filter (all ASVs are fungi).

ps_16S <- readRDS("data/ps.cki.L4.16S.051325") %>%
  subset_taxa(Domain %in% "Bacteria" &
                !(Family %in% "Mitochondria") &
                !(Order  %in% "Chloroplast"))
ps_16S                                   # 7,628 taxa

ps_ITS <- readRDS("data/ps.cki.L4.ITS.051325")
ps_ITS                                   # 4,018 taxa

# ASV x sample read counts (ASVs as rows)
reads_16S <- as(otu_table(ps_16S), "matrix")
reads_ITS <- as(otu_table(ps_ITS), "matrix")


###############################################################################
# STEP 2. Assign each SIP fraction to its treatment x timepoint group
###############################################################################
# sample_df.csv : SampleID (library ID of the fraction), Source (DNA sample)
# source_df.csv : Description (DNA sample), Water ("F"/"H"), Harvest ("T0"/"T1")
# Water is recoded to "Full"/"Half" to match the EAF tables.
# Expect 40 fractions per average-precipitation group, 48 per reduced.

fractions <- read.csv("data/sample_df.csv") %>%
  select(SampleID, Source) %>%
  left_join(read.csv("data/source_df.csv") %>%
              select(Description, Water, Harvest),
            by = c("Source" = "Description")) %>%
  mutate(Water = recode(Water, "F" = "Full", "H" = "Half"))

count(fractions, Water, Harvest)


###############################################################################
# STEP 3. Reads per ASV per group, summed over the group's fractions
###############################################################################
# Long table: one row per ASV per group, ASVs with > 0 reads only.

reads_per_group_16S <- reads_16S[, fractions$SampleID] %>%
  as.data.frame() %>%
  rownames_to_column("feature_id") %>%
  pivot_longer(-feature_id, names_to = "SampleID", values_to = "reads") %>%
  left_join(fractions, by = "SampleID") %>%
  group_by(Water, Harvest, feature_id) %>%
  summarise(reads = sum(reads), .groups = "drop") %>%
  filter(reads > 0) %>%
  mutate(Marker = "16S")

reads_per_group_ITS <- reads_ITS[, fractions$SampleID] %>%
  as.data.frame() %>%
  rownames_to_column("feature_id") %>%
  pivot_longer(-feature_id, names_to = "SampleID", values_to = "reads") %>%
  left_join(fractions, by = "SampleID") %>%
  group_by(Water, Harvest, feature_id) %>%
  summarise(reads = sum(reads), .groups = "drop") %>%
  filter(reads > 0) %>%
  mutate(Marker = "ITS2")

reads_per_group <- bind_rows(reads_per_group_16S, reads_per_group_ITS)


###############################################################################
# STEP 4. Mark the testable ASVs (rows of the EAF tables)
###############################################################################

testable <- bind_rows(
  readRDS("data/eaf_16S_corrected_taxa.rds") %>% mutate(Marker = "16S"),
  readRDS("data/eaf_ITS.rds")                %>% mutate(Marker = "ITS2")) %>%
  select(Marker, Water, Harvest, feature_id) %>%
  mutate(testable = TRUE)

reads_per_group <- reads_per_group %>%
  left_join(testable, by = c("Marker", "Water", "Harvest", "feature_id")) %>%
  mutate(testable = replace_na(testable, FALSE))


###############################################################################
# STEP 5. Retention per group, and the ranges given in the Methods
###############################################################################
# Expect ASVs in fractions (Table S2):
#   16S  4,839 / 4,896 / 5,642 / 5,722;  ITS2 1,539 / 1,590 / 2,596 / 2,758
# Expect testable ASVs (Table S3):
#   16S  199 / 270 / 204 / 337;          ITS2 40 / 43 / 37 / 41
# (order: Mar 12 average, Mar 12 reduced, Apr 13 average, Apr 13 reduced)

retention <- reads_per_group %>%
  group_by(Marker, Harvest, Water) %>%
  summarise(ASVs_in_fractions = n(),
            testable_ASVs     = sum(testable),
            pct_ASVs          = 100 * testable_ASVs / ASVs_in_fractions,
            pct_reads         = 100 * sum(reads[testable]) / sum(reads),
            .groups = "drop")

print(retention, width = Inf)

# Ranges across the four groups of each marker (rounded in the Methods)
retention %>%
  group_by(Marker) %>%
  summarise(pct_ASVs_min  = min(pct_ASVs),  pct_ASVs_max  = max(pct_ASVs),
            pct_reads_min = min(pct_reads), pct_reads_max = max(pct_reads),
            .groups = "drop") %>%
  print(width = Inf)


sessionInfo()
