###############################################################################
# qSIP, 16S rRNA gene (bacteria): 13C excess atom fraction (EAF) of each ASV
#
# Runs quantitative stable isotope probing (qSIP2 package) on the four
# density fractions of each rhizosphere DNA sample, separately for each
# precipitation treatment x timepoint, and saves the EAF tables that the
# figure scripts read:
#   output/eaf_16S_corrected_taxa.rds      all sources (Step 7)
#                                          -> Fig. 2, Fig. S2, Table S3,
#                                             Table S4, Fig. S3, Figs. S4-S5
#   output/half_equal_rep_subsets_16S.rds  reduced precipitation, 36 subsets
#                                          of 5 + 5 sources per timepoint
#                                          (Step 9) -> Fig. S2, Table S3,
#                                             Fig. S5
# The same two files are on Zenodo; Step 10 checks the new ones against them.
#
# Also prints:
#   - the percentage of ASVs and reads in SIP fractions that were testable,
#     and that were consumers (Methods 2.4, Results 3.2) (Step 8)
#
# Inputs:  data/source_df.csv              one row per DNA sample (source)
#          data/sample_df.csv              one row per density fraction
#          data/ps.cki.L4.16S.051325       phyloseq object (16S ASVs)
# Outputs: output/eaf_16S_corrected_taxa.rds
#          output/half_equal_rep_subsets_16S.rds
#
###############################################################################

library(tidyverse)   
library(phyloseq)    # ASV table and taxonomy
library(qSIP2)       # qSIP (install from https://github.com/jeffkimbrel/qSIP2)
packageVersion("qSIP2")   # published results used 0.24.1

dir.create("output", showWarnings = FALSE)


###############################################################################
# STEP 1. Source table: one row per rhizosphere DNA sample
###############################################################################
# 44 samples = 2 timepoints x (5 average + 6 reduced precipitation plots)
#              x 2 isotopes (13CO2-labeled and 12CO2 unlabeled collar)
# Columns used:
#   Description : sample ID (RH1 ... RH44)
#   Isotope     : "12C" or "13C"
#   Isotopolog  : labeled compound (CO2)
#   Water       : "F" (average precipitation) or "H" (reduced)
#   Harvest     : "T0" (Mar 12) or "T1" (Apr 13)
#   Plot        : field plot

source_table <- read.csv("data/source_df.csv")

source_table %>%
  select(Description, Plot, Water, Harvest, Isotope) %>%
  arrange(Harvest, Water, Plot, Isotope)

source_object <- qsip_source_data(source_table,
                                  isotope       = "Isotope",
                                  isotopolog    = "Isotopolog",
                                  source_mat_id = "Description")


###############################################################################
# STEP 2. Fraction table: one row per density fraction
###############################################################################
# Each sample's CsCl gradient was pooled into 4 fractions (176 in total).
# Columns used:
#   SampleID         : sequencing library ID of the fraction (Plate1-1, ...)
#   Description      : fraction ID = sample ID + fraction number (RH1_1, ...)
#   Source           : sample ID the fraction came from (RH1, ...)
#   Fraction         : 1-4
#   AverageDensity   : buoyant density of the fraction (g/mL)
#   DNAConcentration : DNA in the fraction
# Each fraction's share of its sample's DNA (gradient_pos_rel_amt) is added
# here; it weights the fractions when qSIP computes weighted average density.

fraction_table <- read.csv("data/sample_df.csv") %>%
  add_gradient_pos_rel_amt(source_mat_id = "Source", amt = "DNAConcentration") %>%
  ungroup()

sample_object <- qsip_sample_data(fraction_table,
                                  sample_id            = "Description",
                                  source_mat_id        = "Source",
                                  gradient_position    = "Fraction",
                                  gradient_pos_density = "AverageDensity",
                                  gradient_pos_amt     = "DNAConcentration",
                                  gradient_pos_rel_amt = "gradient_pos_rel_amt")


###############################################################################
# STEP 3. ASV table of the 176 fractions, bacteria only
###############################################################################
# The phyloseq object holds the 176 fractions and 44 unfractionated samples.
# Keep bacteria and remove mitochondria and chloroplasts. %in% returns FALSE
# (not NA) for unassigned ranks, so bacteria unclassified at Order or Family
# are kept. In SILVA 138, chloroplasts are classified at Order.

ps <- readRDS("data/ps.cki.L4.16S.051325")
ps                                       # 7,743 taxa

ps <- ps %>%
  subset_taxa(Domain %in% "Bacteria" &
                !(Family %in% "Mitochondria") &
                !(Order  %in% "Chloroplast"))
ps                                       # 7,628 taxa

# Keep the 176 fraction columns, renamed from library ID (SampleID) to
# fraction ID (Description), and add the ASV ID as a column.
feature_table <- as.data.frame(otu_table(ps))[, fraction_table$SampleID]
colnames(feature_table) <- fraction_table$Description
feature_table$ASV <- rownames(feature_table)
rownames(feature_table) <- NULL

feature_object <- qsip_feature_data(feature_table, feature_id = "ASV")


###############################################################################
# STEP 4. Combine into one qSIP object
###############################################################################
# Expect: 44 source_mat_ids and 176 sample_ids, all shared between tables.

qsip_object <- qsip_data(source_data  = source_object,
                         sample_data  = sample_object,
                         feature_data = feature_object)


###############################################################################
# STEP 5. The four groups: precipitation treatment x timepoint
###############################################################################
# EAF is computed within each group by comparing its 13C samples with its
# 12C samples. Sample IDs per group, as listed by get_comparison_groups():

get_comparison_groups(qsip_object,
                      group         = c("Water", "Harvest"),
                      isotope       = "isotope",
                      source_mat_id = "source_mat_id")

full_T0_12C <- c("RH1", "RH3", "RH6", "RH7", "RH11")
full_T0_13C <- c("RH12", "RH16", "RH17", "RH18", "RH22")
half_T0_12C <- c("RH2", "RH4", "RH5", "RH8", "RH9", "RH10")
half_T0_13C <- c("RH13", "RH14", "RH15", "RH19", "RH20", "RH21")
full_T1_12C <- c("RH23", "RH25", "RH28", "RH29", "RH33")
full_T1_13C <- c("RH34", "RH38", "RH39", "RH40", "RH44")
half_T1_12C <- c("RH24", "RH26", "RH27", "RH30", "RH31", "RH32")
half_T1_13C <- c("RH35", "RH36", "RH37", "RH41", "RH42", "RH43")


###############################################################################
# STEP 6. qSIP settings (the same for every run)
###############################################################################
# 1. Filter: keep ASVs found in >= 4 of the 12C samples AND >= 4 of the 13C
#    samples, with >= 3 fractions in each of those samples.
# 2. Bootstrap: resample the samples 1,000 times (seed 17, set inside each
#    call, so every run is reproducible on its own). allow_failures = TRUE
#    keeps ASVs for which some resamples fail.
# 3. EAF of each ASV, observed and per resample.
# 4. Summary: mean resampled EAF and 90% bootstrap confidence interval.
# Output: one row per testable ASV. Columns used downstream:
#   feature_id, mean_resampled_EAF, lower, upper (90% CI)

run_qsip <- function(unlabeled_samples, labeled_samples) {
  q <- run_feature_filter(qsip_object,
                          unlabeled_source_mat_ids = unlabeled_samples,
                          labeled_source_mat_ids   = labeled_samples,
                          min_unlabeled_sources    = 4,
                          min_labeled_sources      = 4,
                          min_unlabeled_fractions  = 3,
                          min_labeled_fractions    = 3)
  q <- run_resampling(q, resamples = 1000, with_seed = 17,
                      progress = FALSE, allow_failures = TRUE)
  q <- run_EAF_calculations(q)
  summarize_EAF_values(q, confidence = 0.9)
}


###############################################################################
# STEP 7. qSIP with all samples of each group
###############################################################################
# The filter messages report, for each group, the number of ASVs present in
# its fractions (Table S2, SIP fractions, Total ASVs) and the number that
# passed the filter (Table S3, SIP testable ASVs).

eaf_full_T0 <- run_qsip(full_T0_12C, full_T0_13C) %>% mutate(Water = "Full", Harvest = "T0")
eaf_half_T0 <- run_qsip(half_T0_12C, half_T0_13C) %>% mutate(Water = "Half", Harvest = "T0")
eaf_full_T1 <- run_qsip(full_T1_12C, full_T1_13C) %>% mutate(Water = "Full", Harvest = "T1")
eaf_half_T1 <- run_qsip(half_T1_12C, half_T1_13C) %>% mutate(Water = "Half", Harvest = "T1")

eaf_16S <- bind_rows(eaf_full_T0, eaf_half_T0, eaf_full_T1, eaf_half_T1)

count(eaf_16S, Water, Harvest, name = "testable_ASVs")   # 199, 270, 204, 337

saveRDS(eaf_16S, "output/eaf_16S_corrected_taxa.rds")


###############################################################################
# STEP 8. Share of ASVs and reads that were testable, and that were consumers
###############################################################################
# For each group: ASVs with reads in any of its fractions, and all reads in
# its fractions. Testable = passed the filter (Step 7). Consumer = lower 90%
# CI of EAF > 0.
# Methods 2.4: testable = 4-6% of 16S ASVs (41-57% of reads).
# Results 3.2: consumers at Apr 13 = 5% of ASVs and 48% of reads.

group_samples <- tribble(
  ~Water, ~Harvest, ~Source,
  "Full", "T0",     c(full_T0_12C, full_T0_13C),
  "Half", "T0",     c(half_T0_12C, half_T0_13C),
  "Full", "T1",     c(full_T1_12C, full_T1_13C),
  "Half", "T1",     c(half_T1_12C, half_T1_13C)) %>%
  unnest(Source)

# Reads of each ASV summed over all fractions of each group
reads_per_group <- feature_table %>%
  pivot_longer(-ASV, names_to = "Description", values_to = "reads") %>%
  left_join(select(fraction_table, Description, Source), by = "Description") %>%
  inner_join(group_samples, by = "Source") %>%
  group_by(Water, Harvest, feature_id = ASV) %>%
  summarise(reads = sum(reads), .groups = "drop") %>%
  filter(reads > 0)

reads_per_group %>%
  left_join(select(eaf_16S, Water, Harvest, feature_id, lower),
            by = c("Water", "Harvest", "feature_id")) %>%
  group_by(Water, Harvest) %>%
  summarise(ASVs_in_fractions   = n(),
            testable_ASVs       = sum(!is.na(lower)),
            testable_pct_ASVs   = 100 * testable_ASVs / ASVs_in_fractions,
            testable_pct_reads  = 100 * sum(reads[!is.na(lower)]) / sum(reads),
            consumers           = sum(lower > 0, na.rm = TRUE),
            consumers_pct_ASVs  = 100 * consumers / ASVs_in_fractions,
            consumers_pct_reads = 100 * sum(reads[which(lower > 0)]) / sum(reads),
            .groups = "drop") %>%
  print(width = Inf)


###############################################################################
# STEP 9. qSIP on reduced precipitation at equal replication (36 subsets)
###############################################################################
# Reduced precipitation has 6 12C + 6 13C samples per timepoint; average
# precipitation has 5 + 5. Leave out one 12C and one 13C sample, in all
# 6 x 6 = 36 combinations per timepoint, and rerun qSIP with the same settings.

subsets <- bind_rows(
  expand.grid(dropped_12C = half_T0_12C, dropped_13C = half_T0_13C,
              stringsAsFactors = FALSE) %>% mutate(Harvest = "T0"),
  expand.grid(dropped_12C = half_T1_12C, dropped_13C = half_T1_13C,
              stringsAsFactors = FALSE) %>% mutate(Harvest = "T1"))
nrow(subsets)   # 72

subset_results <- vector("list", nrow(subsets))

for (i in seq_len(nrow(subsets))) {
  if (subsets$Harvest[i] == "T0") {
    all_12C <- half_T0_12C
    all_13C <- half_T0_13C
  } else {
    all_12C <- half_T1_12C
    all_13C <- half_T1_13C
  }

  eaf_subset <- suppressMessages(suppressWarnings(
    run_qsip(setdiff(all_12C, subsets$dropped_12C[i]),
             setdiff(all_13C, subsets$dropped_13C[i]))))

  subset_results[[i]] <- eaf_subset %>%
    mutate(Water       = "Half",
           Harvest     = subsets$Harvest[i],
           dropped_12C = subsets$dropped_12C[i],
           dropped_13C = subsets$dropped_13C[i])
}

subsets_16S <- bind_rows(subset_results)

saveRDS(subsets_16S, "output/half_equal_rep_subsets_16S.rds")


###############################################################################
# STEP 10. Check against the published tables on Zenodo
###############################################################################
# TRUE = identical to the files in data/ that the figure scripts read.

all.equal(eaf_16S,     readRDS("data/eaf_16S_corrected_taxa.rds"))
all.equal(subsets_16S, readRDS("data/half_equal_rep_subsets_16S.rds"))
