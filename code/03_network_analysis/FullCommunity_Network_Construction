###############################################################################
#  FULL COMMUNITY NETWORK CONSTRUCTION
#  -------------------------------------------------------------------------
#  Constructs co-occurrence networks for four treatment × timepoint
#  combinations (T0H, T1H, T0F, T1F) using SpiecEasi (MB method) on
#  prevalence-filtered 16S + ITS ASV tables from unfractionated soil samples.
#
#  Filtering approach: taxa present in > 80% of samples within each treatment
#  subset are retained. No EAF weighting — this represents the full community
#  co-occurrence structure, in contrast to the activity-weighted networks
#  used for Fig 4.
#
#  SpiecEasi parameters: nlambda = 100 (vs 50 for EAF networks) to provide
#  a finer lambda grid for the full community datasets.
#
#  ASV prefixes: "16S_" for bacteria, "ITS_" for fungi, applied before merging.
#
#  Outputs (one per treatment):
#    ./data/networks/full_community/ps_{label}           (phyloseq object)
#    ./data/networks/full_community/network_{label}.rds  (SpiecEasi object)
#
#  DATA FILES: Download from Zenodo [DOI] and place in a /data folder at the
#  repo root. See README.md for full instructions.
#
#  NOTE: SpiecEasi is computationally intensive (rep.num = 100). Run on a
#  cluster or allow several hours per treatment on a desktop.
#  Saved RDS files can be used directly in FigS6_FullCommunity_Network.R.
###############################################################################

library(phyloseq)
library(tidyverse)
library(SpiecEasi)

###############################################################################
# SECTION 1: LOAD DATA
###############################################################################

ps_16s <- readRDS("./data/ps.cki.L4.16S.051325") %>%
  subset_samples(AverageDensity == "NA") %>%
  subset_taxa(Domain == "Bacteria" &
              Family != "Mitochondria" &
              Class  != "Chloroplast")

ps_its <- readRDS("./data/ps.cki.L4.ITS.051325") %>%
  subset_samples(AverageDensity == "NA")

###############################################################################
# SECTION 2: PREVALENCE FILTER FUNCTION
#  Retains taxa present in > 80% of samples within the supplied phyloseq
#  object. Applied separately to each treatment subset.
###############################################################################

filter_by_prevalence <- function(ps) {
  min_presence <- round(0.8 * nsamples(ps))
  prune_taxa(
    apply(otu_table(ps), 1, function(x) sum(x > 0)) > min_presence,
    ps
  )
}

###############################################################################
# SECTION 3: CONSTRUCTION FUNCTION
#  Builds prevalence-filtered combined phyloseq object and runs SpiecEasi
#  for one treatment × timepoint combination.
#
#  Parameters:
#    harvest_val  — "T0" or "T1"
#    water_val    — "H" (Reduced) or "F" (Average)
#    label        — short label for file naming, e.g. "T1F"
###############################################################################

build_full_community_network <- function(harvest_val, water_val, label) {

  cat("\n=== Building full community network:", label, "===\n")

  # --- Subset and filter ---
  ps_16s_sub <- ps_16s %>%
    subset_samples(Harvest == harvest_val & Water == water_val) %>%
    filter_by_prevalence()
  cat("16S ASVs after prevalence filter:", ntaxa(ps_16s_sub), "\n")

  ps_its_sub <- ps_its %>%
    subset_samples(Harvest == harvest_val & Water == water_val) %>%
    filter_by_prevalence()
  cat("ITS ASVs after prevalence filter:", ntaxa(ps_its_sub), "\n")

  # --- Add kingdom prefix to ensure unique ASV names after merging ---
  taxa_names(ps_16s_sub) <- paste0("16S_", taxa_names(ps_16s_sub))
  taxa_names(ps_its_sub) <- paste0("ITS_", taxa_names(ps_its_sub))

  # --- Merge taxonomy tables ---
  tax_16s <- as.data.frame(tax_table(ps_16s_sub))
  tax_its <- as.data.frame(tax_table(ps_its_sub))
  common_cols <- intersect(colnames(tax_16s), colnames(tax_its))

  combined_tax <- tax_table(as.matrix(
    rbind(tax_16s[, common_cols, drop = FALSE],
          tax_its[, common_cols, drop = FALSE])
  ))

  # --- Merge OTU tables ---
  otu_comb  <- rbind(otu_table(ps_16s_sub), otu_table(ps_its_sub))
  sdat_comb <- sample_data(ps_16s_sub)

  ps_combined <- phyloseq(
    otu_table(otu_comb, taxa_are_rows = TRUE),
    combined_tax,
    sdat_comb
  )
  cat("Combined phyloseq:", ntaxa(ps_combined), "taxa,",
      nsamples(ps_combined), "samples\n")

  # --- Save phyloseq ---
  out_dir <- "./data/networks/full_community"
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  saveRDS(ps_combined, file.path(out_dir, paste0("ps_", label)))
  cat("Saved ps_", label, "\n", sep = "")

  # --- Run SpiecEasi ---
  # nlambda = 100 (finer lambda grid than EAF networks) for full community data
  cat("Running SpiecEasi (MB) for", label, "...\n")
  se_obj <- spiec.easi(
    ps_combined,
    method           = "mb",
    nlambda          = 100,
    lambda.min.ratio = 1e-2,
    pulsar.params    = list(rep.num = 100, seed = 123, thresh = 0.05),
    verbose          = TRUE
  )
  cat("Stability:", getStability(se_obj), "\n")

  saveRDS(se_obj, file.path(out_dir, paste0("network_", label, ".rds")))
  cat("Saved network_", label, ".rds\n", sep = "")

  invisible(list(ps = ps_combined, se = se_obj))
}

###############################################################################
# SECTION 4: RUN ALL FOUR TREATMENTS
#  Comment out treatments already completed if resuming a partial run.
###############################################################################

build_full_community_network("T0", "H", "T0H")
build_full_community_network("T1", "H", "T1H")
build_full_community_network("T0", "F", "T0F")
build_full_community_network("T1", "F", "T1F")
