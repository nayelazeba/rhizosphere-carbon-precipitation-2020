###############################################################################
#  FULL COMMUNITY NETWORK CONSTRUCTION
#  -------------------------------------------------------------------------
#  Constructs co-occurrence networks for four treatment x timepoint
#  combinations (T0H, T1H, T0F, T1F) using SpiecEasi (MB method) on
#  prevalence-filtered 16S + ITS ASV tables from unfractionated soil samples.
#
#  Filtering approach: taxa present in > 80% of samples within each treatment
#  subset are retained. No EAF weighting — this represents the full community
#  co-occurrence structure, in contrast to the activity-weighted 13C networks
#  used for Fig. 4.
#
#  SpiecEasi parameters: nlambda = 100 (vs 50 for EAF networks) to provide
#  a finer lambda grid for the full community datasets.
#
#  ASV prefixes: "16S_" for bacteria, "ITS_" for fungi, applied before merging.
#
#  Outputs (one per treatment):
#    ./data/networks/full_community/ps_{label}           (phyloseq object)
#    ./data/networks/full_community/network_{label}.rds  (SpiecEasi object)
#    ./tables/TableS9_16S_fullcommunity_network.csv
#    ./tables/TableS10_ITS_fullcommunity_network.csv
#
#  Downstream: FigS5_FullCommunity_Network.R (visualization and Table S11)
#
#  DATA FILES: Download from Zenodo [DOI] and place in a /data folder at the
#  repo root. See README.md for full instructions.
#
#  NOTE: SpiecEasi is computationally intensive (rep.num = 100). Run on a
#  cluster or allow several hours per treatment on a desktop.
#  Saved RDS files can be used directly in FigS5_FullCommunity_Network.R.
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
# SECTION 2: HELPER FUNCTIONS
###############################################################################

# Retains taxa present in > 80% of samples within the supplied phyloseq object.
# Applied separately to each treatment subset before network construction.
filter_by_prevalence <- function(ps) {
  min_presence <- round(0.8 * nsamples(ps))
  prune_taxa(
    apply(otu_table(ps), 1, function(x) sum(x > 0)) > min_presence,
    ps
  )
}

# Reports the proportion of ASVs and reads retained after prevalence filtering,
# relative to the unfiltered treatment subset. Results are accumulated across
# all four treatments and written to Tables S9 (16S) and S10 (ITS).
#
# Parameters:
#   original_ps — unfiltered phyloseq subset for this treatment x timepoint
#   filtered_ps — prevalence-filtered phyloseq subset (input to SpiecEasi)
#   row_label   — identifier for this row, e.g. "16S-T1F"
report_kept <- function(original_ps, filtered_ps, row_label) {
  original_present <- prune_taxa(taxa_sums(original_ps) > 0, original_ps)

  kept_asv_n     <- ntaxa(filtered_ps)
  orig_asv_n     <- ntaxa(original_present)
  pct_asv_kept   <- round(100 * kept_asv_n / orig_asv_n, 2)

  kept_reads     <- sum(otu_table(filtered_ps))
  orig_reads     <- sum(otu_table(original_present))
  pct_reads_kept <- round(100 * kept_reads / orig_reads, 2)

  n_samples      <- nsamples(filtered_ps)

  cat(sprintf(
    "[%s] n = %d | ASVs: %d / %d (%.2f%%) | Reads: %.0f / %.0f (%.2f%%)\n",
    row_label, n_samples,
    kept_asv_n, orig_asv_n, pct_asv_kept,
    kept_reads, orig_reads, pct_reads_kept))

  data.frame(
    Label       = row_label,
    n           = n_samples,
    ASVs        = kept_asv_n,
    Pct_ASVs    = pct_asv_kept,
    Total_reads = kept_reads,
    Pct_reads   = pct_reads_kept,
    stringsAsFactors = FALSE
  )
}

###############################################################################
# SECTION 3: CONSTRUCTION FUNCTION
#  Builds prevalence-filtered combined phyloseq object and runs SpiecEasi
#  for one treatment x timepoint combination.
#
#  Parameters:
#    harvest_val  — "T0" or "T1"
#    water_val    — "H" (Reduced) or "F" (Average)
#    label        — short label for file naming, e.g. "T1F"
###############################################################################

build_full_community_network <- function(harvest_val, water_val, label) {

  cat("\n=== Building full community network:", label, "===\n")

  # Subset original (unfiltered) treatment slices for report_kept
  ps_16s_orig <- ps_16s %>%
    subset_samples(Harvest == harvest_val & Water == water_val)
  ps_its_orig <- ps_its %>%
    subset_samples(Harvest == harvest_val & Water == water_val)

  # Prevalence filter
  ps_16s_sub <- filter_by_prevalence(ps_16s_orig)
  ps_its_sub <- filter_by_prevalence(ps_its_orig)
  cat("16S ASVs after prevalence filter:", ntaxa(ps_16s_sub), "\n")
  cat("ITS ASVs after prevalence filter:", ntaxa(ps_its_sub), "\n")

  # Report retention stats for Tables S9 and S10
  row_16s <- report_kept(ps_16s_orig, ps_16s_sub, paste0("16S-", label))
  row_its <- report_kept(ps_its_orig, ps_its_sub, paste0("ITS-", label))

  # Add domain prefix to ensure unique ASV names after merging
  taxa_names(ps_16s_sub) <- paste0("16S_", taxa_names(ps_16s_sub))
  taxa_names(ps_its_sub) <- paste0("ITS_", taxa_names(ps_its_sub))

  # Merge taxonomy tables
  tax_16s     <- as.data.frame(tax_table(ps_16s_sub))
  tax_its     <- as.data.frame(tax_table(ps_its_sub))
  common_cols <- intersect(colnames(tax_16s), colnames(tax_its))

  combined_tax <- tax_table(as.matrix(
    rbind(tax_16s[, common_cols, drop = FALSE],
          tax_its[, common_cols, drop = FALSE])
  ))

  # Merge OTU tables
  otu_comb  <- rbind(otu_table(ps_16s_sub), otu_table(ps_its_sub))
  sdat_comb <- sample_data(ps_16s_sub)

  ps_combined <- phyloseq(
    otu_table(otu_comb, taxa_are_rows = TRUE),
    combined_tax,
    sdat_comb
  )
  cat("Combined phyloseq:", ntaxa(ps_combined), "taxa,",
      nsamples(ps_combined), "samples\n")

  # Save phyloseq
  out_dir <- "./data/networks/full_community"
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  saveRDS(ps_combined, file.path(out_dir, paste0("ps_", label)))
  cat("Saved: ps_", label, "\n", sep = "")

  # Run SpiecEasi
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
  cat("Saved: network_", label, ".rds\n", sep = "")

  invisible(list(ps = ps_combined, se = se_obj,
                 stats_16s = row_16s, stats_its = row_its))
}

###############################################################################
# SECTION 4: RUN ALL FOUR TREATMENTS AND WRITE TABLES S9 AND S10
#  Comment out treatments already completed if resuming a partial run.
###############################################################################

out_t0h <- build_full_community_network("T0", "H", "T0H")
out_t1h <- build_full_community_network("T1", "H", "T1H")
out_t0f <- build_full_community_network("T0", "F", "T0F")
out_t1f <- build_full_community_network("T1", "F", "T1F")

###############################################################################
# SECTION 5: COMPILE AND WRITE TABLES S9 (16S) AND S10 (ITS)
###############################################################################

format_table <- function(rows) {
  bind_rows(rows) %>%
    mutate(
      Timepoint = case_when(
        grepl("T0", Label) ~ "Mar 12",
        grepl("T1", Label) ~ "Apr 13"
      ),
      Treatment = case_when(
        grepl("H$", Label) ~ "Reduced",
        grepl("F$", Label) ~ "Average"
      )
    ) %>%
    select(Treatment, Timepoint, n, ASVs, Pct_ASVs, Total_reads, Pct_reads) %>%
    rename(
      `% of ASVs in unfractionated DNA`   = Pct_ASVs,
      `% of reads in unfractionated DNA`  = Pct_reads
    ) %>%
    arrange(Treatment, Timepoint)
}

table_s9 <- format_table(list(
  out_t0h$stats_16s, out_t1h$stats_16s,
  out_t0f$stats_16s, out_t1f$stats_16s
))

table_s10 <- format_table(list(
  out_t0h$stats_its, out_t1h$stats_its,
  out_t0f$stats_its, out_t1f$stats_its
))

dir.create("./tables", showWarnings = FALSE)
write.csv(table_s9,  "./tables/TableS9_16S_fullcommunity_network.csv",  row.names = FALSE)
write.csv(table_s10, "./tables/TableS10_ITS_fullcommunity_network.csv", row.names = FALSE)

cat("\n--- Table S9: 16S Full Community Network Filtering ---\n")
print(table_s9)
cat("\n--- Table S10: ITS Full Community Network Filtering ---\n")
print(table_s10)
cat("\nTables written to ./tables/\n")
