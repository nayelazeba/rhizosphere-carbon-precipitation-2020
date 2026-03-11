###############################################################################
#  NETWORK CONSTRUCTION: EAF-Weighted Cross-Kingdom Co-occurrence Networks
#  -------------------------------------------------------------------------
#  Constructs activity-weighted co-occurrence networks for four treatment ×
#  timepoint combinations (T0H, T1H, T0F, T1F) using SpiecEasi (MB method)
#  on combined 16S + ITS ASV tables weighted by mean EAF enrichment values.
#
#  Weighting approach: relative abundance × mean EAF, re-normalized to sum
#  to 1 across bacteria + fungi per sample. This ensures network edges reflect
#  co-occurrence among actively 13C-incorporating taxa.
#
#  ASV prefixes: "16S_" for bacteria, "ITS_" for fungi, applied before merging
#  to ensure unique names in the combined matrix.
#
#  Outputs (one per treatment):
#    ./data/networks/ps_{label}           (phyloseq object, input to SpiecEasi)
#    ./data/networks/network_{label}.rds  (SpiecEasi object)
#
#  DATA FILES: Download from Zenodo [DOI] and place in a /data folder at the
#  repo root. See README.md for full instructions.
#
#  NOTE: SpiecEasi is computationally intensive (rep.num = 100). Run on a
#  cluster or allow several hours per treatment on a desktop.
#  Saved RDS files can be used directly in Fig4_Network_Analysis.R.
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
              Class  != "Chloroplast") %>%
  prune_taxa(function(x) taxa_sums(x) > 0, .)
# 5,340 taxa, 44 samples after filtering

ps_its <- readRDS("./data/ps.cki.L4.ITS.051325") %>%
  subset_samples(AverageDensity == "NA") %>%
  prune_taxa(function(x) taxa_sums(x) > 0, .)
# 2,977 taxa, 44 samples after filtering

eaf_16s <- read.csv("./data/eaf_allASV_16S.csv", row.names = 1)
eaf_its <- read.csv("./data/eaf_allASV_ITS.csv", row.names = 1)

###############################################################################
# SECTION 2: CONSTRUCTION FUNCTION
#  Builds EAF-weighted combined phyloseq object and runs SpiecEasi for one
#  treatment × timepoint combination. Saves both the phyloseq and SpiecEasi
#  objects to ./data/networks/.
#
#  Parameters:
#    harvest_val  — "T0" or "T1"
#    water_val    — "H" (Reduced) or "F" (Average) in phyloseq metadata;
#                   "Half" or "Full" in EAF table
#    label        — short label for file naming, e.g. "T1H"
###############################################################################

build_and_run_network <- function(harvest_val, water_val, label) {

  cat("\n=== Building network:", label, "===\n")

  # EAF codes use "Half"/"Full"; phyloseq uses "H"/"F"
  eaf_water_val <- ifelse(water_val == "H", "Half", "Full")

  # --- Subset EAF to treatment ---
  pos_16s <- eaf_16s %>%
    filter(mean_resampled_EAF > 0,
           Harvest == harvest_val,
           Water   == eaf_water_val)
  pos_its <- eaf_its %>%
    filter(mean_resampled_EAF > 0,
           Harvest == harvest_val,
           Water   == eaf_water_val)

  # --- Subset phyloseq to treatment ---
  ps_16s_sub <- ps_16s %>%
    subset_samples(Harvest == harvest_val & Water == water_val) %>%
    prune_taxa(function(x) taxa_sums(x) > 0, .)

  ps_its_sub <- ps_its %>%
    subset_samples(Harvest == harvest_val & Water == water_val) %>%
    prune_taxa(function(x) taxa_sums(x) > 0, .)

  # --- Reconcile: drop EAF ASVs absent from phyloseq ---
  missing_16s <- setdiff(pos_16s$feature_id, taxa_names(ps_16s_sub))
  if (length(missing_16s) > 0) {
    warning(paste("Dropping", length(missing_16s), "16S ASVs absent from phyloseq"))
    pos_16s <- filter(pos_16s, feature_id %in% taxa_names(ps_16s_sub))
  }
  missing_its <- setdiff(pos_its$feature_id, taxa_names(ps_its_sub))
  if (length(missing_its) > 0) {
    warning(paste("Dropping", length(missing_its), "ITS ASVs absent from phyloseq"))
    pos_its <- filter(pos_its, feature_id %in% taxa_names(ps_its_sub))
  }

  # --- Subset to enriched ASVs only ---
  ps_16s_enr <- prune_taxa(pos_16s$feature_id, ps_16s_sub)
  ps_its_enr <- prune_taxa(pos_its$feature_id, ps_its_sub)

  # --- Relative abundance ---
  ps_16s_rel <- transform_sample_counts(ps_16s_enr, function(x) x / sum(x))
  ps_its_rel <- transform_sample_counts(ps_its_enr, function(x) x / sum(x))

  # --- Extract matrices (taxa × samples) ---
  mat16  <- as(otu_table(ps_16s_rel), "matrix")
  if (!taxa_are_rows(ps_16s_rel)) mat16  <- t(mat16)
  matITS <- as(otu_table(ps_its_rel), "matrix")
  if (!taxa_are_rows(ps_its_rel)) matITS <- t(matITS)

  # --- EAF weight vectors, aligned to matrix row order ---
  eaf16  <- setNames(pos_16s$mean_resampled_EAF, pos_16s$feature_id)[rownames(mat16)]
  eafITS <- setNames(pos_its$mean_resampled_EAF, pos_its$feature_id)[rownames(matITS)]
  stopifnot(!any(is.na(eaf16)), !any(is.na(eafITS)))

  # --- Weight relative abundance by EAF ---
  weighted_16s <- mat16  * eaf16
  weighted_its <- matITS * eafITS

  # --- Add kingdom prefix to ensure unique ASV names after merging ---
  rownames(weighted_16s) <- paste0("16S_", rownames(weighted_16s))
  rownames(weighted_its) <- paste0("ITS_", rownames(weighted_its))

  # --- Merge and re-normalize so each sample sums to 1 ---
  stopifnot(identical(colnames(weighted_16s), colnames(weighted_its)))
  combined <- rbind(weighted_16s, weighted_its)
  cs <- colSums(combined)
  stopifnot(all(cs > 0))
  merged_norm <- sweep(combined, 2, cs, "/")

  # --- Build combined phyloseq object ---
  otu_comb <- otu_table(merged_norm, taxa_are_rows = TRUE)

  tax_16s <- as.data.frame(tax_table(ps_16s_enr))
  tax_its <- as.data.frame(tax_table(ps_its_enr))
  common_cols <- intersect(colnames(tax_16s), colnames(tax_its))

  tax_16s_c <- tax_16s[, common_cols, drop = FALSE]
  tax_its_c <- tax_its[, common_cols, drop = FALSE]
  rownames(tax_16s_c) <- paste0("16S_", rownames(tax_16s_c))
  rownames(tax_its_c) <- paste0("ITS_", rownames(tax_its_c))

  tax_comb  <- tax_table(as.matrix(rbind(tax_16s_c, tax_its_c)))
  sdat_comb <- sample_data(ps_16s_enr)[colnames(merged_norm), ]

  ps_combined <- phyloseq(otu_comb, tax_comb, sdat_comb)
  stopifnot(identical(sample_names(ps_combined), colnames(merged_norm)))
  stopifnot(ntaxa(ps_combined) == nrow(merged_norm))

  # --- Save phyloseq ---
  dir.create("./data/networks", showWarnings = FALSE, recursive = TRUE)
  saveRDS(ps_combined,
          file.path("./data/networks", paste0("ps_", label)))
  cat("Saved ps_", label, "\n", sep = "")

  # --- Run SpiecEasi ---
  cat("Running SpiecEasi (MB) for", label, "...\n")
  se_obj <- spiec.easi(
    ps_combined,
    method      = "mb",
    nlambda     = 50,
    lambda.min.ratio = 1e-2,
    pulsar.params = list(rep.num = 100, seed = 123),
    verbose     = TRUE
  )
  cat("Stability:", getStability(se_obj), "\n")

  saveRDS(se_obj,
          file.path("./data/networks", paste0("network_", label, ".rds")))
  cat("Saved network_", label, ".rds\n", sep = "")

  invisible(list(ps = ps_combined, se = se_obj))
}

###############################################################################
# SECTION 3: RUN ALL FOUR TREATMENTS
#  Each call saves its own ps_{label} and network_{label}.rds.
#  Comment out treatments already completed if resuming a partial run.
###############################################################################

build_and_run_network("T0", "H", "T0H")
build_and_run_network("T1", "H", "T1H")
build_and_run_network("T0", "F", "T0F")
build_and_run_network("T1", "F", "T1F")
