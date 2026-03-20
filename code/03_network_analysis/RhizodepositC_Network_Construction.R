###############################################################################
#  NETWORK CONSTRUCTION: EAF-Weighted Cross-Domain Co-occurrence Networks
#  -------------------------------------------------------------------------
#  Constructs activity-weighted co-occurrence networks for four treatment x
#  timepoint combinations (T0H, T1H, T0F, T1F) using SpiecEasi (MB method)
#  on combined 16S + ITS ASV tables weighted by mean EAF enrichment values.
#
#  Weighting approach: relative abundance x mean EAF, re-normalized to sum
#  to 1 across bacteria + fungi per sample. This ensures network edges reflect
#  co-occurrence among actively 13C-incorporating taxa.
#
#  ASV prefixes: "16S_" for bacteria, "ITS_" for fungi, applied before merging
#  to ensure unique names in the combined matrix.
#
#  Also generates:
#    Table S6: 16S ASV and read retention for network construction
#    Table S7: ITS ASV and read retention for network construction
#
#  Outputs:
#    ./data/networks/ps_{label}            (phyloseq object)
#    ./data/networks/network_{label}.rds   (SpiecEasi object)
#    ./tables/TableS6_16S_network_retention.csv
#    ./tables/TableS7_ITS_network_retention.csv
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

ps_its <- readRDS("./data/ps.cki.L4.ITS.051325") %>%
  subset_samples(AverageDensity == "NA") %>%
  prune_taxa(function(x) taxa_sums(x) > 0, .)

eaf_16s <- read.csv("./data/eaf_allASV_16S.csv", row.names = 1)
eaf_its <- read.csv("./data/eaf_allASV_ITS.csv", row.names = 1)

###############################################################################
# SECTION 2: NETWORK CONSTRUCTION FUNCTION
#  Builds EAF-weighted combined phyloseq object and runs SpiecEasi for one
#  treatment x timepoint combination.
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

  # Subset EAF to treatment
  pos_16s <- eaf_16s %>%
    filter(mean_resampled_EAF > 0,
           Harvest == harvest_val,
           Water   == eaf_water_val)
  pos_its <- eaf_its %>%
    filter(mean_resampled_EAF > 0,
           Harvest == harvest_val,
           Water   == eaf_water_val)

  # Subset phyloseq to treatment
  ps_16s_sub <- ps_16s %>%
    subset_samples(Harvest == harvest_val & Water == water_val) %>%
    prune_taxa(function(x) taxa_sums(x) > 0, .)

  ps_its_sub <- ps_its %>%
    subset_samples(Harvest == harvest_val & Water == water_val) %>%
    prune_taxa(function(x) taxa_sums(x) > 0, .)

  # Reconcile: drop EAF ASVs absent from phyloseq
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

  # Subset to enriched ASVs only
  ps_16s_enr <- prune_taxa(pos_16s$feature_id, ps_16s_sub)
  ps_its_enr <- prune_taxa(pos_its$feature_id, ps_its_sub)

  # Relative abundance
  ps_16s_rel <- transform_sample_counts(ps_16s_enr, function(x) x / sum(x))
  ps_its_rel <- transform_sample_counts(ps_its_enr, function(x) x / sum(x))

  # Extract matrices (taxa x samples)
  mat16  <- as(otu_table(ps_16s_rel), "matrix")
  if (!taxa_are_rows(ps_16s_rel)) mat16  <- t(mat16)
  matITS <- as(otu_table(ps_its_rel), "matrix")
  if (!taxa_are_rows(ps_its_rel)) matITS <- t(matITS)

  # EAF weight vectors, aligned to matrix row order
  eaf16  <- setNames(pos_16s$mean_resampled_EAF, pos_16s$feature_id)[rownames(mat16)]
  eafITS <- setNames(pos_its$mean_resampled_EAF, pos_its$feature_id)[rownames(matITS)]
  stopifnot(!any(is.na(eaf16)), !any(is.na(eafITS)))

  # Weight relative abundance by EAF
  weighted_16s <- mat16  * eaf16
  weighted_its <- matITS * eafITS

  # Add domain prefix to ensure unique ASV names after merging
  rownames(weighted_16s) <- paste0("16S_", rownames(weighted_16s))
  rownames(weighted_its) <- paste0("ITS_", rownames(weighted_its))

  # Merge and re-normalize so each sample sums to 1
  stopifnot(identical(colnames(weighted_16s), colnames(weighted_its)))
  combined <- rbind(weighted_16s, weighted_its)
  cs <- colSums(combined)
  stopifnot(all(cs > 0))
  merged_norm <- sweep(combined, 2, cs, "/")

  # Build combined phyloseq object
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

  # Save phyloseq
  dir.create("./data/networks", showWarnings = FALSE, recursive = TRUE)
  saveRDS(ps_combined,
          file.path("./data/networks", paste0("ps_", label)))
  cat("Saved: ps_", label, "\n", sep = "")

  # Run SpiecEasi
  # nlambda = 50; thresh = 0.05 (StARS stability threshold)
  cat("Running SpiecEasi (MB) for", label, "...\n")
  se_obj <- spiec.easi(
    ps_combined,
    method           = "mb",
    nlambda          = 50,
    lambda.min.ratio = 1e-2,
    pulsar.params    = list(rep.num = 100, seed = 123, thresh = 0.05),
    verbose          = TRUE
  )
  cat("Stability:", getStability(se_obj), "\n")

  saveRDS(se_obj,
          file.path("./data/networks", paste0("network_", label, ".rds")))
  cat("Saved: network_", label, ".rds\n", sep = "")

  invisible(list(ps = ps_combined, se = se_obj))
}

###############################################################################
# SECTION 3: RUN ALL FOUR TREATMENTS
#  Comment out treatments already completed if resuming a partial run.
###############################################################################

build_and_run_network("T0", "H", "T0H")
build_and_run_network("T1", "H", "T1H")
build_and_run_network("T0", "F", "T0F")
build_and_run_network("T1", "F", "T1F")

###############################################################################
# SECTION 4: TABLES S6 AND S7 — ASV AND READ RETENTION FOR NETWORK INPUT
#  Compares 13C-enriched ASVs used in network construction against the full
#  unfractionated community to assess representativeness.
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

eaf_16s_labeled <- load_eaf_enriched("./data/eaf_allASV_16S.csv")
eaf_its_labeled <- load_eaf_enriched("./data/eaf_allASV_ITS.csv")

compute_retention <- function(ps_unfrac, eaf_data,
                              water_label, harvest_label,
                              water_code, harvest_code) {

  ps_sub <- subset_samples(ps_unfrac,
                           Harvest == harvest_code & Water == water_code)
  ps_sub <- prune_taxa(taxa_sums(ps_sub) > 0, ps_sub)

  enriched_ids <- eaf_data %>%
    filter(Water == water_label, Harvest == harvest_label) %>%
    pull(feature_id) %>%
    unique()

  ps_enriched <- prune_taxa(enriched_ids, ps_sub)

  tibble(
    Treatment        = water_label,
    Timepoint        = harvest_label,
    n                = nsamples(ps_sub),
    ASVs             = ntaxa(ps_enriched),
    Pct_ASVs_unfrac  = round(100 * ntaxa(ps_enriched) / ntaxa(ps_sub), 2),
    Total_reads      = sum(otu_table(ps_enriched)),
    Pct_reads_unfrac = round(100 * sum(otu_table(ps_enriched)) /
                               sum(otu_table(ps_sub)), 2)
  )
}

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

table_s6 <- map_dfr(combos, ~ compute_retention(
  ps_16s, eaf_16s_labeled,
  .x$water_label, .x$harvest_label,
  .x$water_code,  .x$harvest_code
))

table_s7 <- map_dfr(combos, ~ compute_retention(
  ps_its, eaf_its_labeled,
  .x$water_label, .x$harvest_label,
  .x$water_code,  .x$harvest_code
))

dir.create("./tables", showWarnings = FALSE)
write.csv(table_s6, "./tables/TableS6_16S_network_retention.csv", row.names = FALSE)
write.csv(table_s7, "./tables/TableS7_ITS_network_retention.csv", row.names = FALSE)

cat("\n=== TABLE S6: 16S ASV and Read Retention ===\n")
print(table_s6)
cat("\n=== TABLE S7: ITS ASV and Read Retention ===\n")
print(table_s7)
cat("Tables S6 and S7 written to ./tables/\n")
