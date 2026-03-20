###############################################################################
#  qSIP ANALYSIS: 16S BACTERIA
#  -------------------------------------------------------------------------
#  Quantitative stable isotope probing (qSIP) analysis of 13C incorporation
#  into bacterial communities from rhizosphere soil under average (Full) and
#  reduced (Half) precipitation treatments at two sampling timepoints
#  (T0 = March 12, T1 = April 13, 2020).
#
#  Pipeline:
#    1. Load source, sample, and feature data into qSIP2 objects
#    2. Filter ASVs by minimum replicate and fraction thresholds
#       (min 4 sources, min 3 fractions per source)
#    3. Run bootstrap resampling (1000 iterations, seed = 17)
#    4. Calculate excess atom fraction (EAF) with 90% confidence intervals
#    5. Combine across treatment x timepoint groups and join taxonomy
#    6. Write output: eaf_allASV_16S.csv
#
#  ASVs with mean EAF > 0 and lower CI > 0 are considered true 13C
#  incorporators. The full EAF table (all ASVs) is used downstream for
#  network construction and bubble matrix figures.
#
#  Inputs:  ./data/qSIP/source_df.csv
#           ./data/qSIP/sample_df.csv
#           ./data/ps.cki.L4.16S.051325   (phyloseq object)
#  Output:  ./data/qSIP/eaf_allASV_16S.csv
#
#  DATA FILES: Download from Zenodo [DOI] and place in a /data folder at the
#  repo root, or update the file paths below to match your local structure.
#  See README.md for full instructions.
#
#  Package version: qSIP2 0.16.10.9000
###############################################################################

library(dplyr)
library(ggplot2)
library(qSIP2)
library(phyloseq)

ggplot2::theme_set(ggplot2::theme_bw())

###############################################################################
# SECTION 1: LOAD SOURCE DATA
#  source_df contains one row per sample (source_mat_id), with isotope and
#  treatment metadata. Each source_mat_id links to one or more density
#  fractions in sample_df.
###############################################################################

source_df <- read.csv("./data/qSIP/source_df.csv")

source_object <- qsip_source_data(
  source_df,
  isotope      = "Isotope",
  isotopolog   = "Isotopolog",
  source_mat_id = "Description"
)

###############################################################################
# SECTION 2: LOAD SAMPLE DATA
#  sample_df contains one row per density fraction. Relative DNA amount
#  (gradient_pos_rel_amt) is calculated per source_mat_id.
###############################################################################

sample_df <- read.csv("./data/qSIP/sample_df.csv")

sample_df <- sample_df |>
  add_gradient_pos_rel_amt(source_mat_id = "Source", amt = "DNAConcentration")

sample_object <- qsip_sample_data(
  sample_df,
  sample_id           = "Description",
  source_mat_id       = "Source",
  gradient_position   = "Fraction",
  gradient_pos_density = "AverageDensity",
  gradient_pos_amt    = "DNAConcentration",
  gradient_pos_rel_amt = "gradient_pos_rel_amt"
)

###############################################################################
# SECTION 3: LOAD FEATURE DATA (16S ASV TABLE)
#  Load phyloseq object, remove chloroplasts and mitochondria, subset to
#  fraction samples, and rename columns to match qSIP sample IDs.
###############################################################################

ps <- readRDS("./data/ps.cki.L4.16S.051325") %>%
  subset_taxa(
    Domain == "Bacteria" &
    Family != "Mitochondria" &
    Class  != "Chloroplast"
  )
# 7,015 taxa remaining after filtering

# Subset OTU table to fraction samples only
sip_otu_table          <- as.data.frame(otu_table(ps))
Fraction_ID            <- sample_df$SampleID
sip_otu_table_filtered <- sip_otu_table %>%
  select(all_of(Fraction_ID))
sip_otu_table_filtered$ASV <- rownames(sip_otu_table)
rownames(sip_otu_table_filtered) <- NULL

# Rename columns from SampleID (e.g. "Plate1-1") to Description (e.g. "RH1_1")
sample_mapping <- setNames(sample_df$Description, sample_df$SampleID)
colnames(sip_otu_table_filtered) <- sapply(
  colnames(sip_otu_table_filtered),
  function(col) {
    if (col %in% names(sample_mapping)) sample_mapping[col] else col
  }
)

feature_object <- qsip_feature_data(sip_otu_table_filtered, feature_id = "ASV")

###############################################################################
# SECTION 4: BUILD qSIP DATA OBJECT
###############################################################################

qsip_object <- qsip_data(
  source_data  = source_object,
  sample_data  = sample_object,
  feature_data = feature_object
)

# Diagnostic: check WAD distributions across treatment groups
plot_source_wads(qsip_object, group = c("Water", "Harvest"))

# Verify comparison group assignments
show_comparison_groups(
  qsip_object,
  group         = c("Water", "Harvest"),
  isotope       = "isotope",
  source_mat_id = "source_mat_id"
)

###############################################################################
# SECTION 5: FILTER FEATURES AND RUN RESAMPLING
#  For each treatment x timepoint combination: filter ASVs by minimum
#  replicate (min 4 sources) and fraction (min 3 fractions per source)
#  thresholds, then run bootstrap resampling (1000 iterations, seed = 17).
#
#  allow_failures = TRUE: proceed with resampling even when some ASVs fail
#  to meet the internal resampling criteria. Inspect failed ASVs using
#  plot_successful_resamples() after each run.
#
#  Source IDs from show_comparison_groups() output:
#    Full  T0: unlabeled = RH1, RH3, RH6, RH7, RH11
#               labeled  = RH12, RH16, RH17, RH18, RH22
#    Half  T0: unlabeled = RH2, RH4, RH5, RH8, RH9, RH10
#               labeled  = RH13, RH14, RH15, RH19, RH20, RH21
#    Full  T1: unlabeled = RH23, RH25, RH28, RH29, RH33
#               labeled  = RH34, RH38, RH39, RH40, RH44
#    Half  T1: unlabeled = RH24, RH26, RH27, RH30, RH31, RH32
#               labeled  = RH35, RH36, RH37, RH41, RH42, RH43
###############################################################################

# --- Full precipitation, T0 ---
qsip_full_T0 <- run_feature_filter(
  qsip_object,
  unlabeled_source_mat_ids = c("RH1", "RH3", "RH6", "RH7", "RH11"),
  labeled_source_mat_ids   = c("RH12", "RH16", "RH17", "RH18", "RH22"),
  min_unlabeled_sources    = 4,
  min_labeled_sources      = 4,
  min_unlabeled_fractions  = 3,
  min_labeled_fractions    = 3
)
plot_filter_gradient_position(qsip_full_T0)

qsip_full_T0 <- run_resampling(
  qsip_full_T0,
  resamples      = 1000,
  with_seed      = 17,
  progress       = FALSE,
  allow_failures = TRUE
)
plot_successful_resamples(qsip_full_T0)

# --- Full precipitation, T1 ---
qsip_full_T1 <- run_feature_filter(
  qsip_object,
  unlabeled_source_mat_ids = c("RH23", "RH25", "RH28", "RH29", "RH33"),
  labeled_source_mat_ids   = c("RH34", "RH38", "RH39", "RH40", "RH44"),
  min_unlabeled_sources    = 4,
  min_labeled_sources      = 4,
  min_unlabeled_fractions  = 3,
  min_labeled_fractions    = 3
)
plot_filter_gradient_position(qsip_full_T1)

qsip_full_T1 <- run_resampling(
  qsip_full_T1,
  resamples      = 1000,
  with_seed      = 17,
  progress       = FALSE,
  allow_failures = TRUE
)
plot_successful_resamples(qsip_full_T1)

# --- Reduced (Half) precipitation, T0 ---
qsip_half_T0 <- run_feature_filter(
  qsip_object,
  unlabeled_source_mat_ids = c("RH2", "RH4", "RH5", "RH8", "RH9", "RH10"),
  labeled_source_mat_ids   = c("RH13", "RH14", "RH15", "RH19", "RH20", "RH21"),
  min_unlabeled_sources    = 4,
  min_labeled_sources      = 4,
  min_unlabeled_fractions  = 3,
  min_labeled_fractions    = 3
)
plot_filter_gradient_position(qsip_half_T0)

qsip_half_T0 <- run_resampling(
  qsip_half_T0,
  resamples      = 1000,
  with_seed      = 17,
  progress       = FALSE,
  allow_failures = TRUE
)
plot_successful_resamples(qsip_half_T0)

# --- Reduced (Half) precipitation, T1 ---
qsip_half_T1 <- run_feature_filter(
  qsip_object,
  unlabeled_source_mat_ids = c("RH24", "RH26", "RH27", "RH30", "RH31", "RH32"),
  labeled_source_mat_ids   = c("RH35", "RH36", "RH37", "RH41", "RH42", "RH43"),
  min_unlabeled_sources    = 4,
  min_labeled_sources      = 4,
  min_unlabeled_fractions  = 3,
  min_labeled_fractions    = 3
)
plot_filter_gradient_position(qsip_half_T1)

qsip_half_T1 <- run_resampling(
  qsip_half_T1,
  resamples      = 1000,
  with_seed      = 17,
  progress       = FALSE,
  allow_failures = TRUE
)
plot_successful_resamples(qsip_half_T1)

###############################################################################
# SECTION 6: CALCULATE EAF VALUES
#  90% bootstrap confidence intervals used throughout.
#  ASVs with lower CI > 0 are considered true 13C incorporators.
###############################################################################

qsip_full_T0 <- run_EAF_calculations(qsip_full_T0)
full_T0 <- summarize_EAF_values(qsip_full_T0, confidence = 0.9) |>
  mutate(Water = "Full", Harvest = "T0")

qsip_full_T1 <- run_EAF_calculations(qsip_full_T1)
full_T1 <- summarize_EAF_values(qsip_full_T1, confidence = 0.9) |>
  mutate(Water = "Full", Harvest = "T1")

qsip_half_T0 <- run_EAF_calculations(qsip_half_T0)
half_T0 <- summarize_EAF_values(qsip_half_T0, confidence = 0.9) |>
  mutate(Water = "Half", Harvest = "T0")

qsip_half_T1 <- run_EAF_calculations(qsip_half_T1)
half_T1 <- summarize_EAF_values(qsip_half_T1, confidence = 0.9) |>
  mutate(Water = "Half", Harvest = "T1")

# Combine all treatment x timepoint groups
eaf <- bind_rows(full_T0, half_T0, full_T1, half_T1)

###############################################################################
# SECTION 7: DIAGNOSTIC PLOT — TOP INCORPORATORS
#  Top 25 ASVs by observed EAF per treatment x timepoint.
#  Blue error bars = lower CI > 0 (true incorporators).
###############################################################################

eaf |>
  group_by(Water, Harvest) |>
  slice_max(observed_EAF, n = 25) |>
  ggplot(aes(y = reorder(feature_id, observed_EAF),
             x = mean_resampled_EAF)) +
  geom_errorbar(aes(
    xmin  = lower,
    xmax  = upper,
    color = ifelse(lower > 0, "cornflowerblue", "gray10")
  )) +
  geom_point(color = "gray30") +
  geom_vline(xintercept = 0) +
  scale_color_identity() +
  theme(legend.position = "none") +
  facet_wrap(~ interaction(Water, Harvest), ncol = 2)

###############################################################################
# SECTION 8: JOIN TAXONOMY AND WRITE OUTPUT
#  Joins EAF results with taxonomy from phyloseq tax_table.
#  Output includes all ASVs that passed filtering (not just true incorporators)
#  to allow flexible downstream filtering by mean_resampled_EAF threshold.
###############################################################################

tax_table_df <- tax_table(ps) %>%
  data.frame() %>%
  tibble::rownames_to_column("feature_id")

eaf_annotated <- left_join(eaf, tax_table_df, by = "feature_id")

write.csv(eaf_annotated, "./data/qSIP/eaf_allASV_16S.csv", row.names = FALSE)
cat("Saved: ./data/qSIP/eaf_allASV_16S.csv\n")
cat("Total ASVs:", nrow(eaf_annotated), "\n")
cat("True incorporators (lower CI > 0):", sum(eaf_annotated$lower > 0), "\n")
