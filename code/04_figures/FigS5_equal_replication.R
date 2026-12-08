###############################################################################
# Figure S5: Treatment comparisons of Fig. 2 (13C enrichment) and Fig. S4
#            (relative abundance) repeated at equal replication
#
# Reduced precipitation has 6 13C-labeled + 6 unlabeled samples per
# timepoint; average precipitation has 5 + 5. Reduced precipitation is
# subsampled to 5 + 5 by excluding one labeled and one unlabeled sample,
# in all 36 combinations per timepoint.
#
#   Top row (Fig. 2): qSIP was rerun for each subset (subset tables are
#     read here; no qSIP is rerun). For each subset: % of shared ASVs more
#     13C-enriched under reduced, and a paired Wilcoxon signed-rank test on
#     EAF (shared ASVs = testable in that subset and under average).
#   Bottom row (Fig. S4): for each subset, mean relative abundance of the
#     Fig. S4 shared ASVs is recomputed; median change under reduced
#     (back-transformed Hodges-Lehmann estimate of the log2 ratio) with 95%
#     CI, and a Wilcoxon signed-rank test on the per-ASV log2 ratios.
#
# Also produces the numbers reported in Results section 3.2 (Step 6):
#   enrichment higher under reduced at p < 0.05 (and p < 0.001) in n of 36
#   subsets, and the counts of subsets significantly higher / not
#   significant / lower in each panel of Fig. S5.
#
# Inputs : data/eaf_16S_corrected_taxa.rds       (qSIP, all samples, 16S)
#          data/eaf_ITS.rds                      (qSIP, all samples, ITS2)
#          data/half_equal_rep_subsets_16S.rds   (qSIP, 36 subsets, 16S)
#          data/half_equal_rep_subsets_ITS.rds   (qSIP, 36 subsets, ITS2)
#          data/ps.cki.L4.16S.051325             (phyloseq object, 16S)
#          data/ps.cki.L4.ITS.051325             (phyloseq object, ITS2)
#          data/sample_df.csv                    (IDs of the SIP fractions)
# Outputs: figures/figS5_equal_replication.pdf
#          figures/figS5_subset_results.csv      (one row per subset)
#
###############################################################################

library(tidyverse)   
library(phyloseq)    # ASV tables of the unfractionated samples
library(qSIP2)       # loaded so readRDS() restores the qSIP output objects
                     # (install from https://github.com/jeffkimbrel/qSIP2)


###############################################################################
# STEP 1. Read the data
###############################################################################

eaf_16S      <- readRDS("data/eaf_16S_corrected_taxa.rds")
eaf_ITS      <- readRDS("data/eaf_ITS.rds")
subsets_16S  <- readRDS("data/half_equal_rep_subsets_16S.rds")
subsets_ITS  <- readRDS("data/half_equal_rep_subsets_ITS.rds")
ps_16S       <- readRDS("data/ps.cki.L4.16S.051325")
ps_ITS       <- readRDS("data/ps.cki.L4.ITS.051325")
fraction_ids <- read.csv("data/sample_df.csv")$SampleID   # 176 SIP fractions

# 16S: keep bacteria; remove mitochondria and chloroplasts (as in Fig. S4)
ps_16S <- subset_taxa(ps_16S, Domain %in% "Bacteria" &
                        !(Family %in% "Mitochondria") &
                        !(Order  %in% "Chloroplast"))


###############################################################################
# STEP 2. Top row: 13C enrichment in each subset (Fig. 2 comparison)
###############################################################################
# For each subset: join the subset's reduced-precipitation EAF to the
# average-precipitation EAF (all samples), keeping ASVs testable in both.
# Used for 16S and ITS2, so written once as a function.

enrichment_subsets <- function(subsets, eaf_all, kingdom) {
  average <- eaf_all %>%
    filter(Water == "Full") %>%
    select(feature_id, Harvest, EAF_Average = mean_resampled_EAF)

  subsets %>%
    select(feature_id, Harvest, dropped_12C, dropped_13C,
           EAF_Reduced = mean_resampled_EAF) %>%
    inner_join(average, by = c("feature_id", "Harvest")) %>%
    group_by(Harvest, dropped_12C, dropped_13C) %>%
    summarise(n_shared   = n(),
              pct_higher = 100 * mean(EAF_Reduced > EAF_Average),
              p          = wilcox.test(EAF_Reduced, EAF_Average, paired = TRUE,
                                       exact = FALSE)$p.value,
              .groups = "drop") %>%
    mutate(Kingdom = kingdom)
}

enrichment <- bind_rows(enrichment_subsets(subsets_16S, eaf_16S, "Bacteria"),
                        enrichment_subsets(subsets_ITS, eaf_ITS, "Fungi"))

# Value with all samples (solid line): % of the Fig. 2 shared ASVs more
# enriched under reduced precipitation
enrichment_all <- bind_rows(
  eaf_16S %>% mutate(Kingdom = "Bacteria"),
  eaf_ITS %>% mutate(Kingdom = "Fungi")
) %>%
  select(Kingdom, feature_id, Harvest, Water, mean_resampled_EAF) %>%
  pivot_wider(names_from = Water, values_from = mean_resampled_EAF) %>%
  filter(!is.na(Full), !is.na(Half)) %>%
  group_by(Kingdom, Harvest) %>%
  summarise(all_samples = 100 * mean(Half > Full), .groups = "drop")


###############################################################################
# STEP 3. Bottom row: relative abundance in each subset (Fig. S4 comparison)
###############################################################################

# 3a. Shared ASVs, as in Fig. 2 and Fig. S4 (testable under both treatments,
#     all samples)
shared_asvs <- function(eaf, kingdom) {
  eaf %>%
    mutate(Treatment = ifelse(Water == "Half", "Reduced", "Average")) %>%
    select(feature_id, Harvest, Treatment, lower) %>%
    pivot_wider(names_from = Treatment, values_from = lower,
                names_prefix = "lower_") %>%
    filter(!is.na(lower_Average), !is.na(lower_Reduced)) %>%
    transmute(feature_id, Harvest, Kingdom = kingdom)
}

shared <- bind_rows(shared_asvs(eaf_16S, "Bacteria"),
                    shared_asvs(eaf_ITS, "Fungi"))

# 3b. Relative abundance of the shared ASVs in each unfractionated sample
#     (long format: one row per ASV x sample)
relative_abundance_long <- function(ps, kingdom) {
  unfractionated <- prune_samples(!(sample_names(ps) %in% fraction_ids), ps)
  rel_abund      <- transform_sample_counts(unfractionated, function(x) x / sum(x))

  abundance <- as(otu_table(rel_abund), "matrix")      # ASVs x samples
  if (!taxa_are_rows(rel_abund)) abundance <- t(abundance)

  samples <- data.frame(sample_data(unfractionated)) %>%
    rownames_to_column("sid") %>%
    transmute(sid,
              Treatment = ifelse(Water %in% c("H", "Half"), "Reduced", "Average"),
              Harvest   = as.character(Harvest),
              Isotope   = as.character(Isotope))        # collar: 12C or 13C

  as.data.frame(abundance) %>%
    rownames_to_column("feature_id") %>%
    pivot_longer(-feature_id, names_to = "sid", values_to = "RA") %>%
    left_join(samples, by = "sid") %>%
    semi_join(shared %>% filter(Kingdom == kingdom),
              by = c("feature_id", "Harvest")) %>%
    mutate(Kingdom = kingdom)
}

abundance <- bind_rows(relative_abundance_long(ps_16S, "Bacteria"),
                       relative_abundance_long(ps_ITS, "Fungi"))

# 3c. Test for one set of samples: mean relative abundance per treatment,
#     per-ASV log2(reduced / average), Wilcoxon signed-rank test against 0
abundance_test <- function(samples_used) {
  means <- samples_used %>%
    group_by(feature_id, Treatment) %>%
    summarise(RA = mean(RA), .groups = "drop") %>%
    pivot_wider(names_from = Treatment, values_from = RA)
  log2_ratio <- log2(means$Reduced / means$Average)
  test <- wilcox.test(log2_ratio, mu = 0, conf.int = TRUE, exact = FALSE)
  tibble(n_asv    = nrow(means),
         ratio    = 2^unname(test$estimate),
         ratio_lo = 2^test$conf.int[1],
         ratio_hi = 2^test$conf.int[2],
         p        = test$p.value)
}

# Value with all samples (solid line; the Fig. S4 result)
abundance_all <- abundance %>%
  group_by(Kingdom, Harvest) %>%
  group_modify(~ abundance_test(.x)) %>%
  ungroup()

# 3d. The 36 subsets for one kingdom x timepoint: every combination of one
#     excluded unlabeled (12C) and one excluded 13C reduced-precipitation sample
abundance_subsets <- function(kingdom, harvest) {
  data_kh <- abundance %>% filter(Kingdom == kingdom, Harvest == harvest)
  reduced <- data_kh %>% filter(Treatment == "Reduced") %>% distinct(sid, Isotope)
  combinations <- expand.grid(drop12 = reduced$sid[reduced$Isotope == "12C"],
                              drop13 = reduced$sid[reduced$Isotope == "13C"],
                              stringsAsFactors = FALSE)
  pmap_dfr(combinations, function(drop12, drop13) {
    data_kh %>%
      filter(!sid %in% c(drop12, drop13)) %>%
      abundance_test() %>%
      mutate(drop12 = drop12, drop13 = drop13)
  }) %>%
    mutate(Kingdom = kingdom, Harvest = harvest)
}

abundance_by_subset <- bind_rows(abundance_subsets("Bacteria", "T0"),
                                 abundance_subsets("Bacteria", "T1"),
                                 abundance_subsets("Fungi",    "T0"),
                                 abundance_subsets("Fungi",    "T1"))


###############################################################################
# STEP 4. Combine the two rows and classify each subset
###############################################################################
# Each subset is significantly higher under reduced, not significant, or
# significantly lower under reduced (p < 0.05).

row_enrichment <- "Shared ASVs more enriched\nunder reduced (%)"
row_abundance  <- "Change in relative abundance\nunder reduced (%)"
result_levels  <- c("Higher under reduced (p < 0.05)", "Not significant",
                    "Lower under reduced (p < 0.05)")
panel_levels   <- c("Bacteria, Mar 12", "Bacteria, Apr 13",
                    "Fungi, Mar 12", "Fungi, Apr 13")

classify <- function(p, higher) {
  case_when(p < 0.05 &  higher ~ result_levels[1],
            p < 0.05 & !higher ~ result_levels[3],
            TRUE               ~ result_levels[2])
}

subset_results <- bind_rows(
  enrichment %>%
    transmute(row = row_enrichment, Kingdom, Harvest,
              y = pct_higher, lo = NA_real_, hi = NA_real_, p,
              result = classify(p, pct_higher > 50)),
  abundance_by_subset %>%
    transmute(row = row_abundance, Kingdom, Harvest,
              y  = 100 * (ratio - 1),
              lo = 100 * (ratio_lo - 1),
              hi = 100 * (ratio_hi - 1), p,
              result = classify(p, ratio > 1))
) %>%
  mutate(Timepoint = case_when(Harvest == "T0" ~ "Mar 12",
                               Harvest == "T1" ~ "Apr 13"),
         panel  = factor(paste(Kingdom, Timepoint, sep = ", "),
                         levels = panel_levels),
         row    = factor(row, levels = c(row_enrichment, row_abundance)),
         result = factor(result, levels = result_levels)) %>%
  group_by(row, panel) %>%
  arrange(y, .by_group = TRUE) %>%
  mutate(rank = row_number()) %>%            # 1 = lowest, 36 = highest
  ungroup()

dir.create("figures", showWarnings = FALSE)
write.csv(subset_results %>% select(-rank),
          "figures/figS5_subset_results.csv", row.names = FALSE)


###############################################################################
# STEP 5. Reference lines: no difference (dashed) and all samples (solid)
###############################################################################

reference_lines <- bind_rows(
  enrichment_all %>%
    transmute(row = row_enrichment, Kingdom, Harvest,
              no_difference = 50, all_samples),
  abundance_all %>%
    transmute(row = row_abundance, Kingdom, Harvest,
              no_difference = 0, all_samples = 100 * (ratio - 1))
) %>%
  mutate(Timepoint = case_when(Harvest == "T0" ~ "Mar 12",
                               Harvest == "T1" ~ "Apr 13"),
         panel = factor(paste(Kingdom, Timepoint, sep = ", "),
                        levels = panel_levels),
         row   = factor(row, levels = c(row_enrichment, row_abundance)))


###############################################################################
# STEP 6. Numbers reported in Results 3.2 and the Fig. S5 panels
###############################################################################

cat("===== Subsets higher / not significant / lower under reduced (Fig. S5 panels) =====\n")
print(subset_results %>%
        group_by(row, panel) %>%
        summarise(higher = sum(result == result_levels[1]),
                  not_significant = sum(result == result_levels[2]),
                  lower  = sum(result == result_levels[3]),
                  .groups = "drop"),
      n = Inf)

cat("\n===== Enrichment, Apr 13: subsets with p < 0.05 and p < 0.001 (Results 3.2) =====\n")
print(enrichment %>%
        filter(Harvest == "T1") %>%
        group_by(Kingdom) %>%
        summarise(n_subsets = n(),
                  p_below_0.05  = sum(p < 0.05),
                  p_below_0.001 = sum(p < 0.001),
                  .groups = "drop"))


###############################################################################
# STEP 7. Plot Figure S5
###############################################################################

color_higher <- "#c2672b"
color_ns     <- "gray75"
color_lower  <- "#377EB8"

# Keep the enrichment row on a 0-100% axis
enrichment_axis <- expand_grid(row = row_enrichment, panel = panel_levels,
                               y = c(0, 100)) %>%
  mutate(row   = factor(row, levels = c(row_enrichment, row_abundance)),
         panel = factor(panel, levels = panel_levels))

figS5 <- ggplot(subset_results, aes(x = rank, y = y)) +
  geom_blank(data = enrichment_axis, aes(x = 1, y = y)) +
  geom_hline(data = reference_lines, aes(yintercept = no_difference),
             linetype = "dashed", colour = "gray40", linewidth = 0.4) +
  geom_hline(data = reference_lines, aes(yintercept = all_samples),
             colour = "black", linewidth = 0.6) +
  geom_linerange(aes(ymin = lo, ymax = hi), colour = "gray55",
                 linewidth = 0.3, na.rm = TRUE) +   # 95% CI (bottom row only)
  geom_point(aes(fill = result), shape = 21, size = 2, colour = "gray30",
             stroke = 0.3) +
  facet_grid(row ~ panel, scales = "free_y", switch = "y") +
  scale_fill_manual(values = setNames(c(color_higher, color_ns, color_lower),
                                      result_levels),
                    drop = FALSE, name = NULL) +
  scale_x_continuous(breaks = c(1, 12, 24, 36), expand = expansion(add = 1)) +
  # extra space at the top of each panel for the higher / ns / lower counts
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
  labs(x = "Subsets of reduced precipitation, ranked (5 ¹³C + 5 unlabeled samples)",
       y = NULL) +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor   = element_blank(),
        strip.background   = element_rect(fill = "gray92"),
        strip.text         = element_text(face = "bold"),
        strip.placement    = "outside",
        strip.background.y = element_blank(),
        strip.text.y.left  = element_text(face = "plain", size = 10, angle = 90),
        legend.position    = "bottom")

ggsave("figures/figS5_equal_replication.pdf", figS5,
       width = 10, height = 6.5, device = cairo_pdf)

sessionInfo()
