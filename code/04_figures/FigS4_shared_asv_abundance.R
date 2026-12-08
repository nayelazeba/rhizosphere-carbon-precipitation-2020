###############################################################################
# Figure S4: Relative abundance of the shared ASVs (same ASVs as Fig. 2)
#            under reduced vs average precipitation
#
# Shared ASVs = ASVs SIP-testable under BOTH precipitation treatments at a
# timepoint (as in Fig. 2). Each point = one ASV:
#   x = mean relative abundance under average precipitation,
#   y = mean relative abundance under reduced precipitation,
# in unfractionated DNA. Point style as in Fig. 2 (treatment(s) in which the
# ASV was a consumer, lower 90% CI of EAF > 0).
#
# Also produces the numbers reported in Results section 3.2 and the text
# added to the Fig. S4 panels (Step 5):
#   - median % change in relative abundance (reduced vs average; back-
#     transformed Hodges-Lehmann estimate of the log2 ratio) with 95% CI
#   - p from a Wilcoxon signed-rank test on the per-ASV log2 ratios
#
# Inputs : data/eaf_16S_corrected_taxa.rds   (qSIP output, 16S)
#          data/eaf_ITS.rds                  (qSIP output, ITS2)
#          data/ps.cki.L4.16S.051325         (phyloseq object, 16S)
#          data/ps.cki.L4.ITS.051325         (phyloseq object, ITS2)
#          data/sample_df.csv                (IDs of the SIP density fractions)
# Output : figures/figS4_shared_asv_abundance.png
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
ps_16S       <- readRDS("data/ps.cki.L4.16S.051325")
ps_ITS       <- readRDS("data/ps.cki.L4.ITS.051325")
fraction_ids <- read.csv("data/sample_df.csv")$SampleID   # 176 SIP fractions

# 16S: keep bacteria; remove mitochondria and chloroplasts (as in the qSIP
# analysis), so relative abundance is out of bacterial reads only.
# ITS: no taxonomy filter.
ps_16S <- subset_taxa(ps_16S, Domain %in% "Bacteria" &
                        !(Family %in% "Mitochondria") &
                        !(Order  %in% "Chloroplast"))


###############################################################################
# STEP 2. Shared ASVs and consumer status (same as Fig. 2)
###############################################################################
# Used for 16S and ITS2, so written once as a function.

shared_asvs <- function(eaf, kingdom) {
  eaf %>%
    mutate(Treatment = ifelse(Water == "Half", "Reduced", "Average")) %>%
    select(feature_id, Harvest, Treatment, lower) %>%
    pivot_wider(names_from = Treatment, values_from = lower,
                names_prefix = "lower_") %>%
    filter(!is.na(lower_Average), !is.na(lower_Reduced)) %>%  # testable in both
    mutate(Kingdom = kingdom,
           Status  = case_when(
             lower_Average > 0 & lower_Reduced > 0 ~ "Both treatments",
             lower_Reduced > 0                     ~ "Reduced only",
             lower_Average > 0                     ~ "Average only",
             TRUE                                  ~ "Not a consumer"))
}

shared <- bind_rows(shared_asvs(eaf_16S, "Bacteria"),
                    shared_asvs(eaf_ITS, "Fungi"))

# Expected: Bacteria 183 (Mar 12) / 190 (Apr 13); Fungi 29 / 27
print(count(shared, Kingdom, Harvest))


###############################################################################
# STEP 3. Mean relative abundance in the unfractionated samples
###############################################################################
# Relative abundance within each unfractionated sample (44 per marker), then
# the mean per ASV x timepoint x treatment
# (10 average and 12 reduced samples per timepoint).
# Used for 16S and ITS2, so written once as a function.

mean_relative_abundance <- function(ps) {
  unfractionated <- prune_samples(!(sample_names(ps) %in% fraction_ids), ps)
  rel_abund      <- transform_sample_counts(unfractionated, function(x) x / sum(x))

  abundance <- as(otu_table(rel_abund), "matrix")      # ASVs x samples
  if (!taxa_are_rows(rel_abund)) abundance <- t(abundance)

  samples <- data.frame(sample_data(unfractionated)) %>%
    rownames_to_column("sid") %>%
    transmute(sid,
              Treatment = ifelse(Water %in% c("H", "Half"), "Reduced", "Average"),
              Harvest   = as.character(Harvest))

  as.data.frame(abundance) %>%
    rownames_to_column("feature_id") %>%
    pivot_longer(-feature_id, names_to = "sid", values_to = "RA") %>%
    left_join(samples, by = "sid") %>%
    group_by(feature_id, Harvest, Treatment) %>%
    summarise(RA = mean(RA), .groups = "drop") %>%
    pivot_wider(names_from = Treatment, values_from = RA, names_prefix = "RA_")
}

mean_abundance <- bind_rows(mean_relative_abundance(ps_16S),
                            mean_relative_abundance(ps_ITS))

shared_abundance <- shared %>%
  left_join(mean_abundance, by = c("feature_id", "Harvest")) %>%
  mutate(Timepoint = case_when(Harvest == "T0" ~ "Mar 12",
                               Harvest == "T1" ~ "Apr 13"),
         Timepoint = factor(Timepoint, levels = c("Mar 12", "Apr 13")),
         Kingdom   = factor(Kingdom, levels = c("Bacteria", "Fungi")),
         log2_ratio = log2(RA_Reduced / RA_Average))

# Every shared ASV should have a non-zero mean abundance under both
# treatments, so every log2 ratio is defined
cat("\nShared ASVs with an undefined log2 ratio:",
    sum(!is.finite(shared_abundance$log2_ratio)), "\n")


###############################################################################
# STEP 4. Statistics for each kingdom x timepoint
###############################################################################
# Wilcoxon signed-rank test of the per-ASV log2(reduced / average) against 0.
# The Hodges-Lehmann estimate and its 95% CI are back-transformed to a
# ratio (2^estimate) and reported as % change.

facet_stats <- shared_abundance %>%
  group_by(Kingdom, Timepoint) %>%
  group_modify(~ {
    test <- wilcox.test(.x$log2_ratio, mu = 0, conf.int = TRUE, exact = FALSE)
    tibble(n_shared   = nrow(.x),
           pct_higher = 100 * mean(.x$RA_Reduced > .x$RA_Average),
           ratio      = 2^unname(test$estimate),
           ratio_lo   = 2^test$conf.int[1],
           ratio_hi   = 2^test$conf.int[2],
           p          = test$p.value)
  }) %>%
  ungroup()

cat("\n===== Fig. S4 statistics (Results 3.2) =====\n")
print(facet_stats %>% mutate(across(where(is.double), ~ signif(.x, 3))),
      width = Inf)


###############################################################################
# STEP 5. Panel text, as added to Fig. S4
###############################################################################

percent_change <- function(ratio) {
  sub("^-", "−", sprintf("%+.0f%%", 100 * (ratio - 1)))  # true minus sign
}

cat("\n===== Fig. S4 panel text =====\n")
cat(sprintf("%s, %s\n  %d shared ASVs\n  Median abundance change (reduced vs. average): %s [%s, %s]\n  %s\n\n",
            facet_stats$Kingdom, facet_stats$Timepoint, facet_stats$n_shared,
            percent_change(facet_stats$ratio),
            percent_change(facet_stats$ratio_lo),
            percent_change(facet_stats$ratio_hi),
            ifelse(facet_stats$p < 0.001, "p < 0.001",
                   sprintf("p = %.3f", facet_stats$p))),
    sep = "")


###############################################################################
# STEP 6. Plot Figure S4
###############################################################################

# Equal x and y limits within each panel (log10 axes), so the 1:1 line runs
# at 45 degrees: two invisible points per panel at (low, low), (high, high)
panel_limits <- shared_abundance %>%
  group_by(Kingdom, Timepoint) %>%
  summarise(lo = min(c(RA_Average, RA_Reduced)),
            hi = max(c(RA_Average, RA_Reduced)),
            .groups = "drop") %>%
  pivot_longer(c(lo, hi), values_to = "v") %>%
  transmute(Kingdom, Timepoint, RA_Average = v, RA_Reduced = v)

# Point style by consumer status (as Fig. 2, slightly larger points)
status_levels <- c("Both treatments", "Reduced only", "Average only",
                   "Not a consumer")
status_labels <- c("Both treatments" = "Both treatments",
                   "Reduced only"    = "Reduced only",
                   "Average only"    = "Average only",
                   "Not a consumer"  = "Neither (testable)")
status_fill   <- c("Both treatments" = "gray10", "Reduced only" = "#c2672b",
                   "Average only"    = "gray65", "Not a consumer" = "white")
status_line   <- c("Both treatments" = "gray10", "Reduced only" = "gray15",
                   "Average only"    = "gray15", "Not a consumer" = "gray60")
status_size   <- c("Both treatments" = 2.6, "Reduced only" = 2.6,
                   "Average only"    = 2.6, "Not a consumer" = 1.8)

# Draw non-consumers first so consumers sit on top
plot_data <- shared_abundance %>%
  mutate(Status = factor(Status, levels = status_levels)) %>%
  arrange(match(Status, c("Not a consumer", "Average only",
                          "Both treatments", "Reduced only")))

figS4 <- ggplot(plot_data, aes(x = RA_Average, y = RA_Reduced)) +
  geom_blank(data = panel_limits) +                    # equal x/y limits
  geom_abline(slope = 1, intercept = 0, linetype = "dashed",
              color = "gray35", linewidth = 0.5) +
  geom_point(aes(fill = Status, colour = Status, size = Status),
             shape = 21, stroke = 0.35) +
  scale_x_log10() +
  scale_y_log10() +
  scale_fill_manual(values = status_fill, limits = status_levels,
                    labels = status_labels, name = "Consumer in") +
  scale_colour_manual(values = status_line, limits = status_levels,
                      labels = status_labels, name = "Consumer in") +
  scale_size_manual(values = status_size, limits = status_levels,
                    labels = status_labels, name = "Consumer in") +
  facet_wrap(Kingdom ~ Timepoint, ncol = 2, scales = "free",
             labeller = labeller(.multi_line = FALSE)) +
  labs(x = "Relative abundance under average precipitation",
       y = "Relative abundance under reduced precipitation") +
  theme_bw(base_size = 14) +
  theme(aspect.ratio      = 1,                         # square panels
        panel.grid.minor  = element_blank(),
        strip.background  = element_rect(fill = "gray92"),
        strip.text        = element_text(face = "bold", size = 12),
        legend.position   = "right",
        legend.key.height = unit(0.9, "lines"),
        axis.title        = element_text(face = "bold")) +
  guides(fill = guide_legend(override.aes = list(stroke = 0.5)))

dir.create("figures", showWarnings = FALSE)
ggsave("figures/figS4_shared_asv_abundance.png", figS4,
       width = 10, height = 8, dpi = 400)

sessionInfo()
