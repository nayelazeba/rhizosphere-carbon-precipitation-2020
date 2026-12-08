###############################################################################
# Figure 2: 13C enrichment of the same ASVs under reduced vs average
#           precipitation (shared ASVs)
#
# Shared ASVs = ASVs that were SIP-testable under BOTH precipitation
# treatments at a timepoint (included regardless of enrichment).
# Each point = one ASV: x = mean EAF under average precipitation,
#                       y = mean EAF under reduced precipitation.
# Dashed line = 1:1. Points above it were more enriched under reduced.
# Point style = treatment(s) in which the ASV was a consumer
#   (lower 90% CI of EAF > 0): black = both, orange = reduced only,
#   gray = average only, small open circle = neither.
#
# Also produces the numbers reported in Results section 3.2 and the text
# added to the Fig. 2 panels (Step 3):
#   - number of shared ASVs and % more enriched under reduced precipitation
#   - median paired difference in EAF (Hodges-Lehmann estimate, reduced -
#     average) with 95% CI, and p from a paired Wilcoxon signed-rank test
#
# Inputs : data/eaf_16S_corrected_taxa.rds   (qSIP output, 16S)
#          data/eaf_ITS.rds                  (qSIP output, ITS2)
# Output : figures/fig2_shared_asv_enrichment.svg
#
###############################################################################

library(tidyverse)   
library(qSIP2)       # loaded so readRDS() restores the qSIP output objects
                     # (install from https://github.com/jeffkimbrel/qSIP2)


###############################################################################
# STEP 1. Read the qSIP output
###############################################################################
# One row per SIP-testable ASV x treatment x timepoint. Columns used:
#   feature_id, Water ("Full" = average, "Half" = reduced),
#   Harvest ("T0" = Mar 12, "T1" = Apr 13), mean_resampled_EAF,
#   lower (lower bound of the 90% bootstrap CI of EAF)

eaf_16S <- readRDS("data/eaf_16S_corrected_taxa.rds")
eaf_ITS <- readRDS("data/eaf_ITS.rds")


###############################################################################
# STEP 2. Shared ASVs: testable under both treatments at a timepoint
###############################################################################
# Put the two treatments side by side, keep ASVs with an EAF under both,
# and record in which treatment(s) each ASV was a consumer.
# Used for 16S and ITS2, so written once as a function.

shared_asvs <- function(eaf, kingdom) {
  eaf %>%
    mutate(Treatment = ifelse(Water == "Half", "Reduced", "Average"),
           EAF       = mean_resampled_EAF) %>%
    select(feature_id, Harvest, Treatment, EAF, lower) %>%
    pivot_wider(names_from  = Treatment,
                values_from = c(EAF, lower),
                names_glue  = "{.value}_{Treatment}") %>%
    filter(!is.na(EAF_Average), !is.na(EAF_Reduced)) %>%   # testable in both
    mutate(Kingdom  = kingdom,
           consumer = lower_Average > 0 | lower_Reduced > 0,
           Status   = case_when(
             lower_Average > 0 & lower_Reduced > 0 ~ "Both treatments",
             lower_Reduced > 0                     ~ "Reduced only",
             lower_Average > 0                     ~ "Average only",
             TRUE                                  ~ "Not a consumer"))
}

shared <- bind_rows(shared_asvs(eaf_16S, "Bacteria"),
                    shared_asvs(eaf_ITS, "Fungi")) %>%
  mutate(Timepoint = case_when(Harvest == "T0" ~ "Mar 12",
                               Harvest == "T1" ~ "Apr 13"),
         Timepoint = factor(Timepoint, levels = c("Mar 12", "Apr 13")),
         Kingdom   = factor(Kingdom, levels = c("Bacteria", "Fungi")))

# Expected shared ASVs: Bacteria 183 (Mar 12) / 190 (Apr 13);
#                       Fungi 29 / 27
cat("===== Shared ASVs by consumer status =====\n")
print(shared %>%
        count(Kingdom, Timepoint, Status) %>%
        pivot_wider(names_from = Status, values_from = n, values_fill = 0),
      width = Inf)


###############################################################################
# STEP 3. Statistics for each kingdom x timepoint
###############################################################################
# Paired Wilcoxon signed-rank test of reduced vs average EAF across the
# shared ASVs. The Hodges-Lehmann estimate is the median paired difference
# (reduced - average), with its 95% CI.

facet_stats <- shared %>%
  group_by(Kingdom, Timepoint) %>%
  group_modify(~ {
    test <- wilcox.test(.x$EAF_Reduced, .x$EAF_Average, paired = TRUE,
                        conf.int = TRUE, conf.level = 0.95, exact = FALSE)
    tibble(n_shared    = nrow(.x),
           n_consumers = sum(.x$consumer),
           pct_higher  = 100 * mean(.x$EAF_Reduced > .x$EAF_Average),
           median_diff = unname(test$estimate),
           ci_lower    = test$conf.int[1],
           ci_upper    = test$conf.int[2],
           p           = test$p.value)
  }) %>%
  ungroup()

cat("\n===== Fig. 2 statistics (Results 3.2) =====\n")
print(facet_stats %>% mutate(across(where(is.double), ~ signif(.x, 3))),
      width = Inf)

# Panel text, as added to Fig. 2
cat("\n===== Fig. 2 panel text =====\n")
cat(sprintf("%s, %s\n  %d shared ASVs\n  Median EAF difference (reduced − average): %+.3f [%.3f, %.3f]\n  %s\n\n",
            facet_stats$Kingdom, facet_stats$Timepoint, facet_stats$n_shared,
            facet_stats$median_diff, facet_stats$ci_lower, facet_stats$ci_upper,
            ifelse(facet_stats$p < 0.001, "p < 0.001",
                   sprintf("p = %.3f", facet_stats$p))),
    sep = "")


###############################################################################
# STEP 4. Plot Figure 2
###############################################################################

# Equal x and y limits within each panel, so the 1:1 line runs at 45 degrees:
# two invisible points per panel at (low, low) and (high, high), 5% padding
panel_limits <- shared %>%
  group_by(Kingdom, Timepoint) %>%
  summarise(lo = min(c(EAF_Average, EAF_Reduced)),
            hi = max(c(EAF_Average, EAF_Reduced)),
            .groups = "drop") %>%
  mutate(pad = 0.05 * (hi - lo),
         lo  = lo - pad,
         hi  = hi + pad) %>%
  select(Kingdom, Timepoint, lo, hi) %>%
  pivot_longer(c(lo, hi), values_to = "v") %>%
  transmute(Kingdom, Timepoint, EAF_Average = v, EAF_Reduced = v)

# Point style by consumer status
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
status_size   <- c("Both treatments" = 2, "Reduced only" = 2,
                   "Average only"    = 2, "Not a consumer" = 1.5)

# Draw non-consumers first so consumers sit on top
plot_data <- shared %>%
  mutate(Status = factor(Status, levels = status_levels)) %>%
  arrange(match(Status, c("Not a consumer", "Average only",
                          "Both treatments", "Reduced only")))

fig2 <- ggplot(plot_data, aes(x = EAF_Average, y = EAF_Reduced)) +
  geom_blank(data = panel_limits) +                      # equal x/y limits
  geom_hline(yintercept = 0, color = "gray85", linewidth = 0.3) +
  geom_vline(xintercept = 0, color = "gray85", linewidth = 0.3) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed",
              color = "gray35", linewidth = 0.5) +
  geom_point(aes(fill = Status, colour = Status, size = Status),
             shape = 21, stroke = 0.35) +
  scale_fill_manual(values = status_fill, limits = status_levels,
                    labels = status_labels, name = "Consumer in") +
  scale_colour_manual(values = status_line, limits = status_levels,
                      labels = status_labels, name = "Consumer in") +
  scale_size_manual(values = status_size, limits = status_levels,
                    labels = status_labels, name = "Consumer in") +
  facet_wrap(Kingdom ~ Timepoint, ncol = 2, scales = "free",
             labeller = labeller(.multi_line = FALSE)) +
  labs(x = "EAF under average precipitation",
       y = "EAF under reduced precipitation") +
  theme_bw(base_size = 14) +
  theme(aspect.ratio      = 1,                           # square panels
        panel.grid.minor  = element_blank(),
        strip.background  = element_rect(fill = "gray92"),
        strip.text        = element_text(face = "bold", size = 12),
        legend.position   = "right",
        legend.key.height = unit(0.9, "lines"),
        axis.title        = element_text(face = "bold")) +
  guides(fill = guide_legend(override.aes = list(stroke = 0.5)))

dir.create("figures", showWarnings = FALSE)
ggsave("figures/fig2_shared_asv_enrichment.svg", fig2, width = 10, height = 9)

sessionInfo()
