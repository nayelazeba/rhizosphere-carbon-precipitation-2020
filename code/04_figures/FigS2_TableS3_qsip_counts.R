###############################################################################
# Figure S2: 13C-enriched ASVs and rhizodeposit C consumers under reduced
#            precipitation at replication equal to average precipitation
#
# Reduced precipitation (6 13C-labeled + 6 unlabeled sources) was rerun in
# qSIP for all 36 combinations of one excluded 13C and one excluded
# unlabeled source, giving 5 + 5 sources as for average precipitation.
# This script counts enriched ASVs and consumers in each of the 36 subsets,
# ranks them, and compares them with average precipitation and with reduced
# precipitation using all sources. No qSIP is rerun here.
#
# Also produces:
#   - the values in Table S3 (average, reduced with all sources, and the
#     mean and range of the 36 subsets) (Step 4), and Table S3 formatted as
#     in the Supplement (Step 7)
#   - the number of subsets above average precipitation, given in each
#     panel of Fig. S2 (Step 5)
#
# Inputs (qSIP output tables):
#   data/eaf_16S_corrected_taxa.rds      16S, average and reduced, all sources
#   data/half_equal_rep_subsets_16S.rds  16S, reduced, 36 subsets
#   data/eaf_ITS.rds                     ITS2, average and reduced, all sources
#   data/half_equal_rep_subsets_ITS.rds  ITS2, reduced, 36 subsets
# Outputs: figures/figS2_qsip_equal_replication.pdf
#          figures/tableS3_qsip_counts.csv
#
###############################################################################

library(tidyverse)   
library(qSIP2)       # loaded so readRDS() restores the qSIP output objects
                     # (install from https://github.com/jeffkimbrel/qSIP2)


###############################################################################
# STEP 1. Read the qSIP output tables
###############################################################################
# One row per SIP-testable ASV per group. Columns used:
#   Water              : "Full" (average) or "Half" (reduced)  [eaf tables]
#   Harvest            : "T0" (Mar 12) or "T1" (Apr 13)
#   dropped_12C, dropped_13C : the unlabeled and 13C sources left out of
#                        that subset                      [subset tables]
#   mean_resampled_EAF : mean excess atom fraction 13C (1,000 bootstraps)
#   lower              : lower bound of the 90% bootstrap CI of EAF

eaf_16S     <- readRDS("data/eaf_16S_corrected_taxa.rds")
subsets_16S <- readRDS("data/half_equal_rep_subsets_16S.rds")
eaf_ITS     <- readRDS("data/eaf_ITS.rds")
subsets_ITS <- readRDS("data/half_equal_rep_subsets_ITS.rds")


###############################################################################
# STEP 2. Counting rule (same as Table S3)
###############################################################################
#   SIP ASVs  = number of SIP-testable ASVs
#   Enriched  = ASVs with mean EAF > 0
#   Consumers = ASVs with lower 90% CI of EAF > 0
#   % consumers = consumers / SIP ASVs x 100
# Applied to each group of a grouped table.

count_asvs <- function(grouped_table) {
  grouped_table %>%
    summarise(`SIP ASVs`                     = n(),
              `Enriched (mean EAF > 0)`      = sum(mean_resampled_EAF > 0, na.rm = TRUE),
              `Consumers (lower 90% CI > 0)` = sum(lower > 0, na.rm = TRUE),
              .groups = "drop") %>%
    mutate(`Consumers (% of SIP ASVs)` =
             100 * `Consumers (lower 90% CI > 0)` / `SIP ASVs`)
}


###############################################################################
# STEP 3. Counts for every group
###############################################################################
# "Average" and "Reduced, all sources": one value per timepoint.
# "Reduced, subsampled": one value per timepoint per subset (36 subsets).

counts_16S <- bind_rows(
  eaf_16S %>%
    group_by(Water, Harvest) %>%
    count_asvs() %>%
    mutate(set = ifelse(Water == "Full", "Average", "Reduced, all sources")),
  subsets_16S %>%
    group_by(Harvest, dropped_12C, dropped_13C) %>%
    count_asvs() %>%
    mutate(set = "Reduced, subsampled")
) %>%
  mutate(Marker = "16S")

counts_ITS <- bind_rows(
  eaf_ITS %>%
    group_by(Water, Harvest) %>%
    count_asvs() %>%
    mutate(set = ifelse(Water == "Full", "Average", "Reduced, all sources")),
  subsets_ITS %>%
    group_by(Harvest, dropped_12C, dropped_13C) %>%
    count_asvs() %>%
    mutate(set = "Reduced, subsampled")
) %>%
  mutate(Marker = "ITS2")

# Long format: one row per marker x timepoint x set x subset x metric
counts <- bind_rows(counts_16S, counts_ITS) %>%
  mutate(Time = case_when(Harvest == "T0" ~ "Mar 12",
                          Harvest == "T1" ~ "Apr 13"),
         Time = factor(Time, levels = c("Mar 12", "Apr 13"))) %>%
  pivot_longer(c(`SIP ASVs`, `Enriched (mean EAF > 0)`,
                 `Consumers (lower 90% CI > 0)`, `Consumers (% of SIP ASVs)`),
               names_to = "metric", values_to = "value")

# Expected: 36 subsets per marker x timepoint
print(counts %>%
        filter(set == "Reduced, subsampled", metric == "SIP ASVs") %>%
        count(Marker, Time, name = "n_subsets"))


###############################################################################
# STEP 4. Values in Table S3
###############################################################################
# Average, reduced with all sources, and mean (min-max) of the 36 subsets.

tableS3 <- counts %>%
  group_by(Marker, Time, metric) %>%
  summarise(average     = value[set == "Average"],
            reduced_all = value[set == "Reduced, all sources"],
            sub_mean    = mean(value[set == "Reduced, subsampled"]),
            sub_min     = min(value[set == "Reduced, subsampled"]),
            sub_max     = max(value[set == "Reduced, subsampled"]),
            .groups     = "drop")

cat("\n===== Table S3 values (rounded to 1 decimal) =====\n")
print(tableS3 %>% mutate(across(where(is.double), ~ round(.x, 1))),
      n = Inf, width = Inf)


###############################################################################
# STEP 5. Rank the 36 subsets and compare with average precipitation
###############################################################################

ranked <- counts %>%
  filter(set == "Reduced, subsampled") %>%
  group_by(Marker, Time, metric) %>%
  arrange(value, .by_group = TRUE) %>%
  mutate(rank = row_number()) %>%           # 1 = lowest, 36 = highest
  ungroup() %>%
  left_join(tableS3 %>% select(Marker, Time, metric, average, reduced_all),
            by = c("Marker", "Time", "metric"))

# Number of subsets above / equal to / below average precipitation
# ("n of 36 above average", given in each panel of Fig. S2)
above_average <- ranked %>%
  group_by(Marker, Time, metric) %>%
  summarise(above = sum(value > average),
            equal = sum(value == average),
            below = sum(value < average),
            .groups = "drop")

cat("\n===== Subsets above / below average precipitation (Fig. S2 panels) =====\n")
print(above_average, n = Inf, width = Inf)


###############################################################################
# STEP 6. Plot Figure S2
###############################################################################
# Rows: marker x timepoint. Columns: enriched, consumers, % consumers.
# Points and step line = the 36 subsets, ranked.
# Solid gray line   = average precipitation (5 + 5 sources).
# Dashed orange line = reduced precipitation, all 6 + 6 sources.

plot_metrics <- c("Enriched (mean EAF > 0)",
                  "Consumers (lower 90% CI > 0)",
                  "Consumers (% of SIP ASVs)")
panel_rows   <- c("16S Mar 12", "16S Apr 13", "ITS2 Mar 12", "ITS2 Apr 13")

ranked_plot <- ranked %>%
  filter(metric %in% plot_metrics) %>%
  mutate(metric = factor(metric, levels = plot_metrics),
         row    = factor(paste(Marker, Time), levels = panel_rows))

reference_plot <- tableS3 %>%
  filter(metric %in% plot_metrics) %>%
  mutate(metric = factor(metric, levels = plot_metrics),
         row    = factor(paste(Marker, Time), levels = panel_rows))

color_average <- "gray45"
color_reduced <- "#c2672b"

figS2 <- ggplot(ranked_plot, aes(x = rank, y = value)) +
  geom_hline(data = reference_plot, aes(yintercept = average),
             colour = color_average, linewidth = 0.8) +
  geom_hline(data = reference_plot, aes(yintercept = reduced_all),
             colour = color_reduced, linewidth = 0.6, linetype = "dashed") +
  geom_step(colour = color_reduced, linewidth = 0.4, direction = "mid") +
  geom_point(colour = color_reduced, size = 1.3) +
  facet_grid(row ~ metric, scales = "free_y") +
  scale_x_continuous(breaks = c(1, 12, 24, 36),
                     expand = expansion(add = 1)) +
  # extra space at the top of each panel for the "n of 36 above average" text
  scale_y_continuous(limits = c(0, NA),
                     expand = expansion(mult = c(0.02, 0.2))) +
  labs(x = "Subsets of reduced precipitation, ranked (36 combinations of 5 ¹³C + 5 unlabeled sources)",
       y = "Number of ASVs (or %)") +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "gray92"),
        strip.text       = element_text(face = "bold"))

dir.create("figures", showWarnings = FALSE)
ggsave("figures/figS2_qsip_equal_replication.pdf", figS2,
       width = 10, height = 9, device = cairo_pdf)


###############################################################################
# STEP 7. Table S3, formatted as in the Supplement
###############################################################################
# One row per marker x timepoint x treatment. Subsampled rows show
# "mean (min-max)" across the 36 subsets; counts are rounded to whole numbers
# and % consumers to one decimal.
# n = number of SIP sources (13C-labeled + unlabeled):
#     average 5 + 5 = 10; reduced 6 + 6 = 12; reduced, subsampled 5 + 5 = 10.

mean_range <- function(x, digits) {
  sprintf(paste0("%.", digits, "f (%.", digits, "f–%.", digits, "f)"),
          mean(x), min(x), max(x))
}

tableS3_formatted <- bind_rows(counts_16S, counts_ITS) %>%
  mutate(Timepoint     = case_when(Harvest == "T0" ~ "Mar 12",
                                   Harvest == "T1" ~ "Apr 13"),
         Timepoint     = factor(Timepoint, levels = c("Mar 12", "Apr 13")),
         Precipitation = case_when(set == "Average"              ~ "Average",
                                   set == "Reduced, all sources" ~ "Reduced",
                                   TRUE                          ~ "Reduced, subsampled"),
         Precipitation = factor(Precipitation,
                                levels = c("Average", "Reduced", "Reduced, subsampled")),
         n_sources     = ifelse(Precipitation == "Reduced", 12, 10)) %>%
  group_by(Marker, Timepoint, Precipitation, n = n_sources) %>%
  summarise(
    `SIP ASVs` = if (n() == 1) sprintf("%.0f", `SIP ASVs`)
                 else mean_range(`SIP ASVs`, 0),
    `Enriched (mean EAF > 0)` =
      if (n() == 1) sprintf("%.0f", `Enriched (mean EAF > 0)`)
      else mean_range(`Enriched (mean EAF > 0)`, 0),
    `Consumers (lower 90% CI > 0)` =
      if (n() == 1) sprintf("%.0f", `Consumers (lower 90% CI > 0)`)
      else mean_range(`Consumers (lower 90% CI > 0)`, 0),
    `% consumers` =
      if (n() == 1) sprintf("%.1f", `Consumers (% of SIP ASVs)`)
      else mean_range(`Consumers (% of SIP ASVs)`, 1),
    .groups = "drop") %>%
  arrange(Marker, Timepoint, Precipitation)

write.csv(tableS3_formatted, "figures/tableS3_qsip_counts.csv",
          row.names = FALSE)

cat("\n===== Table S3 (formatted) =====\n")
print(tableS3_formatted, n = Inf, width = Inf)

sessionInfo()
