###############################################################################
#  SUPPLEMENTARY FIGURE S2: Temporal Shift in EAF and RA Ratios — Fungi (ITS)
#  -------------------------------------------------------------------------
#  Arrow plot showing the relative effect of reduced precipitation on 13C
#  enrichment (R_EAF) and relative abundance (R_RA) for fungal ASVs present
#  in both treatments at both timepoints (T0 → T1). ITS counterpart to Fig 3.
#
#  R = (Reduced - Average) / Average
#  Positive R: higher under Reduced precipitation
#  Negative R: lower under Reduced precipitation
#
#  Only phyla with >= 5 ASVs present at both timepoints are shown.
#  ASVs with unknown genus labels excluded from plot (retained in supp table).
#  One ASV (b3c088898274e2b335814459418c9478) excluded — no taxonomy available.
#
#  NOTE: ITS taxonomy table has 8 columns; column 8 named "SH_ID" here to
#  avoid empty-name errors in phyloseq.
#
#  Inputs:  ./data/ps.cki.L4.ITS.051325
#           ./data/eaf_allASV_ITS.csv
#  Output:  ./figures/FigS2_EAF_RA_Shifts_ITS.svg
#
#  DATA FILES: Download from Zenodo [DOI] and place in a /data folder at the
#  repo root, or update the file paths below to match your local structure.
#  See README.md for full instructions.
###############################################################################

library(phyloseq)
library(tidyverse)

###############################################################################
# SECTION 1: DEFINE FUNGAL CLASS COLOR PALETTE
#  Defined for reference; arrows in FigS2 are not colored by class.
###############################################################################

fungal_class_colors <- c(
  "#1B9E77",  # green
  "#D95F02",  # orange
  "#7570B3",  # purple
  "#E7298A",  # pink
  "#66A61E",  # olive
  "#E6AB02",  # mustard
  "#A6761D",  # brown
  "#666666"   # gray
)

###############################################################################
# SECTION 2: LOAD AND PREPARE PHYLOSEQ DATA
#  ITS taxonomy table has 8 columns — column 8 named "SH_ID" explicitly to
#  avoid the "Empty name" error in phyloseq's tax_table().
###############################################################################

ps <- readRDS("./data/ps.cki.L4.ITS.051325")

colnames(tax_table(ps)) <- c("Kingdom", "Phylum", "Class", "Order",
                              "Family", "Genus", "Species", "SH_ID")

# Build genus label lookup — prefer Genus, fall back to Family, else Unknown
tax_map <- as.data.frame(tax_table(ps)) %>%
  rownames_to_column("feature_id") %>%
  select(feature_id, Genus, Family) %>%
  mutate(
    Genus  = as.character(Genus),
    Family = as.character(Family),
    Genus_Label = case_when(
      (is.na(Genus) | Genus == "uncultured") &
        (is.na(Family) | Family == "uncultured") ~ "Unknown",
      is.na(Genus)          ~ paste("Unkn.", Family),
      Genus == "uncultured" ~ paste("Uncl.", Family),
      TRUE                  ~ Genus
    )
  )

# Filter to unfractionated bulk soil samples and compute relative abundance
bulk_ps <- subset_samples(ps, grepl("^RH[0-9]+$", sample_data(ps)$Description))
ps_rel  <- transform_sample_counts(bulk_ps, function(x) x / sum(x))
ps_tab  <- psmelt(ps_rel)

###############################################################################
# SECTION 3: LOAD EAF DATA AND COMPUTE EAF RATIOS
#  R_EAF = (EAF_Reduced - EAF_Average) / EAF_Average
#  SE estimated from 90% bootstrap CI: SE = (upper - lower) / (2 * z_90)
#  SE propagated using standard ratio error formula.
###############################################################################

z_90 <- 1.645  # z-score for 90% CI

eaf_asv <- read.csv("./data/eaf_allASV_ITS.csv", row.names = 1) %>%
  filter(mean_resampled_EAF > 0) %>%
  select(feature_id, Phylum, Harvest, Water, mean_resampled_EAF, lower, upper) %>%
  mutate(se = (upper - lower) / (2 * z_90))

eaf_wide <- eaf_asv %>%
  select(feature_id, Phylum, Harvest, Water, mean_resampled_EAF, se) %>%
  pivot_wider(
    names_from  = Water,
    values_from = c(mean_resampled_EAF, se),
    names_glue  = "{.value}_{Water}"
  ) %>%
  filter(!is.na(mean_resampled_EAF_Full),
         !is.na(mean_resampled_EAF_Half),
         mean_resampled_EAF_Full != 0)

eaf_ratio_summary <- eaf_wide %>%
  mutate(
    ratio_eaf = (mean_resampled_EAF_Half - mean_resampled_EAF_Full) /
      mean_resampled_EAF_Full,
    se_ratio = sqrt(
      (se_Half / mean_resampled_EAF_Full)^2 +
        (se_Full * mean_resampled_EAF_Half / (mean_resampled_EAF_Full^2))^2
    )
  ) %>%
  select(feature_id, Phylum, Harvest, ratio_eaf, se_ratio)

###############################################################################
# SECTION 4: COMPUTE RELATIVE ABUNDANCE RATIOS
#  R_RA = (RA_Reduced - RA_Average) / RA_Average
#  Class retained as grouping variable throughout (ITS-specific).
#  Aggregated first to plot-level means, then to treatment-level means.
###############################################################################

ra_plot <- ps_tab %>%
  filter(OTU %in% eaf_wide$feature_id) %>%
  select(OTU, Phylum, Class, Sample, Abundance, Harvest, Water, Plot) %>%
  group_by(OTU, Phylum, Class, Plot, Harvest, Water) %>%
  summarise(ra = mean(Abundance, na.rm = TRUE), .groups = "drop")

ra_group <- ra_plot %>%
  group_by(OTU, Phylum, Class, Harvest, Water) %>%
  summarise(
    mean_ra = mean(ra, na.rm = TRUE),
    se_ra   = sd(ra,   na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

ra_wide <- ra_group %>%
  pivot_wider(
    names_from  = Water,
    values_from = c(mean_ra, se_ra),
    names_glue  = "{.value}_{Water}"
  ) %>%
  filter(!is.na(mean_ra_F), !is.na(mean_ra_H), mean_ra_F > 0)

ra_ratio_summary <- ra_wide %>%
  mutate(
    mean_ra_ratio = (mean_ra_H - mean_ra_F) / mean_ra_F,
    se_ra_ratio = sqrt(
      (se_ra_H / mean_ra_F)^2 +
        (se_ra_F * mean_ra_H / (mean_ra_F^2))^2
    )
  ) %>%
  rename(feature_id = OTU) %>%
  select(feature_id, Phylum, Class, Harvest, mean_ra_ratio, se_ra_ratio)

###############################################################################
# SECTION 5: MERGE EAF AND RA RATIOS
#  Keep only ASVs present at both timepoints in both treatments.
###############################################################################

merged_ratios <- inner_join(eaf_ratio_summary, ra_ratio_summary,
                            by = c("feature_id", "Phylum", "Harvest"))

wide_pairs <- merged_ratios %>%
  select(feature_id, Phylum, Class, Harvest,
         ratio_eaf, mean_ra_ratio, se_ratio, se_ra_ratio) %>%
  pivot_wider(
    names_from  = Harvest,
    values_from = c(ratio_eaf, mean_ra_ratio, se_ratio, se_ra_ratio),
    names_sep   = "_"
  ) %>%
  filter(!is.na(ratio_eaf_T0), !is.na(ratio_eaf_T1))

###############################################################################
# SECTION 6: PREPARE DATA FOR FIGURE
#  Restrict to phyla with >= 5 ASVs; exclude Unknown genus labels and one
#  ASV with no taxonomy available (b3c088898274e2b335814459418c9478).
#  Sort ASVs within phyla by dEAF (T1 - T0 change in EAF ratio).
###############################################################################

top_phyla <- wide_pairs %>%
  count(Phylum, name = "n_features") %>%
  filter(n_features >= 5) %>%
  pull(Phylum)

id_to_genus_labels <- setNames(tax_map$Genus_Label, tax_map$feature_id)

df_both <- wide_pairs %>%
  filter(Phylum %in% top_phyla) %>%
  left_join(tax_map, by = "feature_id") %>%
  filter(Genus_Label != "Unknown") %>%
  filter(feature_id != "b3c088898274e2b335814459418c9478") %>%
  mutate(
    dEAF = ratio_eaf_T1 - ratio_eaf_T0,
    dRA  = mean_ra_ratio_T1 - mean_ra_ratio_T0
  ) %>%
  group_by(Phylum) %>%
  arrange(dEAF, .by_group = TRUE) %>%
  mutate(feature_id = factor(feature_id, levels = unique(feature_id))) %>%
  ungroup()

df_long <- bind_rows(
  df_both %>% transmute(feature_id, Phylum,
                        metric = "R_EAF",
                        x0 = ratio_eaf_T0,
                        x1 = ratio_eaf_T1),
  df_both %>% transmute(feature_id, Phylum,
                        metric = "R_RA",
                        x0 = mean_ra_ratio_T0,
                        x1 = mean_ra_ratio_T1)
) %>%
  mutate(metric = factor(metric, levels = c("R_EAF", "R_RA")))

# Compute x-axis limits per facet (reference — not passed to scale_x_continuous
# since facet scales = "free" handles this automatically)
x_limits_df <- df_long %>%
  group_by(metric) %>%
  summarise(
    xmin = min(c(x0, x1), na.rm = TRUE),
    xmax = max(c(x0, x1), na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(pad  = (xmax - xmin) * 0.05,
         xmin = xmin - pad,
         xmax = xmax + pad)

###############################################################################
# SECTION 7: SUPPLEMENTARY FIGURE S2 — ARROW PLOT
###############################################################################

p_prominent <- ggplot(df_long, aes(y = feature_id)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey70") +
  geom_segment(
    aes(x = x0, xend = x1, yend = feature_id, linetype = "T0 \u2192 T1"),
    linewidth = 0.6,
    alpha     = 1,
    arrow     = arrow(length = unit(0.12, "cm"), type = "closed")
  ) +
  scale_linetype_manual(name = "Shift", values = 1) +
  facet_grid(Phylum ~ metric,
             scales = "free",
             space  = "free_y",
             switch = "y") +
  scale_y_discrete(labels = id_to_genus_labels,
                   expand = expansion(add = 0.6)) +
  labs(
    x      = "Relative Effect of Reduced Precipitation (R)",
    y      = NULL,
    colour = "Phylum"
  ) +
  theme_classic(base_size = 12) +
  theme(
    strip.placement   = "outside",
    panel.spacing.y   = unit(0, "pt"),
    plot.margin       = margin(2, 2, 2, 2, "mm"),
    strip.text.y.left = element_text(face = "bold", angle = 0, size = 8),
    strip.text.x      = element_text(face = "bold"),
    axis.text.y       = element_text(size = 5, face = "italic"),
    axis.ticks.y      = element_line(linewidth = 0.3),
    legend.position   = "none",
    panel.border      = element_rect(color = "grey90", fill = NA, linewidth = 0.5)
  )

ggsave("./figures/FigS2_EAF_RA_Shifts_ITS.svg", p_prominent,
       width = 7, height = 9.5, device = "svg")
