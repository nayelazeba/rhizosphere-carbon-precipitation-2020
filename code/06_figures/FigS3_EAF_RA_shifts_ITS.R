###############################################################################
#  SUPPLEMENTARY FIGURE S3 + SUPPLEMENTARY DATA 3:
#  Temporal Shifts in REAF and RRA Across Fungal Phyla
#  -------------------------------------------------------------------------
#  Produces arrow plots showing the relative effect of reduced precipitation
#  on 13C enrichment (R_EAF) and relative abundance (R_RA) for persistent
#  fungal ASVs detected in both treatments at both timepoints.
#
#  Also generates Supplementary Data 3: full table of R_EAF and R_RA values
#  with standard errors for all persistent fungal ASVs, including complete
#  taxonomy.
#
#  Two ASVs with ambiguous UNITE classifications are assigned taxonomy based
#  on BLASTN searches against the UNITE database (see blast_overrides).
#
#  Persistent ASVs: mean EAF > 0 in both treatments (Full and Half) at both
#  timepoints (T0 and T1). Only phyla with >= 3 persistent ASVs are shown
#  in the figure.
#
#  R = (Reduced - Average) / Average; values > 0 indicate higher incorporation
#  or abundance under reduced precipitation.
#
#  Inputs:  ./data/ps.cki.L4.ITS.051325
#           ./data/qSIP/eaf_allASV_ITS.csv
#  Outputs: ./figures/FigS3_REAF_RRA_Fungi.svg
#           ./supplementary/SupplementaryData3_EAF_RA_Ratios_ITS.csv
#
#  DATA FILES: Download from Zenodo [DOI] and place in a /data folder at the
#  repo root, or update the file paths below to match your local structure.
#  See README.md for full instructions.
###############################################################################

library(phyloseq)
library(tidyverse)
library(ggtext)

dir.create("./figures",       showWarnings = FALSE)
dir.create("./supplementary", showWarnings = FALSE)

###############################################################################
# SECTION 1: LOAD PHYLOSEQ AND BUILD TAXONOMY + LABEL MAP
#  ITS tax_table column 1 is renamed from default empty name to "Domain".
#  Column 8 is the UNITE SH identifier.
###############################################################################

ps <- readRDS("./data/ps.cki.L4.ITS.051325")

# Assign column names — fixes empty name on column 8 and renames Kingdom to Domain
colnames(tax_table(ps)) <- c("Domain", "Phylum", "Class", "Order",
                              "Family", "Genus", "Species", "SH_ID")

# Full taxonomy table for Supplementary Data 3
full_tax <- as.data.frame(tax_table(ps)) %>%
  rownames_to_column("feature_id")

# Condensed label map for figure y-axis
tax_map <- full_tax %>%
  select(feature_id, Order, Family, Genus) %>%
  mutate(
    Order  = as.character(Order),
    Family = as.character(Family),
    Genus  = as.character(Genus),

    # Plain-text label: best resolved name
    Genus_Label = case_when(
      (is.na(Genus) | Genus == "uncultured") &
        (is.na(Family) | Family == "uncultured") &
        (!is.na(Order) & Order != "uncultured") ~ paste("Unkn.", Order),
      (is.na(Genus) | Genus == "uncultured") &
        (is.na(Family) | Family == "uncultured") ~ "Unknown",
      is.na(Genus)          ~ paste("Unkn.", Family),
      Genus == "uncultured" ~ paste("Uncl.", Family),
      Genus == Family       ~ paste("Uncl.", Family),
      TRUE                  ~ Genus
    ),

    # Is this a true genus (deserves italics)?
    is_true_genus = !is.na(Genus) &
      Genus != "uncultured" &
      Genus != Family,

    # Markdown label: italic genus, plain otherwise
    Genus_Label_md = case_when(
      is_true_genus ~ paste0("*", Genus_Label, "*"),
      TRUE          ~ Genus_Label
    )
  )

# BLASTN overrides for two ASVs with ambiguous UNITE classifications
blast_overrides <- tribble(
  ~feature_id,                              ~Genus_Label,         ~is_true_genus,
  "b3c088898274e2b335814459418c9478", "Uncl. Pleosporales", FALSE,  # 97.83% Trematosphaeria hydrela; genus uncertain
  "f104bd114b9eaeb1959418d2d2f078ea", "Podospora",          TRUE    # 99.38% Podospora; genus confident
) %>%
  mutate(
    Genus_Label_md = case_when(
      is_true_genus ~ paste0("*", Genus_Label, "*"),
      TRUE          ~ Genus_Label
    )
  )

tax_map <- tax_map %>%
  rows_update(
    blast_overrides %>%
      select(feature_id, Genus_Label, is_true_genus, Genus_Label_md),
    by = "feature_id"
  )

###############################################################################
# SECTION 2: LOAD EAF DATA AND COMPUTE R_EAF
###############################################################################

eaf_raw <- read.csv("./data/qSIP/eaf_allASV_ITS.csv")

z_value <- 1.645  # 90% CI z-score

eaf_asv <- eaf_raw %>%
  filter(mean_resampled_EAF > 0) %>%
  select(feature_id, Phylum, Harvest, Water,
         mean_resampled_EAF, lower, upper) %>%
  mutate(se = (upper - lower) / (2 * z_value))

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

# R_EAF = (Half - Full) / Full
eaf_ratio_summary <- eaf_wide %>%
  mutate(
    ratio_eaf = (mean_resampled_EAF_Half - mean_resampled_EAF_Full) /
                  mean_resampled_EAF_Full,
    se_ratio  = sqrt(
      (se_Half / mean_resampled_EAF_Full)^2 +
      (se_Full * mean_resampled_EAF_Half / (mean_resampled_EAF_Full^2))^2
    )
  ) %>%
  select(feature_id, Phylum, Harvest, ratio_eaf, se_ratio)

###############################################################################
# SECTION 3: COMPUTE R_RA FROM UNFRACTIONATED RELATIVE ABUNDANCES
###############################################################################

ps_unfrac <- subset_samples(ps, AverageDensity == "NA")
ps_rel    <- transform_sample_counts(ps_unfrac, function(x) x / sum(x))
ps_tab    <- psmelt(ps_rel)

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

# R_RA = (Half - Full) / Full
ra_ratio_summary <- ra_wide %>%
  mutate(
    mean_ra_ratio = (mean_ra_H - mean_ra_F) / mean_ra_F,
    se_ra_ratio   = sqrt(
      (se_ra_H / mean_ra_F)^2 +
      (se_ra_F * mean_ra_H / (mean_ra_F^2))^2
    )
  ) %>%
  rename(feature_id = OTU) %>%
  select(feature_id, Phylum, Class, Harvest, mean_ra_ratio, se_ra_ratio)

###############################################################################
# SECTION 4: MERGE AND PIVOT TO WIDE FORMAT
###############################################################################

merged_ratios <- inner_join(
  eaf_ratio_summary,
  ra_ratio_summary,
  by = c("feature_id", "Phylum", "Harvest")
)

wide_pairs <- merged_ratios %>%
  select(feature_id, Phylum, Class, Harvest,
         ratio_eaf, mean_ra_ratio, se_ratio, se_ra_ratio) %>%
  pivot_wider(
    names_from  = Harvest,
    values_from = c(ratio_eaf, mean_ra_ratio, se_ratio, se_ra_ratio),
    names_sep   = "_"
  ) %>%
  filter(!is.na(ratio_eaf_T0), !is.na(ratio_eaf_T1))

cat("Persistent fungal ASVs (both treatments, both timepoints):",
    nrow(wide_pairs), "\n")

###############################################################################
# SECTION 5: SUPPLEMENTARY DATA 3
#  Column names match Supplementary Data 2 format (March12/April13).
###############################################################################

supp_data3 <- wide_pairs %>%
  left_join(full_tax, by = c("feature_id", "Phylum", "Class")) %>%
  select(
    feature_id, Domain, Phylum, Class, Order, Family, Genus, Species,
    R_EAF_March12  = ratio_eaf_T0,
    SE_EAF_March12 = se_ratio_T0,
    R_EAF_April13  = ratio_eaf_T1,
    SE_EAF_April13 = se_ratio_T1,
    R_RA_March12   = mean_ra_ratio_T0,
    SE_RA_March12  = se_ra_ratio_T0,
    R_RA_April13   = mean_ra_ratio_T1,
    SE_RA_April13  = se_ra_ratio_T1
  ) %>%
  arrange(Phylum, Class, Order, Family, Genus)

write.csv(supp_data3,
          "./supplementary/SupplementaryData3_EAF_RA_Ratios_ITS.csv",
          row.names = FALSE)
cat("Saved: ./supplementary/SupplementaryData3_EAF_RA_Ratios_ITS.csv\n")
cat("ASVs:", nrow(supp_data3), "| Columns:", ncol(supp_data3), "\n")

###############################################################################
# SECTION 6: PREPARE DATA FOR FIGURE
#  Filter to phyla with >= 3 persistent ASVs; add markdown y-axis labels.
###############################################################################

top_phyla <- wide_pairs %>%
  count(Phylum, name = "n_features") %>%
  filter(n_features >= 3) %>%
  arrange(desc(n_features)) %>%
  pull(Phylum)

df_both <- wide_pairs %>%
  filter(Phylum %in% top_phyla) %>%
  left_join(tax_map, by = "feature_id") %>%
  mutate(
    dEAF     = ratio_eaf_T1 - ratio_eaf_T0,
    dRA      = mean_ra_ratio_T1 - mean_ra_ratio_T0,
    short_id = substr(feature_id, 1, 4),
    y_label  = paste0(Genus_Label_md, " [", short_id, "]")
  ) %>%
  group_by(Phylum) %>%
  arrange(dEAF, .by_group = TRUE) %>%
  mutate(feature_id = factor(feature_id, levels = unique(feature_id))) %>%
  ungroup()

# Lookup: feature_id -> markdown y-label
id_to_label_md <- setNames(
  as.character(df_both$y_label),
  as.character(df_both$feature_id)
)

###############################################################################
# SECTION 7: FIGURE S3 — ARROW PLOTS
###############################################################################

df_long <- bind_rows(
  df_both %>%
    transmute(feature_id, Phylum,
              metric = "R_EAF",
              x0 = ratio_eaf_T0,
              x1 = ratio_eaf_T1),
  df_both %>%
    transmute(feature_id, Phylum,
              metric = "R_RA",
              x0 = mean_ra_ratio_T0,
              x1 = mean_ra_ratio_T1)
) %>%
  mutate(metric = factor(metric, levels = c("R_EAF", "R_RA")))

n_asvs     <- nrow(df_both)
fig_height <- max(6, n_asvs * 0.12)   # ~0.12 inches per ASV row, minimum 6

p_supp_its <- ggplot(df_long, aes(y = feature_id)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey70") +

  geom_segment(
    aes(x = x0, xend = x1, yend = feature_id,
        linetype = "T0 \u2192 T1"),
    linewidth = 0.6,
    alpha     = 1,
    arrow     = arrow(length = unit(0.12, "cm"), type = "closed")
  ) +

  scale_linetype_manual(name = "Shift", values = 1) +

  facet_grid(Phylum ~ metric,
             scales = "free",
             space  = "free_y",
             switch = "y") +

  scale_y_discrete(
    labels = id_to_label_md,
    expand = expansion(add = 0.6)
  ) +

  labs(
    x = expression("Relative Effect of Reduced Precipitation" ~
                    (R == frac(Reduced - Average, Average))),
    y = NULL
  ) +

  theme_classic(base_size = 14) +
  theme(
    strip.placement   = "outside",
    panel.spacing.y   = unit(0, "pt"),
    plot.margin       = margin(2, 2, 2, 2, "mm"),
    strip.text.y.left = element_text(face = "bold", angle = 0, size = 12),
    strip.text.x      = element_text(face = "bold"),
    axis.text.y       = element_markdown(size = 12),
    axis.ticks.y      = element_line(linewidth = 0.3),
    legend.position   = "none",
    panel.border      = element_rect(color = "grey90", fill = NA,
                                     linewidth = 0.5)
  )

ggsave("./figures/FigS3_REAF_RRA_Fungi.svg", p_supp_its,
       width = 8, height = fig_height, device = "svg")
cat("Saved: ./figures/FigS3_REAF_RRA_Fungi.svg\n")
