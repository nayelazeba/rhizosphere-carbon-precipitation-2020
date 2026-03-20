###############################################################################
#  FIGURE 2 PANELS A AND C:
#  (A) Bacterial bubble matrix of 13C-rhizodeposit incorporation by phylum
#  (C) Persistent Acidobacteriota REAF arrow plot
#  -------------------------------------------------------------------------
#  Panel A: Bubble matrix summarizing 13C-enriched bacterial ASVs aggregated
#  by phylum under average and reduced precipitation. ASVs are assigned to
#  four temporal categories: Persistent (March 12), Exclusive Early,
#  Persistent (April 13), Exclusive Late. Bubble size = ASV count;
#  fill color = median EAF.
#
#  Panel C: Arrow plot showing the relative effect of reduced precipitation
#  on 13C enrichment (R_EAF) for persistent Acidobacteriota ASVs enriched
#  in both treatments at both timepoints. Arrow tail = March 12; arrowhead
#  = April 13.
#
#
#  Inputs:  ./data/ps.cki.L4.16S.051325
#           ./data/qSIP/eaf_allASV_16S.csv
#  Output:  ./figures/Fig2AC_BubbleMatrix_Acidobacteriota.svg
#
#  DATA FILES: Download from Zenodo [DOI] and place in a /data folder at the
#  repo root, or update the file paths below to match your local structure.
#  See README.md for full instructions.
###############################################################################

library(tidyverse)
library(patchwork)
library(phyloseq)
library(ggtext)

dir.create("./figures", showWarnings = FALSE)

###############################################################################
# SECTION 1: COLOR PALETTE AND TAXONOMY MAP
###############################################################################

phyla_colors <- c(
  "Acidobacteriota"   = "#1f77b4",
  "Actinobacteriota"  = "#ff7f0e",
  "Armatimonadota"    = "#2ca02c",
  "Bacteroidota"      = "#d62728",
  "Bdellovibrionota"  = "#9467bd",
  "Chloroflexi"       = "#8c564b",
  "Cyanobacteria"     = "#e377c2",
  "Desulfobacterota"  = "#7f7f7f",
  "Fibrobacterota"    = "#bcbd22",
  "Firmicutes"        = "#17becf",
  "Gemmatimonadota"   = "#aec7e8",
  "Latescibacterota"  = "#ffbb78",
  "Methylomirabilota" = "#98df8a",
  "Myxococcota"       = "#ff9896",
  "Nitrospirota"      = "#c5b0d5",
  "Planctomycetota"   = "#c49c94",
  "Proteobacteria"    = "#f7b6d2",
  "Verrucomicrobiota" = "#dbdb8d"
)

ps <- readRDS("./data/ps.cki.L4.16S.051325") %>%
  subset_taxa(
    Domain == "Bacteria" &
    Family != "Mitochondria" &
    Class  != "Chloroplast"
  )

tax_map <- as.data.frame(tax_table(ps)) %>%
  rownames_to_column("feature_id") %>%
  select(feature_id, Genus, Family, Order) %>%
  mutate(
    Genus  = as.character(Genus),
    Family = as.character(Family),
    Order  = as.character(Order),
    Genus_Label = case_when(
      !is.na(Genus)  & Genus  != "uncultured"                          ~ Genus,
      !is.na(Family) & Family != "uncultured" & Family != "Unknown"    ~ Family,
      !is.na(Order)  & Order  != "uncultured" & Order  != "Unknown"    ~ Order,
      TRUE                                                              ~ "Unknown"
    ),
    is_true_genus = !is.na(Genus) & Genus != "uncultured" & Genus != Family,
    Genus_Label_md = case_when(
      is_true_genus ~ paste0("*", Genus_Label, "*"),
      TRUE          ~ Genus_Label
    )
  )

###############################################################################
# SECTION 2: LOAD EAF DATA AND CLASSIFY TEMPORAL CATEGORIES
###############################################################################

inc_ASV <- read.csv("./data/qSIP/eaf_allASV_16S.csv")

inc_pos <- inc_ASV %>%
  filter(mean_resampled_EAF > 0) %>%
  mutate(
    Display_group = Phylum,
    Treatment     = ifelse(Water == "Half", "Reduced", "Average")
  )

# Pivot to wide to assign temporal category per ASV x Treatment
enr_wide <- inc_pos %>%
  distinct(feature_id, Treatment, Harvest, Display_group,
           Phylum, Order, Family, Genus, mean_resampled_EAF) %>%
  pivot_wider(
    id_cols     = c(feature_id, Treatment, Display_group,
                    Phylum, Order, Family, Genus),
    names_from  = Harvest,
    values_from = mean_resampled_EAF
  ) %>%
  rename(EAF_T0 = T0, EAF_T1 = T1) %>%
  mutate(
    temporal_cat = case_when(
      !is.na(EAF_T0) &  is.na(EAF_T1) ~ "Early-exclusive",
       is.na(EAF_T0) & !is.na(EAF_T1) ~ "Late-exclusive",
      !is.na(EAF_T0) & !is.na(EAF_T1) ~ "Both"
    )
  )

###############################################################################
# SECTION 3: PREPARE BUBBLE DATA
#  Column order matches manuscript figure and caption:
#  Persistent (March 12) | Exclusive Early |
#  Persistent (April 13) | Exclusive Late
###############################################################################

pers_t0 <- enr_wide %>%
  filter(temporal_cat == "Both") %>%
  group_by(Treatment, Display_group) %>%
  summarise(n = n(), med_eaf = median(EAF_T0), .groups = "drop") %>%
  mutate(Column = "Persistent\n(March 12)")

excl_early <- enr_wide %>%
  filter(temporal_cat == "Early-exclusive") %>%
  group_by(Treatment, Display_group) %>%
  summarise(n = n(), med_eaf = median(EAF_T0), .groups = "drop") %>%
  mutate(Column = "Exclusive\nEarly")

pers_t1 <- enr_wide %>%
  filter(temporal_cat == "Both") %>%
  group_by(Treatment, Display_group) %>%
  summarise(n = n(), med_eaf = median(EAF_T1), .groups = "drop") %>%
  mutate(Column = "Persistent\n(April 13)")

excl_late <- enr_wide %>%
  filter(temporal_cat == "Late-exclusive") %>%
  group_by(Treatment, Display_group) %>%
  summarise(n = n(), med_eaf = median(EAF_T1), .groups = "drop") %>%
  mutate(Column = "Exclusive\nLate")

bubble_data <- bind_rows(pers_t0, excl_early, pers_t1, excl_late) %>%
  mutate(
    Treatment = factor(Treatment, levels = c("Average", "Reduced")),
    Column    = factor(Column,
                       levels = c("Persistent\n(March 12)", "Exclusive\nEarly",
                                  "Persistent\n(April 13)", "Exclusive\nLate"))
  )

# Retain phyla with at least one ASV, complete missing combinations with NA
keep_groups <- bubble_data %>%
  group_by(Display_group) %>%
  summarise(total = sum(n, na.rm = TRUE), .groups = "drop") %>%
  filter(total >= 1) %>%
  pull(Display_group)

bubble_data <- bubble_data %>%
  filter(Display_group %in% keep_groups) %>%
  complete(Treatment, Column, Display_group,
           fill = list(n = NA_real_, med_eaf = NA_real_))

# Order phyla by total ASV count at April 13 persistent
phylum_order <- bubble_data %>%
  filter(Column == "Persistent\n(April 13)") %>%
  group_by(Display_group) %>%
  summarise(total = sum(n, na.rm = TRUE), .groups = "drop") %>%
  arrange(desc(total)) %>%
  pull(Display_group)

bubble_data <- bubble_data %>%
  mutate(
    Display_group = factor(Display_group, levels = rev(phylum_order)),
    Treatment     = factor(Treatment, levels = c("Average", "Reduced"))
  )

eaf_range_bubble <- range(bubble_data$med_eaf, na.rm = TRUE)

###############################################################################
# SECTION 4: PREPARE ACIDOBACTERIOTA ARROW DATA (PANEL C)
###############################################################################

acido_reaf <- enr_wide %>%
  filter(Phylum == "Acidobacteriota", temporal_cat == "Both") %>%
  select(feature_id, Treatment, Order, Family, Genus, EAF_T0, EAF_T1) %>%
  pivot_longer(cols = c(EAF_T0, EAF_T1),
               names_to  = "Timepoint",
               values_to = "EAF") %>%
  mutate(Timepoint = ifelse(Timepoint == "EAF_T0", "T0", "T1")) %>%
  pivot_wider(id_cols     = c(feature_id, Order, Family, Genus, Timepoint),
              names_from  = Treatment,
              values_from = EAF) %>%
  filter(!is.na(Reduced) & !is.na(Average)) %>%
  mutate(
    R_EAF     = (Reduced - Average) / Average,
    Timepoint = factor(Timepoint, levels = c("T0", "T1"))
  )

# Keep only ASVs present at both timepoints
keep_asvs  <- acido_reaf %>%
  group_by(feature_id) %>%
  filter(n() == 2) %>%
  pull(feature_id) %>%
  unique()

acido_reaf <- acido_reaf %>% filter(feature_id %in% keep_asvs)

acido_arrows <- acido_reaf %>%
  pivot_wider(id_cols    = c(feature_id, Order, Family, Genus),
              names_from  = Timepoint,
              values_from = R_EAF) %>%
  rename(R_EAF_T0 = T0, R_EAF_T1 = T1) %>%
  mutate(
    dEAF   = R_EAF_T1 - R_EAF_T0,
    Phylum = "Acidobacteriota"
  ) %>%
  left_join(tax_map %>% select(feature_id, Genus_Label, Genus_Label_md,
                               is_true_genus),
            by = "feature_id") %>%
  mutate(
    short_id = substr(as.character(feature_id), 1, 4),
    y_label  = paste0(Genus_Label_md, " [", short_id, "]")
  ) %>%
  arrange(dEAF) %>%
  mutate(feature_id = factor(feature_id, levels = unique(feature_id)))

id_to_ylabel <- setNames(acido_arrows$y_label, acido_arrows$feature_id)

###############################################################################
# SECTION 5: PANEL A — BUBBLE MATRIX
###############################################################################

panel_A <- ggplot(bubble_data, aes(x = Column, y = Display_group)) +

  geom_tile(fill = "gray97", color = "gray82", linewidth = 0.5) +

  geom_vline(xintercept = 2.5, color = "gray30",
             linewidth = 0.7, linetype = "dashed") +
  geom_vline(xintercept = c(1.5, 3.5), color = "gray65",
             linewidth = 0.35, linetype = "dotted") +

  geom_point(
    aes(size = n, fill = med_eaf),
    shape  = 21,
    color  = "gray25",
    stroke = 1.0,
    na.rm  = TRUE
  ) +

  facet_wrap(~ Treatment, ncol = 2) +

  scale_size_continuous(
    range  = c(2, 18),
    name   = "ASV count",
    breaks = c(5, 20, 50, 100),
    guide  = guide_legend(
      title.position = "top",
      title.hjust    = 0.5,
      direction      = "horizontal",
      override.aes   = list(fill = "gray60", color = "gray25"),
      order          = 2
    )
  ) +

  scale_fill_gradientn(
    colors   = c("#f7fbff", "#c6dbef", "#6baed6", "#2171b5", "#08306b"),
    na.value = "gray91",
    limits   = eaf_range_bubble,
    name     = "Median EAF",
    guide    = guide_colorbar(
      title.position = "top",
      title.hjust    = 0.5,
      barwidth       = unit(5, "cm"),
      barheight      = unit(0.30, "cm"),
      ticks.colour   = "gray40",
      frame.colour   = "gray40",
      direction      = "horizontal",
      order          = 1
    )
  ) +

  labs(x = NULL, y = NULL) +

  scale_y_discrete(expand = expansion(add = 0.7)) +

  coord_cartesian(clip = "off") +

  theme_classic(base_size = 18) +
  theme(
    panel.grid       = element_blank(),
    panel.border     = element_rect(color = "gray55", linewidth = 0.5, fill = NA),
    axis.text.y      = element_text(size = 18, color = "gray15"),
    axis.text.x      = element_text(size = 14, color = "gray15",
                                    angle = 45, hjust = 1, vjust = 1,
                                    margin = margin(t = -3)),
    axis.ticks       = element_blank(),
    legend.position  = "none",
    legend.direction = "horizontal",
    legend.box       = "horizontal",
    legend.title     = element_text(size = 16, face = "bold", color = "gray15"),
    legend.text      = element_text(size = 14, color = "gray15"),
    legend.spacing.x = unit(0.4, "cm"),
    legend.margin    = margin(0, 0, 2, 0),
    plot.margin      = margin(4, 4, 4, 6),
    plot.tag         = element_text(face = "bold", size = 24),
    strip.background = element_rect(color = "gray55", linewidth = 0.5),
    strip.text       = element_text(face = "bold", size = 18, color = "gray10")
  )

###############################################################################
# SECTION 6: PANEL C — ACIDOBACTERIOTA REAF ARROWS
###############################################################################

panel_C <- ggplot(acido_arrows) +

  geom_vline(xintercept = 0, color = "gray50",
             linewidth = 0.5, linetype = "dashed") +

  geom_segment(
    aes(x     = R_EAF_T0,
        xend  = R_EAF_T1,
        y     = feature_id,
        yend  = feature_id,
        color = Phylum),
    arrow     = arrow(length = unit(0.20, "cm"), type = "closed"),
    linewidth = 1,
    na.rm     = TRUE
  ) +

  geom_point(
    aes(x = R_EAF_T0, y = feature_id, color = Phylum),
    size  = 4,
    shape = 16,
    na.rm = TRUE
  ) +

  scale_color_manual(values = phyla_colors, guide = "none") +

  scale_y_discrete(
    labels = id_to_ylabel,
    expand = expansion(add = 0.5)
  ) +

  scale_x_continuous(
    name   = expression(R[EAF] * " = (Reduced \u2212 Average) / Average"),
    expand = expansion(mult = 0.08)
  ) +

  labs(y = expression(bold("Persistent Acidobacteriota "^13*"C Rhizodeposit Incorporators"))) +

  theme_classic(base_size = 18) +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.major.x = element_line(color = "gray90", linewidth = 0.30),
    panel.grid.minor   = element_blank(),
    panel.border       = element_rect(color = "gray55", linewidth = 0.5, fill = NA),
    axis.text.y        = element_markdown(size = 16, color = "gray15"),
    axis.ticks.y       = element_line(color = "gray70", linewidth = 0.2),
    axis.text.x        = element_text(size = 16, color = "gray15"),
    axis.title.x       = element_text(size = 16, color = "gray15", face = "bold"),
    axis.title.y       = element_text(size = 16, color = "gray15"),
    legend.position    = "none",
    plot.margin        = margin(4, 6, 4, 2),
    plot.tag           = element_text(face = "bold", size = 24)
  )

###############################################################################
# SECTION 7: COMBINE AND SAVE
###############################################################################

combined <- panel_A / panel_C +
  plot_layout(heights = c(2, 1)) +
  plot_annotation(tag_levels = list(c("A", "C")))

ggsave("./figures/Fig2AC_BubbleMatrix_Acidobacteriota.svg",
       combined,
       width  = 14,
       height = 20,
       device = "svg")
cat("Saved: ./figures/Fig2AC_BubbleMatrix_Acidobacteriota.svg\n")
