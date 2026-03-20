###############################################################################
#  FIGURE 2 PANEL B: Bubble Matrix — 13C-Rhizodeposit Incorporation
#                    Across Fungal Classes
#  -------------------------------------------------------------------------
#  Bubble matrix summarizing 13C-enriched fungal ASVs aggregated by class
#  under average and reduced precipitation treatments across four temporal
#  categories:
#    Persistent (March 12):  mean EAF > 0 at both timepoints
#    Exclusive Early:        mean EAF > 0 at March 12 only
#    Persistent (April 13):  mean EAF > 0 at both timepoints
#    Exclusive Late:         mean EAF > 0 at April 13 only
#
#  Bubble size = ASV count per class-category combination.
#  Bubble fill = median EAF within that combination.
#
#  Legend position set to "none" — combined legend for Fig. 2 panels
#  is assembled separately using patchwork.
#
#  Input:  ./data/qSIP/eaf_allASV_ITS.csv
#          ./data/ps.cki.L4.ITS.051325
#  Output: ./figures/Fig2B_BubbleMatrix_ITS.svg
#
#  DATA FILES: Download from Zenodo [DOI] and place in a /data folder at the
#  repo root, or update the file paths below to match your local structure.
#  See README.md for full instructions.
###############################################################################

library(tidyverse)
library(phyloseq)
library(ggtext)

###############################################################################
# SECTION 1: LOAD DATA
###############################################################################

inc_ASV <- read.csv("./data/qSIP/eaf_allASV_ITS.csv")
ps      <- readRDS("./data/ps.cki.L4.ITS.051325")

# Rename taxonomy columns — first column is Domain (not Kingdom)
colnames(tax_table(ps)) <- c("Domain", "Phylum", "Class", "Order",
                              "Family", "Genus", "Species", "SH_ID")

###############################################################################
# SECTION 2: PREPARE DATA
#  Filter to mean EAF > 0, recode treatment labels, and clean UNITE class
#  names (NA → "Unclassified"; Incertae_sedis suffix cleaned for display).
###############################################################################

inc_pos <- inc_ASV %>%
  filter(mean_resampled_EAF > 0) %>%
  mutate(
    Display_group = case_when(
      is.na(Class)                                        ~ "Unclassified",
      grepl("Incertae_sedis", Class, ignore.case = TRUE) ~
        gsub("_cls_Incertae_sedis", " (Incertae sedis)", Class),
      TRUE                                                ~ Class
    ),
    Treatment = ifelse(Water == "Half", "Reduced", "Average")
  )

###############################################################################
# SECTION 3: COMPUTE TEMPORAL CATEGORIES
#  Pivot to wide format to identify ASVs present at one or both timepoints.
###############################################################################

enr_wide <- inc_pos %>%
  distinct(feature_id, Treatment, Harvest, Display_group,
           Phylum, Class, Order, Family, Genus, mean_resampled_EAF) %>%
  pivot_wider(
    id_cols     = c(feature_id, Treatment, Display_group,
                    Phylum, Class, Order, Family, Genus),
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
# SECTION 4: AGGREGATE TO BUBBLE DATA
#  Persistent ASVs appear in both Persistent columns (March 12 and April 13).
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
                       levels = c("Exclusive\nEarly", "Persistent\n(March 12)",
                                  "Persistent\n(April 13)", "Exclusive\nLate"))
  )

###############################################################################
# SECTION 5: FILTER AND ORDER CLASSES
#  Keep classes with at least 1 ASV across any category.
#  Order by total ASV count in Persistent (April 13); "Unclassified" at bottom.
###############################################################################

keep_groups <- bubble_data %>%
  group_by(Display_group) %>%
  summarise(total = sum(n, na.rm = TRUE), .groups = "drop") %>%
  filter(total >= 1) %>%
  pull(Display_group)

bubble_data <- bubble_data %>%
  filter(Display_group %in% keep_groups) %>%
  complete(Treatment, Column, Display_group,
           fill = list(n = NA_real_, med_eaf = NA_real_))

class_order <- bubble_data %>%
  filter(Column == "Persistent\n(April 13)") %>%
  group_by(Display_group) %>%
  summarise(total = sum(n, na.rm = TRUE), .groups = "drop") %>%
  arrange(desc(total)) %>%
  pull(Display_group)

# "Unclassified" always at bottom (lowest on y-axis)
class_order <- c(setdiff(class_order, "Unclassified"), "Unclassified")

bubble_data <- bubble_data %>%
  mutate(
    Display_group = factor(Display_group, levels = rev(class_order)),
    Treatment     = factor(Treatment, levels = c("Average", "Reduced"))
  )

###############################################################################
# SECTION 6: FIGURE 2B
###############################################################################

eaf_range_bubble <- range(bubble_data$med_eaf, na.rm = TRUE)

panel_B_ITS <- ggplot(bubble_data,
                      aes(x = Column, y = Display_group)) +

  geom_tile(fill = "gray97", color = "gray82",
            linewidth = 0.5) +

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
    range  = c(1.5, 13.5),
    name   = "ASV count",
    breaks = c(1, 5, 10, 15),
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
    breaks   = pretty(eaf_range_bubble, n = 4),
    name     = "Median EAF",
    guide    = guide_colorbar(
      title.position = "top",
      title.hjust    = 0.5,
      barwidth       = unit(5, "cm"),
      barheight      = unit(0.3, "cm"),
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
    legend.position  = "none",   # combined legend assembled separately in patchwork
    legend.direction = "horizontal",
    legend.box       = "horizontal",
    legend.title     = element_text(size = 16, face = "bold", color = "gray15"),
    legend.text      = element_text(size = 14, color = "gray15"),
    legend.spacing.x = unit(0.4, "cm"),
    legend.margin    = margin(0, 0, 2, 0),
    plot.margin      = margin(4, 4, 4, 6),
    strip.background = element_rect(color = "gray55", linewidth = 0.5),
    strip.text       = element_text(face = "bold", size = 18, color = "gray10")
  )

ggsave("./figures/Fig2B_BubbleMatrix_ITS.svg", panel_B_ITS,
       width = 8, height = 6, device = "svg")
cat("Saved: ./figures/Fig2B_BubbleMatrix_ITS.svg\n")
