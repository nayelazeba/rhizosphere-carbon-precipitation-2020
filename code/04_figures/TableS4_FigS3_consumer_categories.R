###############################################################################
# Table S4, Supplementary Data 1 and Figure S3:
# Rhizodeposit C consumers and their temporal categories
#
# Consumers are ASVs whose lower 90% bootstrap CI of EAF is > 0. Within each
# precipitation treatment, each consumer is classified as
#   Persistent   : consumer on Mar 12 (T0) and Apr 13 (T1)
#   Mar 12 only  : consumer on T0 only
#   Apr 13 only  : consumer on T1 only
#
# Produces:
#   - Table S4 category counts (Step 4)
#   - numbers in Results 3.2: consumers per timepoint, ASVs detected only at
#     the later timepoint, consumers by phylum, most enriched consumers (Step 5)
#   - Supplementary Data 1: one row per consumer ASV per treatment (Step 6)
#   - Fig. S3: bubble matrices of consumers by bacterial phylum and fungal
#     class (Steps 7-8)
#
# Inputs : data/eaf_16S_corrected_taxa.rds   (qSIP output, 16S)
#          data/eaf_ITS.rds                  (qSIP output, ITS2)
#          data/ps.cki.L4.16S.051325         (phyloseq object, for taxonomy)
#          data/ps.cki.L4.ITS.051325         (phyloseq object, for taxonomy)
# Outputs: figures/tableS4_consumer_categories.csv
#          figures/SupplementaryData1_consumer_ASVs.csv
#          figures/figS3_consumer_bubbles.png
#
###############################################################################

library(tidyverse)   
library(phyloseq)    # taxonomy tables
library(patchwork)   # bacteria and fungi panels side by side
library(qSIP2)       # loaded so readRDS() restores the qSIP output objects
                     # (install from https://github.com/jeffkimbrel/qSIP2)


###############################################################################
# STEP 1. Read the qSIP output and the taxonomy
###############################################################################
# qSIP output: one row per SIP-testable ASV x treatment x timepoint.
# Columns used: feature_id, Water ("Full" = average, "Half" = reduced),
#   Harvest ("T0" = Mar 12, "T1" = Apr 13), mean_resampled_EAF,
#   lower and upper (90% bootstrap CI of EAF).

eaf_16S <- readRDS("data/eaf_16S_corrected_taxa.rds")
eaf_ITS <- readRDS("data/eaf_ITS.rds")

# 16S taxonomy, with the same filter as the qSIP analysis:
# bacteria only, no mitochondria or chloroplasts (7,628 taxa)
ps_16S <- readRDS("data/ps.cki.L4.16S.051325")
ps_16S <- subset_taxa(ps_16S, Domain %in% "Bacteria" &
                        !(Family %in% "Mitochondria") &
                        !(Order  %in% "Chloroplast"))
taxonomy_16S <- as.data.frame(tax_table(ps_16S)) %>%
  rownames_to_column("feature_id") %>%
  select(feature_id, Phylum, Class, Order, Family, Genus)

# ITS2 taxonomy: the 8th taxonomy column has no name in the object, so all
# columns are named here (4,018 taxa)
ps_ITS <- readRDS("data/ps.cki.L4.ITS.051325")
colnames(tax_table(ps_ITS)) <- c("Kingdom", "Phylum", "Class", "Order",
                                 "Family", "Genus", "Species", "SH_ID")
taxonomy_ITS <- as.data.frame(tax_table(ps_ITS)) %>%
  rownames_to_column("feature_id") %>%
  select(feature_id, Phylum, Class, Order, Family, Genus)


###############################################################################
# STEP 2. Add taxonomy to the EAF tables
###############################################################################

eaf_16S <- eaf_16S %>% left_join(taxonomy_16S, by = "feature_id")
eaf_ITS <- eaf_ITS %>% left_join(taxonomy_ITS, by = "feature_id")

# Testable ASVs and consumers per treatment x timepoint (Table S3).
# Expected 16S: 199 / 270 / 204 / 337 testable; 22 / 61 / 90 / 266 consumers
# Expected ITS: 40 / 43 / 37 / 41 testable;     5 / 9 / 11 / 24 consumers
cat("===== Testable ASVs and consumers (lower 90% CI > 0) =====\n")
print(bind_rows(
  eaf_16S %>% group_by(Water, Harvest) %>%
    summarise(testable = n(), consumers = sum(lower > 0, na.rm = TRUE),
              .groups = "drop") %>% mutate(Marker = "16S"),
  eaf_ITS %>% group_by(Water, Harvest) %>%
    summarise(testable = n(), consumers = sum(lower > 0, na.rm = TRUE),
              .groups = "drop") %>% mutate(Marker = "ITS2")
))


###############################################################################
# STEP 3. Consumers and their temporal category
###############################################################################
# For each treatment: keep consumers (lower CI > 0), put the two timepoints
# side by side (EAF_T0, EAF_T1 = mean resampled EAF; NA = not a consumer at
# that timepoint), and assign the temporal category.
# Used for 16S and ITS2, so written once as a function.

consumer_categories <- function(eaf) {
  eaf %>%
    filter(lower > 0) %>%
    mutate(Treatment = ifelse(Water == "Half", "Reduced", "Average")) %>%
    distinct(feature_id, Treatment, Harvest,
             Phylum, Class, Order, Family, Genus, mean_resampled_EAF) %>%
    pivot_wider(id_cols     = c(feature_id, Treatment,
                                Phylum, Class, Order, Family, Genus),
                names_from  = Harvest,
                values_from = mean_resampled_EAF) %>%
    rename(EAF_T0 = T0, EAF_T1 = T1) %>%
    mutate(temporal_cat = case_when(
      !is.na(EAF_T0) &  is.na(EAF_T1) ~ "Early-exclusive",   # Mar 12 only
       is.na(EAF_T0) & !is.na(EAF_T1) ~ "Late-exclusive",    # Apr 13 only
      !is.na(EAF_T0) & !is.na(EAF_T1) ~ "Both"               # Persistent
    ))
}

consumers_16S <- consumer_categories(eaf_16S)
consumers_ITS <- consumer_categories(eaf_ITS)


###############################################################################
# STEP 4. Table S4: number of consumers in each temporal category
###############################################################################
# Per treatment, and "Both": ASVs counted once across the two treatments,
# counted at a timepoint if a consumer there under either treatment.
# Used for 16S and ITS2, so written once as a function.

count_categories <- function(consumers, domain) {

  per_treatment <- consumers %>%
    group_by(Treatment) %>%
    summarise(
      `Total consumers`      = n(),
      `All Mar 12 consumers` = sum(!is.na(EAF_T0)),
      `All Apr 13 consumers` = sum(!is.na(EAF_T1)),
      Persistent             = sum(temporal_cat == "Both"),
      `Mar 12 only`          = sum(temporal_cat == "Early-exclusive"),
      `Apr 13 only`          = sum(temporal_cat == "Late-exclusive"),
      .groups = "drop")

  both_treatments <- consumers %>%
    group_by(feature_id) %>%
    summarise(t0 = any(!is.na(EAF_T0)),
              t1 = any(!is.na(EAF_T1)),
              .groups = "drop") %>%
    summarise(
      Treatment              = "Both",
      `Total consumers`      = n(),
      `All Mar 12 consumers` = sum(t0),
      `All Apr 13 consumers` = sum(t1),
      Persistent             = sum(t0 & t1),
      `Mar 12 only`          = sum(t0 & !t1),
      `Apr 13 only`          = sum(!t0 & t1))

  bind_rows(per_treatment, both_treatments) %>%
    mutate(Domain = domain) %>%
    relocate(Domain, Treatment)
}

tableS4 <- bind_rows(count_categories(consumers_16S, "Bacteria"),
                     count_categories(consumers_ITS, "Fungi"))

dir.create("figures", showWarnings = FALSE)
write.csv(tableS4, "figures/tableS4_consumer_categories.csv", row.names = FALSE)

cat("\n===== Table S4 =====\n")
print(tableS4, width = Inf)


###############################################################################
# STEP 5. Other numbers reported in Results 3.2
###############################################################################

# Consumers per timepoint and ASVs detected only at the later timepoint
# (from the "Both" rows of Table S4)
both_rows <- tableS4 %>% filter(Treatment == "Both")
cat("\n===== Results 3.2 =====\n")
cat(sprintf("Mar 12 consumers: %d bacterial, %d fungal\n",
            both_rows$`All Mar 12 consumers`[1], both_rows$`All Mar 12 consumers`[2]))
cat(sprintf("Apr 13 consumers: %d bacterial, %d fungal\n",
            both_rows$`All Apr 13 consumers`[1], both_rows$`All Apr 13 consumers`[2]))
cat(sprintf("Apr 13 only: %d of %d bacterial, %d of %d fungal\n",
            both_rows$`Apr 13 only`[1], both_rows$`Total consumers`[1],
            both_rows$`Apr 13 only`[2], both_rows$`Total consumers`[2]))

# Unique consumer ASVs by phylum
cat("\n--- Unique bacterial consumer ASVs by phylum ---\n")
print(consumers_16S %>% distinct(feature_id, Phylum) %>% count(Phylum, sort = TRUE),
      n = Inf)
cat("\n--- Unique fungal consumer ASVs by phylum ---\n")
print(consumers_ITS %>% distinct(feature_id, Phylum) %>% count(Phylum, sort = TRUE))

# Most 13C-enriched consumer (highest mean resampled EAF) in each domain
cat("\n--- Most enriched consumers ---\n")
print(bind_rows(
  eaf_16S %>% filter(lower > 0) %>% slice_max(mean_resampled_EAF, n = 1) %>%
    mutate(Domain = "Bacteria"),
  eaf_ITS %>% filter(lower > 0) %>% slice_max(mean_resampled_EAF, n = 1) %>%
    mutate(Domain = "Fungi")
) %>%
  select(Domain, feature_id, Water, Harvest, Class, Genus, mean_resampled_EAF))


###############################################################################
# STEP 6. Supplementary Data 1: one row per consumer ASV per treatment
###############################################################################
# Taxonomy, consumer status at each timepoint, temporal category, and the
# mean EAF and 90% CI at each timepoint (also where it was not a consumer).

eaf_by_timepoint <- function(eaf) {
  eaf %>%
    mutate(Treatment = ifelse(Water == "Half", "Reduced", "Average")) %>%
    select(feature_id, Treatment, Harvest, mean_resampled_EAF, lower, upper) %>%
    pivot_wider(names_from  = Harvest,
                values_from = c(mean_resampled_EAF, lower, upper),
                names_glue  = "{.value}_{Harvest}") %>%
    rename(mean_EAF_T0  = mean_resampled_EAF_T0,
           mean_EAF_T1  = mean_resampled_EAF_T1,
           lower_EAF_T0 = lower_T0, lower_EAF_T1 = lower_T1,
           upper_EAF_T0 = upper_T0, upper_EAF_T1 = upper_T1)
}

supplementary_data_1 <- bind_rows(
  consumers_16S %>% mutate(Kingdom = "Bacteria") %>%
    left_join(eaf_by_timepoint(eaf_16S), by = c("feature_id", "Treatment")),
  consumers_ITS %>% mutate(Kingdom = "Fungi") %>%
    left_join(eaf_by_timepoint(eaf_ITS), by = c("feature_id", "Treatment"))
) %>%
  transmute(feature_id, Treatment, Kingdom,
            Phylum, Class, Order, Family, Genus,
            T0_consumer = !is.na(EAF_T0),
            T1_consumer = !is.na(EAF_T1),
            Category = case_when(temporal_cat == "Both"            ~ "Persistent",
                                 temporal_cat == "Early-exclusive" ~ "Exclusive Early",
                                 temporal_cat == "Late-exclusive"  ~ "Exclusive Late"),
            mean_EAF_T0, mean_EAF_T1,
            lower_EAF_T0, lower_EAF_T1,
            upper_EAF_T0, upper_EAF_T1) %>%
  arrange(Kingdom, Treatment, Category, Phylum, Order)

write.csv(supplementary_data_1, "figures/SupplementaryData1_consumer_ASVs.csv",
          row.names = FALSE)
cat("\nSupplementary Data 1 rows:", nrow(supplementary_data_1), "\n")


###############################################################################
# STEP 7. Bubble data for Figure S3
###############################################################################
# Rows: bacterial phylum (A) or fungal class (B). Columns:
#   Mar 12 only | Persistent (Mar 12) | Persistent (Apr 13) | Apr 13 only
# Bubble size = number of consumer ASVs; fill = median mean-resampled EAF
# (persistent consumers appear in both persistent columns, with their EAF
# on that date).

columns <- c("Mar 12\nonly", "Persistent\n(Mar 12)",
             "Persistent\n(Apr 13)", "Apr 13\nonly")

# Count and median EAF for each treatment x row group x column
bubble_data <- function(consumers) {
  summarise_column <- function(category, eaf_column, column_label) {
    consumers %>%
      filter(temporal_cat == category) %>%
      group_by(Treatment, Display_group) %>%
      summarise(n       = n(),
                med_eaf = median(.data[[eaf_column]]),
                .groups = "drop") %>%
      mutate(Column = column_label)
  }
  bind_rows(
    summarise_column("Early-exclusive", "EAF_T0", columns[1]),
    summarise_column("Both",            "EAF_T0", columns[2]),
    summarise_column("Both",            "EAF_T1", columns[3]),
    summarise_column("Late-exclusive",  "EAF_T1", columns[4])
  ) %>%
    mutate(Treatment = factor(Treatment, levels = c("Average", "Reduced")),
           Column    = factor(Column, levels = columns))
}

# Fill in empty cells (drawn as gray tiles) and order rows by total number
# of consumers, with the unassigned group last
complete_grid <- function(bubbles, last_group) {
  row_order <- bubbles %>%
    group_by(Display_group) %>%
    summarise(total = sum(n), .groups = "drop") %>%
    arrange(desc(total)) %>%
    pull(Display_group)
  row_order <- c(setdiff(row_order, last_group),
                 intersect(last_group, row_order))
  bubbles %>%
    complete(Treatment, Column, Display_group,
             fill = list(n = NA_real_, med_eaf = NA_real_)) %>%
    mutate(Display_group = factor(Display_group, levels = rev(row_order)))
}

# A. Bacteria: rows = phylum
bubbles_bacteria <- consumers_16S %>%
  mutate(Display_group = ifelse(is.na(Phylum), "Unassigned", Phylum)) %>%
  bubble_data() %>%
  complete_grid(last_group = "Unassigned")

# B. Fungi: rows = class ("..._cls_Incertae_sedis" shown as "(Incertae sedis)")
bubbles_fungi <- consumers_ITS %>%
  mutate(Display_group = case_when(
    is.na(Class) ~ "Unclassified",
    grepl("Incertae_sedis", Class, ignore.case = TRUE) ~
      gsub("_cls_Incertae_sedis", " (Incertae sedis)", Class),
    TRUE ~ Class)) %>%
  bubble_data() %>%
  complete_grid(last_group = "Unclassified")


###############################################################################
# STEP 8. Plot Figure S3
###############################################################################
# Both panels share the same size and color scales.

eaf_limits <- range(c(bubbles_bacteria$med_eaf, bubbles_fungi$med_eaf),
                    na.rm = TRUE)
max_n      <- max(c(bubbles_bacteria$n, bubbles_fungi$n), na.rm = TRUE)

bubble_plot <- function(bubbles) {
  ggplot(bubbles, aes(x = Column, y = Display_group)) +
    geom_tile(fill = "gray97", color = "gray82", linewidth = 0.5) +
    # dashed line between the Mar 12 and Apr 13 halves
    geom_vline(xintercept = 2.5, color = "gray30", linewidth = 0.7,
               linetype = "dashed") +
    geom_vline(xintercept = c(1.5, 3.5), color = "gray65", linewidth = 0.35,
               linetype = "dotted") +
    geom_point(aes(size = n, fill = med_eaf), shape = 21, color = "gray25",
               stroke = 1.0, na.rm = TRUE) +
    facet_wrap(~ Treatment, ncol = 2) +
    scale_size_continuous(range = c(2, 16), limits = c(1, max_n),
                          breaks = c(1, 10, 50, 100), name = "ASV count") +
    scale_fill_gradientn(
      colors   = c("#f7fbff", "#c6dbef", "#6baed6", "#2171b5", "#08306b"),
      na.value = "gray91", limits = eaf_limits, name = "Median EAF",
      guide    = guide_colorbar(barwidth = unit(5, "cm"),
                                barheight = unit(0.3, "cm"),
                                title.position = "top", title.hjust = 0.5)) +
    labs(x = NULL, y = NULL) +
    scale_y_discrete(expand = expansion(add = 0.7)) +
    coord_cartesian(clip = "off") +
    theme_classic(base_size = 18) +
    theme(panel.grid       = element_blank(),
          panel.border     = element_rect(color = "gray55", linewidth = 0.5,
                                          fill = NA),
          axis.text.y      = element_text(size = 16, color = "gray15"),
          axis.text.x      = element_text(size = 14, color = "gray15",
                                          angle = 45, hjust = 1, vjust = 1),
          axis.ticks       = element_blank(),
          strip.background = element_rect(color = "gray55", linewidth = 0.5),
          strip.text       = element_text(face = "bold", size = 18,
                                          color = "gray10"),
          plot.tag         = element_text(face = "bold", size = 24),
          legend.title     = element_text(size = 16, face = "bold"),
          legend.text      = element_text(size = 14))
}

panel_A <- bubble_plot(bubbles_bacteria)
panel_B <- bubble_plot(bubbles_fungi)

# Bacteria left, fungi right. A spacer under the fungi panel keeps the row
# height the same in both panels.
n_rows_bacteria <- n_distinct(bubbles_bacteria$Display_group)
n_rows_fungi    <- n_distinct(bubbles_fungi$Display_group)

figS3 <- (panel_A |
            (panel_B / plot_spacer() +
               plot_layout(heights = c(n_rows_fungi,
                                       n_rows_bacteria - n_rows_fungi)))) +
  plot_layout(widths = c(1, 1), guides = "collect") +
  plot_annotation(tag_levels = list(c("A.", "B."))) &
  theme(legend.position = "top", legend.box = "horizontal")

ggsave("figures/figS3_consumer_bubbles.png", figS3,
       width = 18, height = 0.4 * n_rows_bacteria + 5,
       limitsize = FALSE, dpi = 400)

sessionInfo()
