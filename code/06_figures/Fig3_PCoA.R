###############################################################################
#  FIGURE 2B: PCoA of 13C-Enriched Microbial Communities
#  -------------------------------------------------------------------------
#  Principal Coordinates Analysis (PCoA) on Bray-Curtis dissimilarities of
#  13C-enriched (EAF > 0) ASV communities in unfractionated rhizosphere DNA.
#  Shown separately for bacteria (16S) and fungi (ITS).
#
#  PERMANOVA tests Water * Harvest interaction using full sample matrix with
#  strata = Plot to account for repeated sampling of the same plots across
#  timepoints. Plot-level centroids used for the Water main effect to avoid
#  pseudoreplication; strata = Plot used for Harvest and interaction terms.
#  Only the interaction test p-value is reported in the main text.
#
#  Inputs:  ./data/ps.cki.L4.16S.051325   (phyloseq object)
#           ./data/ps.cki.L4.ITS.051325   (phyloseq object)
#           ./data/eaf_allASV_16S.csv
#           ./data/eaf_allASV_ITS.csv
#  Output:  ./figures/Fig2B_PCoA_16S.svg
#           ./figures/Fig2B_PCoA_ITS.svg
#
#  DATA FILES: Download from Zenodo [DOI] and place in a /data folder at the
#  repo root, or update the file paths below to match your local structure.
#  See README.md for full instructions.
###############################################################################

library(tidyverse)
library(phyloseq)
library(vegan)
library(tools)

###############################################################################
# SECTION 1: HELPER FUNCTIONS
###############################################################################

# Normalize phyloseq object
normalize_ps <- function(ps, norm_type) {
  if (norm_type == "relative") {
    transform_sample_counts(ps, function(x) x / sum(x))
  } else if (norm_type == "log") {
    transform_sample_counts(ps, function(x) log(1 + x))
  } else if (norm_type == "sqrt") {
    transform_sample_counts(ps, function(x) x^0.5)
  }
}

# Run PCoA and return ordination + % variance explained
get_pcoa <- function(ps, distance = "bray") {
  ordination  <- ordinate(ps, method = "PCoA", distance = distance)
  explained_var <- ordination$values$Relative_eig * 100
  list(ordination = ordination, explained_var = explained_var)
}

# Convert phyloseq OTU table to samples x taxa matrix
psotu2mat <- function(ps) {
  OTU <- otu_table(ps)
  if (taxa_are_rows(OTU)) OTU <- t(OTU)
  as.matrix(OTU)
}

# Plot PCoA — points only, colored by Water, shaped by Harvest
plot_pcoa <- function(pcoa_results, ps, color_v, shape_v) {
  ordination    <- pcoa_results$ordination
  explained_var <- pcoa_results$explained_var

  ordination_df <- plot_ordination(ps, ordination, justDF = TRUE)
  color_v <- sym(color_v)
  shape_v <- sym(shape_v)

  ggplot(ordination_df,
         aes(x = Axis.1, y = Axis.2,
             color = as.factor(!!color_v),
             shape = as.factor(!!shape_v))) +
    geom_point(size = 3, stroke = 1) +
    scale_shape_manual(name  = "Timepoint",
                       values = c(0, 16),
                       labels = c("Mar 12", "Apr 13")) +
    scale_color_viridis_d(name   = "Treatment",
                          labels = c("Average", "Reduced")) +
    labs(
      x = paste0("Axis 1 (", round(explained_var[1], 2), "%)"),
      y = paste0("Axis 2 (", round(explained_var[2], 2), "%)")
    ) +
    theme_bw(base_size = 14) +
    theme(
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      axis.ticks       = element_blank(),
      axis.text        = element_text(colour = "black"),
      axis.title       = element_text(face = "bold"),
      legend.title     = element_text(face = "bold"),
      legend.position  = "none"
    )
}

# Run PERMANOVA (Water * Harvest interaction) with strata = Plot
# Returns the full adonis2 result table
run_permanova <- function(ps_rel) {
  sdat <- data.frame(sample_data(ps_rel))
  X    <- psotu2mat(ps_rel)
  bray_full <- vegan::vegdist(X, method = "bray")

  set.seed(129)
  vegan::adonis2(
    bray_full ~ Water * Harvest,
    data         = sdat,
    strata       = sdat$Plot,
    permutations = 999,
    by           = "terms"
  )
}

# Run betadisper homogeneity of dispersion test
run_betadisper <- function(ps_rel) {
  sdat      <- data.frame(sample_data(ps_rel))
  X         <- psotu2mat(ps_rel)
  bray_full <- vegan::vegdist(X, method = "bray")

  bd <- vegan::betadisper(bray_full,
                          group = interaction(sdat$Water, sdat$Harvest))
  anova(bd)
}

###############################################################################
# SECTION 2: LOAD AND PREPARE DATA — SHARED STEPS
###############################################################################

load_eaf_active <- function(path) {
  read.csv(path, row.names = 1) %>%
    filter(mean_resampled_EAF > 0) %>%
    pull(feature_id) %>%
    unique()
}

recode_ps_metadata <- function(ps) {
  sample_data(ps)$Water <- recode_factor(
    sample_data(ps)$Water, "F" = "Average", "H" = "Reduced", .ordered = TRUE
  )
  sample_data(ps)$Harvest <- recode_factor(
    factor(sample_data(ps)$Harvest, levels = c("T0", "T1")),
    "T0" = "Mar 12", "T1" = "Apr 13", .ordered = TRUE
  )
  sample_data(ps)$Plot <- as.factor(sample_data(ps)$Plot)
  ps
}

###############################################################################
# SECTION 3: 16S ANALYSIS
###############################################################################

cat("=== 16S BACTERIA ===\n")

# Load phyloseq, filter to unfractionated samples
ps_16s <- readRDS("./data/ps.cki.L4.16S.051325") %>%
  subset_samples(AverageDensity == "NA") %>%
  subset_taxa(Domain == "Bacteria" &
              Family != "Mitochondria" &
              Class  != "Chloroplast") %>%
  prune_taxa(function(x) taxa_sums(x) > 0, .) %>%
  recode_ps_metadata()

# Subset to 13C-enriched ASVs and normalize to relative abundance
active_ids_16s <- load_eaf_active("./data/eaf_allASV_16S.csv")
ps_rel_16s     <- normalize_ps(prune_taxa(active_ids_16s, ps_16s), "relative")

cat("Phyloseq after filtering:", ntaxa(ps_rel_16s), "taxa,",
    nsamples(ps_rel_16s), "samples\n")

# PERMANOVA — Water * Harvest interaction, strata = Plot
cat("\n--- PERMANOVA (Water * Harvest | strata = Plot) ---\n")
perm_16s <- run_permanova(ps_rel_16s)
print(perm_16s)

# Betadisper — check homogeneity of dispersion
cat("\n--- Betadisper (Water x Harvest groups) ---\n")
print(run_betadisper(ps_rel_16s))

# PCoA plot
pcoa_16s <- get_pcoa(ps_rel_16s, distance = "bray")
p_16s <- plot_pcoa(pcoa_16s, ps_rel_16s,
                   color_v = "Water", shape_v = "Harvest") +
  coord_cartesian(xlim = c(-0.15, 0.3), ylim = c(-0.15, 0.25))

ggsave("./figures/Fig2B_PCoA_16S.svg", p_16s,
       width = 3, height = 3, device = "svg")

###############################################################################
# SECTION 4: ITS ANALYSIS
###############################################################################

cat("\n=== ITS FUNGI ===\n")

# Load phyloseq, filter to unfractionated samples
ps_its <- readRDS("./data/ps.cki.L4.ITS.051325") %>%
  subset_samples(AverageDensity == "NA") %>%
  prune_taxa(function(x) taxa_sums(x) > 0, .) %>%
  recode_ps_metadata()

# Subset to 13C-enriched ASVs and normalize to relative abundance
active_ids_its <- load_eaf_active("./data/eaf_allASV_ITS.csv")
ps_rel_its     <- normalize_ps(prune_taxa(active_ids_its, ps_its), "relative")

cat("Phyloseq after filtering:", ntaxa(ps_rel_its), "taxa,",
    nsamples(ps_rel_its), "samples\n")

# PERMANOVA — Water * Harvest interaction, strata = Plot
cat("\n--- PERMANOVA (Water * Harvest | strata = Plot) ---\n")
perm_its <- run_permanova(ps_rel_its)
print(perm_its)

# Betadisper — check homogeneity of dispersion
cat("\n--- Betadisper (Water x Harvest groups) ---\n")
print(run_betadisper(ps_rel_its))

# PCoA plot
pcoa_its <- get_pcoa(ps_rel_its, distance = "bray")
p_its <- plot_pcoa(pcoa_its, ps_rel_its,
                   color_v = "Water", shape_v = "Harvest") +
  coord_cartesian(xlim = c(-0.3, 0.35), ylim = c(-0.2, 0.35))

ggsave("./figures/Fig2B_PCoA_ITS.svg", p_its,
       width = 3, height = 3, device = "svg")
