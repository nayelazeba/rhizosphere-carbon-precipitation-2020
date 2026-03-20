###############################################################################
#  FIGURE 3 PANELS A & B: PCoA of 13C-Enriched Microbial Communities
#  -------------------------------------------------------------------------
#  Principal Coordinates Analysis (PCoA) on Bray-Curtis dissimilarities of
#  13C-enriched (mean EAF > 0) ASV communities in unfractionated rhizosphere
#  DNA. Shown separately for bacteria (16S; Panel A) and fungi (ITS; Panel B).
#
#  PERMANOVA tests Water * Harvest interaction using full sample matrix with
#  strata = Plot to account for repeated sampling of the same plots across
#  timepoints. Permutations restricted within plots treat plot as the unit of
#  replication for the between-subject precipitation effect.
#
#  Key results:
#    16S: P_water = 0.012, P_time = 0.007, P_water x time = 0.543
#    ITS: P_water = 0.203, P_time = 0.034, P_water x time = 0.933
#    All betadisper tests non-significant (all p > 0.27)
#
#  Inputs:  ./data/ps.cki.L4.16S.051325   (phyloseq object)
#           ./data/ps.cki.L4.ITS.051325   (phyloseq object)
#           ./data/eaf_allASV_16S.csv
#           ./data/eaf_allASV_ITS.csv
#  Output:  ./figures/Fig3A_PCoA_16S.svg
#           ./figures/Fig3B_PCoA_ITS.svg
#
#  DATA FILES: Download from Zenodo [DOI] and place in a /data folder at the
#  repo root, or update the file paths below to match your local structure.
#  See README.md for full instructions.
###############################################################################

library(tidyverse)
library(phyloseq)
library(vegan)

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
  ordination    <- ordinate(ps, method = "PCoA", distance = distance)
  explained_var <- ordination$values$Relative_eig * 100
  list(ordination = ordination, explained_var = explained_var)
}

# Convert phyloseq OTU table to samples x taxa matrix
psotu2mat <- function(ps) {
  OTU <- otu_table(ps)
  if (taxa_are_rows(OTU)) OTU <- t(OTU)
  as.matrix(OTU)
}

# Plot PCoA — points colored by Water, shaped by Harvest
# p_vals: named vector with Water, Harvest, Interaction p-values
plot_pcoa <- function(pcoa_results, ps, color_v, shape_v, p_vals) {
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

    # PERMANOVA p-value annotations
    annotate("text", x = -Inf, y = Inf,
             label = paste0("P[water] == ", p_vals["water"]),
             parse = TRUE, hjust = -0.1, vjust = 1.5,
             size = 3, fontface = "bold") +
    annotate("text", x = -Inf, y = Inf,
             label = paste0("P[time] == ", p_vals["time"]),
             parse = TRUE, hjust = -0.1, vjust = 3.0,
             size = 3, fontface = "bold") +
    annotate("text", x = -Inf, y = Inf,
             label = paste0("P[water %*% time] == ", p_vals["interaction"]),
             parse = TRUE, hjust = -0.1, vjust = 4.5,
             size = 3, fontface = "italic") +

    scale_shape_manual(name   = "Timepoint",
                       values = c(0, 16),
                       labels = c("Mar 12", "Apr 13")) +
    scale_color_viridis_d(name   = "Water",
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

# Run PERMANOVA (Water * Harvest, strata = Plot)
run_permanova <- function(ps_rel) {
  sdat      <- data.frame(sample_data(ps_rel))
  X         <- psotu2mat(ps_rel)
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
  bd        <- vegan::betadisper(bray_full,
                                 group = interaction(sdat$Water, sdat$Harvest))
  anova(bd)
}

###############################################################################
# SECTION 2: SHARED DATA LOADING FUNCTIONS
###############################################################################

load_eaf_active <- function(path) {
  read.csv(path, row.names = 1) %>%
    filter(mean_resampled_EAF > 0) %>%
    pull(feature_id) %>%
    unique()
}

recode_ps_metadata <- function(ps) {
  sample_data(ps)$Water <- recode_factor(
    sample_data(ps)$Water,
    "F" = "Average", "H" = "Reduced", .ordered = TRUE
  )
  sample_data(ps)$Harvest <- recode_factor(
    factor(sample_data(ps)$Harvest, levels = c("T0", "T1")),
    "T0" = "Mar 12", "T1" = "Apr 13", .ordered = TRUE
  )
  sample_data(ps)$Plot <- as.factor(sample_data(ps)$Plot)
  ps
}

###############################################################################
# SECTION 3: 16S BACTERIA (FIGURE 3A)
###############################################################################

cat("=== 16S BACTERIA (Fig. 3A) ===\n")

ps_16s <- readRDS("./data/ps.cki.L4.16S.051325") %>%
  subset_samples(AverageDensity == "NA") %>%
  subset_taxa(Domain == "Bacteria" &
              Family != "Mitochondria" &
              Class  != "Chloroplast") %>%
  prune_taxa(function(x) taxa_sums(x) > 0, .) %>%
  recode_ps_metadata()

active_ids_16s <- load_eaf_active("./data/eaf_allASV_16S.csv")
ps_rel_16s     <- normalize_ps(prune_taxa(active_ids_16s, ps_16s), "relative")

cat("Phyloseq after filtering:", ntaxa(ps_rel_16s), "taxa,",
    nsamples(ps_rel_16s), "samples\n")

# PERMANOVA
cat("\n--- PERMANOVA (Water * Harvest | strata = Plot) ---\n")
perm_16s <- run_permanova(ps_rel_16s)
print(perm_16s)

# Betadisper
cat("\n--- Betadisper ---\n")
print(run_betadisper(ps_rel_16s))

# Extract p-values for annotation
p_vals_16s <- c(
  water       = round(perm_16s["Water",    "Pr(>F)"], 3),
  time        = round(perm_16s["Harvest",  "Pr(>F)"], 3),
  interaction = round(perm_16s["Water:Harvest", "Pr(>F)"], 3)
)

# PCoA plot
pcoa_16s <- get_pcoa(ps_rel_16s, distance = "bray")
p_16s    <- plot_pcoa(pcoa_16s, ps_rel_16s,
                      color_v = "Water", shape_v = "Harvest",
                      p_vals  = p_vals_16s) +
  coord_cartesian(xlim = c(-0.15, 0.3), ylim = c(-0.15, 0.25))

ggsave("./figures/Fig3A_PCoA_16S.svg", p_16s,
       width = 3, height = 3, device = "svg")
cat("Saved: ./figures/Fig3A_PCoA_16S.svg\n")

###############################################################################
# SECTION 4: ITS FUNGI (FIGURE 3B)
###############################################################################

cat("\n=== ITS FUNGI (Fig. 3B) ===\n")

ps_its <- readRDS("./data/ps.cki.L4.ITS.051325") %>%
  subset_samples(AverageDensity == "NA") %>%
  prune_taxa(function(x) taxa_sums(x) > 0, .) %>%
  recode_ps_metadata()

active_ids_its <- load_eaf_active("./data/eaf_allASV_ITS.csv")
ps_rel_its     <- normalize_ps(prune_taxa(active_ids_its, ps_its), "relative")

cat("Phyloseq after filtering:", ntaxa(ps_rel_its), "taxa,",
    nsamples(ps_rel_its), "samples\n")

# PERMANOVA
cat("\n--- PERMANOVA (Water * Harvest | strata = Plot) ---\n")
perm_its <- run_permanova(ps_rel_its)
print(perm_its)

# Betadisper
cat("\n--- Betadisper ---\n")
print(run_betadisper(ps_rel_its))

# Extract p-values for annotation
p_vals_its <- c(
  water       = round(perm_its["Water",    "Pr(>F)"], 3),
  time        = round(perm_its["Harvest",  "Pr(>F)"], 3),
  interaction = round(perm_its["Water:Harvest", "Pr(>F)"], 3)
)

# PCoA plot
pcoa_its <- get_pcoa(ps_rel_its, distance = "bray")
p_its    <- plot_pcoa(pcoa_its, ps_rel_its,
                      color_v = "Water", shape_v = "Harvest",
                      p_vals  = p_vals_its) +
  coord_cartesian(xlim = c(-0.3, 0.35), ylim = c(-0.2, 0.35))

ggsave("./figures/Fig3B_PCoA_ITS.svg", p_its,
       width = 3, height = 3, device = "svg")
cat("Saved: ./figures/Fig3B_PCoA_ITS.svg\n")
