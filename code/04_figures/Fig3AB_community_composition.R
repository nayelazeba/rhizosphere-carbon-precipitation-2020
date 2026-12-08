###############################################################################
# Figure 3A-B: Bacterial and fungal community composition (PCoA)
#              under average and reduced precipitation, at two timepoints
#
# Also produces the numbers reported in Results section 3.2 and Table S8:
#   - PERMANOVA of precipitation at each timepoint, and of timepoint
#     (permutations within plots), for bacteria (16S) and fungi (ITS2)
#   - the same tests repeated as sensitivity analyses: 13C collars only,
#     unlabeled (12C) collars only, and rarefied data
#   - betadisper tests of homogeneity of multivariate dispersion
#
# Inputs : data/ps.cki.L4.16S.051325   (phyloseq object, 16S)
#          data/ps.cki.L4.ITS.051325   (phyloseq object, ITS2)
#          data/sample_df.csv          (IDs of the SIP density fractions)
# Outputs: figures/fig3AB_pcoa.svg
#          figures/fig3AB_permanova_results.csv  (all tests; Table S8)
#
#
# REPRODUCING THE PUBLISHED P VALUES
# PERMANOVA p values come from random permutations. The seed is set once
# (set.seed(129)), and rarefy_even_depth(rngseed = 129) resets it before each
# rarefied analysis. Every permutation test therefore has to run in the
# order written below; removing or reordering a test changes the p values
# of the tests after it (slightly, but enough to change the third decimal).
###############################################################################

library(tidyverse)   
library(phyloseq)    
library(vegan)       # vegdist(), adonis2() (PERMANOVA), betadisper()
library(permute)     # how(): permutations restricted within plots
library(patchwork)   # bacteria and fungi panels side by side

set.seed(129)        # see "Reproducing the published p values" above
n_perm <- 9999       # permutations per PERMANOVA


###############################################################################
# STEP 1. Read the data
###############################################################################
# Each phyloseq object holds the unfractionated DNA samples and the SIP
# density fractions. sample_df.csv lists the 176 fraction sample IDs.

ps_16S       <- readRDS("data/ps.cki.L4.16S.051325")
ps_ITS       <- readRDS("data/ps.cki.L4.ITS.051325")
fraction_ids <- read.csv("data/sample_df.csv")$SampleID


###############################################################################
# STEP 2. Keep all ASVs in the unfractionated samples
###############################################################################
# 16S: keep bacteria; remove mitochondria and chloroplasts (7,628 taxa).
# ITS: no taxonomy filter (4,018 taxa).
# Then drop the SIP fractions (44 unfractionated samples remain) and any
# ASV with no reads in those samples.

ps_16S <- subset_taxa(ps_16S, Domain %in% "Bacteria" &
                        !(Family %in% "Mitochondria") &
                        !(Order  %in% "Chloroplast"))

ps_16S <- prune_samples(!(sample_names(ps_16S) %in% fraction_ids), ps_16S)
ps_16S <- prune_taxa(taxa_sums(ps_16S) > 0, ps_16S)

ps_ITS <- prune_samples(!(sample_names(ps_ITS) %in% fraction_ids), ps_ITS)
ps_ITS <- prune_taxa(taxa_sums(ps_ITS) > 0, ps_ITS)

cat("16S:", nsamples(ps_16S), "samples,", ntaxa(ps_16S), "ASVs\n")
cat("ITS:", nsamples(ps_ITS), "samples,", ntaxa(ps_ITS), "ASVs\n")


###############################################################################
# STEP 3. Two functions used for every analysis below
###############################################################################
# These steps are repeated for 2 markers x 4 analyses, so they are written
# once here.

# --- 3a. One relative-abundance profile per plot per timepoint ---------------
# Precipitation was applied to plots, so the plot is the replicate. A plot
# has one or two collars (13C-labeled and/or unlabeled 12C). The relative
# abundances of a plot's collars are averaged at each timepoint, so each
# plot counts once. `collars` selects which collars to use: both (main
# analysis) or one type only (sensitivity analyses).
# Returns X (plot-timepoint x ASV matrix) and units (one row of metadata
# per plot-timepoint, in the same order as the rows of X).

plot_timepoint_profiles <- function(ps, collars = c("12C", "13C")) {

  # Read counts with samples as rows and ASVs as columns
  counts <- as(otu_table(ps), "matrix")
  if (taxa_are_rows(ps)) counts <- t(counts)

  # Sample metadata, with sequencing depth
  meta <- data.frame(sample_data(ps)) %>%
    rownames_to_column("sid") %>%
    transmute(sid,
              Plot    = as.character(Plot),
              Water   = ifelse(Water %in% c("H", "Half"), "Reduced", "Average"),
              Harvest = as.character(Harvest),    # T0 = Mar 12, T1 = Apr 13
              Isotope = as.character(Isotope))    # collar: 12C or 13C
  meta$depth <- rowSums(counts)[meta$sid]

  # Relative abundance of each ASV within each sample
  rel_abund <- counts / rowSums(counts)
  rel_abund <- rel_abund[meta$sid, , drop = FALSE]

  # Keep the requested collars
  keep      <- meta$Isotope %in% collars
  meta      <- meta[keep, ]
  rel_abund <- rel_abund[keep, , drop = FALSE]

  # Average the collars within each plot x timepoint
  unit_id   <- paste(meta$Plot, meta$Harvest, sep = "_")
  sums      <- rowsum(rel_abund, unit_id)
  n_collars <- as.vector(table(unit_id)[rownames(sums)])
  X         <- sums / n_collars

  # One metadata row per plot x timepoint, in the row order of X
  units <- meta %>%
    mutate(unit = unit_id) %>%
    group_by(unit, Plot, Harvest) %>%
    summarise(Water     = unique(Water),
              n_collars = n(),
              log_depth = mean(log(depth)),   # used in the depth check
              .groups   = "drop")
  units <- units[match(rownames(X), units$unit), ]
  stopifnot(all(rownames(X) == units$unit))

  list(X = X, units = units)
}

# --- 3b. The four PERMANOVA tests for one set of profiles --------------------
#   1. Precipitation on Mar 12 (plots permuted freely), with betadisper
#   2. Precipitation on Apr 13 (plots permuted freely), with betadisper
#   3. Timepoint, all plots, permutations restricted within plots
#      (each plot is its own repeated measure), with betadisper
#   4. Timepoint after log sequencing depth (depth entered first)
# Distances are Bray-Curtis on relative abundance.

composition_tests <- function(X, units) {

  # 1. Precipitation, Mar 12
  mar <- units$Harvest == "T0"
  d_mar <- vegdist(X[mar, , drop = FALSE], method = "bray")
  pm_mar <- adonis2(d_mar ~ Water, data = units[mar, ],
                    permutations = n_perm, by = "terms")
  disp_mar <- anova(betadisper(d_mar, units$Water[mar]))$`Pr(>F)`[1]

  # 2. Precipitation, Apr 13
  apr <- units$Harvest == "T1"
  d_apr <- vegdist(X[apr, , drop = FALSE], method = "bray")
  pm_apr <- adonis2(d_apr ~ Water, data = units[apr, ],
                    permutations = n_perm, by = "terms")
  disp_apr <- anova(betadisper(d_apr, units$Water[apr]))$`Pr(>F)`[1]

  # 3. Timepoint, permutations within plots
  d_all       <- vegdist(X, method = "bray")
  perm_within <- how(nperm = n_perm, blocks = factor(units$Plot))
  pm_time <- adonis2(d_all ~ Harvest, data = units,
                     permutations = perm_within, by = "terms")
  disp_time <- anova(betadisper(d_all, units$Harvest))$`Pr(>F)`[1]

  # 4. Timepoint after sequencing depth
  pm_time_depth <- adonis2(d_all ~ log_depth + Harvest, data = units,
                           permutations = perm_within, by = "terms")

  # Collect the results in one table
  n_mar <- table(units$Water[mar])
  n_apr <- table(units$Water[apr])
  n_tp  <- sprintf("%d plots x 2 timepoints", n_distinct(units$Plot))

  tibble(
    Test = c("Precipitation, Mar 12", "Precipitation, Apr 13",
             "Timepoint", "Timepoint | log depth"),
    n    = c(sprintf("%d average / %d reduced plots",
                     n_mar[["Average"]], n_mar[["Reduced"]]),
             sprintf("%d average / %d reduced plots",
                     n_apr[["Average"]], n_apr[["Reduced"]]),
             n_tp, n_tp),
    R2   = c(pm_mar["Water", "R2"], pm_apr["Water", "R2"],
             pm_time["Harvest", "R2"], pm_time_depth["Harvest", "R2"]),
    F    = c(pm_mar["Water", "F"], pm_apr["Water", "F"],
             pm_time["Harvest", "F"], pm_time_depth["Harvest", "F"]),
    p    = c(pm_mar["Water", "Pr(>F)"], pm_apr["Water", "Pr(>F)"],
             pm_time["Harvest", "Pr(>F)"], pm_time_depth["Harvest", "Pr(>F)"]),
    dispersion_p = c(disp_mar, disp_apr, disp_time, NA)
  )
}


###############################################################################
# STEP 4. Bacteria (16S): main analysis and sensitivity analyses
###############################################################################

# Main: both collars averaged; 15 plots x 2 timepoints = 30 profiles
bac_main       <- plot_timepoint_profiles(ps_16S)
bac_main_tests <- composition_tests(bac_main$X, bac_main$units) %>%
  mutate(Marker = "16S", Analysis = "Main (collars averaged)")

# Sensitivity: 13C collars only (11 plots x 2 timepoints)
bac_13C       <- plot_timepoint_profiles(ps_16S, collars = "13C")
bac_13C_tests <- composition_tests(bac_13C$X, bac_13C$units) %>%
  mutate(Marker = "16S", Analysis = "Sensitivity: 13C collars only")

# Sensitivity: unlabeled (12C) collars only (11 plots x 2 timepoints)
bac_12C       <- plot_timepoint_profiles(ps_16S, collars = "12C")
bac_12C_tests <- composition_tests(bac_12C$X, bac_12C$units) %>%
  mutate(Marker = "16S", Analysis = "Sensitivity: 12C collars only")

# Sensitivity: every sample rarefied to the smallest sequencing depth
min_depth_16S <- min(sample_sums(ps_16S))
ps_16S_rare   <- rarefy_even_depth(ps_16S, sample.size = min_depth_16S,
                                   rngseed = 129, replace = FALSE,
                                   verbose = FALSE)
bac_rare       <- plot_timepoint_profiles(ps_16S_rare)
bac_rare_tests <- composition_tests(bac_rare$X, bac_rare$units) %>%
  mutate(Marker = "16S", Analysis = "Sensitivity: rarefied",
         n = paste0(n, ", rarefied to ", min_depth_16S, " reads"))


###############################################################################
# STEP 5. Fungi (ITS2): main analysis and sensitivity analyses
###############################################################################

fun_main       <- plot_timepoint_profiles(ps_ITS)
fun_main_tests <- composition_tests(fun_main$X, fun_main$units) %>%
  mutate(Marker = "ITS", Analysis = "Main (collars averaged)")

fun_13C       <- plot_timepoint_profiles(ps_ITS, collars = "13C")
fun_13C_tests <- composition_tests(fun_13C$X, fun_13C$units) %>%
  mutate(Marker = "ITS", Analysis = "Sensitivity: 13C collars only")

fun_12C       <- plot_timepoint_profiles(ps_ITS, collars = "12C")
fun_12C_tests <- composition_tests(fun_12C$X, fun_12C$units) %>%
  mutate(Marker = "ITS", Analysis = "Sensitivity: 12C collars only")

min_depth_ITS <- min(sample_sums(ps_ITS))
ps_ITS_rare   <- rarefy_even_depth(ps_ITS, sample.size = min_depth_ITS,
                                   rngseed = 129, replace = FALSE,
                                   verbose = FALSE)
fun_rare       <- plot_timepoint_profiles(ps_ITS_rare)
fun_rare_tests <- composition_tests(fun_rare$X, fun_rare$units) %>%
  mutate(Marker = "ITS", Analysis = "Sensitivity: rarefied",
         n = paste0(n, ", rarefied to ", min_depth_ITS, " reads"))


###############################################################################
# STEP 6. Results table (Results 3.2 and Table S8)
###############################################################################

permanova_results <- bind_rows(bac_main_tests, bac_13C_tests,
                               bac_12C_tests, bac_rare_tests,
                               fun_main_tests, fun_13C_tests,
                               fun_12C_tests, fun_rare_tests) %>%
  relocate(Marker, Analysis, Test, n) %>%
  mutate(across(c(R2, F), ~ round(.x, 3)),
         across(c(p, dispersion_p), ~ signif(.x, 3)))

dir.create("figures", showWarnings = FALSE)
write.csv(permanova_results, "figures/fig3AB_permanova_results.csv",
          row.names = FALSE)

cat("\n===== All PERMANOVA results (Table S8) =====\n")
print(permanova_results, n = Inf, width = Inf)

cat("\n===== Main analysis (Results 3.2; Fig. 3A-B) =====\n")
print(permanova_results %>%
        filter(Analysis == "Main (collars averaged)",
               Test != "Timepoint | log depth") %>%
        select(Marker, Test, R2, p, dispersion_p),
      n = Inf)


###############################################################################
# STEP 7. Plot Figure 3A-B
###############################################################################
# One PCoA of Bray-Curtis distances per marker, using the 30 averaged
# profiles from the main analysis (both timepoints on shared axes).
# Colour = precipitation; open squares = Mar 12, filled circles = Apr 13.

pcoa_panel <- function(X, units, title) {
  ord     <- cmdscale(vegdist(X, method = "bray"), k = 2, eig = TRUE)
  var_exp <- 100 * ord$eig[1:2] / sum(ord$eig[ord$eig > 0])

  points <- tibble(
    Axis1         = ord$points[, 1],
    Axis2         = ord$points[, 2],
    Precipitation = factor(units$Water, levels = c("Average", "Reduced")),
    Timepoint     = factor(ifelse(units$Harvest == "T0", "Mar 12", "Apr 13"),
                           levels = c("Mar 12", "Apr 13"))
  )

  ggplot(points, aes(Axis1, Axis2, color = Precipitation, shape = Timepoint)) +
    geom_point(size = 3, stroke = 1) +
    scale_color_viridis_d() +
    scale_shape_manual(values = c("Mar 12" = 0, "Apr 13" = 16)) +
    labs(title = title,
         x = sprintf("Axis 1 (%.1f%%)", var_exp[1]),
         y = sprintf("Axis 2 (%.1f%%)", var_exp[2])) +
    theme_bw(base_size = 14) +
    theme(panel.grid   = element_blank(),
          axis.ticks   = element_blank(),
          axis.text    = element_text(colour = "black"),
          axis.title   = element_text(face = "bold"),
          plot.title   = element_text(face = "bold", hjust = 0.5),
          aspect.ratio = 1)
}

panel_A <- pcoa_panel(bac_main$X, bac_main$units, "Bacteria")
panel_B <- pcoa_panel(fun_main$X, fun_main$units, "Fungi")

fig3AB <- (panel_A | panel_B) & theme(legend.position = "none")

ggsave("figures/fig3AB_pcoa.svg", fig3AB, width = 9, height = 5)

sessionInfo()
