###############################################################################
# Co-occurrence networks: build all SPIEC-EASI networks (Methods 2.6)
#
# Two network types per precipitation treatment x timepoint:
#   13C-informed ("SIP")  : nodes = ASVs with mean resampled EAF > 0 under that
#                           treatment and timepoint; values = read counts x EAF
#   Total community       : nodes = ASVs detected in > 80% of that treatment's
#                           samples; values = read counts
# Bacterial (16S) and fungal (ITS2) tables are given to SPIEC-EASI as two
# separate tables, so each is transformed separately (Tipton et al., 2018).
#
# Networks built (2 types x 2 timepoints):
#   full      : all samples of each treatment (average 10, reduced 12)
#               -> Fig. 4, Fig. S6, Table S6 "Average" and "Reduced, all
#                  samples", Table S7                             (8 networks)
#   subsets   : reduced precipitation, all 66 combinations of 10 of its 12
#               samples -> Table S6 "Reduced, subsampled"       (264 networks)
#   stability : each sample left out in turn, each treatment
#               -> Table S6 ranges, Table S7 baseline, Fig. 4 marked taxa
#                                                                 (88 networks)
#
# The published networks are on Zenodo (data/networks/). The table and figure
# scripts read those, so this script does not need to be run to reproduce
# them. Note: some published networks were built with the samples in a
# different row order; because StARS subsamples rows, a rebuild may differ
# slightly from the archived networks.
#
# Inputs:  data/ps.cki.L4.16S.051325, data/ps.cki.L4.ITS.051325 (phyloseq)
#          data/eaf_16S_corrected_taxa.rds, data/eaf_ITS.rds    (qSIP output)
#          data/sample_df.csv                                   (SIP fraction IDs)
# Outputs: output/networks/full/, output/networks/subsets/,
#          output/networks/stability/  (one .rds per network)
#
# Run from the repository root. 360 SPIEC-EASI runs of ~2-3 min each
# (~15 h). Networks already in output/networks/ are skipped, so the script
# can be stopped and restarted.
#   Rscript code/networks_build.R
###############################################################################

library(tidyverse)  
library(phyloseq)    # ASV tables
library(SpiecEasi)   # network inference (https://github.com/zdk123/SpiecEasi)
library(igraph)      # edge lists
library(qSIP2)       # loaded so readRDS() restores the qSIP output objects

STARS_REP <- 100     # StARS subsamples per network
SEED      <- 123     # seed for StARS subsampling

dir.create("output/networks/full",      recursive = TRUE, showWarnings = FALSE)
dir.create("output/networks/subsets",   recursive = TRUE, showWarnings = FALSE)
dir.create("output/networks/stability", recursive = TRUE, showWarnings = FALSE)


###############################################################################
# STEP 1. ASV tables of the 44 unfractionated samples
###############################################################################
# 16S: bacteria only, mitochondria and chloroplasts removed (7,628 taxa).
# ITS2: no filter (4,018 taxa). The SIP density fractions are removed.

fraction_ids <- read.csv("data/sample_df.csv")$SampleID

ps_16S <- readRDS("data/ps.cki.L4.16S.051325") %>%
  subset_taxa(Domain %in% "Bacteria" &
                !(Family %in% "Mitochondria") &
                !(Order  %in% "Chloroplast"))
ps_16S <- prune_samples(!(sample_names(ps_16S) %in% fraction_ids), ps_16S)

ps_ITS <- readRDS("data/ps.cki.L4.ITS.051325")
ps_ITS <- prune_samples(!(sample_names(ps_ITS) %in% fraction_ids), ps_ITS)

reads_16S <- as(otu_table(ps_16S), "matrix")   # ASVs x samples
reads_ITS <- as(otu_table(ps_ITS), "matrix")

eaf_16S <- readRDS("data/eaf_16S_corrected_taxa.rds")
eaf_ITS <- readRDS("data/eaf_ITS.rds")


###############################################################################
# STEP 2. Samples of each treatment x timepoint
###############################################################################
# Water: "F" = average, "H" = reduced. Harvest: "T0" = Mar 12, "T1" = Apr 13.
# 10 average and 12 reduced samples per timepoint.

samples <- data.frame(sample_data(ps_16S)) %>%
  rownames_to_column("sample_id") %>%
  select(sample_id, Water, Harvest)

samples_of <- function(treatment, timepoint) {
  water <- c(Average = "F", Reduced = "H")[[treatment]]
  samples$sample_id[samples$Water == water & samples$Harvest == timepoint]
}


###############################################################################
# STEP 3. Nodes of each network (each treatment keeps its own node set)
###############################################################################
# 13C-informed: mean resampled EAF > 0 (EAF tables use "Full" / "Half").
# Total community: detected in more than round(0.8 x n) of the n samples.

eaf_positive <- function(eaf, treatment, timepoint) {
  water <- c(Average = "Full", Reduced = "Half")[[treatment]]
  eaf %>%
    filter(Water == water, Harvest == timepoint, mean_resampled_EAF > 0) %>%
    pull(feature_id)
}

prevalent <- function(reads, ids) {
  n_present <- rowSums(reads[, ids, drop = FALSE] > 0)
  rownames(reads)[n_present > round(0.8 * length(ids))]
}

nodes_of <- function(type, treatment, timepoint) {
  if (type == "SIP") {
    list(bac = eaf_positive(eaf_16S, treatment, timepoint),
         fun = eaf_positive(eaf_ITS, treatment, timepoint))
  } else {
    ids <- samples_of(treatment, timepoint)
    list(bac = prevalent(reads_16S, ids),
         fun = prevalent(reads_ITS, ids))
  }
}


###############################################################################
# STEP 4. Network input: samples x taxa, one table per kingdom
###############################################################################
# 13C-informed: each ASV's read counts x its mean resampled EAF under that
# treatment and timepoint. Total community: read counts.
# Taxa with no reads in this set of samples are dropped (no variance).
# Taxon names get a "16S_" / "ITS_" prefix.

network_input <- function(type, treatment, timepoint, ids) {
  nodes <- nodes_of(type, treatment, timepoint)
  x_bac <- reads_16S[nodes$bac, ids, drop = FALSE]
  x_fun <- reads_ITS[nodes$fun, ids, drop = FALSE]

  if (type == "SIP") {
    water <- c(Average = "Full", Reduced = "Half")[[treatment]]
    w_bac <- eaf_16S %>% filter(Water == water, Harvest == timepoint) %>%
      select(feature_id, mean_resampled_EAF) %>% deframe()
    w_fun <- eaf_ITS %>% filter(Water == water, Harvest == timepoint) %>%
      select(feature_id, mean_resampled_EAF) %>% deframe()
    x_bac <- x_bac * w_bac[rownames(x_bac)]
    x_fun <- x_fun * w_fun[rownames(x_fun)]
  }

  rownames(x_bac) <- paste0("16S_", rownames(x_bac))
  rownames(x_fun) <- paste0("ITS_", rownames(x_fun))
  x_bac <- t(x_bac); x_fun <- t(x_fun)                       # samples x taxa
  list(bac = x_bac[, colSums(x_bac) > 0, drop = FALSE],
       fun = x_fun[, colSums(x_fun) > 0, drop = FALSE])
}


###############################################################################
# STEP 5. One SPIEC-EASI network, saved as an .rds file
###############################################################################
# Meinshausen-Buhlmann neighbourhood selection, 100 lambda values
# (lambda.min.ratio 0.01), StARS with 100 subsamples (threshold 0.05).
# Edge signs from the "maxabs" symmetrization of the coefficients.
# Saved: nodes, n_samples, StARS stability, and the edge list (a, b, weight).
# suppressWarnings() hides only SpiecEasi's "mixed classes" warning, which
# R >= 4 matrices trigger and which does not affect the result.

build_network <- function(type, treatment, timepoint, ids, file) {
  x  <- network_input(type, treatment, timepoint, ids)
  se <- suppressWarnings(
    spiec.easi(list(x$bac, x$fun), method = "mb", nlambda = 100,
               lambda.min.ratio = 1e-2,
               pulsar.params = list(rep.num = STARS_REP, seed = SEED)))
  taxa <- c(colnames(x$bac), colnames(x$fun))
  beta <- as.matrix(symBeta(getOptBeta(se), mode = "maxabs"))
  dimnames(beta) <- list(taxa, taxa)
  g  <- graph_from_adjacency_matrix(beta, mode = "undirected", weighted = TRUE, diag = FALSE)
  el <- as_edgelist(g)
  saveRDS(list(nodes = taxa, n_samples = length(ids), stability = getStability(se),
               edges = tibble(a = el[, 1], b = el[, 2], weight = E(g)$weight)),
          file)
}


###############################################################################
# STEP 6. List of all networks
###############################################################################
# File names as in the Zenodo archive:
#   full/      SIP_T1_Reduced_full.rds
#   subsets/   SIP_T1_Reduced_drop_<sample>+<sample>.rds  (the 2 samples left out)
#   stability/ SIP_T1_Reduced_LOO_<sample>.rds             (the sample left out)

clean <- function(x) gsub("[^A-Za-z0-9+_-]", "", x)
network_list <- list()

for (type in c("SIP", "Total")) {
  for (timepoint in c("T0", "T1")) {
    for (treatment in c("Average", "Reduced")) {
      ids <- samples_of(treatment, timepoint)

      # Full: all samples
      network_list[[length(network_list) + 1]] <- tibble(
        type, timepoint, treatment, set = "full", ids = list(ids),
        file = sprintf("output/networks/full/%s_%s_%s_full.rds", type, timepoint, treatment))

      # Stability: each sample left out in turn
      network_list[[length(network_list) + 1]] <- tibble(
        type, timepoint, treatment, set = "stability",
        ids  = map(seq_along(ids), ~ ids[-.x]),
        file = sprintf("output/networks/stability/%s_%s_%s_LOO_%s.rds",
                       type, timepoint, treatment, clean(ids)))
    }

    # Subsets: reduced precipitation, every 10 of its 12 samples
    red     <- sort(samples_of("Reduced", timepoint))
    subsets <- combn(red, 10, simplify = FALSE)
    dropped <- map_chr(subsets, ~ paste(sort(setdiff(red, .x)), collapse = "+"))
    network_list[[length(network_list) + 1]] <- tibble(
      type, timepoint, treatment = "Reduced", set = "subsets", ids = subsets,
      file = sprintf("output/networks/subsets/%s_%s_Reduced_drop_%s.rds",
                     type, timepoint, clean(dropped)))
  }
}

network_list <- bind_rows(network_list)
count(network_list, set)          # full 8, stability 88, subsets 264


###############################################################################
# STEP 7. Build every network not built yet
###############################################################################

for (i in seq_len(nrow(network_list))) {
  r <- network_list[i, ]
  if (file.exists(r$file)) next
  cat(sprintf("[%d/%d] %s\n", i, nrow(network_list), basename(r$file)))
  build_network(r$type, r$treatment, r$timepoint, r$ids[[1]], r$file)
}


sessionInfo()
