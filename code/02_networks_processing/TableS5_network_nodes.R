###############################################################################
# Table S5: nodes of the co-occurrence networks
#
# For each network type x timepoint x treatment: number of nodes (bacterial /
# fungal), and the share of ASVs and reads they represent in the
# unfractionated samples of that treatment and timepoint.
#
# Also produces:
#   - Methods 2.6: "EAF filtering retained 5-9% of 16S ASVs and 1.7-2.1% of
#     ITS2 ASVs, capturing 40-53% and 40-48% of total 16S and ITS reads" and
#     "This prevalence filter retained 6-9% of 16S ASVs and 4-6% of ITS2 ASVs,
#     accounting for 45-55% and 54-62% of total 16S and ITS reads" (Step 5)
#
# Node definitions are the same as in networks_build.R.
#
# Inputs:  data/ps.cki.L4.16S.051325, data/ps.cki.L4.ITS.051325 (phyloseq)
#          data/eaf_16S_corrected_taxa.rds, data/eaf_ITS.rds    (qSIP output)
#          data/sample_df.csv                                   (SIP fraction IDs)
# Outputs: figures/tableS5_network_nodes.csv
#
###############################################################################

library(tidyverse)  
library(phyloseq)   
library(qSIP2)       # loaded so readRDS() restores the qSIP output objects

dir.create("figures", showWarnings = FALSE)


###############################################################################
# STEP 1. ASV tables of the 44 unfractionated samples
###############################################################################
# 16S: bacteria only, mitochondria and chloroplasts removed. ITS2: no filter.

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

samples <- data.frame(sample_data(ps_16S)) %>%
  rownames_to_column("sample_id") %>%
  select(sample_id, Water, Harvest)

samples_of <- function(treatment, timepoint) {
  water <- c(Average = "F", Reduced = "H")[[treatment]]
  samples$sample_id[samples$Water == water & samples$Harvest == timepoint]
}


###############################################################################
# STEP 3. Nodes of each network
###############################################################################
# 13C-informed: mean resampled EAF > 0 under that treatment and timepoint.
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


###############################################################################
# STEP 4. Share of ASVs and reads that are nodes
###############################################################################
# % ASVs  = nodes / ASVs with reads in the group's samples
# % reads = mean over samples of (reads of node ASVs / all reads)

share_kept <- function(reads, ids, nodes) {
  r <- reads[, ids, drop = FALSE]
  r <- r[rowSums(r) > 0, , drop = FALSE]                 # ASVs detected in the group
  is_node <- rownames(r) %in% nodes
  c(pct_ASVs  = 100 * mean(is_node),
    pct_reads = 100 * mean(colSums(r[is_node, , drop = FALSE]) / colSums(r)))
}

table_S5 <- expand_grid(type      = c("SIP", "Total"),
                        timepoint = c("T0", "T1"),
                        treatment = c("Average", "Reduced")) %>%
  mutate(nodes_bac = NA_integer_, nodes_fun = NA_integer_,
         pct_ASVs_16S = NA_real_, pct_ASVs_ITS = NA_real_,
         pct_reads_16S = NA_real_, pct_reads_ITS = NA_real_)

for (i in seq_len(nrow(table_S5))) {
  type <- table_S5$type[i]; timepoint <- table_S5$timepoint[i]; treatment <- table_S5$treatment[i]
  ids  <- samples_of(treatment, timepoint)

  if (type == "SIP") {
    nodes_bac <- eaf_positive(eaf_16S, treatment, timepoint)
    nodes_fun <- eaf_positive(eaf_ITS, treatment, timepoint)
  } else {
    nodes_bac <- prevalent(reads_16S, ids)
    nodes_fun <- prevalent(reads_ITS, ids)
  }
  kept_16S <- share_kept(reads_16S, ids, nodes_bac)
  kept_ITS <- share_kept(reads_ITS, ids, nodes_fun)

  table_S5$nodes_bac[i]     <- length(nodes_bac)
  table_S5$nodes_fun[i]     <- length(nodes_fun)
  table_S5$pct_ASVs_16S[i]  <- kept_16S[["pct_ASVs"]]
  table_S5$pct_ASVs_ITS[i]  <- kept_ITS[["pct_ASVs"]]
  table_S5$pct_reads_16S[i] <- kept_16S[["pct_reads"]]
  table_S5$pct_reads_ITS[i] <- kept_ITS[["pct_reads"]]
}


###############################################################################
# STEP 5. Table S5 and the ranges given in the Methods
###############################################################################
# Expect nodes (bacterial / fungal):
#   13C:   Mar 12 175/27, 229/30;  Apr 13 189/32, 315/36
#   Total: Mar 12 166/90, 194/64;  Apr 13 362/74, 309/62

table_S5 <- table_S5 %>%
  mutate(Nodes = sprintf("%d (%d / %d)", nodes_bac + nodes_fun, nodes_bac, nodes_fun),
         `% of ASVs (16S / ITS2)`  = sprintf("%.1f / %.1f", pct_ASVs_16S,  pct_ASVs_ITS),
         `% of reads (16S / ITS2)` = sprintf("%.1f / %.1f", pct_reads_16S, pct_reads_ITS))

print(table_S5 %>% select(type, timepoint, treatment, Nodes,
                          `% of ASVs (16S / ITS2)`, `% of reads (16S / ITS2)`),
      width = Inf)
write.csv(table_S5, "figures/tableS5_network_nodes.csv", row.names = FALSE)

# Ranges across the four treatment x timepoint groups of each network type
table_S5 %>%
  group_by(type) %>%
  summarise(across(c(pct_ASVs_16S, pct_ASVs_ITS, pct_reads_16S, pct_reads_ITS),
                   ~ sprintf("%.1f-%.1f", min(.x), max(.x)))) %>%
  print(width = Inf)


sessionInfo()
