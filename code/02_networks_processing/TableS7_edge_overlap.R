###############################################################################
# Table S7: edge overlap between 13C-informed and total-community networks
#
# For each treatment x timepoint, the 13C-informed and total-community
# networks built from all samples are compared among the taxa present in
# both (shared nodes): an edge to a taxon missing from the other network
# cannot be shared, so it is left out.
#   Jaccard = shared edges / edges in either network
# Baseline: the same overlap between each network and its own stability
# networks (each sample left out in turn), restricted to the same shared
# nodes; shown as median (minimum). A 13C-vs-total Jaccard below the baseline
# minimum means the two network types differ beyond resampling variability.
#
# Also produces:
#   - Results 3.3: total-community networks captured 68-95% of the nodes but
#     only 33-51% of the edges among these nodes in the 13C networks (Step 3)
#
# Inputs:  data/networks/full/       8 networks, all samples
#          data/networks/stability/  88 leave-one-out networks
#          (built by networks_build.R; the published networks are on Zenodo)
#          data/ps.cki.L4.16S.051325 (sample IDs and groups)
#          data/sample_df.csv        (SIP fraction IDs, removed)
# Outputs: figures/tableS7_edge_overlap.csv
#
###############################################################################

library(tidyverse)   
library(phyloseq)    

dir.create("figures", showWarnings = FALSE)


###############################################################################
# STEP 1. Samples of each treatment x timepoint (to find the stability files)
###############################################################################

fraction_ids <- read.csv("data/sample_df.csv")$SampleID
samples <- data.frame(sample_data(readRDS("data/ps.cki.L4.16S.051325"))) %>%
  rownames_to_column("sample_id") %>%
  filter(!sample_id %in% fraction_ids) %>%
  select(sample_id, Water, Harvest)

samples_of <- function(treatment, timepoint) {
  water <- c(Average = "F", Reduced = "H")[[treatment]]
  samples$sample_id[samples$Water == water & samples$Harvest == timepoint]
}
clean <- function(x) gsub("[^A-Za-z0-9+_-]", "", x)


###############################################################################
# STEP 2. Edge lists and the overlap of two edge lists
###############################################################################
# An edge is identified by its two taxa in alphabetical order ("a|b").

full_file <- function(type, timepoint, treatment)
  sprintf("data/networks/full/%s_%s_%s_full.rds", type, timepoint, treatment)

read_edges <- function(file) {
  net <- readRDS(file)
  a <- net$edges$a; b <- net$edges$b
  list(nodes = net$nodes,
       edges = tibble(a, b,
                      key  = ifelse(a < b, paste(a, b, sep = "|"), paste(b, a, sep = "|")),
                      sign = sign(net$edges$weight)))
}

edges_among <- function(net, taxa) filter(net$edges, a %in% taxa, b %in% taxa)

overlap <- function(e1, e2) {                 # e1 = reference (13C or full network)
  shared <- intersect(e1$key, e2$key)
  tibble(edges_1       = nrow(e1),
         edges_2       = nrow(e2),
         shared_edges  = length(shared),
         pct_of_1      = 100 * length(shared) / nrow(e1),
         jaccard       = length(shared) / length(union(e1$key, e2$key)),
         pct_same_sign = 100 * mean(e1$sign[match(shared, e1$key)] ==
                                      e2$sign[match(shared, e2$key)]))
}


###############################################################################
# STEP 3. 13C-informed vs total-community networks (all samples)
###############################################################################
# Expect (Table S7): shared nodes 149 / 176 / 211 / 270; Jaccard
# 0.20 / 0.19 / 0.23 / 0.34 (Mar 12 average, reduced; Apr 13 average, reduced)

groups <- expand_grid(timepoint = c("T0", "T1"), treatment = c("Average", "Reduced"))

main <- list()
for (i in seq_len(nrow(groups))) {
  timepoint <- groups$timepoint[i]; treatment <- groups$treatment[i]
  sip   <- read_edges(full_file("SIP",   timepoint, treatment))
  total <- read_edges(full_file("Total", timepoint, treatment))
  shared_nodes <- intersect(sip$nodes, total$nodes)

  n_shared <- length(shared_nodes)
  main[[i]] <- tibble(timepoint, treatment,
                      shared_nodes     = n_shared,
                      pct_of_13C_nodes = 100 * n_shared / length(sip$nodes)) %>%
    bind_cols(overlap(edges_among(sip, shared_nodes), edges_among(total, shared_nodes)))
}
main <- bind_rows(main)
print(main, width = Inf)

range(main$pct_of_13C_nodes)   # 68-95% of 13C nodes are in the total network
range(main$pct_of_1)           # 33-51% of 13C edges among them are shared


###############################################################################
# STEP 4. Baseline: each network vs its stability networks
###############################################################################
# Same shared-node set as in Step 3 (and only taxa in both networks compared).

baseline <- list()
for (type in c("SIP", "Total")) {
  for (i in seq_len(nrow(groups))) {
    timepoint <- groups$timepoint[i]; treatment <- groups$treatment[i]
    full <- read_edges(full_file(type, timepoint, treatment))
    shared_nodes <- intersect(read_edges(full_file("SIP",   timepoint, treatment))$nodes,
                              read_edges(full_file("Total", timepoint, treatment))$nodes)

    for (left_out in samples_of(treatment, timepoint)) {
      loo  <- read_edges(sprintf("data/networks/stability/%s_%s_%s_LOO_%s.rds",
                                 type, timepoint, treatment, clean(left_out)))
      keep <- intersect(intersect(full$nodes, loo$nodes), shared_nodes)
      baseline[[length(baseline) + 1]] <- tibble(type, timepoint, treatment, left_out) %>%
        bind_cols(overlap(edges_among(full, keep), edges_among(loo, keep)))
    }
  }
}
baseline <- bind_rows(baseline)

baseline_summary <- baseline %>%
  group_by(type, timepoint, treatment) %>%
  summarise(jaccard_median = median(jaccard), jaccard_min = min(jaccard), .groups = "drop")
print(baseline_summary)


###############################################################################
# STEP 5. Table S7 as printed
###############################################################################

table_S7 <- main %>%
  left_join(baseline_summary %>% filter(type == "SIP") %>%
              select(timepoint, treatment, b13C_med = jaccard_median, b13C_min = jaccard_min),
            by = c("timepoint", "treatment")) %>%
  left_join(baseline_summary %>% filter(type == "Total") %>%
              select(timepoint, treatment, bTot_med = jaccard_median, bTot_min = jaccard_min),
            by = c("timepoint", "treatment")) %>%
  transmute(timepoint, treatment,
            `Shared nodes (% of 13C nodes)`          = sprintf("%d (%.1f)", shared_nodes, pct_of_13C_nodes),
            `Edges among shared nodes, 13C / total` = sprintf("%d / %d", edges_1, edges_2),
            `Shared edges (% of 13C edges)`          = sprintf("%d (%.1f)", shared_edges, pct_of_1),
            `Jaccard, 13C vs total`                  = sprintf("%.2f", jaccard),
            `Jaccard, baseline, 13C / total`         = sprintf("%.2f (%.2f) / %.2f (%.2f)",
                                                               b13C_med, b13C_min, bTot_med, bTot_min),
            `% shared edges with the same sign`      = pct_same_sign)

print(table_S7, width = Inf)
write.csv(table_S7, "figures/tableS7_edge_overlap.csv", row.names = FALSE)


sessionInfo()
