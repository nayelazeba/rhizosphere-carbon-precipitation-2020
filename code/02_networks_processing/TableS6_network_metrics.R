###############################################################################
# Table S6: co-occurrence network metrics under average and reduced
#           precipitation
#
# Average precipitation : network from all 10 samples, with the range across
#                         its 10 stability networks (each sample left out)
# Reduced, subsampled   : median and range of the 66 networks built from all
#                         combinations of 10 of its 12 samples
# Reduced, all samples  : network from all 12 samples
# A difference is robust (* in Table S6) when >= 90% of the 66 reduced
# networks are on the same side of the average network AND their median lies
# outside the range of the average stability networks.
#
# Also produces (Step 7):
#   - Results 3.3: the Apr 13 reduced 13C network had 36% more nodes and 48%
#     higher average degree than the other 13C networks, and higher modularity
#     relative to random (1.75 vs 1.53-1.60); bacterial-fungal observed /
#     expected 0.94 vs 0.75 on Apr 13
#   - Results 3.3: total-community networks had 4-121% higher average degree
#     than the 13C networks
#
# Inputs:  data/networks/full/       8 networks, all samples
#          data/networks/subsets/    264 reduced networks, 10 of 12 samples
#          data/networks/stability/  88 leave-one-out networks
#          (built by networks_build.R; the published networks are on Zenodo)
#          data/ps.cki.L4.16S.051325 (sample IDs and groups)
#          data/sample_df.csv        (SIP fraction IDs, removed)
# Outputs: figures/tableS6_network_metrics.csv
#          figures/tableS6_network_metrics_all_networks.csv
#
# Clustering and modularity are compared with 100 random networks each, so
# they depend on the random-number sequence. Step 4 computes them in the same
# order as the original analysis, which reproduces the published values.
#
###############################################################################

library(tidyverse)   
library(phyloseq)    # sample IDs
library(igraph)      # network metrics

SEED   <- 123
N_RAND <- 100        # random networks per observed network

dir.create("figures", showWarnings = FALSE)


###############################################################################
# STEP 1. Samples of each treatment x timepoint
###############################################################################
# Needed to name the subset and stability network files.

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
# STEP 2. Network files, in the order of the original analysis
###############################################################################
# 1. comparison networks: per type x timepoint, the average network from all
#    samples, then the 66 reduced subsets (combn order)
# 2. stability networks: per type x timepoint x treatment, each sample left
#    out in turn

comparison_networks <- list()
for (type in c("SIP", "Total")) {
  for (timepoint in c("T0", "T1")) {
    red     <- sort(samples_of("Reduced", timepoint))
    subsets <- combn(red, 10, simplify = FALSE)
    dropped <- map_chr(subsets, ~ paste(sort(setdiff(red, .x)), collapse = "+"))
    comparison_networks[[length(comparison_networks) + 1]] <- tibble(
      type, timepoint, treatment = "Average", set = "compare",
      file = sprintf("data/networks/full/%s_%s_Average_full.rds", type, timepoint))
    comparison_networks[[length(comparison_networks) + 1]] <- tibble(
      type, timepoint, treatment = "Reduced", set = "compare",
      file = sprintf("data/networks/subsets/%s_%s_Reduced_drop_%s.rds", type, timepoint, clean(dropped)))
  }
}

stability_networks <- list()
for (type in c("SIP", "Total")) {
  for (timepoint in c("T0", "T1")) {
    for (treatment in c("Average", "Reduced")) {
      ids <- samples_of(treatment, timepoint)
      stability_networks[[length(stability_networks) + 1]] <- tibble(
        type, timepoint, treatment, set = "stability",
        file = sprintf("data/networks/stability/%s_%s_%s_LOO_%s.rds",
                       type, timepoint, treatment, clean(ids)))
    }
  }
}

networks <- bind_rows(comparison_networks, stability_networks)
count(networks, set, treatment)    # compare: 4 average + 264 reduced; stability: 40 + 48
all(file.exists(networks$file))    # TRUE


###############################################################################
# STEP 3. Metrics of one network
###############################################################################
# edges, % positive edges, average degree (2 x edges / nodes)
# bacterial-fungal observed / expected = % of edges that are bacterial-fungal
#   / % of all possible node pairs that are bacterial-fungal
# clustering (global transitivity) and modularity (fast-greedy, absolute
#   edge weights), each divided by the mean of 100 random networks with the
#   same numbers of nodes and edges (Erdos-Renyi)

kingdom_of <- function(x) ifelse(startsWith(x, "16S_"), "Bacteria", "Fungi")

network_metrics <- function(file) {
  net   <- readRDS(file)
  e     <- net$edges
  n     <- length(net$nodes)
  n_bac <- sum(kingdom_of(net$nodes) == "Bacteria")
  n_fun <- n - n_bac
  pairs <- n * (n - 1) / 2

  g <- graph_from_data_frame(e, directed = FALSE, vertices = tibble(name = net$nodes))
  g_abs <- g; E(g_abs)$weight <- abs(E(g_abs)$weight)
  clustering <- transitivity(g, type = "global")
  modularity <- modularity(cluster_fast_greedy(g_abs))

  random <- replicate(N_RAND, {
    g_rand <- sample_gnm(vcount(g), ecount(g))
    c(transitivity(g_rand, type = "global"), modularity(cluster_fast_greedy(g_rand)))
  })

  pct_bf <- 100 * mean(kingdom_of(e$a) != kingdom_of(e$b))
  tibble(n_samples = net$n_samples, nodes = n, bac = n_bac, fun = n_fun,
         edges                = nrow(e),
         pct_positive         = 100 * mean(e$weight > 0),
         bf_obs_exp           = pct_bf / (100 * n_bac * n_fun / pairs),
         clustering_vs_random = clustering / mean(random[1, ], na.rm = TRUE),
         mean_degree          = 2 * nrow(e) / n,
         modularity_vs_random = modularity / mean(random[2, ], na.rm = TRUE))
}


###############################################################################
# STEP 4. Metrics of every network
###############################################################################
# Comparison and stability networks in one seeded sequence (as originally run),
# then the four reduced networks from all samples.

set.seed(SEED)
metrics <- networks %>%
  mutate(m = map(file, network_metrics)) %>%
  unnest(m)

set.seed(SEED)
reduced_all <- tibble(type      = c("SIP", "SIP", "Total", "Total"),
                      timepoint = c("T0", "T1", "T0", "T1"),
                      treatment = "Reduced", set = "all samples") %>%
  mutate(file = sprintf("data/networks/full/%s_%s_Reduced_full.rds", type, timepoint),
         m = map(file, network_metrics)) %>%
  unnest(m)

all_metrics <- bind_rows(metrics, reduced_all)
write.csv(select(all_metrics, -file), "figures/tableS6_network_metrics_all_networks.csv",
          row.names = FALSE)


###############################################################################
# STEP 5. Treatment comparison and robustness
###############################################################################

METRICS <- c("pct_positive", "bf_obs_exp", "clustering_vs_random",
             "mean_degree", "modularity_vs_random")

comparison <- all_metrics %>%
  pivot_longer(all_of(METRICS), names_to = "metric") %>%
  group_by(type, timepoint, metric) %>%
  summarise(average        = value[treatment == "Average" & set == "compare"],
            avg_stab_min   = min(value[treatment == "Average" & set == "stability"]),
            avg_stab_max   = max(value[treatment == "Average" & set == "stability"]),
            reduced_median = median(value[treatment == "Reduced" & set == "compare"]),
            reduced_min    = min(value[treatment == "Reduced" & set == "compare"]),
            reduced_max    = max(value[treatment == "Reduced" & set == "compare"]),
            reduced_all    = value[treatment == "Reduced" & set == "all samples"],
            pct_higher     = 100 * mean(value[treatment == "Reduced" & set == "compare"] > average),
            pct_lower      = 100 * mean(value[treatment == "Reduced" & set == "compare"] < average),
            .groups = "drop") %>%
  mutate(consistent        = pct_higher >= 90 | pct_lower >= 90,
         outside_avg_range = reduced_median > avg_stab_max | reduced_median < avg_stab_min,
         robust            = consistent & outside_avg_range)

print(comparison %>% mutate(across(where(is.double), ~ round(.x, 3))), n = Inf, width = Inf)


###############################################################################
# STEP 6. Table S6 as printed
###############################################################################

digits <- c(pct_positive = 1, bf_obs_exp = 2, clustering_vs_random = 1,
            mean_degree = 1, modularity_vs_random = 2)
f <- function(x, metric) mapply(function(value, d) formatC(value, format = "f", digits = d),
                                 x, digits[metric])

table_S6 <- comparison %>%
  mutate(`Average`              = sprintf("%s (%s-%s)", f(average, metric),
                                          f(avg_stab_min, metric), f(avg_stab_max, metric)),
         `Reduced, subsampled`  = sprintf("%s (%s-%s)%s", f(reduced_median, metric),
                                          f(reduced_min, metric), f(reduced_max, metric),
                                          ifelse(robust, "*", "")),
         `Reduced, all samples` = f(reduced_all, metric)) %>%
  select(type, timepoint, metric, `Average`, `Reduced, subsampled`, `Reduced, all samples`) %>%
  pivot_longer(c(`Average`, `Reduced, subsampled`, `Reduced, all samples`),
               names_to = "treatment") %>%
  pivot_wider(names_from = metric, values_from = value) %>%
  select(type, timepoint, treatment, all_of(METRICS))

print(table_S6, n = Inf, width = Inf)
write.csv(table_S6, "figures/tableS6_network_metrics.csv", row.names = FALSE)


###############################################################################
# STEP 7. Numbers in the Results (networks from all samples)
###############################################################################

all_samples <- all_metrics %>%
  filter((treatment == "Average" & set == "compare") | set == "all samples") %>%
  select(type, timepoint, treatment, nodes, edges, mean_degree,
         bf_obs_exp, modularity_vs_random)
print(all_samples, width = Inf)

# 13C networks: Apr 13 reduced vs the largest of the other three
sip       <- filter(all_samples, type == "SIP")
sip_red13 <- filter(sip, timepoint == "T1", treatment == "Reduced")
sip_other <- filter(sip, !(timepoint == "T1" & treatment == "Reduced"))
100 * (sip_red13$nodes       / max(sip_other$nodes)       - 1)   # % more nodes (36)
100 * (sip_red13$mean_degree / max(sip_other$mean_degree) - 1)   # % higher degree (48)
range(sip_other$modularity_vs_random)                            # 1.53-1.60 (vs 1.75)

# Total-community vs 13C networks: % higher average degree (4-121)
all_samples %>%
  select(type, timepoint, treatment, mean_degree) %>%
  pivot_wider(names_from = type, values_from = mean_degree) %>%
  mutate(pct_higher_total = 100 * (Total / SIP - 1))


sessionInfo()
