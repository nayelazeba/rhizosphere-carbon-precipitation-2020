###############################################################################
#  SUPPLEMENTARY FIGURE S5 + SUPPLEMENTARY TABLE S11:
#  Full Community Network Analysis and Visualization
#  -------------------------------------------------------------------------
#  Reads saved SpiecEasi and phyloseq objects for full community networks,
#  builds igraph networks, computes node roles and topology statistics,
#  and produces network plots for all four treatment x timepoint combinations.
#
#  All four panels (T0H, T0F, T1H, T1F) use step3_plot_standard()
#  (clean network, no keystone labels).
#
#  Supplementary Table S11 source:
#    step4_save_summary_stats() writes summary_stats_{label}.txt for each
#    treatment. Numbers are manually transferred to the manuscript table.
#
#  Differences from EAF activity-weighted networks (Fig. 4):
#    - Input: prevalence-filtered full community (no EAF weighting)
#    - nlambda = 100 during construction (vs 50 for EAF networks)
#    - Cross_Connector threshold: degree >= 5 (consistent with Fig. 4)
#    - No keystone label plot for any treatment
#
#  Run as a template: set `label` at the bottom and re-run for each treatment.
#
#  Inputs:  ./data/networks/full_community/ps_{label}
#           ./data/networks/full_community/network_{label}.rds
#  Outputs: ./results/networks/full_community/{label}/
#             Network_{label}_Clean.svg          (Fig. S5)
#             keystones_detailed_{label}.csv
#             edge_list_{label}.csv
#             summary_stats_{label}.txt          (Table S11 source)
#             degree_dist_{label}.pdf/.svg       (diagnostic only)
#             power_law_stats_{label}.txt        (diagnostic only)
#
#  DATA FILES: Download network RDS files from Zenodo [DOI] and place in
#  ./data/networks/full_community/. See README.md for full instructions.
###############################################################################

library(phyloseq)
library(tidyverse)
library(SpiecEasi)
library(igraph)

###############################################################################
# SECTION 1: GLOBAL VISUAL CONSTANTS
#  Shared across all four network plots for visual consistency.
#  Note: size_inc = 0.5 here vs 0.7 in EAF networks — full community networks
#  have more nodes and a smaller increment avoids overly large high-degree nodes.
###############################################################################

col_bac <- "#377EB8"  # Blue  — bacterial (16S) nodes
col_fun <- "#4DAF4A"  # Green — fungal (ITS) nodes

col_pos   <- "gray30"   # Positive edge color
col_neg   <- "#D55E00"  # Negative edge color

width_int <- 3.0   # Inter-domain edges (thick)
width_neg <- 1.0   # Intra-domain negative edges
width_std <- 0.4   # Intra-domain positive edges (thin)

base_size <- 1     # Node size base
size_inc  <- 0.5   # Node size increment per degree unit

###############################################################################
# SECTION 2: STEP 1 — BUILD NETWORK
#  Identical logic to EAF network step1_build_network() with one difference:
#  Cross_Connector threshold is degree >= 5 (consistent with Fig. 4).
###############################################################################

step1_build_network <- function(se_object, ps_object, out_dir, net_label) {

  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  cat("--- STEP 1: Building Network for", net_label, "---\n")

  se_weights <- symBeta(getOptBeta(se_object), mode = "maxabs")
  adj_matrix <- as.matrix(se_weights)
  rownames(adj_matrix) <- taxa_names(ps_object)
  colnames(adj_matrix) <- taxa_names(ps_object)

  g <- graph_from_adjacency_matrix(adj_matrix, mode = "undirected",
                                   weighted = TRUE, diag = FALSE)

  V(g)$name <- taxa_names(ps_object)
  V(g)$type <- ifelse(grepl("^16S_", V(g)$name), "16S", "ITS")
  E(g)$sign <- ifelse(E(g)$weight > 0, "Positive", "Negative")

  # Node metrics
  node_degrees     <- as.numeric(igraph::degree(g))
  node_betweenness <- as.numeric(igraph::betweenness(g, weights = NA,
                                                     normalized = TRUE))
  node_inter_links <- as.numeric(sapply(seq_len(igraph::vcount(g)), function(x) {
    nbrs <- as.integer(igraph::neighbors(g, x))
    sum(V(g)$type[nbrs] != V(g)$type[x])
  }))
  node_pct_inter <- round(100 * node_inter_links / pmax(node_degrees, 1), 1)

  V(g)$degree      <- node_degrees
  V(g)$betweenness <- node_betweenness
  V(g)$inter_links <- node_inter_links
  V(g)$pct_inter   <- node_pct_inter

  keystone_df <- data.frame(
    ASV                 = V(g)$name,
    Kingdom             = V(g)$type,
    Degree              = node_degrees,
    Betweenness         = node_betweenness,
    Inter_Kingdom_Links = node_inter_links,
    Pct_Inter_Kingdom   = node_pct_inter,
    stringsAsFactors    = FALSE
  )

  tax_df <- as.data.frame(as(tax_table(ps_object), "matrix")) %>%
    rownames_to_column("ASV")

  keystone_merged <- left_join(keystone_df, tax_df, by = "ASV") %>%
    arrange(desc(Betweenness))

  bet_cutoff <- quantile(keystone_merged$Betweenness, 0.90, na.rm = TRUE)
  deg_cutoff <- quantile(keystone_merged$Degree,      0.90, na.rm = TRUE)

  keystone_merged$Role <- case_when(
    keystone_merged$Betweenness >= bet_cutoff &
      keystone_merged$Degree >= deg_cutoff ~ "Broker-Hub",
    keystone_merged$Betweenness >= bet_cutoff ~ "Broker",
    keystone_merged$Degree >= deg_cutoff      ~ "Hub",
    TRUE                                      ~ "Peripheral"
  )

  # Cross-Domain Connector: degree >= 5 and > 50% inter-domain connections
  keystone_merged$Cross_Connector <- ifelse(
    keystone_merged$Pct_Inter_Kingdom > 50 & keystone_merged$Degree >= 5,
    "Yes", "No"
  )

  overlap_asvs <- keystone_merged %>%
    filter(Role == "Broker-Hub" & Cross_Connector == "Yes") %>%
    pull(ASV)

  if (length(overlap_asvs) > 0) {
    message(net_label, ": ", length(overlap_asvs),
            " taxa qualify as both Broker-Hub and Cross-Domain Connector.")
    message("  Classified as Broker-Hub; flagged in Dual_Role column.")
  } else {
    message(net_label, ": No overlap between Broker-Hubs and Cross-Domain Connectors.")
  }

  keystone_merged$Dual_Role <- ifelse(
    keystone_merged$ASV %in% overlap_asvs,
    "Broker-Hub and Connector", NA
  )

  write.csv(keystone_merged,
            file.path(out_dir, paste0("keystones_detailed_", net_label, ".csv")),
            row.names = FALSE)
  cat("   -> Saved keystones_detailed_", net_label, ".csv\n", sep = "")

  message(net_label, " role counts:")
  message("  Broker-Hubs:                          ", sum(keystone_merged$Role == "Broker-Hub"))
  message("  Brokers:                              ", sum(keystone_merged$Role == "Broker"))
  message("  Hubs:                                 ", sum(keystone_merged$Role == "Hub"))
  message("  Cross-Domain Connectors (deg >= 5):   ", sum(keystone_merged$Cross_Connector == "Yes"))

  el      <- as_edgelist(g)
  v_types <- setNames(V(g)$type, V(g)$name)

  data.frame(
    Source  = el[, 1],
    Target  = el[, 2],
    Weight  = E(g)$weight,
    Sign    = E(g)$sign,
    SrcType = v_types[el[, 1]],
    TgtType = v_types[el[, 2]]
  ) %>%
    mutate(Category = case_when(
      SrcType == "16S" & TgtType == "16S" ~ "16S-16S",
      SrcType == "ITS" & TgtType == "ITS" ~ "ITS-ITS",
      TRUE                                ~ "16S-ITS"
    )) %>%
    write.csv(file.path(out_dir, paste0("edge_list_", net_label, ".csv")),
              row.names = FALSE)
  cat("   -> Saved edge_list_", net_label, ".csv\n", sep = "")

  return(g)
}

###############################################################################
# SECTION 3: STEP 2 — DEGREE DISTRIBUTION (DIAGNOSTIC ONLY)
###############################################################################

step2_analyze_topology <- function(g, out_dir, net_label) {
  cat("--- STEP 2: Degree distribution (diagnostic) for", net_label, "---\n")

  deg    <- degree(g)
  pl_fit <- tryCatch(fit_power_law(deg),
                     error = function(e) list(KS.p = NA, alpha = NA, KS.stat = NA))
  pl_pval <- if (!is.null(pl_fit$KS.p) && is.numeric(pl_fit$KS.p))
    round(pl_fit$KS.p, 3) else "NA"

  draw_dist <- function() {
    par(mfrow = c(1, 1))
    hist(deg, breaks = 20, col = "#56B4E9", border = "white",
         main = paste("Degree Dist:", net_label),
         xlab = "Node Degree", ylab = "Frequency", las = 1)
    lines(density(deg), col = "#D55E00", lwd = 2)
    legend("topright", legend = paste("Power Law p-val:", pl_pval),
           bty = "n", cex = 0.8)
  }

  pdf(file.path(out_dir, paste0("degree_dist_", net_label, ".pdf")),
      width = 6, height = 5)
  draw_dist(); dev.off()

  svg(file.path(out_dir, paste0("degree_dist_", net_label, ".svg")),
      width = 6, height = 5)
  draw_dist(); dev.off()

  txt_file <- file.path(out_dir, paste0("power_law_stats_", net_label, ".txt"))
  sink(txt_file)
  cat("Scale-Free Topology Check\n")
  cat("-------------------------\n")
  cat("Power Law Alpha:", round(pl_fit$alpha,   3), "\n")
  cat("KS Statistic:   ", round(pl_fit$KS.stat, 3), "\n")
  cat("p-value:        ", pl_pval,                  "\n")
  sink()
  cat("   -> Saved degree_dist and power_law_stats (diagnostic)\n")
}

###############################################################################
# SECTION 4: STEP 3 — STANDARD NETWORK PLOT (Fig. S5: all four treatments)
###############################################################################

step3_plot_standard <- function(g, out_dir, net_label) {
  cat("--- STEP 3: Standard network plot for", net_label, "(Fig. S5) ---\n")

  V(g)$size        <- base_size + (as.numeric(igraph::degree(g)) * size_inc)
  V(g)$color       <- ifelse(V(g)$type == "ITS", col_fun, col_bac)
  V(g)$frame.color <- "gray80"
  V(g)$frame.width <- 0.5
  V(g)$label       <- NA

  el      <- as_edgelist(g)
  v_types <- setNames(V(g)$type, V(g)$name)
  is_inter <- v_types[el[, 1]] != v_types[el[, 2]]
  is_pos   <- E(g)$weight > 0

  E(g)$color <- ifelse(is_pos, col_pos, col_neg)
  E(g)$width <- ifelse(is_inter, width_int,
                       ifelse(!is_pos, width_neg, width_std))

  fname <- file.path(out_dir, paste0("Network_", net_label, "_Clean.svg"))
  svg(fname, width = 10, height = 10)
  par(mar = c(0, 0, 0, 0))
  set.seed(123)
  plot(g, layout = layout_with_fr(g, weights = abs(E(g)$weight)), main = "")
  dev.off()
  cat("   -> Saved", fname, "\n")
}

###############################################################################
# SECTION 5: STEP 4 — SUMMARY STATISTICS (Table S11 source)
###############################################################################

step4_save_summary_stats <- function(g, out_dir, net_label) {
  cat("--- STEP 4: Summary statistics for", net_label, "(Table S11 source) ---\n")

  num_nodes   <- vcount(g)
  num_edges   <- ecount(g)
  pos_edges   <- sum(E(g)$weight > 0)
  neg_edges   <- sum(E(g)$weight < 0)
  n_16s       <- sum(V(g)$type == "16S")
  n_its       <- sum(V(g)$type == "ITS")
  avg_degree  <- mean(degree(g))
  avg_clust   <- transitivity(g, type = "global")
  net_density <- edge_density(g)

  g_abs <- g
  E(g_abs)$weight <- abs(E(g)$weight)
  comm      <- cluster_fast_greedy(g_abs)
  mod_score <- modularity(comm)

  el      <- as_edgelist(g)
  v_types <- setNames(V(g)$type, V(g)$name)

  breakdown <- data.frame(
    Source  = el[, 1],
    Target  = el[, 2],
    Weight  = E(g)$weight,
    Sign    = ifelse(E(g)$weight > 0, "Positive", "Negative"),
    SrcType = v_types[el[, 1]],
    TgtType = v_types[el[, 2]]
  ) %>%
    mutate(Category = case_when(
      SrcType == "16S" & TgtType == "16S" ~ "16S-16S",
      SrcType == "ITS" & TgtType == "ITS" ~ "ITS-ITS",
      TRUE                                ~ "16S-ITS"
    )) %>%
    group_by(Category, Sign) %>%
    summarise(Count = n(), .groups = "drop_last") %>%
    mutate(Pct_Within_Cat = round(100 * Count / sum(Count), 2)) %>%
    ungroup() %>%
    mutate(Pct_Global = round(100 * Count / num_edges, 2))

  txt_file <- file.path(out_dir, paste0("summary_stats_", net_label, ".txt"))
  sink(txt_file)
  cat("================================================\n")
  cat(" NETWORK SUMMARY:", net_label, "\n")
  cat("================================================\n")
  cat("Total Nodes:              ", num_nodes, "\n")
  cat("  - 16S Nodes:            ", n_16s, "\n")
  cat("  - ITS Nodes:            ", n_its, "\n\n")
  cat("Total Edges:              ", num_edges, "\n")
  cat("  - Positive:             ", pos_edges,
      "(", round(100 * pos_edges / num_edges, 1), "%)\n")
  cat("  - Negative:             ", neg_edges,
      "(", round(100 * neg_edges / num_edges, 1), "%)\n\n")
  cat("Avg Degree:               ", round(avg_degree,  3), "\n")
  cat("Network Density:          ", round(net_density, 4), "\n")
  cat("Avg Clustering Coeff:     ", round(avg_clust,   3), "\n")
  cat("Modularity (M):           ", round(mod_score,   3), "\n")
  cat("\n================================================\n")
  cat(" INTERACTION BREAKDOWN\n")
  cat(" Pct_Within_Cat = % of edges within that pair type\n")
  cat(" Pct_Global     = % of all edges in the network\n")
  cat("================================================\n")
  print(as.data.frame(breakdown), row.names = FALSE, right = FALSE)
  sink()
  cat("   -> Saved summary_stats_", net_label, ".txt\n", sep = "")
}

###############################################################################
# SECTION 6: EXECUTE — TEMPLATE
#  Set label, then run all steps. All four treatments use step3_plot_standard.
#  Re-run this block for each of: T0H, T1H, T0F, T1F
###############################################################################

# --- SET THIS VARIABLE ---
label    <- "T1F"   # T0H | T1H | T0F | T1F
# -------------------------

out_path <- file.path("./results/networks/full_community", label)
se_obj   <- readRDS(file.path("./data/networks/full_community",
                              paste0("network_", label, ".rds")))
ps_obj   <- readRDS(file.path("./data/networks/full_community",
                              paste0("ps_", label)))

g_obj <- step1_build_network(se_obj, ps_obj, out_path, label)
step2_analyze_topology(g_obj, out_path, label)    # diagnostic only
step3_plot_standard(g_obj, out_path, label)
step4_save_summary_stats(g_obj, out_path, label)
