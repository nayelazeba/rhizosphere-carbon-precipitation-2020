###############################################################################
#  FIGURE 4 + TABLE 1: Network Analysis, Topology, and Visualization
#  -------------------------------------------------------------------------
#  Reads saved SpiecEasi and phyloseq objects, builds igraph networks,
#  computes node roles and topology statistics, and produces network plots.
#
#  Figure 4 panels:
#    T0H, T0F, T1F — step3_plot_standard()  (clean network, no labels)
#    T1H            — step5_plot_keystones() (keystone-highlighted with numbers)
#
#  Table 1 source:
#    step4_save_summary_stats() writes summary_stats_{label}.txt for each
#    treatment. Numbers are manually transferred to the manuscript table.
#
#  Run as a template: set `label`, `harvest_val`, `water_val` at the bottom
#  and re-run for each treatment. Outputs go to ./results/networks/{label}/.
#
#  Inputs:  ./data/networks/ps_{label}
#           ./data/networks/network_{label}.rds
#  Outputs: ./results/networks/{label}/
#             Network_{label}_Clean.svg           (Fig 4, step3)
#             Network_{label}_Keystones_Clean.svg  (Fig 4 T1H only, step5)
#             keystones_detailed_{label}.csv
#             edge_list_{label}.csv
#             summary_stats_{label}.txt            (Table 1 source)
#             degree_dist_{label}.pdf/.svg         (diagnostic only)
#             power_law_stats_{label}.txt          (diagnostic only)
#
#  DATA FILES: Download network RDS files from Zenodo [DOI] and place in
#  ./data/networks/. See README.md for full instructions.
###############################################################################

library(phyloseq)
library(tidyverse)
library(SpiecEasi)
library(igraph)

###############################################################################
# SECTION 1: GLOBAL VISUAL CONSTANTS
#  Shared across all four network plots for visual consistency.
###############################################################################

col_bac <- "#377EB8"  # Blue — bacterial (16S) nodes
col_fun <- "#4DAF4A"  # Green — fungal (ITS) nodes

col_pos   <- "gray30"   # Positive edge color
col_neg   <- "#D55E00"  # Negative edge color (orange-red)

width_int <- 3.0   # Inter-kingdom edges (thick)
width_neg <- 1.0   # Intra-kingdom negative edges
width_std <- 0.4   # Intra-kingdom positive edges (thin)

base_size <- 1     # Node size base
size_inc  <- 0.7   # Node size increment per degree unit

###############################################################################
# SECTION 2: STEP 1 — BUILD NETWORK
#  Extracts SpiecEasi edge weights, builds igraph object, computes node metrics
#  (degree, betweenness, inter-kingdom links), assigns roles, and saves
#  keystones_detailed_{label}.csv and edge_list_{label}.csv.
#
#  Node roles assigned at 90th percentile thresholds:
#    Broker-Hub: betweenness >= 90th AND degree >= 90th
#    Broker:     betweenness >= 90th only
#    Hub:        degree >= 90th only
#    Peripheral: neither
#
#  Cross-Kingdom Connector: > 50% inter-kingdom links AND degree >= 5
#  (degree >= 5 threshold excludes peripheral nodes with few connections)
#
#  Betweenness uses unweighted paths (weights = NA): SpiecEasi edge weights
#  are association strengths, not distances, and are not appropriate for
#  shortest-path calculations.
###############################################################################

step1_build_network <- function(se_object, ps_object, out_dir, net_label) {

  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  cat("--- STEP 1: Building Network for", net_label, "---\n")

  # Extract edge weights — maxabs symmetrization assigns the maximum absolute
  # value across both directions of each edge pair
  se_weights <- symBeta(getOptBeta(se_object), mode = "maxabs")
  adj_matrix <- as.matrix(se_weights)
  rownames(adj_matrix) <- taxa_names(ps_object)
  colnames(adj_matrix) <- taxa_names(ps_object)

  g <- graph_from_adjacency_matrix(adj_matrix, mode = "undirected",
                                   weighted = TRUE, diag = FALSE)

  V(g)$name <- taxa_names(ps_object)
  V(g)$type <- ifelse(grepl("^16S_", V(g)$name), "16S", "ITS")
  E(g)$sign <- ifelse(E(g)$weight > 0, "Positive", "Negative")

  # Node metrics computed as plain numeric vectors before assigning to igraph
  # to avoid type coercion issues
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

  # Build keystone table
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

  # Role assignment at 90th percentile thresholds
  bet_cutoff <- quantile(keystone_merged$Betweenness, 0.90, na.rm = TRUE)
  deg_cutoff <- quantile(keystone_merged$Degree,      0.90, na.rm = TRUE)

  keystone_merged$Role <- case_when(
    keystone_merged$Betweenness >= bet_cutoff &
      keystone_merged$Degree >= deg_cutoff ~ "Broker-Hub",
    keystone_merged$Betweenness >= bet_cutoff ~ "Broker",
    keystone_merged$Degree >= deg_cutoff      ~ "Hub",
    TRUE                                      ~ "Peripheral"
  )

  # Cross-Kingdom Connector: conservative degree >= 5 cutoff
  keystone_merged$Cross_Connector <- ifelse(
    keystone_merged$Pct_Inter_Kingdom > 50 & keystone_merged$Degree >= 5,
    "Yes", "No"
  )

  # Flag ASVs qualifying as both Broker-Hub and Cross-Kingdom Connector
  # Primary classification remains Broker-Hub; overlap flagged in Dual_Role
  overlap_asvs <- keystone_merged %>%
    filter(Role == "Broker-Hub" & Cross_Connector == "Yes") %>%
    pull(ASV)

  if (length(overlap_asvs) > 0) {
    message(net_label, ": ", length(overlap_asvs),
            " taxa qualify as both Broker-Hub and Cross-Kingdom Connector.")
    message("  Classified as Broker-Hub; flagged in Dual_Role column.")
  } else {
    message(net_label, ": No overlap between Broker-Hubs and Cross-Kingdom Connectors.")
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
  message("  Broker-Hubs:                         ", sum(keystone_merged$Role == "Broker-Hub"))
  message("  Brokers:                             ", sum(keystone_merged$Role == "Broker"))
  message("  Hubs:                                ", sum(keystone_merged$Role == "Hub"))
  message("  Cross-Kingdom Connectors (deg >= 5): ", sum(keystone_merged$Cross_Connector == "Yes"))
  message("  Dual-role (Broker-Hub + Connector):  ", length(overlap_asvs))

  # Edge list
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
#  Saves degree distribution plots and power-law fit statistics.
#  Not included in the manuscript.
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
# SECTION 4: STEP 3 — STANDARD NETWORK PLOT (Fig 4: T0H, T0F, T1F)
#  Clean network visualization with no keystone labels.
###############################################################################

step3_plot_standard <- function(g, out_dir, net_label) {
  cat("--- STEP 3: Standard network plot for", net_label, "---\n")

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
# SECTION 5: STEP 4 — SUMMARY STATISTICS (Table 1 source)
#  Writes summary_stats_{label}.txt. Numbers are manually copied to Table 1.
###############################################################################

step4_save_summary_stats <- function(g, out_dir, net_label) {
  cat("--- STEP 4: Summary statistics for", net_label, "---\n")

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

  # --- Table S8 (T1H only) ---
  # Aggregates breakdown into the format used in Supplementary Table S8:
  # one row per interaction category, with total edge count, % of total
  # network, and % negative edges within each category.
  if (net_label == "T1H") {
    table_s8 <- breakdown %>%
      group_by(Category) %>%
      summarise(
        Edge_count       = sum(Count),
        Pct_total_network = round(100 * sum(Count) / num_edges, 1),
        Pct_negative     = round(
          100 * Count[Sign == "Negative"] / sum(Count), 1),
        .groups = "drop"
      ) %>%
      bind_rows(
        tibble(
          Category          = "Total",
          Edge_count        = num_edges,
          Pct_total_network = 100,
          Pct_negative      = round(100 * neg_edges / num_edges, 1)
        )
      ) %>%
      # Reorder rows to match manuscript table order
      mutate(Category = factor(Category,
               levels = c("16S-16S", "ITS-ITS", "16S-ITS", "Total"))) %>%
      arrange(Category)

    s8_file <- file.path(out_dir, "TableS8_T1H_network_breakdown.csv")
    write.csv(table_s8, s8_file, row.names = FALSE)
    cat("   -> Saved TableS8_T1H_network_breakdown.csv\n")

    cat("\n--- Table S8 preview ---\n")
    print(as.data.frame(table_s8), row.names = FALSE)
  }
}

###############################################################################
# SECTION 6: STEP 5 — KEYSTONE NETWORK PLOT (Fig 4: T1H only)
#  Highlights top Broker-Hubs (black border) and Cross-Kingdom Connectors
#  (cyan border) with numbered labels. Numbers keyed to printed taxon table.
###############################################################################

step5_plot_keystones <- function(g, out_dir, net_label, keystone_csv_path,
                                 n_top_brokers = 5, n_top_connectors = 5) {
  cat("--- STEP 5: Keystone network plot for", net_label, "---\n")

  df_keys <- read.csv(keystone_csv_path)

  top_brokers    <- df_keys %>%
    filter(Role == "Broker-Hub") %>%
    arrange(desc(Betweenness)) %>%
    head(n_top_brokers)
  top_conns      <- df_keys %>%
    filter(Cross_Connector == "Yes") %>%
    arrange(desc(Pct_Inter_Kingdom)) %>%
    head(n_top_connectors)
  highlight_asvs <- unique(c(top_brokers$ASV, top_conns$ASV))
  asv_to_num     <- setNames(seq_along(highlight_asvs), highlight_asvs)

  V(g)$size        <- base_size + (as.numeric(igraph::degree(g)) * size_inc)
  V(g)$color       <- ifelse(V(g)$type == "ITS", col_fun, col_bac)
  V(g)$frame.color <- "gray80"
  V(g)$frame.width <- 0.5

  V(g)$frame.color[V(g)$name %in% top_brokers$ASV] <- "#000000"  # black
  V(g)$frame.color[V(g)$name %in% top_conns$ASV]   <- "#00FFFF"  # cyan
  V(g)$frame.width[V(g)$name %in% highlight_asvs]  <- 3.0

  V(g)$label <- NA
  nodes_to_label <- V(g)$name[V(g)$name %in% highlight_asvs]
  V(g)$label[V(g)$name %in% highlight_asvs] <- asv_to_num[nodes_to_label]
  V(g)$label.color <- "white"
  V(g)$label.font  <- 2
  V(g)$label.cex   <- 1.4

  el      <- as_edgelist(g)
  v_types <- setNames(V(g)$type, V(g)$name)
  is_inter <- v_types[el[, 1]] != v_types[el[, 2]]
  is_pos   <- as.numeric(E(g)$weight) > 0

  E(g)$color <- ifelse(is_pos, col_pos, col_neg)
  E(g)$width <- ifelse(is_inter, width_int,
                       ifelse(!is_pos, width_neg, width_std))

  fname <- file.path(out_dir, paste0("Network_", net_label, "_Keystones_Clean.svg"))
  svg(fname, width = 10, height = 10)
  par(mar = c(0, 0, 0, 0))
  set.seed(123)
  plot(g, layout = layout_with_fr(g, weights = abs(E(g)$weight)), main = "")
  dev.off()
  cat("   -> Saved", fname, "\n")

  # Print numbered key to console for manuscript reference
  cat("\n--- KEYSTONE ID KEY ---\n")
  key_df <- data.frame(
    ID    = asv_to_num,
    Taxon = paste0(
      df_keys$Family[match(names(asv_to_num), df_keys$ASV)],
      " (", df_keys$Genus[match(names(asv_to_num), df_keys$ASV)], ")"
    )
  )
  print(key_df)
}

###############################################################################
# SECTION 7: EXECUTE — TEMPLATE
#  Set label, harvest_val, water_val, then run all steps.
#  Fig 4 panels:
#    T0H, T0F, T1F → steps 1, 2, 3, 4 (step3_plot_standard)
#    T1H            → steps 1, 2, 3, 4, 5 (step5_plot_keystones for the figure)
###############################################################################

# --- SET THESE THREE VARIABLES ---
label       <- "T1H"   # T0H | T1H | T0F | T1F
# ---------------------------------

out_path  <- file.path("./results/networks", label)
csv_file  <- file.path(out_path, paste0("keystones_detailed_", label, ".csv"))

se_obj    <- readRDS(file.path("./data/networks", paste0("network_", label, ".rds")))
ps_obj    <- readRDS(file.path("./data/networks", paste0("ps_", label)))

g_obj <- step1_build_network(se_obj, ps_obj, out_path, label)
step2_analyze_topology(g_obj, out_path, label)    # diagnostic only
step3_plot_standard(g_obj, out_path, label)
step4_save_summary_stats(g_obj, out_path, label)

# Step 5 only for T1H (keystone-highlighted version is the Fig 4 panel for T1H)
if (label == "T1H") {
  step5_plot_keystones(g_obj, out_path, label, csv_file)
}
