###############################################################################
#  SUPPLEMENTARY TABLE S13: Node and Edge Overlap Between
#  ¹³C-Rhizodeposit and Total Community Networks
#  -------------------------------------------------------------------------
#  Computes the proportion of nodes and edges shared between the
#  EAF-weighted ¹³C-rhizodeposit networks (Fig 4) and the prevalence-filtered
#  total community networks (Fig S6) for all four treatment × timepoint
#  combinations.
#
#  Column definitions (matching Table S13):
#    Node overlap (%) — shared nodes as % of ¹³C network nodes:
#                       (n_shared_nodes / n_13C_nodes) × 100
#    Edge overlap (%) — shared edges as % of ¹³C network edges:
#                       (n_shared_edges / n_13C_edges) × 100
#
#  Edges are treated as unordered pairs: Edge(A,B) == Edge(B,A).
#
#  Inputs:
#    ./data/networks/ps_{label}                          (¹³C phyloseq)
#    ./data/networks/network_{label}.rds                 (¹³C SpiecEasi)
#    ./data/networks/full_community/ps_{label}           (full community phyloseq)
#    ./data/networks/full_community/network_{label}.rds  (full community SpiecEasi)
#
#  Output:
#    ./tables/TableS13_network_overlap.csv
#
#  DATA FILES: Download network RDS files from Zenodo [DOI].
#  See README.md for full instructions.
###############################################################################

library(phyloseq)
library(tidyverse)
library(SpiecEasi)
library(igraph)

dir.create("./tables", showWarnings = FALSE)

###############################################################################
# SECTION 1: HELPER FUNCTIONS
###############################################################################

# Build igraph object from a SpiecEasi result and phyloseq object.
# Returns a named, undirected weighted graph.
build_igraph <- function(se_obj, ps_obj) {
  se_weights <- symBeta(getOptBeta(se_obj), mode = "maxabs")
  adj        <- as.matrix(se_weights)
  rownames(adj) <- taxa_names(ps_obj)
  colnames(adj) <- taxa_names(ps_obj)
  graph_from_adjacency_matrix(adj, mode = "undirected",
                               weighted = TRUE, diag = FALSE)
}

# Return edge strings as sorted "nodeA_nodeB" pairs so Edge(A,B) == Edge(B,A).
get_edge_strings <- function(g) {
  el <- as_edgelist(g)
  if (nrow(el) == 0) return(character(0))
  apply(el, 1, function(x) paste(sort(x), collapse = "_"))
}

# Compute node and edge overlap between a 13C network and a full community
# network for one treatment × timepoint. Returns a one-row data frame.
compute_overlap <- function(g_13c, g_full, treatment, timepoint) {

  nodes_13c  <- V(g_13c)$name
  nodes_full <- V(g_full)$name
  shared_nodes <- intersect(nodes_13c, nodes_full)

  edges_13c  <- get_edge_strings(g_13c)
  edges_full <- get_edge_strings(g_full)
  shared_edges <- intersect(edges_13c, edges_full)

  node_overlap_pct <- round(100 * length(shared_nodes) / length(nodes_13c), 1)
  edge_overlap_pct <- round(100 * length(shared_edges) / length(edges_13c),  1)

  cat(sprintf(
    "[%s %s] Nodes: %d shared / %d 13C (%.1f%%) | Edges: %d shared / %d 13C (%.1f%%)\n",
    treatment, timepoint,
    length(shared_nodes), length(nodes_13c), node_overlap_pct,
    length(shared_edges), length(edges_13c),  edge_overlap_pct
  ))

  data.frame(
    Treatment        = treatment,
    Timepoint        = timepoint,
    Node_overlap_pct = node_overlap_pct,
    Edge_overlap_pct = edge_overlap_pct,
    stringsAsFactors = FALSE
  )
}

###############################################################################
# SECTION 2: RUN ALL FOUR TREATMENTS
###############################################################################

treatments <- list(
  list(label = "T0H", treatment = "Reduced",   timepoint = "Mar 12"),
  list(label = "T1H", treatment = "Reduced",   timepoint = "Apr 13"),
  list(label = "T0F", treatment = "Average",   timepoint = "Mar 12"),
  list(label = "T1F", treatment = "Average",   timepoint = "Apr 13")
)

results <- lapply(treatments, function(x) {

  # Load 13C-rhizodeposit network (EAF-weighted, Fig 4)
  se_13c <- readRDS(file.path("./data/networks",
                              paste0("network_", x$label, ".rds")))
  ps_13c <- readRDS(file.path("./data/networks",
                              paste0("ps_", x$label)))

  # Load full community network (prevalence-filtered, Fig S6)
  se_full <- readRDS(file.path("./data/networks/full_community",
                               paste0("network_", x$label, ".rds")))
  ps_full <- readRDS(file.path("./data/networks/full_community",
                               paste0("ps_", x$label)))

  g_13c  <- build_igraph(se_13c,  ps_13c)
  g_full <- build_igraph(se_full, ps_full)

  compute_overlap(g_13c, g_full, x$treatment, x$timepoint)
})

###############################################################################
# SECTION 3: COMPILE AND WRITE TABLE S13
###############################################################################

table_s13 <- bind_rows(results) %>%
  rename(
    `Node overlap (%)` = Node_overlap_pct,
    `Edge overlap (%)` = Edge_overlap_pct
  ) %>%
  # Match manuscript row order: Average first (Mar 12, Apr 13), then Reduced
  mutate(Treatment = factor(Treatment, levels = c("Average", "Reduced"))) %>%
  arrange(Treatment, Timepoint)

cat("\n--- Table S13: Network Overlap ---\n")
print(table_s13, row.names = FALSE)

write.csv(table_s13, "./tables/TableS13_network_overlap.csv", row.names = FALSE)
cat("\nSaved: ./tables/TableS13_network_overlap.csv\n")
