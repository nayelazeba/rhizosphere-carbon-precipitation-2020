###############################################################################
# Figure 4: co-occurrence networks of 13C-enriched taxa
# Figure S6: co-occurrence networks of the total community
#
# Networks built from all samples of each treatment (average 10, reduced 12),
# on Mar 12 and Apr 13. Nodes: bacteria blue, fungi green; size = degree.
# Edges: grey positive, orange negative; thick = bacterial-fungal.
# In the Apr 13 reduced 13C network, the taxa with the most associations
# recovered in >= 80% of stability networks are outlined and numbered.
#
# Each panel is saved as its own SVG and PNG; the published figures were
# assembled from these panels (titles, legend and taxon key added in
# PowerPoint). A draft 2 x 2 composite of each figure is also saved.
#
# Also produces:
#   - Results 3.3: 30 of 36 fungi had >= 1 reproducible association with
#     bacteria in the Apr 13 reduced 13C network, vs 22 of 32 under average
#     precipitation; Pseudarthrobacter and Cellulomonas were the bacteria
#     with the most reproducible associations (Step 3)
#   - the taxon key listed below Fig. 4 (Step 4)
#
# Inputs:  data/networks/full/       8 networks, all samples
#          data/networks/stability/  88 leave-one-out networks
#          (built by networks_build.R; the published networks are on Zenodo)
#          data/ps.cki.L4.16S.051325, data/ps.cki.L4.ITS.051325 (taxonomy)
# Outputs: figures/Network_<SIP|Total>_<Mar12|Apr13>_<Average|Reduced>.svg/.png
#          figures/fig4_networks_13C_draft.pdf
#          figures/figS6_networks_total_draft.pdf
#          figures/fig4_taxon_key.txt
#
###############################################################################

library(tidyverse)   
library(igraph)      # network drawing
library(phyloseq)    

dir.create("figures", showWarnings = FALSE)

kingdom_of <- function(x) ifelse(startsWith(x, "16S_"), "Bacteria", "Fungi")
tag_of     <- function(x) substr(sub("^(16S|ITS)_", "", x), 1, 4)   # first 4 characters of the ASV ID


###############################################################################
# STEP 1. Networks built from all samples
###############################################################################
# Expect nodes (bacterial / fungal) and edges:
#   13C   Mar 12: 175/27, 388 (average);  229/30, 595 (reduced)
#   13C   Apr 13: 189/32, 468;            315/36, 1193
#   Total Mar 12: 166/90, 659;            194/64, 617
#   Total Apr 13: 362/74, 2047;           309/62, 1332

panels <- expand_grid(type      = c("SIP", "Total"),
                      timepoint = c("T0", "T1"),
                      treatment = c("Average", "Reduced")) %>%
  mutate(date = c(T0 = "Mar12", T1 = "Apr13")[timepoint],
         file = sprintf("data/networks/full/%s_%s_%s_full.rds", type, timepoint, treatment),
         net  = map(file, readRDS))

panels %>%
  mutate(n_samples = map_int(net, "n_samples"),
         bacteria  = map_int(net, ~ sum(kingdom_of(.x$nodes) == "Bacteria")),
         fungi     = map_int(net, ~ sum(kingdom_of(.x$nodes) == "Fungi")),
         edges     = map_int(net, ~ nrow(.x$edges))) %>%
  select(type, timepoint, treatment, n_samples, bacteria, fungi, edges)


###############################################################################
# STEP 2. Reproducible associations: edges in >= 80% of stability networks
###############################################################################
# 13C networks on Apr 13 (average: 10 stability networks; reduced: 12).
# Frequency of an edge = share of the stability networks that contain it.

edge_frequency <- function(type, timepoint, treatment) {
  files <- list.files("data/networks/stability",
                      pattern = sprintf("^%s_%s_%s_LOO_", type, timepoint, treatment),
                      full.names = TRUE)
  map_dfr(files, function(f) {
    e <- readRDS(f)$edges
    tibble(a = pmin(e$a, e$b), b = pmax(e$a, e$b))
  }) %>%
    count(a, b, name = "n_networks") %>%
    mutate(freq = n_networks / length(files))
}

stable_avg <- edge_frequency("SIP", "T1", "Average") %>% filter(freq >= 0.8)
stable_red <- edge_frequency("SIP", "T1", "Reduced") %>% filter(freq >= 0.8)


###############################################################################
# STEP 3. Taxa with the most reproducible associations (Apr 13, 13C)
###############################################################################

# Taxonomy of both markers, with "16S_" / "ITS_" prefixes
taxonomy_of <- function(path, prefix) {
  tt <- as.data.frame(as(tax_table(readRDS(path)), "matrix"))
  tt <- tt[, names(tt) != "" & !is.na(names(tt)), drop = FALSE]   # ITS has an unnamed column
  tt %>% rownames_to_column("ASV") %>% mutate(ASV = paste0(prefix, ASV)) %>%
    select(ASV, Phylum, Family, Genus)
}
taxonomy <- bind_rows(taxonomy_of("data/ps.cki.L4.16S.051325", "16S_"),
                      taxonomy_of("data/ps.cki.L4.ITS.051325", "ITS_"))

# Lowest resolved name: genus, or "Unclassified <family>"
taxon_name <- function(family, genus) {
  strip <- function(x) str_remove(x, "^[a-z]__")
  ifelse(!is.na(genus) & strip(genus) != "" &
           !grepl("uncultured|unidentified", genus, ignore.case = TRUE),
         strip(genus), paste("Unclassified", strip(family)))
}

# Reproducible associations per taxon, with bacteria and with fungi
associations_per_taxon <- function(stable) {
  bind_rows(transmute(stable, ASV = a, partner = b),
            transmute(stable, ASV = b, partner = a)) %>%
    group_by(ASV) %>%
    summarise(with_bacteria = sum(kingdom_of(partner) == "Bacteria"),
              with_fungi    = sum(kingdom_of(partner) == "Fungi"), .groups = "drop") %>%
    mutate(Kingdom = kingdom_of(ASV), tag = tag_of(ASV)) %>%
    left_join(taxonomy, by = "ASV") %>%
    mutate(Taxon = taxon_name(Family, Genus))
}
assoc_red <- associations_per_taxon(stable_red)
assoc_avg <- associations_per_taxon(stable_avg)

# Most reproducible associations with bacteria, reduced precipitation
# (Pseudarthrobacter 7, Cellulomonas 6; 8 fungi tied at 3)
assoc_red %>% filter(Kingdom == "Bacteria") %>%
  arrange(desc(with_bacteria)) %>% select(tag, Taxon, Phylum, with_bacteria, with_fungi) %>% head(5)
assoc_red %>% filter(Kingdom == "Fungi") %>%
  arrange(desc(with_bacteria)) %>% select(tag, Taxon, Phylum, with_bacteria, with_fungi) %>% head(10)

# Fungi with >= 1 reproducible association with bacteria
# (reduced 30 of 36; average 22 of 32)
n_fungi <- function(type, timepoint, treatment) {
  nodes <- panels$net[[which(panels$type == type & panels$timepoint == timepoint &
                               panels$treatment == treatment)]]$nodes
  sum(kingdom_of(nodes) == "Fungi")
}
c(reduced = sum(assoc_red$Kingdom == "Fungi" & assoc_red$with_bacteria > 0),
  of      = n_fungi("SIP", "T1", "Reduced"))
c(average = sum(assoc_avg$Kingdom == "Fungi" & assoc_avg$with_bacteria > 0),
  of      = n_fungi("SIP", "T1", "Average"))


###############################################################################
# STEP 4. Marked taxa and the key below Fig. 4
###############################################################################
# The 2 bacteria and 8 fungi from Step 3, numbered 1-10 in this order.

marked_tags <- c("7ff3", "d892",                    # Pseudarthrobacter, Cellulomonas
                 "342d", "d6ff", "58df", "e69d",    # Aspergillus, Fusarium, Hormonema, Humicola
                 "0806", "267d", "469f", "b3c0")    # Preussia, Purpureocillium, Stromatinia,
                                                    # Ascomycota incertae sedis
marked <- assoc_red %>%
  filter(tag %in% marked_tags) %>%
  mutate(number = match(tag, marked_tags)) %>%
  arrange(number)
nrow(marked)   # 10

key <- sprintf("%d  %s: %s [%s]  (reproducible associations: %d with bacteria, %d with fungi)",
               marked$number, ifelse(marked$Kingdom == "Bacteria", "Bac", "Fun"),
               marked$Taxon, marked$tag, marked$with_bacteria, marked$with_fungi)
writeLines(key)
writeLines(key, "figures/fig4_taxon_key.txt")


###############################################################################
# STEP 5. Drawing settings (as in the published figures)
###############################################################################
# Nodes: bacteria #377EB8, fungi #4DAF4A, size = 1 + 0.7 x degree, grey frame
# Edges: positive gray30, negative #D55E00; width 3.0 bacterial-fungal,
#        1.0 within-kingdom negative, 0.4 within-kingdom positive
# Layout: Fruchterman-Reingold, weights = |edge weight|, seed 123
# Marked taxa (Fig. 4D only): black frame, white bold number

styled_network <- function(type, timepoint, treatment) {
  net <- panels$net[[which(panels$type == type & panels$timepoint == timepoint &
                             panels$treatment == treatment)]]
  g <- graph_from_data_frame(net$edges, directed = FALSE, vertices = tibble(name = net$nodes))

  is_fungus <- kingdom_of(V(g)$name) == "Fungi"
  V(g)$size        <- 1 + 0.7 * degree(g)
  V(g)$color       <- ifelse(is_fungus, "#4DAF4A", "#377EB8")
  V(g)$frame.color <- "gray80"
  V(g)$frame.width <- 0.5
  V(g)$label       <- NA

  el <- as_edgelist(g)
  is_bf       <- kingdom_of(el[, 1]) != kingdom_of(el[, 2])
  is_positive <- E(g)$weight > 0
  E(g)$color <- ifelse(is_positive, "gray30", "#D55E00")
  E(g)$width <- ifelse(is_bf, 3.0, ifelse(is_positive, 0.4, 1.0))

  if (type == "SIP" && timepoint == "T1" && treatment == "Reduced") {
    hit <- match(marked$ASV, V(g)$name)
    V(g)$frame.color[hit] <- "#000000"
    V(g)$frame.width[hit] <- 3.0
    V(g)$size[hit]        <- pmax(V(g)$size[hit], 8)    # room for the number
    V(g)$label[hit]       <- marked$number
    V(g)$label.color <- "white"; V(g)$label.font <- 2; V(g)$label.cex <- 1.4
  }
  g
}

draw_network <- function(g) {
  set.seed(123)
  plot(g, layout = layout_with_fr(g, weights = abs(E(g)$weight)), main = "")
}


###############################################################################
# STEP 6. One file per panel
###############################################################################

for (i in seq_len(nrow(panels))) {
  g    <- styled_network(panels$type[i], panels$timepoint[i], panels$treatment[i])
  stem <- sprintf("figures/Network_%s_%s_%s", panels$type[i], panels$date[i], panels$treatment[i])

  svg(paste0(stem, ".svg"), width = 10, height = 10)
  par(mar = c(0, 0, 0, 0)); draw_network(g); dev.off()

  png(paste0(stem, ".png"), width = 10, height = 10, units = "in", res = 300)
  par(mar = c(0, 0, 0, 0)); draw_network(g); dev.off()
}


###############################################################################
# STEP 7. Draft 2 x 2 composites (Fig. 4: 13C; Fig. S6: total community)
###############################################################################

for (type in c("SIP", "Total")) {
  out <- ifelse(type == "SIP", "figures/fig4_networks_13C_draft.pdf",
                "figures/figS6_networks_total_draft.pdf")
  pdf(out, width = 12, height = 13.5)
  layout(matrix(c(1, 1, 2, 3, 4, 5), ncol = 2, byrow = TRUE), heights = c(0.12, 1, 1))

  # Legend row
  par(mar = c(0, 0, 0, 0)); plot.new()
  legend("left", legend = c("Bacteria (16S)", "Fungi (ITS)"), pch = 21,
         pt.bg = c("#377EB8", "#4DAF4A"), col = "gray80", pt.cex = 2.2, bty = "n", cex = 1.3)
  legend("center", legend = c("Bacterial-fungal", "Positive", "Negative"),
         col = c("black", "gray30", "#D55E00"), lwd = c(3.0, 0.4, 1.0) * 1.5, bty = "n", cex = 1.3)
  if (type == "SIP")
    legend("right", legend = "Most connected taxa", pch = 21, pt.bg = "white", col = "black",
           pt.lwd = 3, pt.cex = 2.2, bty = "n", cex = 1.3)

  # Panels A-D: Mar 12 average, Mar 12 reduced, Apr 13 average, Apr 13 reduced
  panel_letter <- c("A.", "B.", "C.", "D."); k <- 0
  for (timepoint in c("T0", "T1")) {
    for (treatment in c("Average", "Reduced")) {
      k <- k + 1
      par(mar = c(0.5, 0.5, 4, 0.5))
      draw_network(styled_network(type, timepoint, treatment))
      title(sprintf("%s  %s precipitation\n(%s)", panel_letter[k], treatment,
                    c(T0 = "Mar 12", T1 = "Apr 13")[[timepoint]]),
            cex.main = 1.6, line = 0.5)
    }
  }
  dev.off()
}


sessionInfo()
