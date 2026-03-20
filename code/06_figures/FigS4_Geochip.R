###############################################################################
#  SUPPLEMENTARY FIGURE S3: GeoChip Differential Abundance Volcano Plots
#  -------------------------------------------------------------------------
#  Identifies differentially abundant functional gene probes between reduced
#  and average precipitation treatments using limma on GeoChip 5 microarray
#  data from rhizosphere soil.
#
#  Two panels:
#    (A) Carbon-degradation genes (geneCategory = "C Cycling" /
#        subcategory1 = "Carbon Degradation"), colored by subcategory2
#    (B) Stress-response genes (geneCategory = "Stress", five subcategories),
#        colored by subcategory1
#
#  Statistical model:
#    ~ Group * Harvest (Full/Half x T0/T1), with array weights to account
#    for heteroscedasticity. Four contrasts are tested and written to CSV;
#    the figure plots the overall main effect (Half_vs_Full_main).
#
#  Probe filtering: retained if present (non-NA) in ≥ 50% of samples within
#  each precipitation treatment group.
#
#  Input files (place in ./geochip/):
#    geochip5.config20220808.rda       — GeoChip probe annotation
#    CKI.Normalized.Result.*.txt       — normalized signal intensities
#    CKI.geochip.norm.setting.*.csv    — sample metadata (skip = 38 header rows)
#
#  Outputs:
#    ./geochip/geochip_out/c_deg/
#      geochip_{contrast}_carbon_deg_results.csv   (one per contrast)
#      FigS3A_Volcano_Half_vs_Full_main.svg         (Fig S3 panel A)
#    ./geochip/geochip_out/stress/
#      geochip_{contrast}_stress_results.csv        (one per contrast)
#      FigS3B_Volcano_Half_vs_Full_main.svg         (Fig S3 panel B)
#
#  DATA FILES: Download from Zenodo [DOI] and place in ./geochip/.
#  See README.md for full instructions.
###############################################################################

suppressPackageStartupMessages({
  library(tidyverse)
  library(limma)
  library(RColorBrewer)
})

###############################################################################
# SECTION 1: SHARED INPUTS
###############################################################################

conf_rda   <- "./geochip/geochip5.config20220808.rda"
result_txt <- "./geochip/CKI.Normalized.Result.b7022ee89ac6910144438626bbdce7f5.txt"
sample_csv <- "./geochip/CKI.geochip.norm.setting.20220829.csv"

min_prop_present_grp <- 0.50   # probe must be non-NA in >= 50% of samples per group
use_array_weights    <- TRUE   # arrayWeights() to account for heteroscedasticity
use_between_array_norm <- FALSE  # quantile normalization (off; data already normalized)

###############################################################################
# SECTION 2: LOAD SHARED DATA
#  All three files are loaded once and reused for both panels.
###############################################################################

load(conf_rda)   # loads 'gc' list object with probe annotations

gc_dat  <- read.table(result_txt, header = TRUE, sep = "\t", check.names = FALSE)
trt_dat <- read.csv(sample_csv, skip = 38, header = TRUE, check.names = FALSE)

# Restrict to sample columns present in both metadata and expression table
sample_cols <- intersect(trt_dat$SampleID, colnames(gc_dat))

# Filter to microbial probes only (Bacteria, Archaea, Fungi)
lin  <- gc_dat$lineage
keep <- !is.na(lin) & (
  grepl("superkingdom:Bacteria", lin, fixed = TRUE) |
  grepl("superkingdom:Archaea",  lin, fixed = TRUE) |
  grepl("kingdom:Fungi",         lin)
)
gc_microbial <- gc_dat[keep, , drop = FALSE]
cat("Microbial probes retained:", nrow(gc_microbial), "of", nrow(gc_dat), "\n")

###############################################################################
# SECTION 3: SHARED ANALYSIS FUNCTION
#  Runs limma differential abundance for a pre-filtered probe set and returns
#  annotated results for all four contrasts.
#
#  Parameters:
#    gc_subset  — data frame of probes to test (rows = probes, must include
#                 uniqueID and annotation columns)
#    ann_col    — column used for coloring volcano points (subcategory1 or 2)
#    outdir     — directory for CSV outputs
#    suffix     — file suffix for CSVs (e.g. "carbon_deg" or "stress")
###############################################################################

run_geochip_limma <- function(gc_subset, ann_col, outdir, suffix) {

  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

  # --- Build expression matrix ---
  expr <- as.matrix(gc_subset[, sample_cols])
  storage.mode(expr) <- "numeric"
  rownames(expr)     <- gc_subset$uniqueID
  cat("\nExpression matrix:", nrow(expr), "probes x", ncol(expr), "samples\n")

  # --- Align sample metadata ---
  smeta             <- trt_dat[match(colnames(expr), trt_dat$SampleID), , drop = FALSE]
  rownames(smeta)   <- smeta$SampleID
  smeta$Group       <- factor(smeta$Group,   levels = c("Full", "Half"))
  smeta$Harvest     <- factor(smeta$Harvest, levels = c("T0",   "T1"))

  # --- Probe presence filter: >= 50% non-NA in each treatment group ---
  grp_full <- smeta$Group == "Full"
  grp_half <- smeta$Group == "Half"
  keep_probes <- rowMeans(!is.na(expr[, grp_full, drop = FALSE])) >= min_prop_present_grp &
                 rowMeans(!is.na(expr[, grp_half, drop = FALSE])) >= min_prop_present_grp
  expr      <- expr[keep_probes, , drop = FALSE]
  gc_subset <- gc_subset[keep_probes, , drop = FALSE]
  cat("Probes after presence filter:", nrow(expr), "\n")

  # --- Log2 transform ---
  expr_log <- log2(expr + 1)
  if (use_between_array_norm) {
    expr_log <- normalizeBetweenArrays(expr_log, method = "quantile")
  }

  # --- Design matrix: Group x Harvest interaction model ---
  design          <- model.matrix(~ Group * Harvest, data = smeta)
  colnames(design) <- make.names(colnames(design))

  # --- Fit with array weights ---
  if (use_array_weights) {
    aw  <- arrayWeights(expr_log, design)
    fit <- lmFit(expr_log, design, weights = aw)
  } else {
    fit <- lmFit(expr_log, design)
  }

  # --- Contrasts ---
  # Half_vs_Full_T0:   effect of water reduction at T0
  # Half_vs_Full_T1:   effect of water reduction at T1
  # Interaction:       whether water effect differs between T0 and T1
  # Half_vs_Full_main: overall main effect (simple average across harvests)
  contrast.matrix <- makeContrasts(
    Half_vs_Full_T0   = GroupHalf,
    Half_vs_Full_T1   = GroupHalf + GroupHalf.HarvestT1,
    Interaction       = GroupHalf.HarvestT1,
    Half_vs_Full_main = GroupHalf + 0.5 * GroupHalf.HarvestT1,
    levels = design
  )
  fit2 <- eBayes(contrasts.fit(fit, contrast.matrix))

  # --- Extract and annotate results for all contrasts, write CSVs ---
  ann_cols <- c("uniqueID", "gene", "species", "annotation", ann_col, "lineage")
  ann      <- gc_subset[, intersect(ann_cols, names(gc_subset)), drop = FALSE]

  results_list <- list()
  for (coef_name in colnames(contrast.matrix)) {
    res          <- topTable(fit2, coef = coef_name, number = Inf, adjust.method = "BH")
    res$uniqueID <- rownames(res)
    res_annot    <- res %>%
      left_join(ann, by = "uniqueID") %>%
      filter(!is.na(adj.P.Val)) %>%
      arrange(adj.P.Val)

    n05 <- sum(res_annot$adj.P.Val < 0.05)
    n10 <- sum(res_annot$adj.P.Val < 0.10)
    cat(sprintf("  %s: %d probes tested; FDR<0.05: %d; FDR<0.10: %d\n",
                coef_name, nrow(res_annot), n05, n10))

    write.csv(res_annot,
              file.path(outdir, paste0("geochip_", coef_name, "_", suffix, "_results.csv")),
              row.names = FALSE)
    results_list[[coef_name]] <- res_annot
  }

  invisible(list(results = results_list, ann_col = ann_col))
}

###############################################################################
# SECTION 4: VOLCANO PLOT FUNCTION
#  Produces a single volcano plot for one contrast, colored by the annotation
#  column used for that panel (subcategory2 for A, subcategory1 for B).
#
#  The figure plots -log10(FDR) on y-axis (not raw p-value) as this directly
#  shows the BH-adjusted threshold used for significance calls.
###############################################################################

make_volcano <- function(res_annot, ann_col, outdir, panel_label) {

  # Dark2 palette (8 colors) + 1 extra for panels with up to 9 categories
  n_cats  <- length(unique(res_annot[[ann_col]]))
  pal     <- c(brewer.pal(min(8, n_cats), "Dark2"),
               if (n_cats > 8) "#a6cee3" else NULL)

  volc <- res_annot %>%
    mutate(P.Value = pmax(P.Value, .Machine$double.xmin))  # floor for log scale

  x_max <- max(abs(volc$logFC), na.rm = TRUE)

  p <- ggplot(volc, aes(x = logFC, y = -log10(adj.P.Val),
                        color = .data[[ann_col]])) +
    geom_point(alpha = 0.6, size = 2) +
    scale_color_manual(values = pal, name = ann_col) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed",
               color = "black",  alpha = 0.6) +
    geom_hline(yintercept = -log10(0.10), linetype = "dashed",
               color = "gray40", alpha = 0.6) +
    geom_vline(xintercept = 0, linetype = "solid",
               color = "black",  alpha = 0.3) +
    annotate("text", x = x_max * 0.5, y = -log10(0.05) + 0.1,
             label = "FDR = 0.05", color = "black",  size = 4) +
    annotate("text", x = x_max * 0.5, y = -log10(0.10) + 0.1,
             label = "FDR = 0.10", color = "gray30", size = 4) +
    labs(
      x = expression("log"[2] * " Fold Change (Reduced vs Average)"),
      y = expression("-log"[10] * "(FDR)")
    ) +
    theme_minimal(base_size = 14) +
    theme(
      legend.position  = "right",
      axis.title       = element_text(face = "bold"),
      legend.title     = element_text(face = "bold"),
      strip.text       = element_text(size = 9, face = "bold")
    )

  fname <- file.path(outdir, paste0(panel_label, "_Volcano_Half_vs_Full_main.svg"))
  ggsave(fname, plot = p, width = 6, height = 4)
  cat("Saved:", fname, "\n")
  invisible(p)
}

###############################################################################
# SECTION 5: PANEL A — CARBON DEGRADATION GENES
#  Probes: geneCategory == "C Cycling", subcategory1 == "Carbon Degradation"
#  Colored by subcategory2 (substrate type)
###############################################################################

cat("\n====== PANEL A: Carbon Degradation ======\n")

gc_c_deg <- gc_microbial %>%
  filter(geneCategory == "C Cycling", subcategory1 == "Carbon Degradation")
cat("Carbon degradation probes before filtering:", nrow(gc_c_deg), "\n")

outdir_a <- "./geochip/geochip_out/c_deg/"
res_a    <- run_geochip_limma(gc_c_deg, ann_col = "subcategory2",
                              outdir = outdir_a, suffix = "carbon_deg")

make_volcano(res_a$results[["Half_vs_Full_main"]], ann_col = "subcategory2",
             outdir = outdir_a, panel_label = "FigS3A")

###############################################################################
# SECTION 6: PANEL B — STRESS RESPONSE GENES
#  Probes: geneCategory == "Stress", restricted to five water-stress-relevant
#  subcategories (osmotic, oxidative, oxygen limitation, envelope, general)
#  Colored by subcategory1 (stress category)
###############################################################################

cat("\n====== PANEL B: Stress Response ======\n")

water_stress_cats <- c("Osmotic stress", "Oxygen limitation", "General stress",
                       "Envelope stress", "Oxidative stress")

gc_stress <- gc_microbial %>%
  filter(geneCategory == "Stress", subcategory1 %in% water_stress_cats)
cat("Stress probes before filtering:", nrow(gc_stress), "\n")

outdir_b <- "./geochip/geochip_out/stress/"
res_b    <- run_geochip_limma(gc_stress, ann_col = "subcategory1",
                              outdir = outdir_b, suffix = "stress")

make_volcano(res_b$results[["Half_vs_Full_main"]], ann_col = "subcategory1",
             outdir = outdir_b, panel_label = "FigS3B")

cat("\n====== FigS3 complete ======\n")
cat("Panel A outputs:", outdir_a, "\n")
cat("Panel B outputs:", outdir_b, "\n")
