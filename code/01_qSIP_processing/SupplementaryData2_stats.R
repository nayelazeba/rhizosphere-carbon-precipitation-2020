###############################################################################
#  SUPPLEMENTARY DATA 2 + FIGURE 3 STATISTICS
#  -------------------------------------------------------------------------
#  Generates Supplementary Data 2: full table of EAF and relative abundance
#  ratios (R) with standard errors for all bacterial ASVs present in both
#  treatments at both timepoints (T0 and T1).
#
#  Also computes summary statistics reported in the manuscript text:
#  - % ASVs with positive R_EAF at T0 and T1 (all ASVs and per phylum)
#  - % ASVs that shifted toward more positive R_EAF from T0 to T1
#
#  Run after Fig3_EAF_RA_Shifts.R — requires wide_pairs and df_both objects.
#  Or re-run the data loading sections from Fig3_EAF_RA_Shifts.R independently.
#
#  Output: ./supplementary/SupplementaryData2_EAF_RA_Ratios.csv
###############################################################################

###############################################################################
# SECTION 1: SUPPLEMENTARY DATA 2 — FULL ASV TABLE
#  Includes complete taxonomy and R values for all 117 ASVs (including those
#  with Unknown genus labels excluded from Fig 3).
###############################################################################

full_taxonomy <- as.data.frame(tax_table(ps)) %>%
  rownames_to_column("feature_id")

supp_data2 <- wide_pairs %>%
  left_join(full_taxonomy, by = c("feature_id", "Phylum")) %>%
  select(
    feature_id, Domain, Phylum, Class, Order, Family, Genus, Species,
    R_EAF_T0  = ratio_eaf_T0,
    SE_EAF_T0 = se_ratio_T0,
    R_EAF_T1  = ratio_eaf_T1,
    SE_EAF_T1 = se_ratio_T1,
    R_RA_T0   = mean_ra_ratio_T0,
    SE_RA_T0  = se_ra_ratio_T0,
    R_RA_T1   = mean_ra_ratio_T1,
    SE_RA_T1  = se_ra_ratio_T1
  ) %>%
  arrange(Phylum, Class, Order, Family, Genus)

write.csv(supp_data2,
          "./supplementary/SupplementaryData2_EAF_RA_Ratios.csv",
          row.names = FALSE)

cat("Supplementary Data 2 saved:",
    nrow(supp_data2), "ASVs,", ncol(supp_data2), "columns\n")

###############################################################################
# SECTION 2: SUMMARY STATISTICS — ALL ASVs (117 total, both treatments + times)
###############################################################################

cat("\n=== ALL ASVs (n = 117, both treatments and timepoints) ===\n")
wide_pairs %>%
  summarise(
    Total_ASVs      = n(),
    Pct_Pos_EAF_T0  = round(sum(ratio_eaf_T0 > 0, na.rm = TRUE) / n() * 100, 1),
    Pct_Pos_EAF_T1  = round(sum(ratio_eaf_T1 > 0, na.rm = TRUE) / n() * 100, 1),
    Pct_Shift_Right = round(sum(ratio_eaf_T1 > ratio_eaf_T0, na.rm = TRUE) / n() * 100, 1)
  ) %>%
  print()

###############################################################################
# SECTION 3: SUMMARY STATISTICS — TOP PHYLA ONLY (shown in Fig 3, n = 94)
###############################################################################

cat("\n=== TOP PHYLA ONLY (>= 5 ASVs, Unknown genus excluded, n = 94) ===\n")
df_both %>%
  summarise(
    Total_ASVs      = n(),
    Pct_Pos_EAF_T0  = round(sum(ratio_eaf_T0 > 0, na.rm = TRUE) / n() * 100, 1),
    Pct_Pos_EAF_T1  = round(sum(ratio_eaf_T1 > 0, na.rm = TRUE) / n() * 100, 1),
    Pct_Shift_Right = round(sum(ratio_eaf_T1 > ratio_eaf_T0, na.rm = TRUE) / n() * 100, 1)
  ) %>%
  print()

###############################################################################
# SECTION 4: SUMMARY STATISTICS — PER PHYLUM
###############################################################################

cat("\n=== BREAKDOWN BY PHYLUM ===\n")
df_both %>%
  group_by(Phylum) %>%
  summarise(
    n               = n(),
    Pct_Pos_EAF_T0  = round(sum(ratio_eaf_T0 > 0, na.rm = TRUE) / n() * 100, 1),
    Pct_Pos_EAF_T1  = round(sum(ratio_eaf_T1 > 0, na.rm = TRUE) / n() * 100, 1),
    Pct_Shift_Right = round(sum(ratio_eaf_T1 > ratio_eaf_T0, na.rm = TRUE) / n() * 100, 1),
    .groups = "drop"
  ) %>%
  print()
