# Reduced precipitation alters microbial availability and uptake of grassland rhizosphere carbon

Code and data for the soil water, plant growth, qSIP, microbial community composition, co-occurrence network and solute transport analyses (Figures 1A–E, 2, 3A–D, 4, 5A–D and S2–S7; Tables S3–S8; Supplementary Data 1) in:

> Zeba N, et al. Reduced precipitation alters microbial availability and uptake of grassland rhizosphere carbon. *Soil Biology and Biochemistry* (2026). https://doi.org/10.1016/j.soilbio.2026.110365

- Data archive (Zenodo): https://doi.org/10.5281/zenodo.18946493 (all versions; always resolves to the latest). The files described here are version v2, https://doi.org/10.5281/zenodo.24985432; the paper cites version v1, 10.5281/zenodo.18946494.
- Code (GitHub): https://github.com/nayelazeba/rhizosphere-carbon-precipitation-2020
- Raw sequence data (NCBI SRA): BioProject [PRJNA1435433](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1435433)

## Repository layout

```
.
├── LICENSE
├── README.md
├── code/
│   ├── 01_qSIP_processing/
│   │   ├── qSIP_16s.R                              # qSIP (16S): makes the 16S EAF tables
│   │   ├── qsip_its.R                              # qSIP (ITS2): makes the ITS EAF tables
│   │   └── qsip_filter_retention.R                 # % of ASVs and reads that were SIP-testable (Methods)
│   ├── 02_networks_processing/
│   │   ├── networks_build.R                        # builds all 360 SPIEC-EASI networks (long run)
│   │   ├── TableS5_network_nodes.R                 # Table S5: network nodes, % of ASVs and reads
│   │   ├── TableS6_network_metrics.R               # Table S6: network metrics, treatment comparison
│   │   └── TableS7_edge_overlap.R                  # Table S7: 13C vs total-community edge overlap
│   └── 04_figures/
│       ├── Fig1AB_soil_moisture.R                  # Fig. 1A-B + mixed models with AR(1) errors
│       ├── Fig1C_gwc.R                             # Fig. 1C + two-way mixed-effects ANOVA
│       ├── fig1D_shoot_biomass.R                   # Fig. 1D + two-way mixed-effects ANOVA
│       ├── Fig1E_grass_height.R                    # Fig. 1E + mixed model, per-date comparisons
│       ├── Fig2_shared_asv_enrichment.R            # Fig. 2 + paired Wilcoxon tests
│       ├── Fig3AB_community_composition.R          # Fig. 3A-B + PERMANOVA (Table S8)
│       ├── Fig3CD_plfa_biomass.R                   # Fig. 3C-D + two-way mixed-effects ANOVA
│       ├── Fig4_S6_networks.R                      # Fig. 4 and Fig. S6 + reproducible associations
│       ├── Fig5A_S7_shoot_excess13C.R              # Fig. 5A and Fig. S7 + mixed models
│       ├── Fig5B_root_excess13C.R                  # Fig. 5B + mixed model
│       ├── Fig5C_soil_excess13C.R                  # Fig. 5C + mixed model
│       ├── Fig5D_transport_ratios.R                # Fig. 5D + Welch t-tests
│       ├── FigS2_TableS3_qsip_counts.R             # Fig. S2 and Table S3
│       ├── FigS4_shared_asv_abundance.R            # Fig. S4 + Wilcoxon tests on log2 ratios
│       ├── FigS5_equal_replication.R               # Fig. S5: Fig. 2 and Fig. S4 at equal replication
│       └── TableS4_FigS3_consumer_categories.R     # Table S4, Supplementary Data 1, Fig. S3
├── data/                           # download from Zenodo (see below)
│   ├── networks/                   # unzip networks.zip here: full/, subsets/, stability/
│   ├── 250904_CAT_processed.csv
│   ├── abvgnd_irms.txt
│   ├── eaf_16S_corrected_taxa.rds
│   ├── eaf_ITS.rds
│   ├── half_equal_rep_subsets_16S.rds
│   ├── half_equal_rep_subsets_ITS.rds
│   ├── PLFA sample sheet_Sep2025.xlsx
│   ├── cki_vwc_derep.txt
│   ├── GWC_long.txt
│   ├── plant_biomass.txt
│   ├── plant_height.txt
│   ├── ps.cki.L4.16S.051325
│   ├── ps.cki.L4.ITS.051325
│   ├── rhizo_influ_soil_irms.txt
│   ├── root_irms_l4.txt
│   ├── sample_df.csv
│   └── source_df.csv
├── figures/                        # created when the scripts run
└── output/                         # created by the qSIP scripts
```

## How to run

1. Download the data files from the Zenodo record and put them in `data/`.
2. From the repository root, run:

```
Rscript code/04_figures/Fig1AB_soil_moisture.R
Rscript code/04_figures/Fig1C_gwc.R
Rscript code/04_figures/fig1D_shoot_biomass.R
Rscript code/04_figures/Fig1E_grass_height.R
Rscript code/04_figures/Fig2_shared_asv_enrichment.R
Rscript code/04_figures/Fig3AB_community_composition.R
Rscript code/04_figures/Fig3CD_plfa_biomass.R
Rscript code/04_figures/Fig5A_S7_shoot_excess13C.R
Rscript code/04_figures/Fig5B_root_excess13C.R
Rscript code/04_figures/Fig5C_soil_excess13C.R
Rscript code/04_figures/FigS2_TableS3_qsip_counts.R
Rscript code/04_figures/FigS4_shared_asv_abundance.R
Rscript code/04_figures/FigS5_equal_replication.R
Rscript code/04_figures/TableS4_FigS3_consumer_categories.R
Rscript code/01_qSIP_processing/qsip_filter_retention.R
Rscript code/02_networks_processing/TableS5_network_nodes.R
Rscript code/02_networks_processing/TableS6_network_metrics.R
Rscript code/02_networks_processing/TableS7_edge_overlap.R
Rscript code/04_figures/Fig4_S6_networks.R
Rscript code/04_figures/Fig5D_transport_ratios.R
```

The figure scripts read the qSIP output tables from `data/` (as archived on Zenodo), so they do not need the qSIP scripts to be run first. To recompute those tables:

```
Rscript code/01_qSIP_processing/qSIP_16s.R
Rscript code/01_qSIP_processing/qsip_its.R
```

Each writes its two tables to `output/` (`eaf_16S_corrected_taxa.rds` and `half_equal_rep_subsets_16S.rds`; `eaf_ITS.rds` and `half_equal_rep_subsets_ITS.rds`) and checks them against the copies in `data/`. Each runs qSIP 76 times with 1,000 bootstrap resamples and takes a while.

Each script runs on its own, from top to bottom. Figures are written to `figures/`. Statistics are printed to the console. `Fig1AB_soil_moisture.R` and `Fig5D_transport_ratios.R` share the same first five steps (reading, filtering, and making daily means of the VWC data).

## Input data

### `data/cki_vwc_derep.txt` (Fig. 1A–B, Fig. 5D)

Tab-delimited soil moisture record, Hopland Research and Extension Center, 2019–2020 growing season: volumetric water content at 0–5 cm depth, recorded every 2 hours by EC-5 probes on EM5b data loggers (Decagon Devices, Pullman, WA) in 16 plots (8 per precipitation treatment). Readings above the saturated water content (0.459 m³ m⁻³) are removed as sensor artifacts in the scripts.

| Column | Description |
|---|---|
| `TimeStamp` | Date and time of reading |
| `EpochTime` | Same time as Unix epoch seconds (not used) |
| `Plot` | Plot ID (P01–P16) |
| `Water` | Precipitation treatment: `full` (average) or `half` (reduced, 50%) |
| `Row` | Not used (all readings in a plot are averaged) |
| `VWC` | Volumetric water content (m³ m⁻³) |

The record starts in February 2018; the scripts use readings from 1 November 2019 onward.

### `data/GWC_long.txt` (Fig. 1C)

Tab-delimited gravimetric water content of root-affected soil from the labeling collars, measured by drying at 65 °C to constant weight. One row per soil sample; the first column is the sample ID.

| Column | Description |
|---|---|
| `Labeling` | ¹³CO₂ labeling campaign; this study is `L4` |
| `Plot` | Plot ID |
| `Water` | Precipitation treatment: `full` (average) or `half` (reduced, 50%) |
| `Harvest` | `T0` (12 March 2020) or `T1` (13 April 2020) |
| `Isotope` | Collar: `C12` (unlabeled) or `C13` (labeled) |
| `GWC` | Gravimetric water content (g water g⁻¹ dry soil) |

Other columns in the file are not used.

### `data/plant_biomass.txt` (Fig. 1D, Fig. S7)

Tab-delimited dry above-ground biomass per collar wedge, clipped at each harvest and dried at 65 °C to constant weight. One row per sample.

| Column | Description |
|---|---|
| `Labeling` | ¹³CO₂ labeling campaign; this study is `L4` |
| `Plot` | Plot ID |
| `Treatment` | Precipitation treatment: `F` (full, average) or `H` (half, reduced) |
| `Harvest` | `T0` (12 March 2020) or `T1` (13 April 2020) |
| `Isotope` | Collar: `C12` (unlabeled) or `C13` (labeled) |
| `Abvgnd_Biomass_wt_g` | Dry above-ground biomass (g) |

Other columns in the file are not used.

### `data/plant_height.txt` (Fig. 1E)

Tab-delimited heights of the three tallest *Avena* plants in each plot, measured on ten dates through the 2019–2020 growing season. One row per plant measurement.

| Column | Description |
|---|---|
| `Date` | Measurement date (m/d/yy) |
| `Plot` | Plot ID |
| `Treatment` | Precipitation treatment: `F` (full, average) or `H` (half, reduced) |
| `Replication` | Plant 1–3 within the plot on that date (not used) |
| `H_cm` | Plant height (cm) |

Other columns in the file are not used.

Per-date treatment comparisons are Holm-adjusted across the ten dates.

### `data/ps.cki.L4.16S.051325` and `data/ps.cki.L4.ITS.051325` (Fig. 3A–B, Figs. S3–S5)

phyloseq objects (R `.rds` format, read with `readRDS()`) holding the ASV tables, taxonomy and sample data for 16S rRNA gene (bacteria) and ITS2 (fungi) amplicons. Each contains the unfractionated DNA samples and the SIP density fractions. Raw reads are in NCBI SRA ([PRJNA1435433](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1435433)). Reads were processed in QIIME 2 v2024.5: primers trimmed with cutadapt, and quality filtering, chimera removal and ASV inference with DADA2; ASVs observed fewer than two times in fewer than two samples were removed. Taxonomy was assigned with classify-sklearn, using SILVA 138 SSURef NR99 for 16S and UNITE v10.0 (04.04.2024) for ITS2. The 16S object still contains archaea, mitochondria and chloroplasts; the scripts remove them (7,628 bacterial ASVs remain). The ITS2 object holds 4,018 fungal ASVs.

Sample data columns used: `Plot`, `Water` (`H` = reduced), `Harvest` (`T0` = 12 March, `T1` = 13 April 2020), `Isotope` (collar: `12C` or `13C`). Unfractionated samples per timepoint: average 5 ¹³C + 5 unlabeled, reduced 6 + 6.

### `data/sample_df.csv` (qSIP, 16S and ITS2; Fig. 3A–B, Figs. S4–S5)

One row per SIP density fraction (176 = 44 DNA samples × 4 pooled fractions).

| Column | Description |
|---|---|
| `SampleID` | Sequencing library ID of the fraction (sample name in the phyloseq object) |
| `Description` | Fraction ID: DNA sample ID and fraction number (`RH1_1` … `RH44_4`) |
| `Source` | DNA sample the fraction came from (`RH1` … `RH44`; matches `source_df.csv`) |
| `Fraction` | Pooled fraction, 1 (heaviest) to 4 |
| `AverageDensity` | Buoyant density of the pooled fraction (g mL⁻¹) |
| `DNAConcentration` | DNA concentration of the fraction |

The figure scripts use only `SampleID`, to remove the 176 fractions and keep the 44 unfractionated samples.

### `data/source_df.csv` (qSIP, 16S and ITS2)

One row per rhizosphere DNA sample (44 = 2 timepoints × 11 plots × 2 collars).

| Column | Description |
|---|---|
| `Description` | DNA sample ID (`RH1` … `RH44`) |
| `Plot` | Plot ID |
| `Water` | `F` (average precipitation) or `H` (reduced) |
| `Harvest` | `T0` (12 March) or `T1` (13 April 2020) |
| `Isotope` | Collar: `12C` (unlabeled) or `13C` (labeled) |
| `Isotopolog` | Labeled compound |
| `BarcodeSequence`, `AverageDensity`, `DNAConcentration` | Not used |

PERMANOVA p values are permutation-based. Running `Fig3AB_community_composition.R` unchanged reproduces the published values exactly; see the note at the top of the script.

### `data/250904_CAT_processed.csv` and `data/PLFA sample sheet_Sep2025.xlsx` (Fig. 3C–D)

PLFA biomarker groups per rhizosphere sample (pmol fatty acid g⁻¹ dry soil), and the sheet linking each sample to its plot, treatment, harvest and collar.

PLFA file columns used: `sample`, `gram_neg`, `gram_pos`, `Anaerobe`, `Actinomycetes` (summed as bacteria), `AM_fungi`, `Fungi` (summed as fungi).
Sample sheet columns used: `sampleID`, `plot`, `water` (`Full` / `Half`), `harvest` (`T0` / `T1`), `bag_label` (contains the collar, `12C` or `13C`).

Fungal plot means include zeros, so the fungal model uses log(x + c) with c = half of the smallest non-zero plot mean.

### `data/abvgnd_irms.txt` (Fig. 5A, Fig. S7)

Tab-delimited EA-IRMS results for shoot samples. One row per sample. Columns used: `Unique_ID`, `Labeling` (`L4` = this study), `Isotope` (collar: `C12` unlabeled or `C13` labeled), `Harvest` (`T0` / `T1`), `Treatment` (`F` / `H`), `Plot`, `atm_pct_13C` (atom % ¹³C), `total_C_ug` (µg C in the capsule), `sample_wt_mg` (mg dry shoot in the capsule).

Excess ¹³C: atom % excess = atom % ¹³C of a labeled shoot minus the mean of the unlabeled shoots in the same treatment × harvest; excess ¹³C (mg g⁻¹) = atom % excess / 100 × C fraction × 1000; per collar = per g × shoot biomass. A single shoot C fraction (0.356, the median of samples with a plausible 0.25–0.50 g C g⁻¹) is used because some ~0.3 mg capsules gave implausible %C.

### `data/root_irms_l4.txt` (Fig. 5B)

Tab-delimited EA-IRMS results for root samples. One row per sample. Columns used: `Unique_ID`, `Labeling` (`L4`), `Isotope` (`C12` / `C13`), `Harvest` (`T0` / `T1`), `Treatment` (`F` / `H`), `Plot`, `atm_pct_13C` (atom % ¹³C), `C_pct` (C content, % of dry mass).

Excess ¹³C (mg g⁻¹ root) = (atom % ¹³C − atom % ¹³C of the single unlabeled root, T0P06) / 100 × C_pct / 100 × 1000, using each sample's own C content. Root biomass was not measured.

### `data/rhizo_influ_soil_irms.txt` (Fig. 5C)

Tab-delimited EA-IRMS results for root-affected soil. One row per sample. Columns used: `Unique_ID`, `Labeling` (`L4`), `Isotope` (`C12` / `C13`), `Harvest` (`T0` / `T1`), `Treatment` (`F` / `H`), `Plot`, `atm_pct_13C` (atom % ¹³C), `C_pct` (C content, % of dry soil).

Excess ¹³C (µg g⁻¹ soil) = (atom % ¹³C − mean atom % ¹³C of the unlabeled soils in the same treatment × harvest) / 100 × C_pct / 100 × 10⁶, using each sample's own C content.

### qSIP output tables (Fig. 2, Figs. S2–S5, Tables S3 and S4, Supplementary Data 1)

`data/eaf_16S_corrected_taxa.rds`, `data/eaf_ITS.rds`: per-ASV excess atom fraction ¹³C (EAF) from qSIP2 for each precipitation treatment and timepoint, using all sources (average: 5 ¹³C + 5 unlabeled; reduced: 6 + 6). Columns used: `Water` (`Full` / `Half`), `Harvest` (`T0` / `T1`), `mean_resampled_EAF`, `lower` (lower bound of the 90% bootstrap CI).

`data/half_equal_rep_subsets_16S.rds`, `data/half_equal_rep_subsets_ITS.rds`: the same output for reduced precipitation rerun on all 36 subsets of 5 ¹³C + 5 unlabeled sources. Additional columns: `dropped_12C`, `dropped_13C` (the sources left out).

Reading these files requires the qSIP2 package (https://github.com/jeffkimbrel/qSIP2; the published tables were made with version 0.24.1). They are made by `code/01_qSIP_processing/qSIP_16s.R` and `code/01_qSIP_processing/qsip_its.R`. `code/01_qSIP_processing/qsip_filter_retention.R` reads them, with the phyloseq objects, `sample_df.csv` and `source_df.csv`, to compute the share of ASVs and reads that were SIP-testable.

`TableS4_FigS3_consumer_categories.R` also reads the two phyloseq objects (taxonomy only). Consumers are ASVs with lower 90% CI of EAF > 0; temporal categories (persistent, Mar 12 only, Apr 13 only) are assigned within each precipitation treatment.

### Co-occurrence networks (Fig. 4, Fig. S6, Tables S5–S7)

`networks_build.R` builds every network with SPIEC-EASI (https://github.com/zdk123/SpiecEasi): for each network type (¹³C-informed, total community), timepoint and treatment, the network from all samples (`full/`, 8), the stability networks with each sample left out in turn (`stability/`, 88), and, for reduced precipitation, the networks from all 66 combinations of 10 of its 12 samples (`subsets/`, 264). It takes about 15 hours and writes to `output/networks/`.

The networks used in the paper are archived on Zenodo as `networks.zip`; unzip it into `data/networks/`. `TableS6_network_metrics.R`, `TableS7_edge_overlap.R` and `Fig4_S6_networks.R` read these, so they run in minutes without SpiecEasi. Some archived networks were built with the samples in a different row order; because StARS subsamples rows, rebuilding them with `networks_build.R` may give slightly different networks.

Each network file (`.rds`) is a list with `nodes` (taxon IDs, prefixed `16S_` or `ITS_`), `n_samples`, `stability` (StARS) and `edges` (columns `a`, `b`, `weight`; the sign of `weight` is the sign of the association). File names: `<type>_<timepoint>_<treatment>_full.rds`, `<type>_<timepoint>_<treatment>_LOO_<sample left out>.rds`, `<type>_<timepoint>_Reduced_drop_<sample>+<sample>.rds`, where type is `SIP` (¹³C-informed) or `Total`, and timepoint `T0` (12 March) or `T1` (13 April).

`networks_build.R` and `TableS5_network_nodes.R` also read the two phyloseq objects, the two EAF tables and `sample_df.csv`.

### Van Genuchten parameters

The van Genuchten parameters (θr, θs, α, n) for three intact soil cores collected next to plots 1, 9 and 13 (`p1`, `p9`, `p13` in the scripts) are set in Step 3 of `Fig1AB_soil_moisture.R` and `Fig5D_transport_ratios.R`. Each core was equilibrated on a pressure-plate apparatus at six matric potentials, and the parameters were fitted to its water-retention curve by minimizing the root-mean-square error between measured and predicted volumetric water content (Methods 2.7).

## Software

R 4.x with tidyverse, readxl, car, qSIP2, patchwork, nlme, lmerTest, emmeans, phyloseq, vegan, permute, igraph and (for `networks_build.R` only) SpiecEasi. `sessionInfo()` at the end of each script prints the package versions used.
