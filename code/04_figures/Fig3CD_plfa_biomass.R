###############################################################################
# Figure 3C-D: Bacterial and fungal biomass (PLFA) in the rhizosphere
#              under average and reduced precipitation, at two timepoints
#
# Also produces the numbers reported in Results section 3.2 and Fig. 3:
#   - plots per treatment and timepoint (Fig. 3 legend; Step 3)
#   - Type III ANOVA for bacteria and fungi: precipitation and timepoint
#     p values (Steps 5 and 6)
#
# Inputs : data/250904_CAT_processed.csv          (PLFA per sample)
#          data/PLFA sample sheet_Sep2025.xlsx    (sample information)
# Output : figures/fig3CD_plfa.svg
#
###############################################################################

library(tidyverse)   
library(readxl)      # reading the sample sheet
library(lmerTest)    # lmer() with Satterthwaite df and Type III ANOVA
library(patchwork)   # bacteria and fungi panels side by side


###############################################################################
# STEP 1. Read the PLFA data and the sample sheet, and join them
###############################################################################
# PLFA file: one row per rhizosphere sample; biomarker groups in
#   pmol fatty acid per g dry soil. Columns used: sample, gram_neg, gram_pos,
#   Anaerobe, Actinomycetes, AM_fungi, Fungi.
# Sample sheet: columns used: sampleID, plot, water ("Full" / "Half"),
#   harvest ("T0" = Mar 12, "T1" = Apr 13), bag_label (contains the collar,
#   "12C" or "13C").

plfa         <- read.csv("data/250904_CAT_processed.csv")
sample_sheet <- read_excel("data/PLFA sample sheet_Sep2025.xlsx")

plfa <- plfa %>%
  left_join(sample_sheet, by = c("sample" = "sampleID")) %>%
  mutate(
    Precipitation = case_when(water == "Full" ~ "Average",
                              water == "Half" ~ "Reduced"),
    Precipitation = factor(Precipitation, levels = c("Average", "Reduced")),
    Timepoint     = case_when(harvest == "T0" ~ "Mar 12",
                              harvest == "T1" ~ "Apr 13"),
    Timepoint     = factor(Timepoint, levels = c("Mar 12", "Apr 13")),
    plot          = as.character(plot),
    collar        = str_extract(bag_label, "1[23]C")
  )

# Expected: 25 samples. Mar 12: 8 Average + 8 Reduced (both collars in some
# plots). Apr 13: 4 Average + 5 Reduced (13C collars only).
print(count(plfa, Timepoint, Precipitation))


###############################################################################
# STEP 2. Total bacterial and fungal biomass per sample
###############################################################################
#   Bacteria = gram-negative + gram-positive + anaerobes + actinomycetes
#   Fungi    = arbuscular mycorrhizal fungi + other fungi (18:2w6c)

plfa <- plfa %>%
  mutate(bacteria = gram_neg + gram_pos + Anaerobe + Actinomycetes,
         fungi    = AM_fungi + Fungi)


###############################################################################
# STEP 3. One value per plot per timepoint
###############################################################################
# Precipitation was applied to plots, so the plot is the replicate.
# Where a plot has two collars (5 plots on Mar 12), their values are averaged.

plot_means <- plfa %>%
  group_by(plot, Precipitation, Timepoint) %>%
  summarise(n_collars = n(),
            bacteria  = mean(bacteria),
            fungi     = mean(fungi),
            .groups   = "drop")

# Expected: 20 plot x timepoint values.
#           Mar 12: 5 Average, 6 Reduced. Apr 13: 4 Average, 5 Reduced.
cat("\n===== Plots per treatment and timepoint (Fig. 3 legend) =====\n")
print(count(plot_means, Timepoint, Precipitation))


###############################################################################
# STEP 4. Plot Figure 3C-D
###############################################################################
# Box plots and points show the plot means from Step 3 (the values tested).
# Points are jittered with a fixed seed, so the figure is the same each run.

panel_C <- ggplot(plot_means,
                  aes(x = Timepoint, y = bacteria, fill = Precipitation)) +
  geom_boxplot(position = position_dodge(width = 0.8), alpha = 0.7,
               outlier.shape = NA) +   # every point is drawn by geom_point
  geom_point(position = position_jitterdodge(jitter.width = 0.1,
                                             dodge.width = 0.8, seed = 1),
             size = 2, shape = 21, color = "black") +
  scale_fill_viridis_d() +
  labs(x = "Timepoint",
       y = expression(bold("Bacterial PLFA (pmol g"^{-1}*" soil)")),
       title = "C. Bacteria") +
  theme_bw(base_size = 14) +
  theme(panel.grid = element_blank(),
        axis.title = element_text(face = "bold"),
        plot.title = element_text(face = "bold", hjust = 0.5))

panel_D <- ggplot(plot_means,
                  aes(x = Timepoint, y = fungi, fill = Precipitation)) +
  geom_boxplot(position = position_dodge(width = 0.8), alpha = 0.7,
               outlier.shape = NA) +
  geom_point(position = position_jitterdodge(jitter.width = 0.1,
                                             dodge.width = 0.8, seed = 1),
             size = 2, shape = 21, color = "black") +
  scale_fill_viridis_d() +
  labs(x = "Timepoint",
       y = expression(bold("Fungal PLFA (pmol g"^{-1}*" soil)")),
       title = "D. Fungi") +
  theme_bw(base_size = 14) +
  theme(panel.grid = element_blank(),
        axis.title = element_text(face = "bold"),
        plot.title = element_text(face = "bold", hjust = 0.5))

fig3CD <- (panel_C | panel_D) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

dir.create("figures", showWarnings = FALSE)
ggsave("figures/fig3CD_plfa.svg", fig3CD, width = 9, height = 5)


###############################################################################
# STEP 5. Bacteria: mixed model, precipitation x timepoint
###############################################################################
# log(bacterial PLFA) ~ precipitation x timepoint, random intercept for plot
# (6 plots were sampled at both timepoints). Type III ANOVA with
# Satterthwaite df.

plot_means <- plot_means %>%
  mutate(log_bacteria = log(bacteria))

bacteria_model <- lmer(log_bacteria ~ Precipitation * Timepoint + (1 | plot),
                       data = plot_means)
bacteria_anova <- anova(bacteria_model, type = 3)

cat("\n===== Bacteria: Type III ANOVA =====\n")
print(bacteria_anova)


###############################################################################
# STEP 6. Fungi: mixed model, precipitation x timepoint
###############################################################################
# Some plot means of fungal PLFA are zero, so a small constant c is added
# before the log: c = half of the smallest non-zero fungal plot mean.
# Same model as for bacteria.

fungi_nonzero <- plot_means$fungi[plot_means$fungi > 0]
c_fungi       <- min(fungi_nonzero) / 2

cat("\nPlot means with zero fungal PLFA:", sum(plot_means$fungi == 0), "\n")
cat("Constant added before log: c =", signif(c_fungi, 4), "\n")

plot_means <- plot_means %>%
  mutate(log_fungi = log(fungi + c_fungi))

fungi_model <- lmer(log_fungi ~ Precipitation * Timepoint + (1 | plot),
                    data = plot_means)
fungi_anova <- anova(fungi_model, type = 3)

cat("\n===== Fungi: Type III ANOVA =====\n")
print(fungi_anova)


###############################################################################
# STEP 7. Numbers reported in Results 3.2
###############################################################################

cat("\n===== Results 3.2 =====\n")
cat(sprintf("Precipitation: bacteria p = %.3f; fungi p = %.3f\n",
            bacteria_anova["Precipitation", "Pr(>F)"],
            fungi_anova["Precipitation", "Pr(>F)"]))
cat(sprintf("Timepoint:     bacteria p = %.3f; fungi p = %.3f\n",
            bacteria_anova["Timepoint", "Pr(>F)"],
            fungi_anova["Timepoint", "Pr(>F)"]))

sessionInfo()
