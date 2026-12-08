###############################################################################
# Figure 1C: Soil gravimetric water content at the two harvests
#            under average and reduced precipitation
#
# Also produces the numbers reported in Results section 3.1 and Fig. 1:
#   - plots per treatment and timepoint (Fig. 1 legend; Step 2)
#   - precipitation x timepoint interaction, F(1,22) (Step 4)
#   - Reduced / Average at each harvest: "43% lower" on Apr 13, and the
#     per-timepoint comparisons marked on the panel (Step 5)
#
# Input : data/GWC_long.txt
# Output: figures/fig1C_gwc.svg
#
###############################################################################

library(tidyverse)   
library(lmerTest)    # lmer() with Satterthwaite df and Type III ANOVA
library(emmeans)     # treatment comparisons at each timepoint

# emmeans uses the same df method (Satterthwaite) as anova() in Step 4
emm_options(lmer.df = "satterthwaite")


###############################################################################
# STEP 1. Read the gravimetric water content data
###############################################################################
# One row per soil sample; the first column is the sample ID. Columns used:
#   Labeling : 13CO2 labeling campaign; this study is "L4"
#   Plot     : plot ID
#   Water    : precipitation treatment, "full" or "half"
#   Harvest  : "T0" (Mar 12) or "T1" (Apr 13)
#   Isotope  : collar, "C12" (unlabeled) or "C13" (labeled)
#   GWC      : gravimetric water content (g water per g dry soil)

gwc <- read.table("data/GWC_long.txt", sep = "\t", header = TRUE,
                  row.names = 1)

gwc <- gwc %>%
  filter(Labeling == "L4", !is.na(GWC)) %>%
  mutate(
    Precipitation = case_when(Water == "full" ~ "Average",
                              Water == "half" ~ "Reduced"),
    Precipitation = factor(Precipitation, levels = c("Average", "Reduced")),
    Timepoint     = case_when(Harvest == "T0" ~ "Mar 12",
                              Harvest == "T1" ~ "Apr 13"),
    Timepoint     = factor(Timepoint, levels = c("Mar 12", "Apr 13")),
    Plot          = as.character(Plot)
  )

# Expected: 33 samples. Mar 12: 11 (12C collars only).
#           Apr 13: 22 (11 from 12C collars, 11 from 13C collars).
print(count(gwc, Timepoint, Isotope))


###############################################################################
# STEP 2. One value per plot per timepoint
###############################################################################
# Precipitation was applied to plots, so the plot is the replicate.
# Where a plot has two collars (7 plots on Apr 13), their values are averaged.

plot_means <- gwc %>%
  group_by(Plot, Precipitation, Timepoint) %>%
  summarise(n_collars = n(),
            GWC       = mean(GWC),
            .groups   = "drop")

# Expected: 26 plot x timepoint values.
#           Mar 12: 5 Average, 6 Reduced. Apr 13: 7 Average, 8 Reduced.
cat("\n===== Plots per treatment and timepoint (Fig. 1 legend) =====\n")
print(count(plot_means, Timepoint, Precipitation))


###############################################################################
# STEP 3. Plot Figure 1C
###############################################################################
# Box plots and points show the plot means from Step 2 (the values tested).

fig1C <- ggplot(plot_means,
                aes(x = Timepoint, y = GWC, fill = Precipitation)) +
  geom_boxplot(position = position_dodge(width = 0.8),
               width = 0.6, alpha = 0.7) +
  geom_point(position = position_dodge(width = 0.8),
             size = 2, alpha = 0.5) +
  scale_fill_viridis_d() +
  labs(x    = "Timepoint",
       y    = expression(bold(atop("Gravimetric Water Content",
                                   "(g g"^-1*" dry soil)"))),
       fill = "Precipitation") +
  theme_gray() +
  theme(legend.position = "none",
        axis.title      = element_text(face = "bold"))

dir.create("figures", showWarnings = FALSE)
ggsave("figures/fig1C_gwc.svg", fig1C, width = 4, height = 4)


###############################################################################
# STEP 4. Mixed model: precipitation x timepoint
###############################################################################
# log(GWC) ~ precipitation x timepoint, random intercept for plot.
# Type III ANOVA with Satterthwaite df.
# log() is written inside the formula so that emmeans (Step 5) can
# back-transform differences to Reduced / Average ratios.
# Note: the fit is singular (plot variance estimated at ~0). This message
# is expected and does not affect the fixed-effect tests.

gwc_model <- lmer(log(GWC) ~ Precipitation * Timepoint + (1 | Plot),
                  data = plot_means)

gwc_anova <- anova(gwc_model, type = 3)

cat("\n===== Type III ANOVA =====\n")
print(gwc_anova)

cat(sprintf("\nPrecipitation x timepoint: F(%d,%.0f) = %.1f, p = %.2g\n",
            gwc_anova["Precipitation:Timepoint", "NumDF"],
            gwc_anova["Precipitation:Timepoint", "DenDF"],
            gwc_anova["Precipitation:Timepoint", "F value"],
            gwc_anova["Precipitation:Timepoint", "Pr(>F)"]))


###############################################################################
# STEP 5. Reduced vs Average at each timepoint
###############################################################################
# Ratio of Reduced to Average (back-transformed from the log scale), its
# 95% CI and p value at each harvest. These p values are the comparisons
# marked on Fig. 1C (ns on Mar 12; P < 0.001 on Apr 13).

gwc_contrasts <- emmeans(gwc_model, ~ Precipitation | Timepoint) %>%
  contrast(list("Reduced/Average" = c(-1, 1))) %>%
  summary(infer = TRUE, type = "response")

cat("\n===== Reduced / Average at each timepoint =====\n")
print(gwc_contrasts)

ratio_apr13 <- gwc_contrasts$ratio[gwc_contrasts$Timepoint == "Apr 13"]
cat(sprintf("\nApr 13: GWC %.0f%% lower under reduced precipitation\n",
            100 * (1 - ratio_apr13)))

sessionInfo()
