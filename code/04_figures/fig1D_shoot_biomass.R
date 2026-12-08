###############################################################################
# Figure 1D: Above-ground (shoot) biomass at the two harvests
#            under average and reduced precipitation
#
# Also produces the numbers reported in Results section 3.1 and Fig. 1:
#   - plots per treatment and timepoint (Fig. 1 legend; Step 2)
#   - Type III ANOVA: precipitation effect F(1,26) (Step 4)
#   - Reduced / Average averaged over both harvests: "23% higher" (Step 5)
#
# Input : data/plant_biomass.txt
# Output: figures/fig1D_shoot_biomass.svg
#
###############################################################################

library(tidyverse) 
library(lmerTest)    # lmer() with Satterthwaite df and Type III ANOVA
library(emmeans)     # back-transformed treatment ratio

# emmeans uses the same df method (Satterthwaite) as anova() in Step 4
emm_options(lmer.df = "satterthwaite")


###############################################################################
# STEP 1. Read the biomass data
###############################################################################
# One row per collar sample. Columns used:
#   Labeling            : 13CO2 labeling campaign; this study is "L4"
#   Plot                : plot ID
#   Treatment           : precipitation treatment, "F" (full) or "H" (half)
#   Harvest             : "T0" (Mar 12) or "T1" (Apr 13)
#   Isotope             : collar, "C12" (unlabeled) or "C13" (labeled)
#   Abvgnd_Biomass_wt_g : dry above-ground biomass of the collar wedge (g)

biomass <- read.table("data/plant_biomass.txt", sep = "\t", header = TRUE)

biomass <- biomass %>%
  filter(Labeling == "L4") %>%
  mutate(
    Precipitation = case_when(Treatment == "F" ~ "Average",
                              Treatment == "H" ~ "Reduced"),
    Precipitation = factor(Precipitation, levels = c("Average", "Reduced")),
    Timepoint     = case_when(Harvest == "T0" ~ "Mar 12",
                              Harvest == "T1" ~ "Apr 13"),
    Timepoint     = factor(Timepoint, levels = c("Mar 12", "Apr 13")),
    Plot          = as.character(Plot)
  )

# Expected: 44 samples, 22 per timepoint (11 from 12C and 11 from 13C collars)
print(count(biomass, Timepoint, Isotope))


###############################################################################
# STEP 2. One value per plot per timepoint
###############################################################################
# Precipitation was applied to plots, so the plot is the replicate.
# Seven plots have two collars; their values are averaged.

plot_means <- biomass %>%
  group_by(Plot, Precipitation, Timepoint) %>%
  summarise(n_collars = n(),
            biomass   = mean(Abvgnd_Biomass_wt_g),
            .groups   = "drop")

# Expected: 30 plot x timepoint values; 7 Average and 8 Reduced per timepoint
cat("\n===== Plots per treatment and timepoint (Fig. 1 legend) =====\n")
print(count(plot_means, Timepoint, Precipitation))


###############################################################################
# STEP 3. Plot Figure 1D
###############################################################################
# Box plots and points show the plot means from Step 2 (the values tested).

fig1D <- ggplot(plot_means,
                aes(x = Timepoint, y = biomass, fill = Precipitation)) +
  geom_boxplot(outlier.shape = NA,   # every point is drawn by geom_point
               alpha = 0.7, width = 0.6,
               position = position_dodge(width = 0.8)) +
  geom_point(position = position_dodge(width = 0.8),
             size = 2, alpha = 0.5) +
  scale_fill_viridis_d(option = "D") +
  labs(x    = "Timepoint",
       y    = "Above-ground biomass (g)",
       fill = "Precipitation") +
  theme_gray(base_size = 13) +
  theme(axis.title      = element_text(face = "bold"),
        legend.position = "none")

dir.create("figures", showWarnings = FALSE)
ggsave("figures/fig1D_shoot_biomass.svg", fig1D, width = 4, height = 4)


###############################################################################
# STEP 4. Mixed model: precipitation x timepoint
###############################################################################
# log(biomass) ~ precipitation x timepoint, random intercept for plot.
# Type III ANOVA with Satterthwaite df.
# log() is written inside the formula so that emmeans (Step 5) can
# back-transform the treatment difference to a Reduced / Average ratio.
# Note: the fit is singular (plot variance estimated at ~0). This message
# is expected and does not affect the fixed-effect tests.

biomass_model <- lmer(log(biomass) ~ Precipitation * Timepoint + (1 | Plot),
                      data = plot_means)

biomass_anova <- anova(biomass_model, type = 3)

cat("\n===== Type III ANOVA =====\n")
print(biomass_anova)

cat(sprintf("\nPrecipitation: F(%d,%.0f) = %.2f, p = %.3f\n",
            biomass_anova["Precipitation", "NumDF"],
            biomass_anova["Precipitation", "DenDF"],
            biomass_anova["Precipitation", "F value"],
            biomass_anova["Precipitation", "Pr(>F)"]))


###############################################################################
# STEP 5. Reduced / Average, averaged over both harvests
###############################################################################
# The interaction is not significant (Step 4), so the precipitation effect
# is summarized over both timepoints with estimated marginal means.
# emmeans prints "Results may be misleading due to involvement in
# interactions" because the model includes the interaction term; this is
# expected here.

biomass_ratio <- emmeans(biomass_model, ~ Precipitation) %>%
  contrast(list("Reduced/Average" = c(-1, 1))) %>%
  summary(infer = TRUE, type = "response")

cat("\n===== Reduced / Average, both timepoints =====\n")
print(biomass_ratio)

cat(sprintf("\nShoot biomass %.0f%% higher under reduced precipitation\n",
            100 * (biomass_ratio$ratio - 1)))

sessionInfo()
