###############################################################################
# Figure 5A and Figure S7: Shoot excess 13C after 13CO2 pulse labeling
#   Fig. 5A : excess 13C per gram of dry shoot
#   Fig. S7 : total shoot excess 13C per collar (per gram x shoot biomass)
#
# Also produces the numbers reported in Results section 3.4:
#   - Fig. 5A: precipitation F(1,9), "32% lower", and timepoint F(1,9)
#   - Fig. S7: precipitation F(1,9), "10% lower"
#
# Inputs : data/abvgnd_irms.txt     (shoot IRMS results)
#          data/plant_biomass.txt   (shoot biomass; also used for Fig. 1D)
# Outputs: figures/fig5A_shoot_excess13C_per_g.svg
#          figures/figS7_shoot_excess13C_per_collar.pdf
#
#
# DEFINITIONS
#   Atom % excess (APE) = atom % 13C of a 13C-labeled collar
#                         - mean atom % 13C of the unlabeled (12C) collars
#                           in the same treatment x harvest
#   Excess 13C (mg per g shoot) = APE / 100 x shoot C fraction x 1000
#   Excess 13C (mg per collar)  = excess 13C per g x shoot biomass (g)
#   "Excess 13C" counts C atoms present as 13C above natural abundance.
###############################################################################

library(tidyverse)   
library(lmerTest)    # lmer() with Satterthwaite df and Type III ANOVA
library(emmeans)     # back-transformed Reduced / Average ratio
# car::leveneTest() is also used (Step 7); car is not attached, because it
# would mask dplyr::recode().


###############################################################################
# STEP 1. Read the shoot IRMS and biomass data
###############################################################################
# Both files have stray spaces in some text cells, so text is trimmed and
# numbers are re-read after trimming.
#
# IRMS file, one row per shoot sample. Columns used:
#   Unique_ID, Labeling ("L4" = this study), Isotope ("C12" / "C13" collar),
#   Harvest ("T0" = Mar 12, "T1" = Apr 13), Treatment ("F" / "H"), Plot,
#   atm_pct_13C (atom % 13C), total_C_ug (ug C in the capsule),
#   sample_wt_mg (mg dry shoot in the capsule)
# Biomass file: see code/fig1D_shoot_biomass.R

shoot <- read.table("data/abvgnd_irms.txt", sep = "\t", header = TRUE) %>%
  mutate(across(where(is.character), str_trim)) %>%
  type.convert(as.is = TRUE) %>%
  filter(Labeling == "L4") %>%
  mutate(
    Treatment     = case_when(Treatment == "F" ~ "Average",
                              Treatment == "H" ~ "Reduced"),
    Harvest       = case_when(Harvest == "T0" ~ "Mar 12",
                              Harvest == "T1" ~ "Apr 13"),
    C_frac_sample = total_C_ug / (sample_wt_mg * 1000)   # g C per g shoot
  )

biomass <- read.table("data/plant_biomass.txt", sep = "\t", header = TRUE) %>%
  mutate(across(where(is.character), str_trim)) %>%
  type.convert(as.is = TRUE) %>%
  filter(Labeling == "L4", Isotope == "C13") %>%
  mutate(Harvest = case_when(Harvest == "T0" ~ "Mar 12",
                             Harvest == "T1" ~ "Apr 13")) %>%
  select(Harvest, Plot, Abvgnd_Biomass_wt_g)

# Expected: 5 Average and 6 Reduced collars per isotope and harvest
print(count(shoot, Isotope, Harvest, Treatment))


###############################################################################
# STEP 2. Natural-abundance background from the unlabeled collars
###############################################################################
# Background = mean atom % 13C of the 12C (unlabeled) collars in each
# treatment x harvest. (12C and 13C collars are partly in different plots,
# so they cannot be paired within plots.) Expected: ~1.07-1.08 atom %.

background <- shoot %>%
  filter(Isotope == "C12") %>%
  group_by(Harvest, Treatment) %>%
  summarise(bg_atm_pct = mean(atm_pct_13C), n_bg = n(), .groups = "drop")

cat("\n===== Background atom % 13C (unlabeled collars) =====\n")
print(background)


###############################################################################
# STEP 3. Shoot C fraction
###############################################################################
# The capsules held ~0.3 mg of shoot, and some gave implausible %C. A single
# C fraction is therefore used for all shoots: the median of the L4 samples
# with a plausible C fraction (0.25-0.50 g C per g). Result: 0.356.

C_fraction <- shoot %>%
  filter(between(C_frac_sample, 0.25, 0.50)) %>%
  pull(C_frac_sample) %>%
  median()

cat("\nShoot C fraction used (median of plausible values):",
    round(C_fraction, 3), "\n")
cat("Samples outside the plausible range (not used for the median):\n")
print(shoot %>%
        filter(!between(C_frac_sample, 0.25, 0.50)) %>%
        select(Unique_ID, Isotope, Harvest, Plot, C_frac_sample))


###############################################################################
# STEP 4. Excess 13C in each labeled shoot
###############################################################################

excess <- shoot %>%
  filter(Isotope == "C13") %>%
  left_join(background, by = c("Harvest", "Treatment")) %>%
  left_join(biomass,    by = c("Harvest", "Plot")) %>%
  mutate(
    APE          = atm_pct_13C - bg_atm_pct,
    xs_mg_per_g  = APE / 100 * C_fraction * 1000,
    xs_mg_collar = xs_mg_per_g * Abvgnd_Biomass_wt_g,
    Treatment    = factor(Treatment, levels = c("Average", "Reduced")),
    Harvest      = factor(Harvest,   levels = c("Mar 12", "Apr 13")),
    Plot         = factor(Plot)
  )

# Expected: 22 labeled shoots (11 per harvest), all enriched above background
cat("\nLabeled shoots:", nrow(excess),
    "| all APE > 0:", all(excess$APE > 0), "\n")


###############################################################################
# STEP 5. Plot Figure 5A (excess 13C per gram of shoot)
###############################################################################
# Unlabeled collars are not plotted: they define the background (excess ~0).

fig5A <- ggplot(excess,
                aes(x = Harvest, y = xs_mg_per_g, fill = Treatment)) +
  geom_boxplot(position = position_dodge(width = 0.8), width = 0.6,
               alpha = 0.7, outlier.shape = NA) +   # every point is drawn
  geom_point(position = position_dodge(width = 0.8), size = 2, alpha = 0.5) +
  scale_fill_manual(values = c("Average" = "#440154FF",
                               "Reduced" = "#FDE725FF")) +
  labs(x = "Timepoint",
       y = expression(bold("Shoot excess "^{13}*"C (mg g"^{-1}*" shoot)")),
       fill = "Water") +
  theme_gray(base_size = 14) +
  theme(legend.position = "none",
        axis.title      = element_text(face = "bold"))

dir.create("figures", showWarnings = FALSE)
ggsave("figures/fig5A_shoot_excess13C_per_g.svg", fig5A,
       width = 4, height = 4)


###############################################################################
# STEP 6. Plot Figure S7 (total shoot excess 13C per collar)
###############################################################################

figS7 <- ggplot(excess,
                aes(x = Harvest, y = xs_mg_collar, fill = Treatment)) +
  geom_boxplot(position = position_dodge(width = 0.8), width = 0.6,
               alpha = 0.7, outlier.shape = NA) +
  geom_point(position = position_dodge(width = 0.8), size = 2, alpha = 0.5) +
  scale_fill_manual(values = c("Average" = "#440154FF",
                               "Reduced" = "#FDE725FF")) +
  # extra space above the boxes for the p values
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.30))) +
  labs(x = "Timepoint",
       y = expression(bold("Total shoot excess "^{13}*"C (mg)")),
       fill = "Precipitation") +
  theme_gray(base_size = 14) +
  theme(legend.position = "top",
        axis.title      = element_text(face = "bold"))

ggsave("figures/figS7_shoot_excess13C_per_collar.pdf", figS7,
       width = 4.5, height = 5)


###############################################################################
# STEP 7. Choice of scale: residual checks on original and log scale
###############################################################################
# Model for both responses: y ~ treatment x harvest, random intercept for
# plot. Residuals on the original scale are not normal (Shapiro p < 0.05),
# while those on the log scale are, so both responses are analysed on the
# log scale.

model_raw_g      <- lmer(xs_mg_per_g ~ Treatment * Harvest + (1 | Plot),
                         data = excess)
model_log_g      <- lmer(log(xs_mg_per_g) ~ Treatment * Harvest + (1 | Plot),
                         data = excess)
model_raw_collar <- lmer(xs_mg_collar ~ Treatment * Harvest + (1 | Plot),
                         data = excess)
model_log_collar <- lmer(log(xs_mg_collar) ~ Treatment * Harvest + (1 | Plot),
                         data = excess)

cat("\n===== Residual checks (Shapiro-Wilk and Levene p values) =====\n")
print(tibble(
  Response     = c("per g", "per g", "per collar", "per collar"),
  Scale        = c("original", "log", "original", "log"),
  Shapiro_p    = c(shapiro.test(residuals(model_raw_g))$p.value,
                   shapiro.test(residuals(model_log_g))$p.value,
                   shapiro.test(residuals(model_raw_collar))$p.value,
                   shapiro.test(residuals(model_log_collar))$p.value),
  Levene_p     = c(car::leveneTest(xs_mg_per_g ~ Treatment * Harvest,
                                   data = excess)[["Pr(>F)"]][1],
                   car::leveneTest(log(xs_mg_per_g) ~ Treatment * Harvest,
                                   data = excess)[["Pr(>F)"]][1],
                   car::leveneTest(xs_mg_collar ~ Treatment * Harvest,
                                   data = excess)[["Pr(>F)"]][1],
                   car::leveneTest(log(xs_mg_collar) ~ Treatment * Harvest,
                                   data = excess)[["Pr(>F)"]][1])
))


###############################################################################
# STEP 8. Fig. 5A statistics: excess 13C per gram (log scale)
###############################################################################
# Type III ANOVA with Satterthwaite df. The interaction is not significant,
# so the precipitation effect is summarized over both harvests as a
# Reduced / Average ratio (emmeans notes "Results may be misleading due to
# involvement in interactions" because the model includes the interaction;
# this is expected here).

anova_per_g <- anova(model_log_g, type = 3)
cat("\n===== Fig. 5A: excess 13C per g shoot, Type III ANOVA =====\n")
print(anova_per_g)

ratio_per_g <- emmeans(model_log_g, ~ Treatment, lmer.df = "satterthwaite") %>%
  pairs(reverse = TRUE, type = "response")
print(ratio_per_g)


###############################################################################
# STEP 9. Fig. S7 statistics: total excess 13C per collar (log scale)
###############################################################################

anova_per_collar <- anova(model_log_collar, type = 3)
cat("\n===== Fig. S7: total shoot excess 13C per collar, Type III ANOVA =====\n")
print(anova_per_collar)

ratio_per_collar <- emmeans(model_log_collar, ~ Treatment,
                            lmer.df = "satterthwaite") %>%
  pairs(reverse = TRUE, type = "response")
print(ratio_per_collar)


###############################################################################
# STEP 10. Numbers reported in Results 3.4
###############################################################################

cat("\n===== Results 3.4 =====\n")
cat(sprintf("Fig. 5A, precipitation: %.0f%% lower, F(%d,%.0f) = %.2f, p = %.3f\n",
            100 * (1 - summary(ratio_per_g)$ratio),
            anova_per_g["Treatment", "NumDF"], anova_per_g["Treatment", "DenDF"],
            anova_per_g["Treatment", "F value"], anova_per_g["Treatment", "Pr(>F)"]))
cat(sprintf("Fig. 5A, timepoint:     F(%d,%.0f) = %.1f, p = %.2g\n",
            anova_per_g["Harvest", "NumDF"], anova_per_g["Harvest", "DenDF"],
            anova_per_g["Harvest", "F value"], anova_per_g["Harvest", "Pr(>F)"]))
cat(sprintf("Fig. S7, precipitation: %.0f%% lower, F(%d,%.0f) = %.2f, p = %.3f\n",
            100 * (1 - summary(ratio_per_collar)$ratio),
            anova_per_collar["Treatment", "NumDF"], anova_per_collar["Treatment", "DenDF"],
            anova_per_collar["Treatment", "F value"], anova_per_collar["Treatment", "Pr(>F)"]))
cat(sprintf("Fig. S7 panel p values: precipitation %.3f, timepoint %.3f, interaction %.3f\n",
            anova_per_collar["Treatment", "Pr(>F)"],
            anova_per_collar["Harvest", "Pr(>F)"],
            anova_per_collar["Treatment:Harvest", "Pr(>F)"]))

sessionInfo()
