###############################################################################
# Figure 5C: Root-affected soil excess 13C per gram of soil
#            after 13CO2 pulse labeling
#
# Also produces the numbers reported in Results section 3.4:
#   - precipitation F(1,9) and "45% lower"
#   - soil samples per treatment and timepoint (Fig. 5 legend)
#
# Input : data/rhizo_influ_soil_irms.txt   (root-affected soil IRMS results)
# Output: figures/fig5C_soil_excess13C_per_g.svg
#
#
# DEFINITIONS
#   Atom % excess (APE) = atom % 13C of a 13C-labeled soil
#                         - mean atom % 13C of the unlabeled (12C) soils
#                           in the same treatment x harvest
#   Excess 13C (ug per g soil) = APE / 100 x (C % / 100) x 1,000,000
#   Each soil sample's own C content is used.
###############################################################################

library(tidyverse)   
library(lmerTest)    # lmer() with Satterthwaite df and Type III ANOVA
library(emmeans)     # back-transformed Reduced / Average ratio
# car::leveneTest() is also used (Step 5); car is not attached, because it
# would mask dplyr::recode().


###############################################################################
# STEP 1. Read the soil IRMS data
###############################################################################
# Some text cells have stray spaces, so text is trimmed and numbers are
# re-read after trimming. One row per soil sample. Columns used:
#   Unique_ID, Labeling ("L4" = this study), Isotope ("C12" / "C13" collar),
#   Harvest ("T0" = Mar 12, "T1" = Apr 13), Treatment ("F" / "H"), Plot,
#   atm_pct_13C (atom % 13C), C_pct (C content, % of dry soil)

soil <- read.table("data/rhizo_influ_soil_irms.txt", sep = "\t",
                   header = TRUE) %>%
  mutate(across(where(is.character), str_trim)) %>%
  type.convert(as.is = TRUE) %>%
  filter(Labeling == "L4") %>%
  mutate(
    Treatment = case_when(Treatment == "F" ~ "Average",
                          Treatment == "H" ~ "Reduced"),
    Harvest   = case_when(Harvest == "T0" ~ "Mar 12",
                          Harvest == "T1" ~ "Apr 13")
  )

# Expected: 5 Average and 6 Reduced collars per isotope and harvest
print(count(soil, Isotope, Harvest, Treatment))


###############################################################################
# STEP 2. Natural-abundance background from the unlabeled collars
###############################################################################
# Background = mean atom % 13C of the 12C (unlabeled) soils in each
# treatment x harvest. Soil APE is small (~0.04-0.40 atom %), but the
# spread of the background (SD <= 0.002 atom %) is much smaller still.

background <- soil %>%
  filter(Isotope == "C12") %>%
  group_by(Harvest, Treatment) %>%
  summarise(bg_atm_pct = mean(atm_pct_13C),
            bg_sd      = sd(atm_pct_13C),
            n_bg       = n(),
            .groups    = "drop")

cat("\n===== Background atom % 13C (unlabeled soils) =====\n")
print(background)


###############################################################################
# STEP 3. Excess 13C in each labeled soil
###############################################################################

excess <- soil %>%
  filter(Isotope == "C13") %>%
  left_join(background, by = c("Harvest", "Treatment")) %>%
  mutate(
    APE         = atm_pct_13C - bg_atm_pct,
    xs_ug_per_g = APE / 100 * (C_pct / 100) * 1e6,
    Treatment   = factor(Treatment, levels = c("Average", "Reduced")),
    Harvest     = factor(Harvest,   levels = c("Mar 12", "Apr 13")),
    Plot        = factor(Plot)
  )

# Expected: 22 labeled soils (5 Average + 6 Reduced per harvest),
# all enriched above background
cat("\nLabeled soils:", nrow(excess),
    "| all APE > 0:", all(excess$APE > 0), "\n")


###############################################################################
# STEP 4. Plot Figure 5C
###############################################################################
# Unlabeled soils are not plotted: they define the background (excess ~0).

fig5C <- ggplot(excess,
                aes(x = Harvest, y = xs_ug_per_g, fill = Treatment)) +
  geom_boxplot(position = position_dodge(width = 0.8), width = 0.6,
               alpha = 0.7, outlier.shape = NA) +   # every point is drawn
  geom_point(position = position_dodge(width = 0.8), size = 2, alpha = 0.5) +
  scale_fill_manual(values = c("Average" = "#440154FF",
                               "Reduced" = "#FDE725FF")) +
  labs(x = "Timepoint",
       y = expression(bold("Soil excess "^{13}*"C ("*mu*"g g"^{-1}*" soil)")),
       fill = "Water") +
  theme_gray(base_size = 14) +
  theme(legend.position = "none",
        axis.title      = element_text(face = "bold"))

dir.create("figures", showWarnings = FALSE)
ggsave("figures/fig5C_soil_excess13C_per_g.svg", fig5C, width = 4, height = 4)


###############################################################################
# STEP 5. Choice of scale: residual checks on original and log scale
###############################################################################
# Model: excess 13C ~ treatment x harvest, random intercept for plot.
# Residuals on the original scale are not normal (Shapiro p < 0.05), while
# those on the log scale are, so the analysis uses the log scale.

model_raw <- lmer(xs_ug_per_g ~ Treatment * Harvest + (1 | Plot),
                  data = excess)
model_log <- lmer(log(xs_ug_per_g) ~ Treatment * Harvest + (1 | Plot),
                  data = excess)

cat("\n===== Residual checks (Shapiro-Wilk and Levene p values) =====\n")
print(tibble(
  Scale     = c("original", "log"),
  Shapiro_p = c(shapiro.test(residuals(model_raw))$p.value,
                shapiro.test(residuals(model_log))$p.value),
  Levene_p  = c(car::leveneTest(xs_ug_per_g ~ Treatment * Harvest,
                                data = excess)[["Pr(>F)"]][1],
                car::leveneTest(log(xs_ug_per_g) ~ Treatment * Harvest,
                                data = excess)[["Pr(>F)"]][1])
))


###############################################################################
# STEP 6. Statistics: Type III ANOVA and Reduced / Average ratio
###############################################################################
# The interaction is not significant, so the precipitation effect is
# summarized over both harvests as a Reduced / Average ratio (emmeans notes
# "Results may be misleading due to involvement in interactions" because
# the model includes the interaction; this is expected here).

soil_anova <- anova(model_log, type = 3)
cat("\n===== Soil excess 13C per g, Type III ANOVA =====\n")
print(soil_anova)

soil_ratio <- emmeans(model_log, ~ Treatment, lmer.df = "satterthwaite") %>%
  pairs(reverse = TRUE, type = "response")
print(soil_ratio)


###############################################################################
# STEP 7. Numbers reported in Results 3.4
###############################################################################

cat("\n===== Results 3.4 =====\n")
cat(sprintf("Precipitation: %.0f%% lower, F(%d,%.0f) = %.2f, p = %.3f\n",
            100 * (1 - summary(soil_ratio)$ratio),
            soil_anova["Treatment", "NumDF"], soil_anova["Treatment", "DenDF"],
            soil_anova["Treatment", "F value"], soil_anova["Treatment", "Pr(>F)"]))

sessionInfo()
