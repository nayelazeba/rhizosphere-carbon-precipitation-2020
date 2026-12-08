###############################################################################
# Figure 5B: Root excess 13C per gram of root after 13CO2 pulse labeling
#
# Also produces the numbers reported in Results section 3.4:
#   - precipitation F(1,8.2), "23% lower", and timepoint F(1,7.3)
#   - roots per treatment and timepoint (Fig. 5 legend)
#
# Input : data/root_irms_l4.txt   (root IRMS results)
# Output: figures/fig5B_root_excess13C_per_g.svg
#
#
# DEFINITIONS
#   Atom % excess (APE) = atom % 13C of a 13C-labeled root
#                         - atom % 13C of the unlabeled (12C) root sample
#   Excess 13C (mg per g root) = APE / 100 x (C % / 100) x 1000
#   Each root sample's own C content is used. Root biomass was not measured,
#   so excess 13C is expressed per gram of root only.
###############################################################################

library(tidyverse)   
library(lmerTest)    # lmer() with Satterthwaite df and Type III ANOVA
library(emmeans)     # back-transformed Reduced / Average ratio
# car::leveneTest() is also used (Step 5); car is not attached, because it
# would mask dplyr::recode().


###############################################################################
# STEP 1. Read the root IRMS data
###############################################################################
# Some text cells have stray spaces, so text is trimmed and numbers are
# re-read after trimming. One row per root sample. Columns used:
#   Unique_ID, Labeling ("L4" = this study), Isotope ("C12" / "C13" collar),
#   Harvest ("T0" = Mar 12, "T1" = Apr 13), Treatment ("F" / "H"), Plot,
#   atm_pct_13C (atom % 13C), C_pct (C content, % of dry mass)

root <- read.table("data/root_irms_l4.txt", sep = "\t", header = TRUE) %>%
  mutate(across(where(is.character), str_trim)) %>%
  type.convert(as.is = TRUE) %>%
  filter(Labeling == "L4") %>%
  mutate(
    Treatment = case_when(Treatment == "F" ~ "Average",
                          Treatment == "H" ~ "Reduced"),
    Harvest   = case_when(Harvest == "T0" ~ "Mar 12",
                          Harvest == "T1" ~ "Apr 13")
  )


###############################################################################
# STEP 2. Natural-abundance background
###############################################################################
# One unlabeled (12C) root sample exists (T0P06). Its atom % 13C is the
# background for every labeled root. Natural-abundance variation
# (~0.005 atom %) is small compared with the smallest root APE (~0.4 atom %).

background <- root %>% filter(Isotope == "C12")

cat("===== Background (unlabeled root) =====\n")
print(background %>% select(Unique_ID, Harvest, Plot, atm_pct_13C))

bg_atm_pct <- background$atm_pct_13C


###############################################################################
# STEP 3. Excess 13C in each labeled root
###############################################################################

excess <- root %>%
  filter(Isotope == "C13") %>%
  mutate(
    APE         = atm_pct_13C - bg_atm_pct,
    xs_mg_per_g = APE / 100 * (C_pct / 100) * 1000,
    Treatment   = factor(Treatment, levels = c("Average", "Reduced")),
    Harvest     = factor(Harvest,   levels = c("Mar 12", "Apr 13")),
    Plot        = factor(Plot)
  )

# Expected: 17 labeled roots. Mar 12: 4 Average, 4 Reduced.
#           Apr 13: 4 Average, 5 Reduced. (Some collars had no root sample.)
cat("\n===== Labeled roots per treatment and timepoint (Fig. 5 legend) =====\n")
print(count(excess, Harvest, Treatment))
cat("All APE > 0:", all(excess$APE > 0), "\n")


###############################################################################
# STEP 4. Plot Figure 5B
###############################################################################
# The unlabeled root is not plotted: it defines the background (excess = 0).

fig5B <- ggplot(excess,
                aes(x = Harvest, y = xs_mg_per_g, fill = Treatment)) +
  geom_boxplot(position = position_dodge(width = 0.8), width = 0.6,
               alpha = 0.7, outlier.shape = NA) +   # every point is drawn
  geom_point(position = position_dodge(width = 0.8), size = 2, alpha = 0.5) +
  scale_fill_manual(values = c("Average" = "#440154FF",
                               "Reduced" = "#FDE725FF")) +
  labs(x = "Timepoint",
       y = expression(bold("Root excess "^{13}*"C (mg g"^{-1}*" root)")),
       fill = "Water") +
  theme_gray(base_size = 14) +
  theme(legend.position = "none",
        axis.title      = element_text(face = "bold"))

dir.create("figures", showWarnings = FALSE)
ggsave("figures/fig5B_root_excess13C_per_g.svg", fig5B, width = 4, height = 4)


###############################################################################
# STEP 5. Choice of scale: residual checks on original and log scale
###############################################################################
# Model: excess 13C ~ treatment x harvest, random intercept for plot.
# Residuals on the original scale are not normal (Shapiro p < 0.05), while
# those on the log scale are, so the analysis uses the log scale.
# Note: the fit is singular (plot variance estimated at ~0). This message is
# expected and does not affect the fixed-effect tests.

model_raw <- lmer(xs_mg_per_g ~ Treatment * Harvest + (1 | Plot),
                  data = excess)
model_log <- lmer(log(xs_mg_per_g) ~ Treatment * Harvest + (1 | Plot),
                  data = excess)

cat("\n===== Residual checks (Shapiro-Wilk and Levene p values) =====\n")
print(tibble(
  Scale     = c("original", "log"),
  Shapiro_p = c(shapiro.test(residuals(model_raw))$p.value,
                shapiro.test(residuals(model_log))$p.value),
  Levene_p  = c(car::leveneTest(xs_mg_per_g ~ Treatment * Harvest,
                                data = excess)[["Pr(>F)"]][1],
                car::leveneTest(log(xs_mg_per_g) ~ Treatment * Harvest,
                                data = excess)[["Pr(>F)"]][1])
))


###############################################################################
# STEP 6. Statistics: Type III ANOVA and Reduced / Average ratio
###############################################################################
# The interaction is not significant, so the precipitation effect is
# summarized over both harvests as a Reduced / Average ratio (emmeans notes
# "Results may be misleading due to involvement in interactions" because
# the model includes the interaction; this is expected here).

root_anova <- anova(model_log, type = 3)
cat("\n===== Root excess 13C per g, Type III ANOVA =====\n")
print(root_anova)

root_ratio <- emmeans(model_log, ~ Treatment, lmer.df = "satterthwaite") %>%
  pairs(reverse = TRUE, type = "response")
print(root_ratio)


###############################################################################
# STEP 7. Numbers reported in Results 3.4
###############################################################################

cat("\n===== Results 3.4 =====\n")
cat(sprintf("Precipitation: %.0f%% lower, F(%d,%.1f) = %.2f, p = %.3f\n",
            100 * (1 - summary(root_ratio)$ratio),
            root_anova["Treatment", "NumDF"], root_anova["Treatment", "DenDF"],
            root_anova["Treatment", "F value"], root_anova["Treatment", "Pr(>F)"]))
cat(sprintf("Timepoint:     F(%d,%.1f) = %.2f, p = %.3f\n",
            root_anova["Harvest", "NumDF"], root_anova["Harvest", "DenDF"],
            root_anova["Harvest", "F value"], root_anova["Harvest", "Pr(>F)"]))

sessionInfo()
