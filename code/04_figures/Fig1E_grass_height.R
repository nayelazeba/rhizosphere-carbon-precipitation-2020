###############################################################################
# Figure 1E: Grass height through the 2019-2020 growing season
#            under average and reduced precipitation
#
# Also produces the numbers reported in Results section 3.1 and Fig. 1:
#   - plots per treatment (Fig. 1 legend; Step 2)
#   - precipitation x date interaction, F(9,126) (Step 4)
#   - Reduced / Average at each date: "18-33% greater" and the dates marked
#     with asterisks on the panel (Step 5)
#
# Input : data/plant_height.txt
# Output: figures/fig1E_grass_height.svg
#
###############################################################################

library(tidyverse) 
library(lmerTest)    # lmer() with Satterthwaite df and Type III ANOVA
library(emmeans)     # treatment comparisons at each date

# emmeans uses the same df method (Satterthwaite) as anova() in Step 4
emm_options(lmer.df = "satterthwaite")


###############################################################################
# STEP 1. Read the grass height data
###############################################################################
# One row per plant measurement: the three tallest Avena plants in each plot,
# on each of 10 dates. Columns used:
#   Date      : measurement date (m/d/yy)
#   Plot      : plot ID
#   Treatment : precipitation treatment, "F" (full) or "H" (half)
#   H_cm      : plant height (cm)

height <- read.table("data/plant_height.txt", sep = "\t", header = TRUE)

height <- height %>%
  mutate(
    Date          = as.Date(Date, format = "%m/%d/%y"),
    Precipitation = case_when(Treatment == "F" ~ "Average",
                              Treatment == "H" ~ "Reduced"),
    Precipitation = factor(Precipitation, levels = c("Average", "Reduced")),
    Plot          = as.character(Plot)
  )

# Expected: 480 measurements = 16 plots x 10 dates x 3 plants
cat("Plots:", n_distinct(height$Plot),
    "| dates:", n_distinct(height$Date),
    "| measurements:", nrow(height), "\n")


###############################################################################
# STEP 2. One value per plot per date
###############################################################################
# Precipitation was applied to plots, so the plot is the replicate.
# The three plants measured in a plot on a date are averaged.

plot_means <- height %>%
  filter(!is.na(H_cm)) %>%
  group_by(Plot, Precipitation, Date) %>%
  summarise(n_plants = n(),
            H_cm     = mean(H_cm),
            .groups  = "drop") %>%
  mutate(Date_f = factor(Date))   # date as a categorical factor for the model

# Expected: 160 plot x date values; 8 Average and 8 Reduced plots
cat("\n===== Plots per treatment (Fig. 1 legend) =====\n")
print(count(distinct(plot_means, Plot, Precipitation), Precipitation))


###############################################################################
# STEP 3. Plot Figure 1E
###############################################################################
# Box plots and points show the plot means from Step 2 (the values tested).
# x-axis labels are the dates in order, e.g. "Nov 26 '19".

plot_means <- plot_means %>%
  arrange(Date) %>%
  mutate(Date_Label = format(Date, "%b %d\n'%y"),
         Date_Label = factor(Date_Label, levels = unique(Date_Label)))

fig1E <- ggplot(plot_means,
                aes(x = Date_Label, y = H_cm, fill = Precipitation)) +
  geom_boxplot(position = position_dodge(width = 0.8),
               width = 0.7, alpha = 0.6,
               outlier.shape = NA) +   # every point is drawn by geom_point
  geom_point(position = position_dodge(width = 0.8),
             size = 1, alpha = 0.6, show.legend = FALSE) +
  scale_fill_viridis_d(option = "D", name = "Precipitation") +
  scale_y_log10(breaks = c(10, 20, 50, 100),
                # extra space above the boxes for the significance asterisks
                expand = expansion(mult = c(0.05, 0.12))) +
  labs(x = "Date", y = "Grass height (cm)") +
  theme_gray(base_size = 14) +
  theme(panel.grid.minor = element_blank(),
        legend.position  = "none",
        axis.title       = element_text(face = "bold"),
        axis.text.x      = element_text(angle = 45, hjust = 1))

dir.create("figures", showWarnings = FALSE)
ggsave("figures/fig1E_grass_height.svg", fig1E, width = 9, height = 4.5)


###############################################################################
# STEP 4. Mixed model: precipitation x date
###############################################################################
# log(height) ~ precipitation x date (date as a factor, 10 levels),
# random intercept for plot. Type III ANOVA with Satterthwaite df.
# log() is written inside the formula so that emmeans (Step 5) can
# back-transform differences to Reduced / Average ratios.

height_model <- lmer(log(H_cm) ~ Precipitation * Date_f + (1 | Plot),
                     data = plot_means)

height_anova <- anova(height_model, type = 3)

cat("\n===== Type III ANOVA =====\n")
print(height_anova)

cat(sprintf("\nPrecipitation x date: F(%d,%.0f) = %.2f, p = %.2g\n",
            height_anova["Precipitation:Date_f", "NumDF"],
            height_anova["Precipitation:Date_f", "DenDF"],
            height_anova["Precipitation:Date_f", "F value"],
            height_anova["Precipitation:Date_f", "Pr(>F)"]))


###############################################################################
# STEP 5. Reduced vs Average on each date
###############################################################################
# Ratio of Reduced to Average (back-transformed from the log scale) on each
# of the 10 dates. P values are Holm-adjusted across the 10 dates
# (by = NULL pools the dates into one family of 10 tests).
# Dates with adjusted p < 0.05 are the ones marked with asterisks on Fig. 1E:
#   * p < 0.05   ** p < 0.01   *** p < 0.001

height_contrasts <- emmeans(height_model, ~ Precipitation | Date_f) %>%
  contrast(list("Reduced/Average" = c(-1, 1))) %>%
  summary(by = NULL, adjust = "holm", infer = TRUE, type = "response")

cat("\n===== Reduced / Average on each date (Holm-adjusted) =====\n")
print(height_contrasts)

height_by_date <- as_tibble(height_contrasts) %>%
  transmute(
    Date             = Date_f,
    percent_greater  = round(100 * (ratio - 1)),
    p_holm           = p.value,
    asterisks        = case_when(p_holm < 0.001 ~ "***",
                                 p_holm < 0.01  ~ "**",
                                 p_holm < 0.05  ~ "*",
                                 TRUE           ~ "")
  )

cat("\n===== Height difference and significance by date (Results 3.1; Fig. 1E) =====\n")
print(height_by_date)

sessionInfo()
