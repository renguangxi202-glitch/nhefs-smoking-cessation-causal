# =============================================================================
# 05_figures.R - publication-ready figures for the NHEFS causal analysis
# =============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(patchwork)
  library(scales)
})

pal <- c(navy = "#1b3a5c", teal = "#2a9d8f", gold = "#e9c46a",
         coral = "#e76f51", grey = "#6b7280", light = "#e5e7eb")
pc <- function(x) unname(pal[[x]])
theme_pub <- function(base_size = 11) {
  theme_minimal(base_size = base_size) +
    theme(
      plot.background = element_rect(fill = "white", colour = NA),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = "#eceff3", linewidth = 0.35),
      axis.text = element_text(colour = "#374151"),
      axis.title = element_text(colour = "#1f2937"),
      plot.title = element_text(face = "bold", colour = pal["navy"], size = rel(1.16)),
      plot.subtitle = element_text(colour = "#4b5563", size = rel(0.95)),
      plot.caption = element_text(colour = "#6b7280", hjust = 0, size = rel(0.82)),
      legend.position = "top",
      legend.title = element_blank(),
      strip.text = element_text(face = "bold", colour = pal["navy"], size = rel(0.98)),
      plot.margin = margin(12, 16, 10, 12)
    )
}

# ---- Figure 1: covariate balance (Love plot) --------------------------------------
bal <- read.csv("outputs/tables/balance_table.csv", check.names = FALSE)
bal_long <- bal %>%
  select(label, abs_smd_before, abs_smd_after) %>%
  pivot_longer(cols = c(abs_smd_before, abs_smd_after),
               names_to = "stage", values_to = "abs_smd") %>%
  mutate(stage = factor(ifelse(stage == "abs_smd_before",
                               "Before weighting (unadjusted)",
                               "After stabilized IPTW"),
                        levels = c("Before weighting (unadjusted)",
                                   "After stabilized IPTW")))

bal_order <- bal$label[order(bal$abs_smd_before)]
bal_long$label <- factor(bal_long$label, levels = bal_order)
max_before <- max(bal$abs_smd_before)
max_after <- max(bal$abs_smd_after)
max_x <- max(bal_long$abs_smd) * 1.10

p1 <- ggplot(bal_long, aes(x = abs_smd, y = label, colour = stage, shape = stage)) +
  geom_vline(xintercept = 0.1, linetype = "dashed", colour = pc("coral"), linewidth = 0.45) +
  geom_point(size = 2.7) +
  scale_colour_manual(values = c("Before weighting (unadjusted)" = pc("coral"),
                                 "After stabilized IPTW" = pc("teal"))) +
  scale_shape_manual(values = c(16, 17)) +
  scale_x_continuous(limits = c(0, max_x), expand = expansion(mult = c(0.01, 0.02))) +
  labs(
    title = "Covariate balance before and after inverse probability of treatment weighting",
    subtitle = sprintf("Maximum |SMD|: %.3f before weighting \u2192 %.3f after stabilized IPTW (dashed line = 0.10 threshold)",
                       max_before, max_after),
    x = "Absolute standardized mean difference",
    y = NULL,
    caption = "NHEFS analytic cohort (n = 1,566). SMDs computed for all 18 model covariates, including quadratic and dummy terms."
  ) +
  theme_pub()
ggsave("outputs/figures/fig1_balance_love.png", p1,
       width = 9.4, height = 6.8, dpi = 220, bg = "white")

# ---- Figure 2: propensity-score overlap -------------------------------------------
ps <- read.csv("outputs/tables/propensity_scores.csv")
diag <- read.csv("outputs/tables/weight_diagnostics.csv")
diag_val <- function(metric) diag$value[diag$metric == metric]

ps$group <- factor(ifelse(ps$qsmk == 1, "Quit smoking (1971\u20131982)", "Continued smoking"),
                   levels = c("Continued smoking", "Quit smoking (1971\u20131982)"))

p2 <- ggplot(ps, aes(x = ps, fill = group, colour = group)) +
  geom_density(alpha = 0.26, linewidth = 0.8, adjust = 1.0) +
  geom_vline(xintercept = diag_val("ps_min"), linetype = "dotted",
             colour = pc("grey"), linewidth = 0.4) +
  geom_vline(xintercept = diag_val("ps_max"), linetype = "dotted",
             colour = pc("grey"), linewidth = 0.4) +
  scale_fill_manual(values = c("Continued smoking" = pc("grey"),
                               "Quit smoking (1971\u20131982)" = pc("teal"))) +
  scale_colour_manual(values = c("Continued smoking" = pc("grey"),
                                 "Quit smoking (1971\u20131982)" = pc("teal"))) +
  scale_x_continuous(labels = percent_format(accuracy = 1),
                     breaks = seq(0, 0.8, by = 0.2),
                     expand = expansion(mult = c(0.01, 0.02))) +
  coord_cartesian(xlim = c(0, 0.85)) +
  labs(
    title = "Propensity-score overlap between treatment groups",
    subtitle = sprintf("PS model AUC = %.2f; estimated PS range %.1f%%\u2013%.1f%%; no trimming of the analytic cohort",
                       diag_val("ps_auc"), 100 * diag_val("ps_min"), 100 * diag_val("ps_max")),
    x = "Estimated propensity score P(quit smoking | baseline confounders)",
    y = "Density",
    caption = "Dotted lines mark the minimum and maximum estimated propensity scores in the analytic cohort."
  ) +
  theme_pub()
ggsave("outputs/figures/fig2_ps_overlap.png", p2,
       width = 8.6, height = 5.8, dpi = 220, bg = "white")

# ---- Figure 3: estimator forest plot ----------------------------------------------
est <- read.csv("outputs/tables/estimator_results.csv", stringsAsFactors = FALSE)
est$is_primary <- est$estimator == "aipw"
est$label <- factor(est$label, levels = rev(est$label))
max_hi <- max(est$ci_high)
text_x <- max_hi + 0.18

p3 <- ggplot(est, aes(x = estimate_kg, y = label)) +
  geom_errorbar(aes(xmin = ci_low, xmax = ci_high, colour = is_primary),
                width = 0.18, linewidth = 0.75, orientation = "y") +
  geom_point(aes(colour = is_primary), size = 3.1) +
  geom_text(aes(x = text_x, label = sprintf("%.2f (%.2f, %.2f)", estimate_kg, ci_low, ci_high)),
            hjust = 0, size = 3.05, colour = "#374151") +
  scale_colour_manual(values = c("FALSE" = pc("navy"), "TRUE" = pc("teal")), guide = "none") +
  scale_x_continuous(limits = c(min(est$ci_low) - 0.15, max(est$ci_high) + 2.35),
                     breaks = seq(0, 5, by = 1), expand = expansion(mult = c(0.01, 0.01))) +
  labs(
    title = "Estimated effect of smoking cessation on 10-year weight change",
    subtitle = "Mean difference in weight change (kg), quit smoking vs continued smoking; all models adjust for the same pre-specified confounders",
    x = "Mean difference in 10-year weight change, kg (95% percentile bootstrap CI)",
    y = NULL,
    caption = "AIPW highlighted in teal. Estimates shown with 95% percentile bootstrap CIs from 1,000 participant-level resamples."
  ) +
  theme_pub()
ggsave("outputs/figures/fig3_estimator_forest.png", p3,
       width = 11.0, height = 5.4, dpi = 220, bg = "white")

# ---- Figure 4: weight distributions -----------------------------------------------
p4a <- ggplot(ps, aes(x = w_un)) +
  geom_histogram(bins = 45, fill = pc("navy"), colour = "white", linewidth = 0.25, alpha = 0.85) +
  geom_vline(xintercept = diag_val("w_un_p99"), linetype = "dashed",
             colour = pc("coral"), linewidth = 0.55) +
  geom_vline(xintercept = diag_val("trunc_upper"), linetype = "dotted",
             colour = pc("coral"), linewidth = 0.55) +
  labs(title = "Unstabilized IPTW weights",
       subtitle = sprintf("Range %.2f\u2013%.2f; 99th percentile = %.2f (dashed); truncation cap = %.2f (dotted)",
                          min(ps$w_un), max(ps$w_un), diag_val("w_un_p99"), diag_val("trunc_upper")),
       x = "Weight (unstabilized)", y = "Participants") +
  theme_pub(base_size = 10)

p4b <- ggplot(ps, aes(x = w_st)) +
  geom_histogram(bins = 45, fill = pc("teal"), colour = "white", linewidth = 0.25, alpha = 0.85) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = pc("grey"), linewidth = 0.55) +
  labs(title = "Stabilized IPTW weights",
       subtitle = sprintf("Mean %.2f; range %.2f\u2013%.2f; effective sample size %.0f of %d",
                          mean(ps$w_st), min(ps$w_st), max(ps$w_st),
                          diag_val("ess_total_stabilized"), nrow(ps)),
       x = "Stabilized weight", y = "Participants") +
  theme_pub(base_size = 10)

p4 <- p4a + p4b +
  plot_annotation(
    title = "Distribution of inverse probability of treatment weights",
    subtitle = "Stabilized weights have mean near 1 and reduce the influence of extreme propensity scores",
    caption = sprintf("Weights estimated from logistic propensity-score model; %d of %d participants (%.1f%%) had unstabilized weights outside the 1st\u201399th percentile range.",
                      as.integer(diag_val("n_truncated")), nrow(ps), diag_val("pct_truncated")),
    theme = theme_pub()
  )
ggsave("outputs/figures/fig4_weight_diagnostics.png", p4,
       width = 10.6, height = 5.2, dpi = 220, bg = "white")

# ---- Figure 5: exploratory subgroup forest ----------------------------------------
sub <- read.csv("outputs/tables/subgroup_results.csv", stringsAsFactors = FALSE)
sub$subgroup_variable <- factor(
  sub$subgroup_variable,
  levels = c("Sex", "Baseline smoking intensity", "Age at baseline"),
  labels = c("Sex", "Smoking intensity (cig/day)", "Age at baseline")
)
level_order <- c("Male", "Female", "<20 cig/day", ">=20 cig/day", "<45 years", ">=45 years")
sub$level <- factor(sub$level, levels = rev(level_order[level_order %in% sub$level]))
overall_aipw <- sub$overall_aipw_kg[1]

p5 <- ggplot(sub, aes(x = aipw_estimate_kg, y = level, colour = subgroup_variable)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = pc("grey"), linewidth = 0.45) +
  geom_vline(xintercept = overall_aipw, linetype = "dotted", colour = pc("teal"), linewidth = 0.55) +
  geom_errorbar(aes(xmin = ci_low, xmax = ci_high), width = 0.16, linewidth = 0.75, orientation = "y") +
  geom_point(size = 2.9) +
  facet_wrap(~ subgroup_variable, ncol = 1, scales = "free_y") +
  scale_colour_manual(values = c("Sex" = pc("navy"),
                                 "Smoking intensity (cig/day)" = pc("teal"),
                                 "Age at baseline" = pc("coral")), guide = "none") +
  scale_x_continuous(limits = c(0, 6), breaks = seq(0, 6, by = 1)) +
  labs(
    title = "Exploratory subgroup estimates of smoking cessation on 10-year weight change",
    subtitle = sprintf("AIPW within subgroup; dotted line = overall AIPW estimate (%.2f kg)", overall_aipw),
    x = "AIPW mean difference, kg (95% CI)",
    y = NULL,
    caption = "Exploratory, pointwise 95% CIs from AIPW influence-function standard errors; not adjusted for multiplicity or formal interaction testing."
  ) +
  theme_pub()
ggsave("outputs/figures/fig5_subgroup_forest.png", p5,
       width = 9.2, height = 6.4, dpi = 220, bg = "white")

cat("Figures written to outputs/figures/:\n")
print(list.files("outputs/figures", pattern = "\\.png$"))