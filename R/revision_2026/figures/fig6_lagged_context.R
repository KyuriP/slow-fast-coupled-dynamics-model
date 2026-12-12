# Simulation 6 figure. Lagged networks with persistent context.
# Panel A shows how often a truly absent lagged edge is significant at p < .05.
# Panel B shows the estimated own lag, whose true value is phi.
# Error bars are 2 Monte Carlo SE across replicates.
# Usage: Rscript R/revision_2026/figures/fig6_lagged_context.R [results dir]
# The default is res/revision_2026/sim6. Pass sim6_pilot to check the layout.

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

source("R/revision_2026/figures/theme_publication.R")   # theme_pub(), panel_title()

args <- commandArgs(trailingOnly = TRUE)
res_dir <- if (length(args) >= 1) args[1] else "res/revision_2026/sim6"
sim6 <- readRDS(file.path(res_dir, "sim6_raw.rds"))
raw <- sim6$raw
phi <- sim6$settings$phi
n_reps <- sim6$settings$n_reps

cond_labels <- c(
  "1" = "None",
  "2" = "Stable",
  "3" = "Within\n\u03c1 = 0",
  "4" = "Within\n\u03c1 = 0.5",
  "5" = "Within\n\u03c1 = 0.8",
  "6" = "Within\n\u03c1 = 0.95",
  "7" = "Stable +\n\u03c1 = 0.8"
)

est_labels <- c(
  E1_cross   = "Cross-lags only",
  E2_ownlag  = "With own lag",
  E3_person  = "Person intercepts",
  E4_mu      = "Stable context known",
  E5_context = "Context known"
)

pal_est <- c(
  E1_cross   = col_naive,
  E2_ownlag  = "#8C3A0B",
  E3_person  = col_on,
  E4_mu      = "#C9A13B",
  E5_context = col_adjusted
)

dodge <- position_dodge(width = 0.7)

# Panel A. False positive rate on zero edges, computed per replicate first
fp <- raw |>
  filter(edge_type == "zero") |>
  group_by(cond, estimator, rep) |>
  summarise(rate = mean(sig), .groups = "drop") |>
  group_by(cond, estimator) |>
  summarise(mean = mean(rate), mcse = sd(rate) / sqrt(n()), .groups = "drop") |>
  mutate(cond = factor(cond, levels = names(cond_labels)),
         estimator = factor(estimator, levels = names(est_labels)))

pA <- ggplot(fp, aes(cond, mean, colour = estimator)) +
  geom_hline(yintercept = 0.05, linetype = "dashed", colour = "grey55", linewidth = 0.45) +
  geom_pointrange(aes(ymin = mean - 2 * mcse, ymax = mean + 2 * mcse),
                  position = dodge, size = 0.3, linewidth = 0.5) +
  scale_colour_manual(values = pal_est, labels = est_labels, limits = names(est_labels), name = NULL, drop = FALSE) +
  scale_x_discrete(labels = cond_labels) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                     limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
  labs(title = panel_title("A", "Truly absent lagged edges with p < .05"),
       x = "Context", y = "Rate") +
  theme_pub(base_size = 10)

# Panel B. Own lag. E1 does not estimate it, but stays in the shared legend.
own <- raw |>
  filter(edge_type == "own_lag") |>
  group_by(cond, estimator, rep) |>
  summarise(est = mean(est), .groups = "drop") |>
  group_by(cond, estimator) |>
  summarise(mean = mean(est), mcse = sd(est) / sqrt(n()), .groups = "drop") |>
  mutate(cond = factor(cond, levels = names(cond_labels)),
         estimator = factor(estimator, levels = names(est_labels)))

pB <- ggplot(own, aes(cond, mean, colour = estimator)) +
  geom_hline(yintercept = phi, linetype = "dashed", colour = "grey55", linewidth = 0.45) +
  geom_pointrange(aes(ymin = mean - 2 * mcse, ymax = mean + 2 * mcse),
                  position = dodge, size = 0.3, linewidth = 0.5) +
  scale_colour_manual(values = pal_est, labels = est_labels, limits = names(est_labels), name = NULL, drop = FALSE) +
  scale_x_discrete(labels = cond_labels) +
  labs(title = panel_title("B", "Estimated own lag"),
       x = "Context", y = "Mean estimate") +
  theme_pub(base_size = 10)

p <- (pA / pB) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

out_name <- if (phi == 0) "Figure6_lagged_context" else paste0("Figure6_lagged_context_phi", phi)
if (n_reps < 200) out_name <- paste0(out_name, "_pilot")
dir.create("figs/revision_2026", recursive = TRUE, showWarnings = FALSE)
ggsave(file.path("figs/revision_2026", paste0(out_name, ".pdf")), p, width = 8, height = 7.5, device = cairo_pdf)
ggsave(file.path("figs/revision_2026", paste0(out_name, ".png")), p, width = 8, height = 7.5, dpi = 300)
cat("Saved figs/revision_2026/", out_name, ".pdf\n", sep = "")
