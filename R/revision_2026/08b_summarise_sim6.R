# Summaries for Simulation 6, computed from the saved raw estimates.
# Rates are computed per replicate first, so Monte Carlo SEs treat the
# replicate, not the single edge, as the independent unit.
# Usage: Rscript R/revision_2026/08b_summarise_sim6.R [results dir ...]
# Also sourced at the end of 08_sim_lagged_context.R.

suppressPackageStartupMessages(library(dplyr))

summarise_sim6 <- function(out_dir) {
  raw <- readRDS(file.path(out_dir, "sim6_raw.rds"))$raw

  per_rep <- raw |>
    group_by(cond, label, rho, estimator, edge_type, rep) |>
    summarise(bias = mean(error),
              mse = mean(error^2),
              rate_sig = mean(sig),
              coverage = mean(covered),
              .groups = "drop")

  summary_tbl <- per_rep |>
    group_by(cond, label, rho, estimator, edge_type) |>
    summarise(bias_mean = mean(bias), bias_mcse = sd(bias) / sqrt(n()),
              rmse = sqrt(mean(mse)),
              rate_sig_mean = mean(rate_sig), rate_sig_mcse = sd(rate_sig) / sqrt(n()),
              coverage_mean = mean(coverage), coverage_mcse = sd(coverage) / sqrt(n()),
              n_reps = n(),
              .groups = "drop")

  write.csv(summary_tbl, file.path(out_dir, "sim6_summary.csv"), row.names = FALSE)
  invisible(summary_tbl)
}

if (sys.nframe() == 0) {
  dirs <- commandArgs(trailingOnly = TRUE)
  if (length(dirs) == 0) dirs <- c("res/revision_2026/sim6", "res/revision_2026/sim6_phi1")
  for (d in dirs) {
    s <- summarise_sim6(d)
    cat(sprintf("%s: %d rows, largest MCSE of a rate %.4f\n", d, nrow(s),
                max(s$rate_sig_mcse, s$coverage_mcse, na.rm = TRUE)))
  }
}
