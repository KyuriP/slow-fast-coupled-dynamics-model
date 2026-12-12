# Simulation 6. Persistent context and lagged symptom networks.
# People are observed repeatedly. Symptoms depend on all symptoms at the
# previous occasion and on a context with stable and autocorrelated parts.
# The lagged couplings are omega from 00_parameters_uncentered01.R in every
# condition. Five nodewise estimators are compared.
# The design is in R/revision_2026/sim6_design.txt.
#
# Usage: Rscript R/revision_2026/08_sim_lagged_context.R [n_reps] [n_cores] [phi]
# Runs with fewer than 200 replicates write to res/revision_2026/sim6_pilot.

suppressPackageStartupMessages({
  library(dplyr)
  library(parallel)
})

source("R/revision_2026/00_parameters_uncentered01.R")  # tau (+1.3 shift), omega, gamma, symptoms, N

args <- commandArgs(trailingOnly = TRUE)
n_reps  <- if (length(args) >= 1) as.integer(args[1]) else 20L
n_cores <- if (length(args) >= 2) as.integer(args[2]) else 1L
phi     <- if (length(args) >= 3) as.numeric(args[3]) else 0

# ------------------------------------------------------------------------
# Settings
# ------------------------------------------------------------------------
n_person <- 200L
T_obs    <- 50L
T_burn   <- 50L

conditions <- tibble::tribble(
  ~cond, ~label,                ~sigma_b, ~sigma_w, ~rho,
  1L,    "none",                0,        0,        0,
  2L,    "stable",              0.35,     0,        0,
  3L,    "within_transient",    0,        0.35,     0,
  4L,    "within_moderate",     0,        0.35,     0.5,
  5L,    "within_persistent",   0,        0.35,     0.8,
  6L,    "within_very_slow",    0,        0.35,     0.95,
  7L,    "stable_persistent",   0.25,     0.25,     0.8
)

estimators <- c("E1_cross", "E2_ownlag", "E3_person", "E4_mu", "E5_context")

# True lagged coupling matrix, with the own lag on the diagonal
B_true <- omega
diag(B_true) <- phi

# ------------------------------------------------------------------------
# Generate one panel
# ------------------------------------------------------------------------
simulate_panel <- function(sigma_b, sigma_w, rho) {
  n_total <- T_burn + T_obs + 1L
  mu <- rnorm(n_person, 0, sigma_b)
  P <- matrix(0, n_person, n_total)
  P[, 1] <- mu + rnorm(n_person, 0, sigma_w)
  for (t in 2:n_total) {
    P[, t] <- mu + rho * (P[, t - 1] - mu) +
      sigma_w * sqrt(1 - rho^2) * rnorm(n_person)
  }

  S <- array(0L, c(n_person, N, n_total))
  S[, , 1] <- rbinom(n_person * N, 1, 0.5)
  for (t in 2:n_total) {
    eta <- sweep(S[, , t - 1] %*% t(B_true), 2, tau, "+") + outer(P[, t], gamma)
    S[, , t] <- rbinom(n_person * N, 1, plogis(eta))
  }

  # Keep the last T_obs occasions and their lagged predictors
  keep <- (T_burn + 2L):n_total
  y   <- do.call(rbind, lapply(keep, function(t) S[, , t]))
  lag <- do.call(rbind, lapply(keep, function(t) S[, , t - 1]))
  colnames(y) <- colnames(lag) <- symptoms
  list(y = y, lag = lag,
       person = rep(seq_len(n_person), times = length(keep)),
       mu = rep(mu, times = length(keep)),
       P = as.vector(P[, keep]))
}

# ------------------------------------------------------------------------
# Fit one node with one estimator
# ------------------------------------------------------------------------
fit_node <- function(d, j, est) {
  df <- as.data.frame(d$lag)
  names(df) <- paste0("L", seq_len(N))
  df$y <- d$y[, j]
  preds <- names(df)[1:N]
  if (est == "E1_cross") preds <- preds[-j]
  if (est == "E4_mu" && sd(d$mu) > 0) { df$mu <- d$mu; preds <- c(preds, "mu") }
  if (est == "E5_context" && sd(d$P) > 0) { df$P <- d$P; preds <- c(preds, "P") }

  n_dropped <- NA_integer_
  if (est == "E3_person") {
    df$person <- factor(d$person)
    varies <- tapply(df$y, df$person, function(v) length(unique(v)) > 1)
    n_dropped <- sum(!varies)
    df <- df[df$person %in% names(varies)[varies], , drop = FALSE]
    df$person <- droplevels(df$person)
    form <- as.formula(paste("y ~ 0 +", paste(preds, collapse = " + "), "+ person"))
  } else {
    form <- as.formula(paste("y ~", paste(preds, collapse = " + ")))
  }

  fit <- suppressWarnings(glm(form, data = df, family = binomial()))
  cf <- summary(fit)$coefficients
  lag_rows <- intersect(paste0("L", seq_len(N)), rownames(cf))
  tibble(node = j,
         pred = as.integer(sub("L", "", lag_rows)),
         est = cf[lag_rows, 1],
         se  = cf[lag_rows, 2],
         converged = fit$converged,
         n_dropped = n_dropped)
}

# ------------------------------------------------------------------------
# One replicate of one condition
# ------------------------------------------------------------------------
run_one <- function(c_row, r) {
  set.seed(6000L * c_row$cond + r)
  d <- simulate_panel(c_row$sigma_b, c_row$sigma_w, c_row$rho)
  out <- lapply(estimators, function(est) {
    bind_rows(lapply(seq_len(N), function(j) fit_node(d, j, est))) |>
      mutate(estimator = est)
  })
  bind_rows(out) |>
    mutate(cond = c_row$cond, rep = r,
           prevalence = mean(d$y))
}

tasks <- expand.grid(cond = conditions$cond, rep = seq_len(n_reps))
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

cat(sprintf("Simulation 6. %d conditions x %d replicates, phi = %g, %d cores.\n",
            nrow(conditions), n_reps, phi, n_cores))

res_list <- mclapply(seq_len(nrow(tasks)), function(k) {
  c_row <- conditions[conditions$cond == tasks$cond[k], ]
  run_one(c_row, tasks$rep[k])
}, mc.cores = n_cores)

failed <- vapply(res_list, function(x) inherits(x, "try-error"), logical(1))
if (any(failed)) stop(sprintf("%d of %d tasks failed.", sum(failed), length(failed)))

raw <- bind_rows(res_list) |>
  left_join(conditions, by = "cond") |>
  mutate(truth = B_true[cbind(node, pred)],
         edge_type = case_when(node == pred ~ "own_lag",
                               truth != 0   ~ "nonzero",
                               TRUE         ~ "zero"),
         error = est - truth,
         sig = abs(est / se) > qnorm(0.975),
         covered = abs(error) <= qnorm(0.975) * se)

# ------------------------------------------------------------------------
# Summaries
# ------------------------------------------------------------------------
summary_tbl <- raw |>
  group_by(cond, label, rho, estimator, edge_type) |>
  summarise(bias = mean(error),
            rmse = sqrt(mean(error^2)),
            rate_sig = mean(sig),
            coverage = mean(covered),
            mcse_coverage = sqrt(coverage * (1 - coverage) / n()),
            n_estimates = n(),
            .groups = "drop")

# Mean bias per replicate across zero edges is the cleanest confounding signal
rep_tbl <- raw |>
  filter(edge_type == "zero") |>
  group_by(cond, label, estimator, rep) |>
  summarise(mean_zero_edge = mean(est), .groups = "drop") |>
  group_by(cond, label, estimator) |>
  summarise(mean = mean(mean_zero_edge),
            mcse = sd(mean_zero_edge) / sqrt(n()),
            .groups = "drop")

out_dir <- if (n_reps < 200L) "res/revision_2026/sim6_pilot" else "res/revision_2026/sim6"
if (phi != 0) out_dir <- paste0(out_dir, "_phi", phi)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

saveRDS(list(raw = raw, conditions = conditions, B_true = B_true,
             settings = list(n_person = n_person, T_obs = T_obs, T_burn = T_burn,
                             n_reps = n_reps, phi = phi)),
        file.path(out_dir, "sim6_raw.rds"))
write.csv(summary_tbl, file.path(out_dir, "sim6_summary.csv"), row.names = FALSE)
write.csv(rep_tbl, file.path(out_dir, "sim6_zero_edges.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))

cat("\nNonconverged fits:", sum(!raw$converged[!duplicated(raw[c("cond", "rep", "estimator", "node")])]), "\n")
cat("Mean prevalence by condition:\n")
print(raw |> distinct(cond, rep, prevalence) |> group_by(cond) |>
        summarise(prevalence = mean(prevalence)))
cat("\nZero-edge estimates (mean across replicates):\n")
print(as.data.frame(rep_tbl), digits = 3)
cat("\nSaved to", out_dir, "\n")
