# Check that letting symptoms keep their state with probability q leaves the
# stationary distribution of the fast layer unchanged. Reported in SI S1.
# All 512 states of the nine-symptom model are enumerated at P = 0.3.
# A synchronous update is checked for contrast and does not keep it.
# Run from the repository root: Rscript validation/check_lazy_update.R

source("R/revision_2026/00_parameters_uncentered01.R")

states <- as.matrix(expand.grid(rep(list(0:1), N)))
state_index <- function(s) sum(s * 2^(0:(N - 1))) + 1
P <- 0.3

# Distribution implied by the logistic conditionals
log_weight <- states %*% (tau + gamma * P) + 0.5 * rowSums((states %*% omega) * states)
target <- exp(log_weight - max(log_weight))
target <- target / sum(target)

# Transition matrix for one update of symptom i, kept with probability q
site_kernel <- function(i, q) {
  K <- matrix(0, 2^N, 2^N)
  for (a in seq_len(2^N)) {
    s <- states[a, ]
    p1 <- plogis(tau[i] + sum(omega[i, ] * s) + gamma[i] * P)
    s1 <- s; s1[i] <- 1
    s0 <- s; s0[i] <- 0
    K[a, state_index(s1)] <- K[a, state_index(s1)] + (1 - q) * p1
    K[a, state_index(s0)] <- K[a, state_index(s0)] + (1 - q) * (1 - p1)
    K[a, a] <- K[a, a] + q
  }
  K
}

for (q in c(0, 0.5, 0.9)) {
  Ks <- lapply(seq_len(N), site_kernel, q = q)
  K_single <- Reduce(`+`, Ks) / N     # one randomly chosen symptom per step
  K_sweep <- Reduce(`%*%`, Ks)        # one sweep in fixed order
  err_single <- max(abs(t(target) %*% K_single - t(target)))
  err_sweep <- max(abs(t(target) %*% K_sweep - t(target)))
  lambda2 <- sort(Mod(eigen(K_single, only.values = TRUE)$values), decreasing = TRUE)[2]
  cat(sprintf("q = %.1f  max error single update = %.1e, sweep = %.1e, second eigenvalue = %.4f\n",
              q, err_single, err_sweep, lambda2))
}

# For contrast, a synchronous update in which every symptom responds to the
# states of the previous step. This is not the update used in the paper.
sync_kernel <- matrix(0, 2^N, 2^N)
for (a in seq_len(2^N)) {
  s <- states[a, ]
  p1 <- plogis(tau + as.vector(omega %*% s) + gamma * P)
  sync_kernel[a, ] <- apply(states, 1, function(x) prod(ifelse(x == 1, p1, 1 - p1)))
}
ev <- eigen(t(sync_kernel))
pi_sync <- Re(ev$vectors[, 1]); pi_sync <- pi_sync / sum(pi_sync)
cat(sprintf("Synchronous update  max |pi_sync - target| = %.1e, total variation = %.3f\n",
            max(abs(pi_sync - target)), 0.5 * sum(abs(pi_sync - target))))
cat(sprintf("Mean active symptoms  target = %.3f, synchronous = %.3f\n",
            sum(target * rowSums(states)), sum(pi_sync * rowSums(states))))
