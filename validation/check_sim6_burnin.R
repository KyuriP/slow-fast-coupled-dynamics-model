# Burn-in check for Simulation 6. The lagged (synchronous) symptom process is
# computed exactly over all 512 states at fixed context values. The second
# eigenvalue gives the speed of mixing. The worst-case total variation after
# 50 steps is the distance from equilibrium at the end of the burn-in.
# The last part shows that the starting symptom states are forgotten for any
# context path.
# Run from the repository root: Rscript validation/check_sim6_burnin.R

source("R/revision_2026/00_parameters_uncentered01.R")
states <- as.matrix(expand.grid(rep(list(0:1), N)))
for (phi in c(0, 1)) for (P in c(-0.6, 0, 0.6)) {
  B <- omega; diag(B) <- phi
  K <- t(apply(states, 1, function(s) {
    p1 <- plogis(tau + as.vector(B %*% s) + gamma * P)
    apply(states, 1, function(x) prod(ifelse(x == 1, p1, 1 - p1)))
  }))
  l2 <- sort(Mod(eigen(K, only.values = TRUE)$values), decreasing = TRUE)[2]
  # worst-case total variation after 50 steps from any start
  K50 <- diag(nrow(K)); for (k in 1:50) K50 <- K50 %*% K
  pi <- K50[1, ]
  tv50 <- max(apply(K50, 1, function(r) 0.5 * sum(abs(r - pi))))
  cat(sprintf("phi = %d  P = %+.1f  second eigenvalue = %.3f  steps to 1e-3 ~ %d  worst TV after 50 steps = %.1e\n",
              phi, P, l2, ceiling(log(1e-3) / log(l2)), tv50))
}

# Bound that holds for any context path. Couple two copies of the lagged
# process that share the context path and the uniform draws. Context then
# cancels from the difference in linear predictors, and plogis changes by at
# most 1/4 per unit, so a symptom disagrees at the next occasion with
# probability at most sum_k |B_jk| / 4 over the symptoms k that disagree now.
# At each occasion, the expected number of disagreeing symptoms is at most
# lambda = max_k sum_j |B_jk| / 4 times its previous value. After 50
# occasions, two runs with the same context path but different starting
# states differ in distribution by at most N * lambda^50.
for (phi in c(0, 1)) {
  B <- omega; diag(B) <- phi
  lambda <- max(colSums(abs(B))) / 4
  cat(sprintf("phi = %d  contraction lambda = %.4f  bound after 50 occasions = %.1e\n",
              phi, lambda, N * lambda^50))
}
