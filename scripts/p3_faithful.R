# scripts/p3_faithful.R
# Fit Gibbs and CAVI to Old Faithful waiting times, K=2

source("scripts/gibbs.R")
source("scripts/cavi.R")

y <- faithful$waiting
K <- 2

# --- Gibbs: 4 chains ---
n_iter  <- 5000
burn_in <- 1000
set.seed(42)
chains <- lapply(1:4, function(i) gibbs_mixture(y, K, n_iter = n_iter, burn_in = burn_in, seed = i * 10))

# Fix label switching: sort mu columns by posterior mean within each chain
chains <- lapply(chains, function(ch) {
  ord <- order(colMeans(ch$mu_store))
  ch$mu_store <- ch$mu_store[, ord]
  ch$mu_hat   <- ch$mu_hat[ord]
  ch
})

# Combine chains into coda mcmc.list for diagnostics
chain_list <- lapply(chains, function(ch) mcmc(ch$mu_store))
mc_list    <- mcmc.list(chain_list)

# Gelman-Rubin diagnostic
gr <- gelman.diag(mc_list)

# ESS
ess_vals <- effectiveSize(mc_list)

# Computation time for Gibbs (single chain)
t_gibbs <- system.time(
  gibbs_mixture(y, K, n_iter = n_iter, burn_in = burn_in, seed = 99)
)[["elapsed"]]

# Trace plots
par(mfrow = c(2, 2))
for (k in 1:K) {
  ts.plot(do.call(cbind, lapply(chains, function(ch) ch$mu_store[, k])),
          col = 1:4, main = paste0("Trace: mu_", k), ylab = paste0("mu_", k), xlab = "Iteration")
}

# --- CAVI ---
t_cavi <- system.time(
  cavi_fit <- cavi_mixture(y, K, seed = 42)
)[["elapsed"]]

# Sort CAVI means to match label convention
cavi_ord     <- order(cavi_fit$mu_hat)
cavi_mu_sort <- cavi_fit$mu_hat[cavi_ord]

# ELBO convergence plot
par(mfrow = c(1, 1))
plot(cavi_fit$elbo, type = "l", main = "CAVI ELBO Convergence (Old Faithful)",
     xlab = "Iteration", ylab = "ELBO")

# Export to global env so Rmd kable can render it
gibbs_mu <- colMeans(do.call(rbind, lapply(chains, function(ch) ch$mu_store)))

results_p3 <<- data.frame(
  Method   = c("Gibbs", "CAVI"),
  mu_1_hat = c(gibbs_mu[1], cavi_mu_sort[1]),
  mu_2_hat = c(gibbs_mu[2], cavi_mu_sort[2]),
  Time_sec = c(t_gibbs, t_cavi)
)

cat("\nGelman-Rubin R-hat:\n"); print(gr$psrf)
cat("\nEffective Sample Size:\n"); print(ess_vals)
