# scripts/run_sim.R
# Called by cluster job array. Reads SLURM_ARRAY_TASK_ID to determine scenario.
# Usage: Rscript scripts/run_sim.R
# Each scenario = one (n, method) combination
# Scenarios:
#   1: n=100,   Gibbs
#   2: n=1000,  Gibbs
#   3: n=10000, Gibbs
#   4: n=100,   CAVI
#   5: n=1000,  CAVI
#   6: n=10000, CAVI

source("scripts/gibbs.R")
source("scripts/cavi.R")

# Read job ID from environment
job_id <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", unset = "1"))

# Scenario mapping
scenarios <- expand.grid(
  n      = c(100, 1000, 10000),
  method = c("gibbs", "cavi"),
  stringsAsFactors = FALSE
)
sc <- scenarios[job_id, ]
n_val  <- sc$n
method <- sc$method

# True parameters
K        <- 4
mu_true  <- c(0, 5, 10, 20)
sigma2   <- 100
nsim     <- 500

# Label matching: match estimated means to true means by nearest neighbor
match_means <- function(mu_hat, mu_true) {
  K <- length(mu_true)
  # Hungarian-style greedy match on sorted values (works well when means are well-separated)
  ord_hat  <- order(mu_hat)
  ord_true <- order(mu_true)
  matched  <- numeric(K)
  matched[ord_true] <- mu_hat[ord_hat]
  matched
}

results <- vector("list", nsim)

set.seed(job_id * 1000)

for (sim in 1:nsim) {
  # Generate data
  c_true <- sample(1:K, n_val, replace = TRUE)
  y      <- rnorm(n_val, mean = mu_true[c_true], sd = 1)

  t_start <- proc.time()["elapsed"]

  if (method == "gibbs") {
    fit    <- gibbs_mixture(y, K, n_iter = 10000, burn_in = 2000, sigma2 = sigma2)
    mu_hat <- fit$mu_hat

    # 95% credible intervals from posterior draws
    ci_lower <- apply(fit$mu_store, 2, quantile, 0.025)
    ci_upper <- apply(fit$mu_store, 2, quantile, 0.975)

  } else {
    fit    <- cavi_mixture(y, K, sigma2 = sigma2)
    mu_hat <- fit$mu_hat

    # Approximate 95% CI from variational distribution N(m_k, s_k^2)
    ci_lower <- fit$mu_hat - 1.96 * sqrt(fit$s2)
    ci_upper <- fit$mu_hat + 1.96 * sqrt(fit$s2)
  }

  t_end <- proc.time()["elapsed"]

  # Match estimated means to true means
  mu_matched    <- match_means(mu_hat, mu_true)
  ci_l_matched  <- match_means(ci_lower, mu_true)
  ci_u_matched  <- match_means(ci_upper, mu_true)

  bias     <- mu_matched - mu_true
  covered  <- as.integer(mu_true >= ci_l_matched & mu_true <= ci_u_matched)
  elapsed  <- t_end - t_start

  results[[sim]] <- data.frame(
    sim      = sim,
    n        = n_val,
    method   = method,
    k        = 1:K,
    mu_true  = mu_true,
    mu_hat   = mu_matched,
    bias     = bias,
    covered  = covered,
    time_sec = elapsed
  )
}

out <- do.call(rbind, results)

# Save results
dir.create("results", showWarnings = FALSE)
out_file <- sprintf("results/sim_n%d_%s.rds", n_val, method)
saveRDS(out, out_file)
cat("Saved:", out_file, "\n")
