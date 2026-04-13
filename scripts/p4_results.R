# scripts/p4_results.R
# Aggregates simulation results saved by run_sim.R and produces plots.
# Run this locally after downloading results/ from the cluster.

library(tidyverse)

# Load all result files
result_files <- list.files("results", pattern = "^sim_.*\\.rds$", full.names = TRUE)

if (length(result_files) == 0) {
  # Fallback: generate a small local demo run so the Rmd can still knit
  message("No cluster results found in results/. Running small local demo (nsim=50).")
  source("scripts/gibbs.R")
  source("scripts/cavi.R")

  K       <- 4
  mu_true <- c(0, 5, 10, 20)
  nsim    <- 50

  match_means <- function(mu_hat, mu_true) {
    ord_hat  <- order(mu_hat)
    ord_true <- order(mu_true)
    matched  <- numeric(length(mu_true))
    matched[ord_true] <- mu_hat[ord_hat]
    matched
  }

  sim_list <- list()
  set.seed(1234)
  for (n_val in c(100, 1000)) {
    for (method in c("gibbs", "cavi")) {
      for (sim in 1:nsim) {
        c_true <- sample(1:K, n_val, replace = TRUE)
        y      <- rnorm(n_val, mean = mu_true[c_true], sd = 1)
        t0     <- proc.time()["elapsed"]
        if (method == "gibbs") {
          fit       <- gibbs_mixture(y, K, n_iter = 2000, burn_in = 500)
          mu_hat    <- fit$mu_hat
          ci_lower  <- apply(fit$mu_store, 2, quantile, 0.025)
          ci_upper  <- apply(fit$mu_store, 2, quantile, 0.975)
        } else {
          fit       <- cavi_mixture(y, K)
          mu_hat    <- fit$mu_hat
          ci_lower  <- fit$mu_hat - 1.96 * sqrt(fit$s2)
          ci_upper  <- fit$mu_hat + 1.96 * sqrt(fit$s2)
        }
        t1 <- proc.time()["elapsed"]
        mu_m  <- match_means(mu_hat,  mu_true)
        cil_m <- match_means(ci_lower, mu_true)
        ciu_m <- match_means(ci_upper, mu_true)
        sim_list[[length(sim_list)+1]] <- data.frame(
          sim=sim, n=n_val, method=method, k=1:K,
          mu_true=mu_true, mu_hat=mu_m,
          bias=mu_m - mu_true,
          covered=as.integer(mu_true >= cil_m & mu_true <= ciu_m),
          time_sec=t1-t0
        )
      }
    }
  }
  all_results <- do.call(rbind, sim_list)
} else {
  all_results <- do.call(rbind, lapply(result_files, readRDS))
}

# Monte Carlo SE helper
mc_se <- function(x) sd(x) / sqrt(length(x))

# Summarize
summary_df <- all_results %>%
  group_by(n, method, k) %>%
  summarise(
    mean_bias  = mean(bias),
    se_bias    = mc_se(bias),
    coverage   = mean(covered),
    se_cov     = mc_se(covered),
    mean_time  = mean(time_sec),
    .groups    = "drop"
  ) %>%
  mutate(
    mu_label = factor(paste0("mu[", k, "]=", c(0,5,10,20)[k]),
                      levels = paste0("mu[", 1:4, "]=", c(0,5,10,20))),
    n_label  = factor(paste0("n=", n), levels = paste0("n=", c(100,1000,10000)))
  )

# --- Plot 1: Bias ---
p_bias <- ggplot(summary_df, aes(x = n_label, y = mean_bias, color = method, group = method)) +
  geom_point(position = position_dodge(0.3), size = 2) +
  geom_errorbar(aes(ymin = mean_bias - 1.96*se_bias,
                    ymax = mean_bias + 1.96*se_bias),
                width = 0.2, position = position_dodge(0.3)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  facet_wrap(~ mu_label, labeller = label_parsed, nrow = 1) +
  labs(title = "Bias of Estimated Means with 95% Monte Carlo SE Bars",
       x = "Sample Size", y = expression(hat(mu) - mu), color = "Method") +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom")

print(p_bias)

# --- Plot 2: Coverage ---
p_cov <- ggplot(summary_df, aes(x = n_label, y = coverage, color = method, group = method)) +
  geom_point(position = position_dodge(0.3), size = 2) +
  geom_errorbar(aes(ymin = coverage - 1.96*se_cov,
                    ymax = coverage + 1.96*se_cov),
                width = 0.2, position = position_dodge(0.3)) +
  geom_hline(yintercept = 0.95, linetype = "dashed", color = "gray50") +
  facet_wrap(~ mu_label, labeller = label_parsed, nrow = 1) +
  labs(title = "Coverage of 95% Credible/CI with Monte Carlo SE Bars",
       x = "Sample Size", y = "Coverage", color = "Method") +
  ylim(0, 1) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom")

print(p_cov)

# --- Computation time table ---
time_df <- all_results %>%
  group_by(n, method) %>%
  summarise(mean_time_sec = mean(time_sec), .groups = "drop")

knitr::kable(time_df, digits = 3, caption = "Mean Computation Time per Simulation Run (seconds)")
