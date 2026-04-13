# scripts/gibbs.R
# Gibbs sampler for Bayesian K-component Gaussian mixture model
# Model: mu_k ~ N(0, sigma2), c_i ~ Cat(1/K,...,1/K), y_i|c_i,mu ~ N(c_i^T mu, 1)

gibbs_mixture <- function(y, K, n_iter = 5000, burn_in = 1000, sigma2 = 100, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  n <- length(y)

  # Initialize
  mu    <- rnorm(K, mean = mean(y), sd = sd(y))
  c_vec <- sample(1:K, n, replace = TRUE)

  mu_store <- matrix(NA, nrow = n_iter, ncol = K)
  c_store  <- matrix(NA, nrow = n_iter, ncol = n)

  for (iter in 1:n_iter) {
    # --- Update c_i ---
    log_probs <- outer(y, mu, FUN = function(yi, muk) -0.5 * (yi - muk)^2)
    # log_probs: n x K
    log_probs <- log_probs - apply(log_probs, 1, function(r) {
      m <- max(r); m + log(sum(exp(r - m)))
    })
    probs <- exp(log_probs)  # normalized
    c_vec <- apply(probs, 1, function(p) sample(1:K, 1, prob = p))

    # --- Update mu_k ---
    for (k in 1:K) {
      idx  <- which(c_vec == k)
      nk   <- length(idx)
      ybar <- if (nk > 0) mean(y[idx]) else 0
      post_var  <- 1 / (nk + 1/sigma2)
      post_mean <- post_var * nk * ybar
      mu[k] <- rnorm(1, mean = post_mean, sd = sqrt(post_var))
    }

    mu_store[iter, ] <- mu
    c_store[iter, ]  <- c_vec
  }

  # Discard burn-in
  mu_post <- mu_store[(burn_in + 1):n_iter, ]
  c_post  <- c_store[(burn_in + 1):n_iter, ]

  # Posterior summaries
  mu_hat <- colMeans(mu_post)
  c_hat  <- apply(c_post, 2, function(x) as.integer(names(which.max(table(x)))))

  list(
    mu_hat   = mu_hat,
    c_hat    = c_hat,
    mu_store = mu_post,
    c_store  = c_post
  )
}
