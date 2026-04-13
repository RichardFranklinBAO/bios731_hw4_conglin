# scripts/cavi.R
# Coordinate Ascent Variational Inference (CAVI) for Bayesian K-Mixture Model
# q(mu_k) = N(m_k, s_k^2),  q(c_i) = Categorical(phi_i)

cavi_mixture <- function(y, K, max_iter = 500, tol = 1e-6, sigma2 = 100, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  n <- length(y)

  # Initialize variational parameters
  # phi: n x K  (cluster responsibilities)
  phi <- matrix(1/K, nrow = n, ncol = K)
  m   <- rnorm(K, mean = mean(y), sd = sd(y))   # variational means
  s2  <- rep(1, K)                               # variational variances

  elbo_vec <- numeric(max_iter)

  compute_elbo <- function() {
    elbo <- 0
    # E[log p(y|c,mu)]
    for (k in 1:K) {
      elbo <- elbo + sum(phi[, k] * (-0.5 * ((y - m[k])^2 + s2[k])))
    }
    # E[log p(mu)] - E[log q(mu)]
    for (k in 1:K) {
      elbo <- elbo - 0.5 * (m[k]^2 + s2[k]) / sigma2
      elbo <- elbo + 0.5 * log(s2[k])   # entropy of q(mu_k), up to const
    }
    # E[log p(c)] - E[log q(c)]  (uniform prior => log(1/K) per obs)
    elbo <- elbo + n * log(1/K)
    elbo <- elbo - sum(phi * ifelse(phi > 0, log(phi), 0))  # entropy of q(c)
    elbo
  }

  for (iter in 1:max_iter) {
    # --- Update phi ---
    for (k in 1:K) {
      phi[, k] <- exp(-0.5 * ((y - m[k])^2 + s2[k]))
    }
    phi <- phi / rowSums(phi)

    # --- Update q(mu_k) ---
    for (k in 1:K) {
      nk_eff <- sum(phi[, k])
      s2[k]  <- 1 / (nk_eff + 1/sigma2)
      m[k]   <- s2[k] * sum(phi[, k] * y)
    }

    elbo_vec[iter] <- compute_elbo()

    if (iter > 1 && abs(elbo_vec[iter] - elbo_vec[iter - 1]) < tol) {
      elbo_vec <- elbo_vec[1:iter]
      break
    }
  }

  # Cluster assignment: hard assignment via argmax phi
  c_hat <- apply(phi, 1, which.max)

  list(
    mu_hat   = m,
    s2       = s2,
    phi      = phi,
    c_hat    = c_hat,
    elbo     = elbo_vec
  )
}
