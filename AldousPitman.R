# Exact sampling for lambda ------------------------------------------------------------------------

Rcpp::sourceCpp("Hermites.cpp")
Rcpp::sourceCpp("rstickbreaking.cpp")

ldens_marg <- function(v, n, k, a_gamma, b_gamma) {
  q <- n - k / 2 - 1 / 2
  # v - (a_gamma + k) * log(b_gamma + sqrt(2 * exp(v))) + dgamma(exp(v), q, log = TRUE)
  v + (2 * q - 1) * v - exp(2 * v) / 2 - (a_gamma + k - 1) * log(b_gamma + exp(v) / sqrt(2))
}

# Latent variable "U" generator
rU_marg <- function(R, n, k, a_gamma, b_gamma) {
  a_max <- -nlminb(start = 0, function(x) -ldens_marg(x, n = n, k = k, a_gamma = a_gamma, b_gamma = b_gamma), lower = -Inf, upper = Inf)$objective
  b_plus <- sqrt(exp(-nlminb(start = 1, function(x) -log(x^2) + a_max - ldens_marg(x, n = n, k = k, a_gamma = a_gamma, b_gamma = b_gamma), lower = 0, upper = Inf)$objective))
  b_minus <- -sqrt(exp(-nlminb(start = -1, function(x) -log(x^2) + a_max - ldens_marg(x, n = n, k = k, a_gamma = a_gamma, b_gamma = b_gamma), lower = -Inf, upper = 0)$objective))

  out <- NULL

  while (length(out) < R) {
    # Generate the uniform distributions
    Unif <- runif(R)
    Unif2 <- runif(R, b_minus, b_plus)
    Unif_ratio <- Unif2 / Unif

    accept <- Unif < sqrt(exp(ldens_marg(Unif_ratio, n = n, k = k, a_gamma = a_gamma, b_gamma = b_gamma) - a_max))

    out <- c(out, Unif_ratio[accept])
  }

  # I generate more than necessary. Amen.
  exp(out[1:R])
}

# Main function for simulating the gamma diversity
rgamma_diversity <- function(R, n, k, a_gamma, b_gamma) {
  U <- rU_marg(R, n, k, a_gamma, b_gamma)
  gamma <- rgamma(R, shape = a_gamma + k - 1, b_gamma + U / sqrt(2))
  gamma
}

# Probabilities
aldous_pitman_sb <- function(gamma, trunc = 10^6) {
  Y <- rnorm(trunc)
  sumY2 <- cumsum(Y^2)
  g2 <- gamma^2/2
  R <- g2 / (g2 + sumY2)
  weights <- -diff(c(1, R))
  weights
}

aldous_pitman_sb <- Vectorize(aldous_pitman_sb, vectorize.args = "gamma")

ldens_Utilde <- function(v, n, k, gamma) {
  q <- n - k / 2 - 1 / 2
  (2 * q + 1) * v + log(gamma / sqrt(2) + exp(v)) - (exp(v) / sqrt(2) + gamma/2)^2
}

# Step 1 sampler: ratio-of-uniforms (same machinery as rU_marg). Returns R iid draws of Utilde.
rUtilde <- function(R, n, k, gamma) {
  ld <- function(x) ldens_Utilde(x, n = n, k = k, gamma = gamma)
  a_max   <- -nlminb(start =  0, function(x) -ld(x), lower = -Inf, upper = Inf)$objective
  b_plus  <-  sqrt(exp(-nlminb(start =  1, function(x) -log(x^2) + a_max - ld(x), lower = 0,    upper = Inf)$objective))
  b_minus <- -sqrt(exp(-nlminb(start = -1, function(x) -log(x^2) + a_max - ld(x), lower = -Inf, upper = 0  )$objective))
  out <- NULL
  while (length(out) < R) {
    Unif   <- runif(R)
    Unif2  <- runif(R, b_minus, b_plus)
    ratio  <- Unif2 / Unif
    logacc <- ld(ratio) - a_max
    accept <- is.finite(logacc) & (2 * log(Unif) < logacc)   # reject non-finite tail; log-scale, no exp overflow
    out <- c(out, ratio[accept])
  }
  exp(out[1:R])
}

rAP <- function(n, gamma){
  
  d <- numeric(n)
  d[1] <- k <- 1
  
  for(j in 2:n){
    # X_j is drawn given the previous j - 1 observations (k distinct values)
    u <- rUtilde(R = 1, n = j - 1, k = k, gamma = gamma)
    prob <-  (gamma / sqrt(2)) / (gamma / sqrt(2)  + u)
    d[j] <- rbinom(1, 1, prob)
    k <- k + d[j]
  }
  
  list(K_n = cumsum(d), k = k)
}

rAP_post <- function(m, n, k, gamma){
  
  d <- numeric(m)

  for(j in 1:m){
    # X_{n + j} is drawn given the previous n + j - 1 observations (k distinct values)
    u <- rUtilde(R = 1, n = n + j - 1, k = k, gamma = gamma)
    prob <-  (gamma / sqrt(2)) / (gamma / sqrt(2)  + u)
    d[j] <- rbinom(1, 1, prob)
    k <- k + d[j]
  }
  
  list(K_n_m = cumsum(d), k = k)
}


# Gibbs-sampling for lambda -----------------------------------------------------------------------------
ldens_cond <- function(v, n, k, gamma, rho = 1) {
  q <- n - k / 2 - 1 / 2
  v + rho * ((2 * q - 1) * v - exp(2 * v) / 2 - gamma * exp(v) / sqrt(2))
}

library(truncnorm)

# Main function
rU_cond2_single <- function(n, k, gamma, rho = 1) {
  
  if(n == 1) return(0)
  
  alpha <- rho * (2 * n - k - 1) - rho + 1
  beta <- rho * 0.5
  lambda <- - rho * gamma / sqrt(2)
  if(alpha == 1){
    return(rtruncnorm(1, a = 0, b = Inf, mean = lambda / (2 * beta), sd = 1 / sqrt(2 * beta)))
  }

  m <- (lambda + sqrt(lambda^2 + 8 * beta * (alpha - 1))) / (4 * beta)

  shape <- (alpha * (beta * m + abs(lambda))) / (2 * beta * m + abs(lambda))
  rate <- m * (beta * m + abs(lambda))
  condition <- TRUE

  while (condition) {
    t <- rgamma(1, shape = shape, rate = rate)
    x <- m * (t^((beta * m + abs(lambda)) / (2 * beta * m + abs(lambda))))
    u <- runif(1)
    condition <- !(u < exp(m * (beta * m + abs(lambda)) * ((x / m)^((2 * beta * m + abs(lambda)) / (beta * m + abs(lambda)))) - beta * x^2 - abs(lambda) * x))
  }
  return(x)
}

rU_cond2 <- function(R, n, k, gamma, rho = 1) {
  replicate(R, rU_cond2_single(n = n, k = k, gamma = gamma, rho = rho))
}

# Latent variable "U" generator, given gamma
rU_cond <- function(R, n, k, gamma, rho = 1) {
  a_max <- -nlminb(start = 0, function(x) -ldens_cond(x, n = n, k = k, gamma = gamma, rho = rho), lower = -Inf, upper = Inf)$objective
  b_plus <- sqrt(exp(-nlminb(start = 1, function(x) -log(x^2) + a_max - ldens_cond(x, n = n, k = k, gamma = gamma, rho = rho), lower = 0, upper = Inf)$objective))
  b_minus <- -sqrt(exp(-nlminb(start = -1, function(x) -log(x^2) + a_max - ldens_cond(x, n = n, k = k, gamma = gamma, rho = rho), lower = -Inf, upper = 0)$objective))

  out <- NULL

  while (length(out) < R) {
    # Generate the uniform distributions
    Unif <- runif(R)
    Unif2 <- runif(R, b_minus, b_plus)
    Unif_ratio <- Unif2 / Unif

    accept <- Unif < sqrt(exp(ldens_cond(Unif_ratio, n = n, k = k, gamma = gamma, rho = rho) - a_max))

    out <- c(out, Unif_ratio[accept])
  }

  # I generate more than necessary. Amen.
  exp(out[1:R])
}

# Gibbs-sampling
rgamma_diversity_gibbs <- function(R, burn_in, n, k, a_gamma, b_gamma, rho = 1) {
  gamma_out <- numeric(R)

  # Initalize it at the marginal law
  U <- rU_marg(R, n, k, a_gamma, b_gamma)
  for (r in 1:(burn_in + R)) {
    gamma <- rgamma(1, shape = a_gamma + rho * (k - 1), b_gamma + rho * (U / sqrt(2)))
    U <- rU_cond(1, n, k, gamma, rho)

    # Store the values after the burn-in period
    if (r > burn_in) {
      gamma_out[r - burn_in] <- gamma
    }
  }
  gamma_out
}

# Logposterior
logpost <- function(theta, gammas, mu_a, sd_a, mu_b, sd_b) {
  a_gamma <- exp(theta[1])
  b_gamma <- exp(theta[2])
  sum(dgamma(gammas, a_gamma, b_gamma, log = T)) + dnorm(theta[1], mu_a, sd_a, log = TRUE) + dnorm(theta[2], mu_b, sd_b, log = TRUE)
}

# Gibbs-sampling
gibbs_sampling_taxonomic_gibbs <- function(R, burn_in, n_sizes, k_sizes, mu_a, mu_b, sd_a, sd_b, S, rho = 1) {
  K <- length(n_sizes)
  U_out <- matrix(0, R, K)
  gamma_out <- matrix(0, R, K)
  theta_out <- matrix(0, R, 2) # Mean and variance of hyperprior of gamma

  # Initialization
  theta <- numeric(2)
  theta[1] <- mu_a
  theta[2] <- mu_b

  a_gamma <- exp(theta[1])
  b_gamma <- exp(theta[2])

  gammas <- rgamma_diversity(K, mean(n_sizes), mean(k_sizes), a_gamma, b_gamma)
  U <- numeric(K)
  logp <- logpost(theta, gammas, mu_a = mu_a, mu_b = mu_b, sd_a = sd_a, sd_b = sd_b)

  # Eigen-decomposition
  eig <- eigen(S, symmetric = TRUE)
  A1 <- t(eig$vectors) * sqrt(eig$values)

  for (r in 1:(burn_in + R)) {
    # Local parameters
    for (j in 1:K) {
      U[j] <- rU_cond2_single(n_sizes[j], k_sizes[j], gammas[j], rho)
      gammas[j] <- rgamma(1, shape = a_gamma + rho * (k_sizes[j] - 1), b_gamma + rho * (U[j] / sqrt(2)))
    }

    # Global parameters
    theta_new <- theta + c(matrix(rnorm(2), 1, 2) %*% A1)
    logp <- logpost(theta, gammas, mu_a = mu_a, mu_b = mu_b, sd_a = sd_a, sd_b = sd_b)
    logp_new <- logpost(theta_new, gammas, mu_a = mu_a, sd_a = sd_a, mu_b = mu_b, sd_b = sd_b)
    alpha <- min(1, exp(logp_new - logp))

    if (runif(1) < alpha) {
      logp <- logp_new
      theta <- theta_new # Accept the value
    }

    # Convert into the other scale
    a_gamma <- exp(theta[1])
    b_gamma <- exp(theta[2])

    # Store the values after the burn-in period
    if (r > burn_in) {
      U_out[r - burn_in, ] <- U
      gamma_out[r - burn_in, ] <- gammas
      theta_out[r - burn_in, ] <- theta
    }
  }
  list(gammas = gamma_out, theta = theta_out, U = U_out)
}
