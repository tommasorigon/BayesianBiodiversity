# =============================================================================
# BMKA EST dataset — Aldous–Pitman Bayesian nonparametric diversity analysis
# =============================================================================

rm(list = ls())

library(BNPvegan)     # devtools::install_github("alessandrozito/BNPvegan")
library(ConjugateDP)
library(ggplot2)
library(scales)
library(ggthemes)     # scale_fill_tableau(), scale_color_tableau()
# entropart and knitr are used via :: and need not be attached.

source("AldousPitman.R")

set.seed(123)

## ---- Helper functions ------------------------------------------------------

# Tsallis entropy of order q for a probability vector p (Shannon limit at q = 1).
tsallis_div <- function(p, q) {
  if (abs(q - 1) < 1e-8) -sum(p * log(p)) else (1 - sum(p^q)) / (q - 1)
}

# Tsallis entropy of order q for a probability vector p (Shannon limit at q = 1).
tsallis_div2 <- function(p1, q) {
  if (abs(q - 1) < 1e-8) -log(p1) else (1 - p1^(q-1)) / (q - 1)
}

# Hill number of order q for a probability vector p (exp(Shannon) at q = 1).
hill_div <- function(p, q) {
  if (abs(q - 1) < 1e-8) exp(-sum(p * log(p))) else sum(p^q)^(1 / (1 - q))
}

# Thin a data frame to ~n_points evenly spaced rows, for legible plots.
thin_rows <- function(df, n_points = 100) {
  idx <- unique(round(seq(1, nrow(df), length.out = n_points)))
  df[idx, ]
}

## ---- Data ------------------------------------------------------------------

m_temp <- c(1434, 253, 71, 33, 11, 6, 2, 3, 1, 2, 2, 1, 1, 1, 2, 1, 1)
n_gen  <- rep(c(1:14, 16, 23, 27), m_temp)   # observed species abundance vector

n   <- sum(n_gen)                              # total individuals
k   <- length(n_gen)                           # observed species
M_r <- as.numeric(table(factor(n_gen, levels = 1:n)))  # frequency of frequencies

## ---- Posterior for gamma ---------------------------------------------------

R       <- 10^4      # Monte Carlo replicates
trunc   <- 10^6      # stick-breaking truncation
a_gamma <- b_gamma <- 0.0001

gamma_posterior_samples <- rgamma_diversity(
  R = R, n = n, k = k, a_gamma = a_gamma, b_gamma = b_gamma
)
gamma_hat <- mean(gamma_posterior_samples)
gamma_hat

# Prior sensitivity: a strongly concentrated Gamma(200, 5) prior.
gamma_posterior_concentrated <- rgamma_diversity(
  R = R, n = n, k = k, a_gamma = 200, b_gamma = 5
)

## ---- Posterior predictive frequency-of-frequencies -------------------------
# Only the first ff_max frequency-of-frequency cells are used downstream, so we
# store an R x ff_max matrix instead of R x n (~200 MB saved at this n).

ff_max <- 15
K_sim  <- numeric(R)
M_sim  <- matrix(0, R, ff_max)

set.seed(123)
for (r in 1:R) {
  prob     <- c(aldous_pitman_sb(gamma = gamma_hat, trunc = trunc))
  sim_data <- sample(seq_len(trunc), size = n, prob = prob, replace = TRUE)
  freq_sim <- as.numeric(table(sim_data))
  
  K_sim[r]   <- length(freq_sim)
  M_sim[r, ] <- as.numeric(table(factor(freq_sim, levels = 1:ff_max)))
  
  if (r %% 1000 == 0) cat("predictive:", r, "/", R, "\n")
}

hist(K_sim)
hist(M_sim[, 1])
hist(M_sim[, 2])

## ---- Rarefaction (observed vs model-based) ---------------------------------

n_rar_rep <- 50
rar_ap  <- rowMeans(replicate(n_rar_rep, rAP(n = n, gamma = gamma_hat)$K_n))
rar_obs <- rarefaction(n_gen)

## ---- Plot 1: frequency of abundance vs posterior predictive ----------------

idx   <- 1:ff_max
df_ff <- data.frame(
  Size        = idx,
  M_r         = M_r[idx],
  Theoretical = colMeans(M_sim[, idx])    # expected frequency of frequencies
)

p1 <- ggplot(df_ff, aes(x = Size, y = M_r)) +
  geom_point() +
  geom_line(aes(y = Theoretical), color = "orange",
            linewidth = 0.9, linetype = "dashed") +
  scale_x_log10() +
  scale_y_log10() +
  theme_light() +
  xlab("Size (log scale)") +
  ylab("Frequency of abundance (log scale)") +
  facet_wrap(~"Frequency of abundance")
p1
ggsave("freq_of_freq2.pdf", p1, width = 6, height = 4)

## ---- Plot 2: rarefaction curve ---------------------------------------------

df_rar <- thin_rows(data.frame(
  n       = seq_along(rar_obs),
  rar_obs = rar_obs,
  rar_ap  = rar_ap
))

p2 <- ggplot(df_rar, aes(x = n, y = rar_obs)) +
  geom_point() +
  geom_line(aes(y = rar_ap), color = "orange",
            linetype = "dashed", linewidth = 0.9) +
  scale_x_continuous(breaks = 500 * 0:9, labels = label_comma()) +
  theme_light() +
  xlab("# of individuals") +
  ylab("# of distinct species") +
  facet_wrap(~"Rarefaction curve")
p2
ggsave("rarefaction2.pdf", p2, width = 6, height = 4)

## ---- Plot 3: posterior of gamma (default vs concentrated prior) ------------

# Single-posterior density with posterior mean (dashed) and 99% CI (dotted).
plot_gamma_posterior <- function(samples, title, bw = 0.4) {
  ggplot(data.frame(gamma = samples, panel = title), aes(x = gamma)) +
    geom_density(bw = bw) +
    geom_vline(xintercept = mean(samples), linetype = "dashed") +
    geom_vline(xintercept = quantile(samples, c(0.005, 0.995)), linetype = "dotted") +
    theme_light() +
    xlab(expression(gamma)) +
    ylab("Density") +
    facet_wrap(~ panel)
}

# Default, weakly informative Gamma(1e-4, 1e-4) prior.
p3 <- plot_gamma_posterior(
  gamma_posterior_samples,
  "Posterior distribution of the fundamental number of biodiversity"
)
p3
ggsave("gamma_posterior2.pdf", p3, width = 7, height = 5)

# Highly concentrated Gamma(200, 5) prior.
p3.bis <- plot_gamma_posterior(
  gamma_posterior_concentrated,
  "Posterior under a highly concentrated Gamma(200, 5) prior"
)
p3.bis
ggsave("gamma_posterior2_concentrated.pdf", p3.bis, width = 7, height = 5)

# Overlay both posteriors in a single panel for direct comparison.
gamma_compare <- rbind(
  data.frame(gamma = gamma_posterior_samples,      Prior = "Default: Gamma(1e-4, 1e-4)"),
  data.frame(gamma = gamma_posterior_concentrated, Prior = "Concentrated: Gamma(200, 5)")
)
gamma_compare$Prior <- factor(
  gamma_compare$Prior,
  levels = c("Default: Gamma(1e-4, 1e-4)", "Concentrated: Gamma(200, 5)")
)

p3_compare <- ggplot(gamma_compare, aes(x = gamma, color = Prior, fill = Prior)) +
  geom_density(bw = 0.4, alpha = 0.25, linewidth = 0.8) +
  theme_light() +
  theme(legend.position = "top") +
  xlab(expression(gamma)) +
  ylab("Density") +
  facet_wrap(~"Posterior of gamma under two priors") + scale_fill_tableau() + scale_color_tableau()
p3_compare
ggsave("gamma_posterior2_comparison.pdf", p3_compare, width = 7, height = 5)

## ---- Posterior diversity comparisons ---------------------------------------

q_values <- c(1, 1.5, 2)
q_labels <- c("1", "15", "2")

# Empirical diversity of the OBSERVED data. The observed abundance vector is
# n_gen 
emp_div <- function(correction) {
  c(
    sapply(q_values, function(q) entropart::bcTsallis(n_gen, q = q, Correction = correction)),
    sapply(q_values, function(q) entropart::bcDiversity(n_gen, q = q, Correction = correction))
  )
}

# Model-based (Aldous–Pitman) diversity, averaged over the posterior.
Tsallis_model <- matrix(0, R, length(q_values))
Tsallis_model2 <- matrix(0, R, length(q_values))
Hill_model    <- matrix(0, R, length(q_values))

set.seed(123)
for (r in 1:R) {
  p <- aldous_pitman_sb(gamma = gamma_posterior_samples[r], trunc = trunc)
  p <- p[p > 0]                        # truncated weights, left unnormalised
  
  z <- rnorm(1)
  p1 <- z^2 / (gamma_posterior_samples[r]^2 / 2 + z^2)
  Tsallis_model2[r, ] <- vapply(q_values, function(q) tsallis_div2(p1, q), numeric(1))
  Tsallis_model[r, ] <- vapply(q_values, function(q) tsallis_div(p, q), numeric(1))
  Hill_model[r, ]    <- vapply(q_values, function(q) hill_div(p, q),    numeric(1))
  
  if (r %% 1000 == 0) cat("diversity:", r, "/", R, "\n")
}

out <- rbind(
  "Empirical"                   = emp_div("None"),
  "Empirical (with correction)" = emp_div("ChaoJost"),
  "Model-based (AP)"            = c(colMeans(Tsallis_model2), colMeans(Hill_model))
)
colnames(out) <- c(paste0("Tsallis_", q_labels), paste0("Hill_", q_labels))
knitr::kable(as.data.frame(out), digits = 3)

## ---- Extrapolation ---------------------------------------------------------

m          <- 2 * n
n_ext_rep  <- 50
ext_ap_sim <- matrix(0, n_ext_rep, m)

set.seed(123)
for (r in 1:n_ext_rep) {
  ext_ap_sim[r, ] <- rAP_post(m = m, n = n, k = k,
                              gamma = gamma_posterior_samples[r])$K_n_m
  cat("extrapolation:", r, "/", n_ext_rep, "\n")
}

ext_ap <- k + colMeans(ext_ap_sim)

df_ext <- thin_rows(data.frame(
  n       = 1:(n + m),
  rar_obs = c(rar_obs, rep(NA, m)),
  ext_ap  = c(rep(NA, n), ext_ap)
))

# Expected number of new genes in a further sample of size n and 2n
# (taken before thinning: df_ext may not contain the rows n + m exactly).
ext_ap[n] - k
ext_ap[2 * n] - k

p4 <- ggplot(df_ext, aes(x = n, y = rar_obs)) +
  geom_point() +
  geom_line(aes(y = ext_ap), color = "orange", linetype = "solid", linewidth = 0.9) +
  scale_x_continuous(breaks = 500 * 0:15, labels = label_comma()) +
  theme_light() +
  xlab(expression(n)) +
  ylab("# of distinct ESTs") +
  facet_wrap(~"Rarefaction and extrapolation")
ggsave("extrapolation2.pdf", p4, width = 7, height = 5)
