# =============================================================================
# Amazonia tree-species diversity — Bayesian nonparametric (Dirichlet process)
# =============================================================================
#
# Install the two GitHub packages with:
#   pak::pak("alessandrozito/BNPvegan")
#   pak::pak("alessandrozito/ConjugateDP")
#
# Other dependencies (CRAN): ggplot2, ggthemes, vegan, SPECIES, iNEXT,
# entropart, scales, xtable, knitr, Rcpp.
#
# NOTE ON ORGANISATION: library() and Rcpp::sourceCpp() calls are intentionally
# left near their first use. Several functions are called unqualified (e.g.
# tsallis, rarefaction), so the package load order affects name masking.
#
# DATA AVAILABILITY
# -----------------
# The Amazonian tree dataset analysed here is NOT distributed with this
# repository: we are not the owners of the data and cannot redistribute it.
# The data are, however, publicly available on the website of the original paper
#
#   ter Steege, H. et al. (2013). Hyperdominance in the Amazonian tree flora.
#   Science, 342(6156), 1243092. doi:10.1126/science.1243092
#   https://www.science.org/doi/10.1126/science.1243092
#
# and can be downloaded from its Supporting Online Material.
# To reproduce the analysis, obtain the data from the original source and place
# the resulting table in "dataset/clean_dataset.csv" (semicolon separated). The
# columns used below are:
#
#   Accepted_species  species name (one row per species)
#   Accepted_family   family name
#   n.ind             number of observed individuals of the species
#   population.mean   estimated Amazon-wide population size of the species
#   population.sd     standard deviation of the above
# =============================================================================

rm(list = ls())

library(BNPvegan)
library(ConjugateDP)
library(ggplot2)
library(ggthemes)

# See the DATA AVAILABILITY note above: this file must be reconstructed from the
# supplementary material of ter Steege et al. (2013).
dataset <- read.csv("dataset/clean_dataset.csv", sep = ";")

# =============================================================================
# Frequencies
# =============================================================================

# Total individuals per accepted species -> species abundance vector.
freq_species <- tapply(dataset$n.ind, dataset$Accepted_species, sum)
n <- sum(freq_species)              # Sample size (total individuals)
k <- length(freq_species)           # Number of distinct species
M_r <- as.numeric(table(factor(freq_species, levels = 1:n)))  # Freq. of frequencies

# =============================================================================
# Frequentist estimation and model-checking
# =============================================================================

# Maximum likelihood fit of the Dirichlet process species sampling model.
fit_dp <- ssm(freq_species, model = "DP")
summary(fit_dp)
alpha_hat <- fit_dp$param[1]        # MLE of the concentration / diversity parameter
alpha_hat

n * alpha_hat / (alpha_hat + n - 1)

# Fisher's alpha, for comparison.
library(vegan)
fisher.alpha(freq_species)

# =============================================================================
# Comparisons with classical estimators
# =============================================================================

library(SPECIES)
library(iNEXT)
library(entropart)

# ---- Richness ----
SPECIES::chao1984(cbind(1:n, M_r))
SPECIES::ChaoBunge(cbind(1:n, M_r))
SPECIES::ChaoLee1992(cbind(1:n, M_r))

iNEXT::ChaoRichness(list(amazonia = freq_species)) # Same as above

bcRichness(freq_species, Correction = "Chao1") # Same as above
bcRichness(freq_species, Correction = "iChao1") # Same as above

# ---- Shannon ----
vegan::diversity(freq_species, index = "shannon")
iNEXT::ChaoShannon(list(amazonia = freq_species))
entropart::bcShannon(freq_species, Correction = "None")
entropart::bcShannon(freq_species, Correction = "UnveilJ")
entropart::bcShannon(freq_species, Correction = "ChaoJost")

# ---- Simpson ----
vegan::diversity(freq_species, index = "simpson")
iNEXT::ChaoSimpson(list(amazonia = freq_species))
entropart::bcSimpson(freq_species, Correction = "None")
entropart::bcSimpson(freq_species, Correction = "UnveilJ")
entropart::bcSimpson(freq_species, Correction = "ChaoJost")

# ---- Coverage ----
entropart::Coverage(freq_species)  # default "Best" = Zhang–Huang (uses whole distribution)
entropart::Coverage(freq_species, Estimator = "Turing")  # Good's singleton-only estimator
entropart::Coverage(freq_species, Estimator = "Chao")    # uses singletons + doubletons

# ---- Tsallis ----
entropart::bcTsallis(freq_species, q = 0.5, Correction = "ChaoJost")
entropart::bcTsallis(freq_species, q = 1, Correction = "ChaoJost")
entropart::bcTsallis(freq_species, q = 1.5, Correction = "ChaoJost")
entropart::bcTsallis(freq_species, q = 2, Correction = "ChaoJost")

tsallis(freq_species, scales = 0.5, norm = FALSE)
tsallis(freq_species, scales = 1, norm = FALSE)
tsallis(freq_species, scales = 1.5, norm = FALSE)
tsallis(freq_species, scales = 2, norm = FALSE)

# ---- Hill numbers ----
entropart::bcDiversity(freq_species, q = 0.5, Correction = "ChaoJost")
entropart::bcDiversity(freq_species, q = 1, Correction = "ChaoJost")
entropart::bcDiversity(freq_species, q = 1.5, Correction = "ChaoJost")
entropart::bcDiversity(freq_species, q = 2, Correction = "ChaoJost")

tsallis(freq_species, scales = 0.5, norm = FALSE, hill = TRUE)
tsallis(freq_species, scales = 1, norm = FALSE, hill = TRUE)
tsallis(freq_species, scales = 1.5, norm = FALSE, hill = TRUE)
tsallis(freq_species, scales = 2, norm = FALSE, hill = TRUE)

# ---- Closed-form model-based diversities at the MLE ----
freq_rel <- freq_species / sum(freq_species)
q <- c(0.5, 1, 1.5, 2)   # q = 1 is the Shannon limit (handled separately below)

n / (n + alpha_hat)                              # Coverage
1 / (1 + alpha_hat)                              # Simpson model
digamma(alpha_hat + 1) - digamma(1)              # Shannon model
(1 - alpha_hat * beta(alpha_hat, q[-2])) / (q[-2] - 1)   # Tsallis model (q != 1)

# =============================================================================
# Rarefaction
# =============================================================================

# Model-based vs observed rarefaction curves.
rar_dp <- rarefaction(fit_dp)
rar_obs <- rarefaction(as.integer(fit_dp$abundances))
# ext <- extrapolation(fit_dp, 1:200000)

library(scales)

# ---- Model check: observed vs expected frequency of frequencies ----
# Use only the leading frequency-of-frequency cells (up to the first empty one).
idx <- 1:(which.min(M_r) - 1)
data_plot <- data.frame(
  Size = idx, M_r = M_r[idx],
  Theoretical = BNPvegan:::expected_m_py(idx, n = n, sigma = 0, alpha = alpha_hat)
)

p1 <- ggplot(data = data_plot, aes(x = Size, y = M_r)) +
  geom_point() +
  geom_line(aes(y = Theoretical), color = "orange", linewidth = 0.9, linetype = "dashed") +
  scale_y_log10() +
  scale_x_log10() +
  theme_light() +
  xlab("Size (log scale)") +
  ylab("Frequency of abundance (log scale)") +
  facet_wrap(~"Frequency of abundance")
p1
ggsave("freq_of_freq.pdf", p1, width = 6, height = 4)

# ---- Rarefaction curve ----
data_plot <- data.frame(n = 1:length(rar_obs), rar_obs = rar_obs, rar_dp = rar_dp)
seqX <- 1:nrow(data_plot)   # Thin the curve, otherwise it is almost unreadable
seqY <- split(seqX, sort(seqX %% 100))
data_plot <- data_plot[unlist(lapply(seqY, function(a) utils::tail(a, 1))), ]

p2 <- ggplot(data = data_plot, aes(x = n, y = rar_obs)) +
  geom_point() +
  geom_line(aes(y = rar_dp), color = "orange", linetype = "dashed", linewidth = 0.9) +
  scale_x_continuous(breaks = 100000 * 0:9, labels = label_comma()) +
  theme_light() +
  xlab("# of individuals") +
  ylab("# of distinct species") +
  facet_wrap(~"Rarefaction curve")
p2
ggsave("rarefaction.pdf", p2, width = 6, height = 4)

# ---- Rank-abundance diagram, RAD (see Ter Steege et al., 2003) ----
Rcpp::sourceCpp("DP_sampling.cpp")
set.seed(123)
# Simulated ranked frequencies (1000 Monte Carlo replicates), top-k per replicate.
sim_freq <- replicate(1000, sort(rPY(size = n, alpha = alpha_hat, sigma = 0), decreasing = TRUE)[1:k])
sim_freq[is.na(sim_freq)] <- 0
sim_est_freq <- apply(sim_freq, 1, mean)

data_plot_RAD <- data.frame(
  ranked_frequencies = sort(freq_species, decreasing = TRUE),
  sim_ranked_frequencies = sim_est_freq,
  species_rank = 1:length(freq_species)
)

p3 <- ggplot(data = data_plot_RAD, aes(x = species_rank, y = ranked_frequencies)) +
  geom_point() +
  geom_line(aes(y = sim_est_freq), color = "orange", linetype = "dashed", size = 0.9) +
  scale_x_continuous(breaks = c(1, 500 * 1:10), labels = label_comma()) +
  theme_light() +
  scale_y_log10() +
  xlab("Rank in abundance") +
  ylab("Abundance (log scale)") +
  facet_wrap(~"Rank-abundance diagram (RAD)")
p3
ggsave("RAD.pdf", p3, width = 6, height = 4)

# =============================================================================
# Bayesian analysis
# =============================================================================

R <- 10^6   # Monte Carlo replicates

# Total population size (used to extrapolate the number of distinct species).
N <- sum(dataset$population.mean)
N_sd <- sum(dataset$population.sd)   # Conservative upper bound

# Stirling-gamma SG(a, b, n) prior on alpha; prior mean of K_n equals a / b = k0.
k0 <- 5000
b <- 0.0002
a <- k0 * b

# ---- Poisson approximations to the number of distinct species K_n ----
# Prior (unconditional) sampler.
rK_prior <- function(alpha, N) {
  avg <- alpha * (digamma(alpha + N) - digamma(alpha))
  rpois(1, avg)
}

# Posterior sampler: observed k distinct in n, project to population size N.
rK_posterior <- function(k, n, alpha, N) {
  avg <- alpha * (digamma(alpha + N) - digamma(alpha + n))
  k + rpois(1, avg)
}

rK_prior <- Vectorize(rK_prior, vectorize.args = c("alpha", "N"))
rK_posterior <- Vectorize(rK_posterior, vectorize.args = c("alpha", "N"))

# ---- Prior draws for N ----
set.seed(123)
N_prior <- floor(runif(R, N - 0.5 * N, N + 0.5 * N))
mean(N_prior)

# ---- Prior draws for alpha and K_n ----
set.seed(123)
alpha_prior_samples <- rSg(nsamples = R, a = a, b = b, m = n)
K_prior_samples <- rK_prior(alpha_prior_samples, N = N_prior)

# ---- Posterior draws for alpha and K_n ----
set.seed(123)
alpha_posterior_samples <- rSg(nsamples = R, a = a + k, b = b + 1, m = n)
K_posterior_samples <- rK_posterior(k = k, n = n, alpha = alpha_posterior_samples, N = N_prior)

# ---- Power (coarsened) posteriors: likelihood raised to exponent rho ----
# Each block reseeds, draws alpha at the given rho, then projects to K_n.
set.seed(123)
rho <- 0.25
alpha_power_25 <- rSg(nsamples = R, a = a + rho * k, b = b + rho, m = n)
K_power_25 <- rK_posterior(k = k, n = n, alpha = alpha_power_25, N = N_prior)

set.seed(123)
rho <- 0.1
alpha_power_1 <- rSg(nsamples = R, a = a + rho * k, b = b + rho, m = n)
K_power_1 <- rK_posterior(k = k, n = n, alpha = alpha_power_1, N = N_prior)

set.seed(123)
rho <- 0.01
alpha_power_01 <- rSg(nsamples = R, a = a + rho * k, b = b + rho, m = n)
K_power_01 <- rK_posterior(k = k, n = n, alpha = alpha_power_01, N = N_prior)

set.seed(123)
rho <- 0.001
alpha_power_001 <- rSg(nsamples = R, a = a + rho * k, b = b + rho, m = n)
K_power_001 <- rK_posterior(k = k, n = n, alpha = alpha_power_001, N = N_prior)

# ---- Choice of the coarsening exponent (calibration) ----
loglik <- function(alpha, freq) {
  n <- sum(freq)
  k <- length(freq)
  k * log(alpha) + lgamma(alpha) - lgamma(alpha + n) + sum(lgamma(freq))
}

# loglik <- Vectorize(loglik, vectorize.args = "alpha")

# Additional alpha draws at intermediate rho values for the calibration curve.
# NOTE: a single seed here, followed by sequential draws (the stream is shared
# across these six rSg calls, unlike the reseeded blocks above).
set.seed(123)
alpha_power_5 <- rSg(nsamples = R, a = a + 0.5 * k, b = b + 0.5, m = n)
alpha_power_05 <- rSg(nsamples = R, a = a + 0.05 * k, b = b + 0.05, m = n)
alpha_power_02 <- rSg(nsamples = R, a = a + 0.02 * k, b = b + 0.02, m = n)
alpha_power_005 <- rSg(nsamples = R, a = a + 0.005 * k, b = b + 0.005, m = n)
alpha_power_003 <- rSg(nsamples = R, a = a + 0.003 * k, b = b + 0.003, m = n)
alpha_power_002 <- rSg(nsamples = R, a = a + 0.002 * k, b = b + 0.002, m = n)

data_plot <- data.frame(
  expected_loglik = c(
    mean(loglik(alpha_posterior_samples, freq_species)),
    mean(loglik(alpha_power_5, freq_species)),
    mean(loglik(alpha_power_25, freq_species)),
    mean(loglik(alpha_power_1, freq_species)),
    mean(loglik(alpha_power_05, freq_species)),
    mean(loglik(alpha_power_02, freq_species)),
    mean(loglik(alpha_power_01, freq_species)),
    mean(loglik(alpha_power_005, freq_species)),
    mean(loglik(alpha_power_003, freq_species)),
    mean(loglik(alpha_power_002, freq_species)),
    mean(loglik(alpha_power_001, freq_species))
  ),
  rho = c(1, 0.5, 0.25, 0.1, 0.05, 0.02, 0.01, 0.005, 0.003, 0.002, 0.001)
)

# ---- Calibration plot ----
p10 <- ggplot(data = data_plot, aes(x = rho, y = expected_loglik)) +
  geom_point() +
  geom_line(linetype = "dotted") +
  theme_light() +
  ylab("Expected log-likelihood") +
  xlab(expression(rho)) +
  facet_wrap(~"Calibration plot")
p10
ggsave("calibration_alpha.pdf", p10, width = 6, height = 4)

# =============================================================================
# Results
# =============================================================================

# ---- Quick base-R density checks ----
par(mfrow = c(1, 2))
plot(density(alpha_prior_samples), xlab = expression(alpha), main = "Prior distribution")
plot(density(K_prior_samples), xlab = expression(k), main = "Prior distribution")

plot(density(alpha_posterior_samples), xlab = expression(alpha), main = "Posterior distribution")
plot(density(K_posterior_samples), xlab = "Total number of species", main = "Posterior distribution")

# ---- Posterior of alpha (full posterior) ----
p4 <- ggplot(data = data.frame(alphas = alpha_posterior_samples), aes(x = alphas, y = ..density..)) +
  geom_density() +
  theme_light() +
  ylab("Density") +
  xlab(expression(alpha)) +
  geom_vline(xintercept = mean(alpha_posterior_samples), linetype = "dashed") +
  geom_vline(xintercept = quantile(alpha_posterior_samples, c(0.005, 0.995)), linetype = "dotted") +
  facet_wrap(~"Posterior distribution of the fundamental number of biodiversity")
p4
ggsave("alpha.pdf", p4, width = 6, height = 4)

# ---- Posterior of alpha (coarsened, rho = 0.01) ----
p4.bis <- ggplot(data = data.frame(alphas = alpha_power_01), aes(x = alphas, y = ..density..)) +
  geom_density() +
  theme_light() +
  ylab("Density") +
  xlab(expression(alpha)) +
  geom_vline(xintercept = mean(alpha_power_01), linetype = "dashed") +
  geom_vline(xintercept = quantile(alpha_power_01, c(0.005, 0.995)), linetype = "dotted") +
  facet_wrap(~"Coarsened posterior distribution of the fundamental number of biodiversity")
p4.bis
ggsave("alpha_bis.pdf", p4.bis, width = 6, height = 4)

# ---- Posterior of total species count K_n (full posterior) ----
p5 <- ggplot(data = data.frame(alphas = K_posterior_samples), aes(x = alphas, y = ..density..)) +
  geom_density() +
  theme_light() +
  ylab("Probability") +
  xlab("# of distinct species") +
  geom_vline(xintercept = mean(K_posterior_samples), linetype = "dashed") +
  geom_vline(xintercept = quantile(K_posterior_samples, c(0.005, 0.995)), linetype = "dotted") +
  facet_wrap(~"Posterior distribution of the number of tree species")
p5
ggsave("total_species.pdf", p5, width = 6, height = 4)

# ---- Posterior of K_n (coarsened, rho = 0.01) ----
p5.bis <- ggplot(data = data.frame(alphas = K_power_01), aes(x = alphas, y = ..density..)) +
  geom_density() +
  theme_light() +
  ylab("Probability") +
  xlab("# of distinct species") +
  geom_vline(xintercept = mean(K_power_01), linetype = "dashed") +
  geom_vline(xintercept = quantile(K_power_01, c(0.005, 0.995)), linetype = "dotted") +
  facet_wrap(~"Coarsened posterior distribution of the number of tree species")
p5.bis
ggsave("total_species_bis.pdf", p5.bis, width = 6, height = 4)

# ---- Power posteriors across rho: alpha and K_n ----
p6 <- ggplot(
  data = data.frame(
    alphas = c(alpha_power_25, alpha_power_1, alpha_power_01, alpha_power_001),
    Model = rep(c("A. rho = 0.25", "B. rho = 0.1", "C. rho = 0.01", "D. rho = 0.001"), each = R)
  ),
  aes(x = alphas, y = ..density..)
) +
  geom_density() +
  facet_wrap(. ~ Model, scales = "free_y") +
  theme_light() +
  ylab("Density") +
  xlab(expression(alpha))
p6
ggsave("alpha_power.pdf", p6, width = 7, height = 5)

p7 <- ggplot(
  data = data.frame(
    alphas = c(K_power_25, K_power_1, K_power_01, K_power_001),
    Model = rep(c("A. rho = 0.25", "B. rho = 0.1", "C. rho = 0.01", "D. rho = 0.001"), each = R)
  ),
  aes(x = alphas, y = ..density..)
) +
  geom_density() +
  facet_wrap(. ~ Model, scales = "free_y") +
  theme_light() +
  ylab("Probability") +
  xlab("# of distinct species")
p7
ggsave("total_species_power.pdf", p7, width = 7, height = 5)

# ---- Summary quantiles for credible-interval plots and tables ----
sum_quant <- function(x) {
  first <- quantile(x, probs = c(0.01, 0.25))
  med <- median(x)
  avg <- mean(x)
  last <- quantile(x, probs = c(0.75, 0.99))
  out <- c(first, med, avg, last)
  names(out) <- c("1%", "25%", "50%", "Mean", "75%", "99%")
  out
}

# Credible intervals for K_n across rho.
rho <- c(1, 0.25, 0.1, 0.01, 0.001)
data_plot <- data.frame(t(apply(cbind(K_posterior_samples, K_power_25, K_power_1, K_power_01, K_power_001), 2, sum_quant)), Model = c("A. rho = 1", "B. rho = 0.25", "C. rho = 0.1", "D. rho = 0.01", "E. rho = 0.001"))

p8 <- ggplot(data = data_plot, aes(y = Model, x = Mean, xmin = X1., xmax = X99., col = Model)) +
  geom_pointrange() +
  theme_light() +
  ylab("") +
  xlab("# of distinct species") +
  theme(legend.position = "none") +
  scale_color_tableau(palette = "Color Blind") +
  scale_x_continuous(breaks = 3000 * 0:9, labels = label_comma()) +
  facet_wrap(~"Credible intervals for the total number of species")
p8
ggsave("total_species_power_range.pdf", p8, width = 6, height = 4)

# Credible intervals for alpha across rho.
rho <- c(1, 0.25, 0.1, 0.01, 0.001)
data_plot <- data.frame(t(apply(cbind(alpha_posterior_samples, alpha_power_25, alpha_power_1, alpha_power_01, alpha_power_001), 2, sum_quant)), Model = c("A. rho = 1", "B. rho = 0.25", "C. rho = 0.1", "D. rho = 0.01", "E. rho = 0.001"))

p9 <- ggplot(data = data_plot, aes(y = Model, x = Mean, xmin = X1., xmax = X99., col = Model)) +
  geom_pointrange() +
  theme_light() +
  ylab("") +
  xlab(expression(alpha)) +
  theme(legend.position = "none") +
  scale_color_tableau(palette = "Color Blind") +
  scale_x_continuous(breaks = 200 * 0:20, labels = label_comma()) +
  facet_wrap(~"Credible intervals for the fundamental biodiversity number")
p9
ggsave("alpha_power_range.pdf", p9, width = 6, height = 4)

# ---- Final tables ----
rho <- c(1, 0.25, 0.1, 0.01, 0.001)
tab1 <- t(apply(cbind(
  K_posterior_samples, K_power_25,
  K_power_1, K_power_01, K_power_001
), 2, sum_quant))
tab1 <- cbind(rho, Equivalent_Sample_Size = rho * n, tab1)
knitr::kable(tab1, digits = 0)

library(xtable)
xtable(tab1, digits = 0)

tab2 <- t(apply(cbind(
  alpha_posterior_samples, alpha_power_25,
  alpha_power_1, alpha_power_01, alpha_power_001
), 2, sum_quant))
tab2 <- cbind(rho, Equivalent_Sample_Size = rho * n, tab2)
xtable(tab2)
knitr::kable(tab2, digits = 0)

# =============================================================================
# Posterior diversity comparisons
# =============================================================================

# ---- Empirical (no correction) ----
# Tsallis
Tsallis_05_EMP <- entropart::bcTsallis(freq_species, q = 0.5, Correction = "None")
Tsallis_1_EMP <- entropart::bcTsallis(freq_species, q = 1, Correction = "None")
Tsallis_15_EMP <- entropart::bcTsallis(freq_species, q = 1.5, Correction = "None")
Tsallis_2_EMP <- entropart::bcTsallis(freq_species, q = 2, Correction = "None")

# Hill numbers
Hill_05_EMP <- entropart::bcDiversity(freq_species, q = 0.5, Correction = "None")
Hill_1_EMP <- entropart::bcDiversity(freq_species, q = 1, Correction = "None")
Hill_15_EMP <- entropart::bcDiversity(freq_species, q = 1.5, Correction = "None")
Hill_2_EMP <- entropart::bcDiversity(freq_species, q = 2, Correction = "None")

# ---- Empirical with Chao–Jost correction ----
# Tsallis
Tsallis_05_ChaoJost <- entropart::bcTsallis(freq_species, q = 0.5, Correction = "ChaoJost")
Tsallis_1_ChaoJost <- entropart::bcTsallis(freq_species, q = 1, Correction = "ChaoJost")
Tsallis_15_ChaoJost <- entropart::bcTsallis(freq_species, q = 1.5, Correction = "ChaoJost")
Tsallis_2_ChaoJost <- entropart::bcTsallis(freq_species, q = 2, Correction = "ChaoJost")

# Hill numbers
Hill_05_ChaoJost <- entropart::bcDiversity(freq_species, q = 0.5, Correction = "ChaoJost")
Hill_1_ChaoJost <- entropart::bcDiversity(freq_species, q = 1, Correction = "ChaoJost")
Hill_15_ChaoJost <- entropart::bcDiversity(freq_species, q = 1.5, Correction = "ChaoJost")
Hill_2_ChaoJost <- entropart::bcDiversity(freq_species, q = 2, Correction = "ChaoJost")

# ---- Model-based, via Monte Carlo over the coarsened (rho = 0.01) posterior ----
Rcpp::sourceCpp("rstickbreaking.cpp")
set.seed(123)

# Stick-breaking weights for the first 10,000 coarsened-posterior alpha draws.
# The truncation must be negligible: the residual stick is kept as a single atom,
# which biases the order-0.5 indices downwards if the residual mass is not tiny
# (with prob_cutoff = 0.99999 the Tsallis index at q = 0.5 was 94.63 instead of
# about 94.9). Summaries are computed on the fly to avoid storing all weights.
div_draws <- t(vapply(alpha_power_01[1:10000], function(alpha) {
  p <- rStickBreaking(alpha, sigma = 0, prob_cutoff = 1 - 1e-10)
  c(Tsallis_05 = (1 - sum(p^q[1])) / (q[1] - 1),
    Tsallis_1  = -sum(p * log(p)),                       # Shannon
    Tsallis_15 = (1 - sum(p^q[3])) / (q[3] - 1),
    Tsallis_2  = (1 - sum(p^q[4])) / (q[4] - 1),         # 1 - Simpson
    Hill_05    = sum(p^q[1])^(1 / (1 - q[1])),
    Hill_1     = exp(-sum(p * log(p))),                  # exp(Shannon)
    Hill_15    = sum(p^q[3])^(1 / (1 - q[3])),
    Hill_2     = sum(p^q[4])^(1 / (1 - q[4])))           # 1 / Simpson
}, numeric(8)))
div_model <- colMeans(div_draws)

Tsallis_05_model <- div_model["Tsallis_05"]
Tsallis_1_model  <- div_model["Tsallis_1"]
Tsallis_15_model <- div_model["Tsallis_15"]
Tsallis_2_model  <- div_model["Tsallis_2"]
Hill_05_model    <- div_model["Hill_05"]
Hill_1_model     <- div_model["Hill_1"]
Hill_15_model    <- div_model["Hill_15"]
Hill_2_model     <- div_model["Hill_2"]

# Closed-form check for the Tsallis indices (stick-breaking, size-biased order):
# E{(1 - sum pi^q) / (q - 1)} = {1 - alpha * B(alpha, q)} / (q - 1).
colMeans(sapply(q[-2], function(qq) (1 - alpha_power_01 * beta(alpha_power_01, qq)) / (qq - 1)))

# ---- Final comparison table ----
out <- data.frame(Tsallis_05 = c(Tsallis_05_EMP, Tsallis_05_ChaoJost, Tsallis_05_model),
                  Tsallis_1 = c(Tsallis_1_EMP, Tsallis_1_ChaoJost, Tsallis_1_model),
                  Tsallis_15 = c(Tsallis_15_EMP, Tsallis_15_ChaoJost, Tsallis_15_model),
                  Tsallis_2 = c(Tsallis_2_EMP, Tsallis_2_ChaoJost, Tsallis_2_model),
                  Hill_05 = c(Hill_05_EMP, Hill_05_ChaoJost, Hill_05_model),
                  Hill_1 = c(Hill_1_EMP, Hill_1_ChaoJost, Hill_1_model),
                  Hill_15 = c(Hill_15_EMP, Hill_15_ChaoJost, Hill_15_model),
                  Hill_2 = c(Hill_2_EMP, Hill_2_ChaoJost, Hill_2_model))

rownames(out) <- c("Empirical", "Empirical (with correction)", "Model-based")
knitr::kable(out, digits = 4)

# Reference output (from a previous run, before the truncation fix above;
# with the fix the model-based Tsallis_05 and Hill_05 become ~94.93 and ~2362.4):
# |                            | Shannon| Tsallis_05| Tsallis_1| Tsallis_15| Tsallis_2|  Hill_05|   Hill_1| Hill_15|  Hill_2|
#   |:---------------------------|-------:|----------:|---------:|----------:|---------:|--------:|--------:|-------:|-------:|
#   |Empirical                   |   7.000|     90.421|     7.000|      1.921|     0.998| 2135.401| 1096.558| 640.185| 411.646|
#   |Empirical (with correction) |   7.000|     91.726|     7.005|      1.921|     0.998| 2196.155| 1102.384| 641.214| 411.952|
#   |Model-based                 |   7.189|     94.625|     7.189|      1.935|     0.999| 2347.748| 1340.253| 959.437| 755.104|