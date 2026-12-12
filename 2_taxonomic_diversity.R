# =============================================================================
# Amazonia tree flora -- taxonomic Gibbs-type priors (families / genera / species)
# =============================================================================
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
#   (the genus is the first part of Accepted_species, see below)
#   n.ind             number of observed individuals of the species
# =============================================================================

rm(list = ls())

# Import relevant functions
source("AldousPitman.R", echo = TRUE)

library(BNPvegan)
library(ConjugateDP)
library(tidyverse)      # includes ggplot2 (redundant library(ggplot2) removed)
library(ggthemes)
library(coda)
library(scales)

# See the DATA AVAILABILITY note above: this file must be reconstructed from the
# supplementary material of ter Steege et al. (2013).
dataset <- read.csv("dataset/clean_dataset.csv", sep = ";")

# The genus is taken from the accepted species name ("Genus_species"). The column
# Genus_matched contains a few wrong matches (e.g. Chomelia_polyantha -> Eugenia,
# Mabea_inodora -> Malva), which placed some genera in two different families.
dataset$Genus_matched <- sub("_.*", "", dataset$Accepted_species)
stopifnot(all(tapply(dataset$Accepted_family, dataset$Genus_matched,
                     function(x) length(unique(x))) == 1))

families <- unique(dataset$Accepted_family)
genera <- unique(dataset$Genus_matched)

K_genera <- length(genera) # Total number of genera
K_families <- length(families) # Total number of families

n_genera_within_family <- numeric(K_families) # No. of individuals, for each family
k_genera_within_family <- numeric(K_families) # No. of genera, for each family

n_species_within_family <- numeric(K_families) # No. of individuals, for each family
k_species_within_family <- numeric(K_families) # No. of species, for each family

n_species_within_genus <- numeric(K_genera) # No. of individuals, for each genus
k_species_within_genus <- numeric(K_genera) # No. of species, for each genus

# First layer (genus for each family) --------------------------------------------------------------

R <- 10^5 # Number of replicates

# Output
alpha_families <- matrix(0, R, K_families)

# Hyperparameters
m <- 100 # Prior values for Stirling-gamma
k0 <- 3 # a / b
b <- 0.1 # Quite informative prior, to induce some shrinkage
a <- k0 * b   # = 0.3

set.seed(123)
for (i in 1:K_families) {
  # Identification of the dataset
  freq_genus_within_family <- tapply(
    dataset$n.ind[dataset$Accepted_family == families[i]],
    dataset$Genus_matched[dataset$Accepted_family == families[i]], sum
  )
  freq_species_within_family <- tapply(
    dataset$n.ind[dataset$Accepted_family == families[i]],
    dataset$Accepted_species[dataset$Accepted_family == families[i]], sum
  )
  n_genera_within_family[i] <- sum(freq_genus_within_family)     # individuals
  k_genera_within_family[i] <- length(freq_genus_within_family)  # distinct genera
  n_species_within_family[i] <- sum(freq_species_within_family)  # individuals
  k_species_within_family[i] <- length(freq_species_within_family) # distinct species
  
  # NOTE: n = individual count, k = number of genera. Confirm the genus layer is
  # meant to use individuals (not species) as the sampling units n.
  alpha_families[, i] <- rSg_posterior(
    nsamples = R, a = a, b = b,
    k = length(freq_genus_within_family),
    n = sum(freq_genus_within_family), m = m
  )
}

colnames(alpha_families) <- families
tab <- data.frame(families, alpha = colMeans(alpha_families), n_genera_within_family, k_genera_within_family, k_species_within_family)
tab <- tab[order(tab$alpha, decreasing = TRUE), ]

tab <- tab %>% mutate(families = fct_reorder(families, alpha))
knitr::kable(tab, digits = 2)

data_plot <- tab[1:16, ]
p1 <- ggplot(data = data_plot, aes(y = families, x = alpha, fill = families)) +
  geom_bar(stat = "identity") +
  theme_light() +
  ylab("") +
  xlab(expression(alpha)) +
  theme(legend.position = "none") +
  scale_fill_tableau(palette = "Tableau 20") +
  scale_x_continuous(breaks = 0:20, labels = label_comma()) +
  facet_wrap(~"Taxonomic biodiversity: genera within family")
p1
ggsave("taxonomic_family.pdf", p1, width = 6, height = 4)


# Second layer (species within genera) ----------------------------------------------------------------------

# Initialization
gamma_genera <- matrix(0, R, K_genera)
genus_family <- character(K_genera) # Name of the family for each genus

# Independent priors for the diversity using an informative shrinkage prior
a_gamma <- 1.5
b_gamma <- 10

set.seed(123)
for (i in 1:K_genera) {
  # n.ind is the per-species frequency (one row per species), so each row here is
  # already a distinct species: length() = number of species, sum() = individuals.
  freq_species_within_genus <- dataset$n.ind[dataset$Genus_matched == genera[i]]
  names(freq_species_within_genus) <- dataset$Accepted_species[dataset$Genus_matched == genera[i]]
  genus_family[i] <- dataset$Accepted_family[dataset$Genus_matched == genera[i]][1]
  
  n_species_within_genus[i] <- sum(freq_species_within_genus)    # individuals
  k_species_within_genus[i] <- length(freq_species_within_genus) # distinct species
  
  gamma_genera[, i] <- rgamma_diversity(
    R = R, n = sum(freq_species_within_genus),
    k = length(freq_species_within_genus),
    a_gamma = a_gamma, b_gamma = b_gamma
  )
}

## Optional sanity check: with one row per species, and each species in exactly
## one genus and one family, these three distinct-species totals should all agree.
## (Not required for correctness -- just a quick confirmation of the data layout.)
cat("Distinct species (global):     ", length(unique(dataset$Accepted_species)), "\n")
cat("Sum of species over genera:    ", sum(k_species_within_genus), "\n")
cat("Sum of species over families:  ", sum(k_species_within_family), "\n")

# The choice of a_gamma and b_gamma is roughly the empirical MoM estimate
gammas_hat <- colMeans(gamma_genera)
a_gamma_hat <- mean(gammas_hat)^2 / var(gammas_hat)
b_gamma_hat <- mean(gammas_hat) / var(gammas_hat)
c(a_gamma_hat, b_gamma_hat)


# Gibbs sampling algorithm

# Power posteriors
mu_a <- 0
mu_b <- 0
sd_a <- sd_b <- 10

set.seed(123)
fit_power_100 <- gibbs_sampling_taxonomic_gibbs(
  R = R, burn_in = 1000, n_sizes = n_species_within_genus,
  k_sizes = k_species_within_genus, mu_a = mu_a,
  mu_b = mu_b, sd_a = sd_a, sd_b = sd_b, rho = 1,
  S = 0.025 * matrix(c(1, 0.99, 0.99, 1), 2, 2)
)
plot(as.mcmc(exp(fit_power_100$theta)))

set.seed(123)
fit_power_50 <- gibbs_sampling_taxonomic_gibbs(
  R = R, burn_in = 1000, n_sizes = n_species_within_genus,
  k_sizes = k_species_within_genus, mu_a = mu_a,
  mu_b = mu_b, sd_a = sd_a, sd_b = sd_b, rho = 0.50,
  S = 0.025 * matrix(c(1, 0.99, 0.99, 1), 2, 2)
)
plot(as.mcmc(exp(fit_power_50$theta)))

set.seed(123)
fit_power_25 <- gibbs_sampling_taxonomic_gibbs(
  R = R, burn_in = 1000, n_sizes = n_species_within_genus,
  k_sizes = k_species_within_genus, mu_a = mu_a,
  mu_b = mu_b, sd_a = sd_a, sd_b = sd_b, rho = 0.25,
  S = 0.025 * matrix(c(1, 0.99, 0.99, 1), 2, 2)
)
plot(as.mcmc(exp(fit_power_25$theta)))

set.seed(123)
fit_power_10 <- gibbs_sampling_taxonomic_gibbs(
  R = R, burn_in = 1000, n_sizes = n_species_within_genus,
  k_sizes = k_species_within_genus, mu_a = mu_a,
  mu_b = mu_b, sd_a = sd_a, sd_b = sd_b, rho = 0.10,
  S = 0.04 * matrix(c(1, 0.99, 0.99, 1), 2, 2)
)
plot(as.mcmc(exp(fit_power_10$theta)))

set.seed(123)
fit_power_05 <- gibbs_sampling_taxonomic_gibbs(
  R = R, burn_in = 1000, n_sizes = n_species_within_genus,
  k_sizes = k_species_within_genus, mu_a = mu_a,
  mu_b = mu_b, sd_a = sd_a, sd_b = sd_b, rho = 0.05,
  S = 0.04 * matrix(c(1, 0.99, 0.99, 1), 2, 2)
)
plot(as.mcmc(exp(fit_power_05$theta)))

set.seed(123)
fit_power_01 <- gibbs_sampling_taxonomic_gibbs(
  R = R, burn_in = 1000, n_sizes = n_species_within_genus,
  k_sizes = k_species_within_genus, mu_a = mu_a,
  mu_b = mu_b, sd_a = sd_a, sd_b = sd_b, rho = 0.01,
  S = 0.04 * matrix(c(1, 0.99, 0.99, 1), 2, 2)
)
plot(as.mcmc(exp(fit_power_01$theta)))

# Choice of the coarsening -----------------------------------------------------------

## FIX (performance, numerically identical): vectorized over the R draws; the
## original nested r-loop was O(R * K) in interpreted R (R = 1e5), which is very
## slow. Now we loop only over genera and operate on whole columns at once.
loglik <- function(U, gammas, n_sizes, k_sizes) {
  # When n = 1 the likelihood is constant (no information), so those genera are skipped.
  ll <- numeric(nrow(U))
  for (j in which(n_sizes > 1)) {
    n <- n_sizes[j]
    k <- k_sizes[j]
    u <- U[, j]
    g <- gammas[, j]
    ll <- ll + (k - 1) * log(g) + (2 * n - k - 2) * log(u) - u^2 / 2 - u * g / sqrt(2)
  }
  ll
}

data_plot <- data.frame(
  expected_loglik = c(
    mean(loglik(fit_power_100$U, fit_power_100$gammas, n_species_within_genus, k_species_within_genus)),
    mean(loglik(fit_power_50$U, fit_power_50$gammas, n_species_within_genus, k_species_within_genus)),
    mean(loglik(fit_power_25$U, fit_power_25$gammas, n_species_within_genus, k_species_within_genus)),
    mean(loglik(fit_power_10$U, fit_power_10$gammas, n_species_within_genus, k_species_within_genus)),
    mean(loglik(fit_power_05$U, fit_power_05$gammas, n_species_within_genus, k_species_within_genus)),
    mean(loglik(fit_power_01$U, fit_power_01$gammas, n_species_within_genus, k_species_within_genus))
  ),
  rho = c(1, 0.5, 0.25, 0.1, 0.05, 0.01)
)

# Posterior distributions -----------------------------------------------------------------------------
p2 <- ggplot(data = data_plot, aes(x = rho, y = expected_loglik)) +
  geom_point() +
  geom_line(linetype = "dotted") +
  theme_light() +
  ylab("Expected log-likelihood") +
  xlab(expression(rho)) +
  facet_wrap(~"Calibration plot")
p2
ggsave("calibration_gamma.pdf", p2, width = 6, height = 4)


# Summary of the results -------------------------------------------------------------
a_gamma <- exp(fit_power_25$theta[, 1])
b_gamma <- exp(fit_power_25$theta[, 2])
plot(as.mcmc(a_gamma / b_gamma))
plot(as.mcmc(sqrt(a_gamma / b_gamma^2)))

round(mean(as.mcmc(a_gamma / b_gamma)), 2)
round(mean(as.mcmc(sqrt(a_gamma / b_gamma^2))), 2)

tab <- data.frame(
  family = genus_family, genus = genera,
  n_species_within_genus, k_species_within_genus,
  gamma_ind_mean = colMeans(gamma_genera),
  gammas_mean = colMeans(fit_power_25$gammas),
  gammas_quantile01 = c(apply(fit_power_25$gammas, 2, function(x) quantile(x, 0.01))),
  gammas_quantile99 = c(apply(fit_power_25$gammas, 2, function(x) quantile(x, 0.99)))
)

tab <- tab[order(tab$gammas_mean, decreasing = TRUE), ]
tab <- tab %>% mutate(genus = fct_reorder(genus, gammas_mean))

knitr::kable(tab, digits = 2)


p3 <- ggplot(data = tab[tab$family %in% c("Moraceae", "Myrtaceae"), ], aes(
  y = genus,
  x = gammas_mean, xmin = gammas_quantile01, xmax = gammas_quantile99, col = family
)) +
  geom_pointrange(size = 0.2) +
  theme_light() +
  ylab("Genus") +
  xlab(expression(gamma)) +
  theme(legend.position = "top") +
  scale_color_tableau(palette = "Color Blind") +
  scale_x_continuous(breaks = 0.2 * 0:20, labels = label_comma())
p3
ggsave("taxonomic_genus_diversities.pdf", p3, width = 8, height = 12)

# Conditional biodiversity by family -------------------------------------------------
# For each family, a boxplot of the posterior-mean genus-level gamma diversities
# (one point = one genus's average gamma).

tab_family <- tab %>%
  mutate(family = fct_reorder(family, gammas_mean)) # orders families by median gamma

p4 <- ggplot(data = tab_family, aes(y = family, x = gammas_mean, fill = family)) +
  geom_boxplot(outlier.size = 0.4, linewidth = 0.3) +
  theme_light() +
  ylab("Family") +
  xlab(expression(gamma)) +
  theme(legend.position = "none") +
  scale_x_continuous(labels = label_comma()) +
  facet_wrap(~"Conditional biodiversity: genus-level diversity within family")
p4

ggsave("taxonomic_genus_diversities_full.pdf", p4, width = 8, height = 14)
