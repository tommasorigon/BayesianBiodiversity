## =====================================================================
## Diversity-estimation simulation study
## ---------------------------------------------------------------------
## Data are generated under two regimes and, in each case, analysed under
## BOTH models, so that the effect of misspecification can be assessed:
##
##   Part 1 : data ~ Dirichlet process (sigma = 0)
##   Part 2 : data ~ Aldous-Pitman process (sigma = 1/2)
##
## For every replicate we record:
##   - the diversity number (alpha or gamma): ML (DP only) and posterior mean
##   - the Shannon entropy under the empirical, correct, and misspecified fits
## All quantities are scored against the entropy / parameter of the
## *data-generating* process.  Outputs: summary tables + four figures.
##
## Dependencies
##   dplyr, knitr, ggplot2         (data wrangling, tables, plots)
##   entropart                     bcShannon()
##   BNPvegan / ConjugateDP        ssm(), rStickBreaking(), rSg()
##   AldousPitman.R                aldous_pitman_sb(), rgamma_diversity()
## =====================================================================

library(dplyr)
library(knitr)
library(ggplot2)
library(entropart)
library(BNPvegan)
library(ConjugateDP)

source("AldousPitman.R")

## =====================================================================
## 1. Configuration
## =====================================================================
cfg <- list(
  R           = 1000,        # Monte Carlo replicates per configuration
  n_post      = 1000,        # posterior draws of the diversity parameter
  trunc       = 1e6,         # truncation for AP stick-breaking
  correction  = "ChaoJost",  # empirical Shannon bias correction
  ## Priors. alpha ~ Stirling-gamma SG(a, b, n), with a = k0 * b and E(K_n) = k0 a priori.
  ## SG(a, b, n) is proper iff 1 < a/b < n, so k0 = 500 keeps it proper for every n in
  ## the grid (n >= 1000); the value k0 = 5000 of the application would not.
  dp_prior    = list(k0 = 500, b = 0.002),            # a = 1, b = 0.002
  ap_prior    = list(a_gamma = 1e-4, b_gamma = 1e-4)  # gamma ~ Gamma
)
cfg$dp_prior$a <- cfg$dp_prior$k0 * cfg$dp_prior$b    # implied shape (=1)

## Simulation grids
grids <- list(
  dp = expand.grid(param = c(10, 50, 150), n = c(1e3, 1e4, 1e5)),
  ap = expand.grid(param = c(1, 5, 10),    n = c(1e3, 1e4, 1e5))
)

set.seed(123)

## =====================================================================
## 2. Helpers
## =====================================================================

## Performance summary of an estimator against a scalar truth.
perf <- function(estimate, truth) {
  data.frame(bias     = mean(estimate - truth),
             variance = var(estimate),
             mse      = mean((estimate - truth)^2))
}

## Shannon entropy of a DP with parameter alpha (closed form).
shannon_dp <- function(alpha) digamma(alpha + 1) - digamma(1)

## Shannon entropy of an AP process with diversity gamma, by Monte Carlo,
## via the size-biased identity E[H] = E[-log pi_1], with
## pi_1 = 1 - R_1, R_1 = (g^2/2)/(g^2/2 + Z^2), Z ~ N(0,1).
## Vectorised over gamma (one N(0,1) draw per element).
shannon_ap <- function(gamma_vec) {
  z <- rnorm(length(gamma_vec))
  mean(-log(z^2 / (gamma_vec^2 / 2 + z^2)))
}

## Draw a size-n sample from a discrete distribution; return abundance vector.
draw_counts <- function(probs, n) {
  as.numeric(table(sample(length(probs), size = n, replace = TRUE, prob = probs)))
}

## Fit BOTH models to an abundance vector; return posterior-mean summaries
## and the raw posterior means of the diversity parameters.
fit_both <- function(counts, n) {
  k <- length(counts)
  
  ## DP fit: alpha via ML (ssm) and posterior mean (Stirling-gamma).
  alpha_ml      <- ssm(counts, model = "DP")$param
  alpha_samples <- rSg(nsamples = cfg$n_post,
                       a = cfg$dp_prior$a + k, b = cfg$dp_prior$b + 1, m = n)
  
  ## AP fit: gamma posterior via data augmentation.
  gamma_samples <- rgamma_diversity(R = cfg$n_post, n = n, k = k,
                                    a_gamma = cfg$ap_prior$a_gamma,
                                    b_gamma = cfg$ap_prior$b_gamma)
  
  list(
    alpha_ml         = alpha_ml,
    alpha_bayes      = mean(alpha_samples),
    gamma_bayes      = mean(gamma_samples),
    shannon_dp_ml    = shannon_dp(alpha_ml),
    shannon_dp_bayes = mean(shannon_dp(alpha_samples)),
    shannon_ap_bayes = shannon_ap(gamma_samples)
  )
}

## =====================================================================
## 3. One configuration (generic over the generating model)
## =====================================================================
## gen_model : "DP" or "AP". Returns list(summary, raw), both tidy.
run_config <- function(gen_model, true_param, n) {
  n <- as.integer(n)
  
  ## Generating distribution and true Shannon entropy of that process.
  if (gen_model == "DP") {
    gen_probs    <- function() rStickBreaking(alpha = true_param, sigma = 0,
                                              prob_cutoff = 0.99999)
    true_shannon <- shannon_dp(true_param)
  } else {
    gen_probs    <- function() aldous_pitman_sb(gamma = true_param, trunc = cfg$trunc)
    true_shannon <- shannon_ap(rep(true_param, cfg$trunc))   # heavy MC truth
  }
  
  R <- cfg$R
  p_ml <- p_bayes <- s_emp <- s_correct <- s_miss <- numeric(R)
  
  for (r in 1:R) {
    counts <- draw_counts(gen_probs(), n)
    f      <- fit_both(counts, n)
    
    s_emp[r] <- entropart::bcShannon(counts, Correction = cfg$correction)
    
    if (gen_model == "DP") {
      p_ml[r]      <- f$alpha_ml
      p_bayes[r]   <- f$alpha_bayes
      s_correct[r] <- f$shannon_dp_bayes
      s_miss[r]    <- f$shannon_ap_bayes    # AP fit to DP data
    } else {
      p_bayes[r]   <- f$gamma_bayes
      s_correct[r] <- f$shannon_ap_bayes
      s_miss[r]    <- f$shannon_dp_bayes    # DP fit to AP data
    }
  }
  
  ## ---- Summary rows --------------------------------------------------------
  rows <- list(
    cbind(quantity = "Diversity number",  estimator = "Posterior mean", perf(p_bayes,   true_param)),
    cbind(quantity = "Shannon diversity", estimator = "Empirical",      perf(s_emp,     true_shannon)),
    cbind(quantity = "Shannon diversity", estimator = "Correct model",  perf(s_correct, true_shannon)),
    cbind(quantity = "Shannon diversity", estimator = "Misspecified",   perf(s_miss,    true_shannon))
  )
  if (gen_model == "DP")   # ML diversity number only on the DP side
    rows <- append(rows, after = 0, list(
      cbind(quantity = "Diversity number", estimator = "Maximum likelihood",
            perf(p_ml, true_param))))
  
  summary <- cbind(gen_model = gen_model, true_param = true_param,
                   true_shannon = true_shannon, n = n, do.call(rbind, rows))
  
  raw <- data.frame(gen_model = gen_model, true_param = true_param,
                    true_shannon = true_shannon, n = n,
                    param_bayes = p_bayes, shannon_bayes = s_correct)
  
  list(summary = summary, raw = raw)
}

## =====================================================================
## 4. Run all configurations
## =====================================================================
run_all <- function(gen_model, grid) {
  out <- Map(function(p, nn) {
    cat(sprintf("[%s]  param = %g, n = %d ...\n", gen_model, p, as.integer(nn)))
    run_config(gen_model, p, nn)
  }, grid$param, grid$n)
  list(summary = do.call(rbind, lapply(out, `[[`, "summary")),
       raw     = do.call(rbind, lapply(out, `[[`, "raw")))
}

dp <- run_all("DP", grids$dp)
ap <- run_all("AP", grids$ap)

results_summary <- rbind(dp$summary, ap$summary); rownames(results_summary) <- NULL
results_raw     <- rbind(dp$raw,     ap$raw)

## =====================================================================
## 5. Tables
## =====================================================================
knitr::kable(dp$summary, digits = 4)
knitr::kable(ap$summary, digits = 4)

## =====================================================================
## 6. Plots
## =====================================================================
## Panel labels as a factor: DP before AP, parameters in increasing numeric order
## (a plain character vector would sort them alphabetically, e.g. 10, 150, 50).
facet_expr <- function(gen_model, param) {
  lab <- ifelse(gen_model == "DP", paste0("alpha == ", param), paste0("gamma == ", param))
  ord <- order(gen_model != "DP", param)
  factor(lab, levels = unique(lab[ord]))
}

theme_sim <- theme_light() +
  theme(legend.position  = "top")

pal <- c("Correct" = "#1b6ca8", "Empirical" = "#7a7a7a", "Misspecified" = "#d1495b")

## ---- 6a. Shannon MSE vs n --------------------------------------------------
shannon_df <- results_summary %>%
  filter(quantity == "Shannon diversity") %>%
  mutate(class = factor(recode(estimator, "Correct model" = "Correct"),
                        levels = names(pal)),
         facet_lab = facet_expr(gen_model, true_param))

p_shannon <- ggplot(shannon_df, aes(n, sqrt(mse), colour = class, shape = class)) +
  geom_line(linewidth = 0.6) + geom_point(size = 2.2) +
  facet_wrap(~ facet_lab, scales = "free", nrow = 2, labeller = label_parsed) +
  scale_x_log10() + scale_y_log10() +
  scale_colour_manual(values = pal, name = NULL) +
  scale_shape_manual(values = c(Correct = 15, Empirical = 16, Misspecified = 17),
                     name = NULL) +
  labs(x = "Sample size n", y = "Shannon RMSE") +
  theme_sim
print(p_shannon)
ggsave("sim_shannon_rmse.pdf", p_shannon, width = 8.5, height = 5.2)

## ---- 6b. Diversity-parameter RMSE vs n (posterior mean only) ---------------
div_df <- results_summary %>%
  filter(quantity == "Diversity number", estimator == "Posterior mean") %>%
  mutate(rmse = sqrt(mse), facet_lab = facet_expr(gen_model, true_param))

p_div <- ggplot(div_df, aes(n, rmse)) +
  geom_line(linewidth = 0.6, colour = pal["Correct"]) +
  geom_point(size = 2.2, shape = 15, colour = pal["Correct"]) +
  facet_wrap(~ facet_lab, scales = "free", nrow = 2, labeller = label_parsed) +
  scale_x_log10() + scale_y_log10() +
  labs(x = "Sample size n", y = "RMSE of the diversity parameter") +
  theme_sim
print(p_div)
ggsave("sim_diversity_rmse.pdf", p_div, width = 8.5, height = 5.2)

## ---- 6c/6d. Boxplots of the estimated parameter, with true-value line ------
make_boxplot <- function(gen, sym, file, title) {
  d  <- filter(results_raw, gen_model == gen)
  tr <- distinct(d, true_param)
  p <- ggplot(d, aes(factor(n), param_bayes)) +
    geom_boxplot(linewidth = 0.4, outlier.size = 0.5) +
    geom_hline(data = tr, aes(yintercept = true_param),
               linetype = "dashed", colour = pal["Misspecified"], linewidth = 0.6) +
    facet_wrap(~ true_param, scales = "free_y",
               labeller = as_labeller(function(x) paste0(sym, " == ", x),
                                      label_parsed)) +
    labs(x = "Sample size n",
         y = bquote("Estimated " * .(as.name(sym))), title = title) +
    theme_sim + theme(legend.position = "none")
  print(p)
  ggsave(file, p, width = 8.5, height = 3.2)
  invisible(p)
}

make_boxplot("DP", "alpha", "sim_boxplot_alpha.pdf", "Dirichlet process")
make_boxplot("AP", "gamma", "sim_boxplot_gamma.pdf", "Aldous-Pitman")
