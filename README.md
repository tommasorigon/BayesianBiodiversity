# A Bayesian theory for estimation of biodiversity

Replication material for

> Rigon, T., Hsu, C.-L. and Dunson, D. B. **A Bayesian theory for estimation of biodiversity**. *Statistical Science*, to appear.

The paper develops Bayesian nonparametric methods for the estimation of biodiversity, building on the literature on Gibbs-type priors. It argues that the *σ-diversity* is the natural extension of Hubbell's fundamental biodiversity number, develops theory and posterior sampling for the Aldous–Pitman (AP) process, and proposes *taxonomic Gibbs-type priors* accommodating the hierarchical structure of Linnean taxonomy. The main application concerns the tree flora of the Amazonian basin.

Several of the methods used here are also implemented, in a more user-friendly form, in the companion R package [**BNPvegan**](https://github.com/alessandrozito/BNPvegan).

---

## Data availability

The Amazonian tree dataset analysed in Section 5 is **not distributed with this repository**: we are not the owners of the data and cannot redistribute them. The data are publicly available on the website of the original paper,

> ter Steege, H. et al. (2013). Hyperdominance in the Amazonian tree flora. *Science*, **342**(6156), 1243092. <https://doi.org/10.1126/science.1243092>

and can be downloaded from its Supporting Online Material.

To reproduce the analyses of Section 5, obtain the data from the source above and place them in a `dataset/` folder as semicolon-separated files:

| File | Columns used |
| --- | --- |
| `dataset/clean_dataset.csv` | `Accepted_species`, `Accepted_family`, `n.ind`, `population.mean`, `population.sd` |
| `dataset/sites_data.csv` | `Longitude`, `Latitude_orig`, `Country` |

There is one row per species, whose name is written as `Genus_species`. The genus is taken from the first part of `Accepted_species`, rather than from the `Genus_matched` column of the original file, which contains a few wrong matches. The expressed sequence tag (EST) data of the supplementary case study are small enough to be hard-coded directly in `3_additional_example.R`, and are taken from Lijoi, Mena and Prünster (2007); no download is required.

---

## Requirements

R (≥ 4.1) with a working C++ toolchain (`Rcpp`).

Two packages are installed from GitHub:

```r
# install.packages("pak")
pak::pak("alessandrozito/BNPvegan")
pak::pak("alessandrozito/ConjugateDP")
```

The remaining dependencies are on CRAN:

```r
install.packages(c(
  "Rcpp", "RcppArmadillo", "truncnorm",                 # sampling
  "ggplot2", "ggthemes", "scales", "tidyverse",         # graphics and wrangling
  "coda", "dplyr", "knitr", "xtable",                   # diagnostics and tables
  "vegan", "SPECIES", "iNEXT", "entropart",             # classical diversity estimators
  "ggmap"                                               # map of the plots (optional)
))
```

---

## Contents

Scripts are numbered in the order in which they should be run. Each is self-contained and writes its figures as `.pdf` files in the working directory.

| Script | Produces |
| --- | --- |
| `0_map_of_the_sites.R` | Map of the sampled plots (optional). It downloads the background tiles from Stadia Maps and needs a free API key, read from the environment variable `STADIA_MAPS_KEY` (e.g. a line `STADIA_MAPS_KEY=...` in `~/.Renviron`). |
| `1_Species_Diversity_DP.R` | Section 5.1. Estimation of the σ-diversity under the Dirichlet process (σ = 0): model checking, rarefaction, rank-abundance diagram, coarsened posteriors for α and for the total number of species, calibration of the coarsening exponent ρ, and the comparison of the model-based Simpson, Shannon, Tsallis and Hill measures against their classical counterparts. |
| `2_taxonomic_diversity.R` | Section 5.2. Taxonomic Gibbs-type priors: genus-within-family diversities (σ = 0), species-within-genus diversities (Aldous–Pitman, σ = 1/2), the Gibbs sampler for the hierarchical model, and the conditional biodiversities. |
| `3_additional_example.R` | Supplementary Material. The genomic (EST) case study under the Aldous–Pitman process, including the prior sensitivity analysis and the extrapolation curve. |
| `4_simulations.R` | Supplementary Material. The simulation study: data generated under both the Dirichlet and the Aldous–Pitman process and fitted under both models, so that the cost of misspecification can be read off directly. |

Supporting code, sourced by the scripts above rather than run on its own:

| File | Contents |
| --- | --- |
| `AldousPitman.R` | The Aldous–Pitman machinery: the ratio-of-uniforms samplers for the latent variables, `rgamma_diversity()` for the posterior of the diversity γ, the stick-breaking construction `aldous_pitman_sb()`, the predictive samplers `rAP()` and `rAP_post()`, and the Gibbs sampler for the taxonomic model. |
| `Hermites.cpp` | Hermite functions $h_\nu(t)$ for negative integer $\nu$, computed on the log scale by recursion and used in the Aldous–Pitman predictive formulas. |
| `rstickbreaking.cpp` | Stick-breaking weights for a Gibbs-type prior, with dynamic or static truncation. |
| `DP_sampling.cpp` | Chinese-restaurant sampler for the Pitman–Yor and Dirichlet processes, used for the rank-abundance diagram. |

---

## Reproducing the results

With the data in place:

```r
source("0_map_of_the_sites.R")   # optional, requires STADIA_MAPS_KEY
source("1_Species_Diversity_DP.R")
source("2_taxonomic_diversity.R")
source("3_additional_example.R")
source("4_simulations.R")
```

Every stochastic block is preceded by `set.seed(123)`, so the figures and tables are exactly reproducible.

### Figures and tables

Numbering follows the accepted version of the paper; `S` denotes the Supplementary Material.

| Paper | Output | Script |
| --- | --- | --- |
| Figure 1(a) | `sites.pdf` | `0_map_of_the_sites.R` |
| Figure 1(b) | `alpha_bis.pdf` | `1_Species_Diversity_DP.R` |
| Figure 2 | schematic illustration, not produced by code | — |
| Figure 3 | `rarefaction.pdf` | `1_Species_Diversity_DP.R` |
| Figure 4 | `freq_of_freq.pdf` | `1_Species_Diversity_DP.R` |
| Figure 5 | `RAD.pdf` | `1_Species_Diversity_DP.R` |
| Figure 6 | `total_species_bis.pdf` | `1_Species_Diversity_DP.R` |
| Figure 7 | `taxonomic_family.pdf` | `2_taxonomic_diversity.R` |
| Figure 8 | `taxonomic_genus_diversities.pdf` | `2_taxonomic_diversity.R` |
| Tables 1 and 2 | printed to the console | `1_Species_Diversity_DP.R` |
| Figure S1 | `gamma_posterior2_comparison.pdf` | `3_additional_example.R` |
| Figure S2 | `freq_of_freq2.pdf`, `rarefaction2.pdf` | `3_additional_example.R` |
| Figure S3 | `extrapolation2.pdf` | `3_additional_example.R` |
| Table S1 | printed to the console | `3_additional_example.R` |
| Figures S4–S7 | `sim_shannon_rmse.pdf`, `sim_diversity_rmse.pdf`, `sim_boxplot_alpha.pdf`, `sim_boxplot_gamma.pdf` | `4_simulations.R` |
| Table S2 | printed to the console | `1_Species_Diversity_DP.R` |
| Figure S8 | `calibration_alpha.pdf` | `1_Species_Diversity_DP.R` |
| Figure S9 | `calibration_gamma.pdf` | `2_taxonomic_diversity.R` |
| Figures S10–S13 | `alpha.pdf`, `total_species.pdf`, `alpha_power_range.pdf`, `total_species_power_range.pdf` | `1_Species_Diversity_DP.R` |
| Figure S14 | `taxonomic_genus_diversities_full.pdf` | `2_taxonomic_diversity.R` |

**A warning on running time.** These are not quick scripts. `1_Species_Diversity_DP.R` draws `R = 1e6` Monte Carlo samples for each of several coarsening exponents; `2_taxonomic_diversity.R` runs six Gibbs samplers (one for each coarsening exponent ρ) of `R = 1e5` iterations after a burn-in of 1000 over all genera; and `4_simulations.R` fits both models to 1000 replicates at each of nine configurations per generating process, with sample sizes up to `n = 1e5`. On a recent laptop each script takes from a few minutes (`3_additional_example.R`) to about an hour (`2_taxonomic_diversity.R`), and the four can be run in parallel. Some scripts call base-R `plot()` for MCMC diagnostics, which writes `Rplots.pdf` when run non-interactively. To avoid that file, run `options(device = function(...) pdf(NULL))` first. Reduce `R` (or `cfg$R`) if you only want to check that the code runs.

---

## Citation

If you use this code, please cite the paper and, where relevant, the **BNPvegan** package.

```bibtex
@article{Rigon2026biodiversity,
  author  = {Rigon, Tommaso and Hsu, Ching-Lung and Dunson, David B.},
  title   = {A {B}ayesian theory for estimation of biodiversity},
  journal = {Statistical Science},
  note    = {To appear}
}
```

