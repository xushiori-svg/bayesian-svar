# Bayesian SVAR: what does a surprise rate hike do to the economy?

Blog Post 11 for AEDS 6400. A three-variable Bayesian SVAR (real GDP, inflation, 1-year Treasury yield), US quarterly data from 1985 to the latest quarter, estimated with a Gibbs sampler. Dummies for 2020Q2–2021Q1 absorb the COVID swings. The monetary policy shock is identified with a recursive (Cholesky) ordering.

## How to run

Open `bayesian-svar.Rproj` in RStudio and run the scripts in order:

1. `scripts/01_get_data.R` downloads GDPC1, GDPDEF and GS1 from FRED and builds `data/macro_quarterly.csv`.
2. `scripts/02_estimate.R` sets the Minnesota prior, runs two Gibbs chains, computes impulse responses for every draw and saves MCMC diagnostics.
3. `scripts/03_irf.R` summarizes the posterior impulse responses and draws the figures.

Packages: tidyverse, tidyquant, coda.

## Output

- `results/mcmc_diagnostics.csv`: R-hat and effective sample size
- `results/irf_summary.csv`: posterior median and 68% / 90% credible intervals
- `results/fig1_irf.png`: impulse responses to a 1 percentage point surprise rise in the 1-year yield
- `results/fig2_trace.png`: trace plots of two chains
