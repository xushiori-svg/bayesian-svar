# Bayesian SVAR: what does a surprise rate hike do to the economy?

Blog Post 11 for AEDS 6400. A three-variable Bayesian SVAR (real GDP, inflation, a short-term interest rate) on US quarterly data, estimated with a Gibbs sampler. The monetary policy shock is identified with a recursive (Cholesky) ordering.

The model is estimated on two samples:

- 1965Q1–2007Q4 with the federal funds rate
- 1985Q1 to the latest quarter with the 1-year Treasury yield, plus dummies for 2020Q2–2021Q1 to absorb the COVID swings

## How to run

Open `bayesian-svar.Rproj` in RStudio and run the scripts in order:

1. `scripts/01_get_data.R` downloads GDPC1, GDPDEF, FEDFUNDS and GS1 from FRED and builds `data/macro_quarterly.csv`.
2. `scripts/02_estimate.R` sets the Minnesota prior, runs two Gibbs chains for each sample, computes impulse responses for every draw and saves MCMC diagnostics.
3. `scripts/03_irf.R` summarizes the posterior impulse responses and draws the figures.

Packages: tidyverse, tidyquant, coda.

## Output

- `results/mcmc_diagnostics.csv`: R-hat and effective sample size for both samples
- `results/irf_summary.csv`: posterior median and 68% / 90% credible intervals
- `results/fig1_irf_early.png`: impulse responses, 1965–2007
- `results/fig2_irf_recent.png`: impulse responses, 1985 to latest
- `results/fig3_trace.png`: trace plots of two chains, 1965–2007
