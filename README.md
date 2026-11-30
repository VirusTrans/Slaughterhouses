# Slaughterhouses — Analysis Code

Analysis code accompanying the manuscript:

**High Prevalence of Avian Influenza Virus in Slaughter-Bound Poultry at Centralized Slaughterhouses, China, 2024–2025**

This repository contains the R code used for the monthly odds ratio (OR),
cross-correlation, and confidence interval analyses described in the
Technical Appendix of the manuscript. The study covers serial
cross-sectional surveillance and monthly longitudinal sampling at
centralized slaughterhouses in Hubei Province, China, from September 2024
through December 2025; the OR and cross-correlation time series use the
12 monthly time points from January to December 2025.

## Repository contents

| File | Description |
|---|---|
| `01_monthly_odds_ratios.R` | Runnable script. Computes monthly ORs, 95% CIs, and Wald test P values for poultry and environmental samples relative to January 2025. Writes `or_results.csv`, `poultry_or.csv`, and `environ_or.csv`. |
| `02_cross_correlation.R` | Runnable script. Computes the cross-correlation function between the monthly poultry and environmental OR series for lags −5 to +5 months. Reads `or_results.csv` and writes `ccf_results.csv`. |
| `Analysis_Code_OR_CCF.docx` | Reading version of the two scripts, provided for consistency with the journal appendix workflow. Optional; the `.R` files are the primary, runnable versions. |
| `README.md` | This file. |

## Workflow

1. Run `01_monthly_odds_ratios.R`. It reads the monthly positive/negative
   counts for poultry and environmental samples, computes the ORs against
   January 2025, and writes `or_results.csv`.
2. Run `02_cross_correlation.R`. It reads `or_results.csv` and writes
   `ccf_results.csv`.

Both scripts are self-contained. Each contains clearly labeled
**EXAMPLE DATA** so that the code runs without the study data; replace the
example data frames (script 1) with the study data before running the
final analyses.

## Software requirements

- R version 4.3.1 (or later)
- Packages:
  - `epitools`
  - `dplyr`

Install with:

```r
install.packages(c("epitools", "dplyr"))