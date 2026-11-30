# =============================================================================
# 02_cross_correlation.R
#
# Cross-correlation function (CCF) between the monthly poultry and
# environmental OR series, lags -5 to +5 months.
#
# Manuscript: High Prevalence of Avian Influenza Virus in Slaughter-Bound
#             Poultry at Centralized Slaughterhouses, China, 2024-2025
#
# Environment: R 4.3.1 or later; package: dplyr
# Input:  or_results.csv produced by 01_monthly_odds_ratios.R
# Output: ccf_results.csv
# =============================================================================

library(dplyr)

# ---------------------------------------------------------------------------
# 1. Input: 12 monthly OR values, January to December 2025
# ---------------------------------------------------------------------------

if (!file.exists("or_results.csv")) {
  stop("or_results.csv not found. Run 01_monthly_odds_ratios.R first.")
}

or_results <- read.csv("or_results.csv", stringsAsFactors = FALSE)
poultry_or <- or_results$poultry_or
environ_or <- or_results$environ_or

stopifnot(length(poultry_or) == 12, length(environ_or) == 12)

# ---------------------------------------------------------------------------
# 2. CCF
# ---------------------------------------------------------------------------
# Positive lags (k > 0): poultry OR leads environmental OR.
# Negative lags (k < 0): environmental OR leads poultry OR.
# Lags examined: -5 to +5 months, limited by the 12-point series.

x <- ts(poultry_or, frequency = 1)
y <- ts(environ_or, frequency = 1)

ccf_res <- ccf(x, y, lag.max = 5, plot = FALSE)

# ---------------------------------------------------------------------------
# 3. Tabulate coefficients
# ---------------------------------------------------------------------------

n <- length(poultry_or)  # 12 months

ccf_table <- data.frame(
  lag = as.numeric(ccf_res$lag),
  r   = as.numeric(ccf_res$acf)
) %>%
  mutate(
    t_stat  = r * sqrt((n - 2) / pmax(1 - r^2, .Machine$double.eps)),
    p_value = 2 * pt(-abs(t_stat), df = n - 2)
  )

print(ccf_table)

# ---------------------------------------------------------------------------
# 4. IMPORTANT interpretation note
# ---------------------------------------------------------------------------
# The t-test P values above treat the 12 monthly values as independent
# observations. Monthly ORs are serially correlated and the lags overlap,
# so these P values are DESCRIPTIVE ONLY and are not used for inference in
# the manuscript. The CCF coefficients are reported as exploratory.
#
# If interval estimates are required, use bootstrap resampling, for example:
#
# set.seed(20250101)
# B <- 2000
# boot_r <- matrix(NA_real_, nrow = B, ncol = length(ccf_res$lag))
# for (b in seq_len(B)) {
#   idx <- sample(seq_len(n), n, replace = TRUE)
#   xb  <- ts(poultry_or[idx], frequency = 1)
#   yb  <- ts(environ_or[idx], frequency = 1)
#   cb  <- ccf(xb, yb, lag.max = 5, plot = FALSE)
#   boot_r[b, ] <- as.numeric(cb$acf)
# }
# ci_boot <- apply(boot_r, 2, quantile, probs = c(0.025, 0.975), na.rm = TRUE)
# ccf_table$ci_lower_boot <- ci_boot[1, ]
# ccf_table$ci_upper_boot <- ci_boot[2, ]
# print(ccf_table)

# ---------------------------------------------------------------------------
# 5. Optional: Fisher z interval (approximate, exploratory only)
# ---------------------------------------------------------------------------
# With n = 12 the Fisher z interval is approximate and should be labeled as
# such in the manuscript. r is bounded to +/-0.999 to avoid atanh(+/-1).

ccf_table <- ccf_table %>%
  mutate(
    r_bounded  = pmin(pmax(r, -0.999), 0.999),
    z_fisher   = atanh(r_bounded),
    se_fisher  = 1 / sqrt(n - 3),
    ci_lower_z = tanh(z_fisher - 1.96 * se_fisher),
    ci_upper_z = tanh(z_fisher + 1.96 * se_fisher)
  ) %>%
  select(-r_bounded)

print(ccf_table)

write.csv(ccf_table, "ccf_results.csv", row.names = FALSE)

message("Done. File written: ccf_results.csv")