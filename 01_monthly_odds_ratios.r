# =============================================================================
# 01_monthly_odds_ratios.R
#
# Monthly odds ratios (ORs), 95% confidence intervals, and Wald test P values
# for AIV detection in poultry and environmental samples.
#
# Manuscript: High Prevalence of Avian Influenza Virus in Slaughter-Bound
#             Poultry at Centralized Slaughterhouses, China, 2024-2025
#
# Environment: R 4.3.1 or later; packages: epitools, dplyr
# Output: or_results.csv, poultry_or.csv, environ_or.csv
# =============================================================================

library(epitools)
library(dplyr)

# ---------------------------------------------------------------------------
# 1. Month levels
# ---------------------------------------------------------------------------
# January 2025 is the reference month. The month column must be a factor with
# levels in chronological order and January first. This is enforced below and
# does not depend on the order of rows in the input data.

month_levels <- c("Jan", "Feb", "Mar", "Apr", "May", "Jun",
                  "Jul", "Aug", "Sep", "Oct", "Nov", "Dec")

# ---------------------------------------------------------------------------
# 2. Input data
# ---------------------------------------------------------------------------
# Required columns:
#   month : month label (Jan ... Dec)
#   pos   : number of positive samples in that month
#   neg   : number of negative samples in that month
#
# Replace the EXAMPLE DATA below with the study data, for example:
#   poultry_monthly <- read.csv("poultry_monthly.csv")
#   environ_monthly <- read.csv("environ_monthly.csv")

poultry_monthly <- data.frame(          # EXAMPLE DATA - replace
  month = month_levels,
  pos   = c(12, 10, 14,  9,  7,  6,  8, 11, 15, 18, 20, 16),
  neg   = c(120, 122, 118, 123, 125, 126, 124, 121, 117, 114, 112, 116)
)

environ_monthly <- data.frame(          # EXAMPLE DATA - replace
  month = month_levels,
  pos   = c(5, 4, 6, 3, 2, 2, 3, 5, 7, 9, 10, 8),
  neg   = c(95, 96, 94, 97, 98, 98, 97, 95, 93, 91, 90, 92)
)

# ---------------------------------------------------------------------------
# 3. Function: monthly ORs against the reference month
# ---------------------------------------------------------------------------
# OR_i = (a_i / b_i) / (a_0 / b_0)
# SE[ln(OR_i)] = sqrt(1/a_i + 1/b_i + 1/a_0 + 1/b_0)
# 95% CI = exp(ln(OR_i) +/- 1.96 * SE[ln(OR_i)])
# Wald test: Z = ln(OR_i) / SE[ln(OR_i)], P = 2 * pnorm(-|Z|)

calc_or_wald <- function(df, ref_month = "Jan",
                         month_levels = month_levels,
                         add_half = FALSE) {
  df <- df %>%
    mutate(month = factor(as.character(month), levels = month_levels))

  if (add_half) {
    df <- df %>% mutate(pos = pos + 0.5, neg = neg + 0.5)
    message("Haldane-Anscombe 0.5 correction applied to all cells.")
  } else if (any(df$pos == 0) || any(df$neg == 0)) {
    warning("Zero cell(s) detected; ORs and CIs may be unstable. ",
            "Set add_half = TRUE to apply a 0.5 correction.")
  }

  ref_row <- df %>% filter(month == ref_month)
  if (nrow(ref_row) != 1) {
    stop("Reference month '", ref_month, "' must appear exactly once.")
  }
  a0 <- ref_row$pos[1]
  b0 <- ref_row$neg[1]

  df %>%
    mutate(
      a_i       = pos,
      b_i       = neg,
      or        = (a_i / b_i) / (a0 / b0),
      se_log_or = sqrt(1 / a_i + 1 / b_i + 1 / a0 + 1 / b0),
      ci_lower  = exp(log(or) - 1.96 * se_log_or),
      ci_upper  = exp(log(or) + 1.96 * se_log_or),
      z_stat    = log(or) / se_log_or,
      p_wald    = 2 * pnorm(-abs(z_stat))
    ) %>%
    arrange(month) %>%
    select(month, a_i, b_i, or, se_log_or, ci_lower, ci_upper,
           z_stat, p_wald)
}

poultry_or_df <- calc_or_wald(poultry_monthly, ref_month = "Jan")
environ_or_df <- calc_or_wald(environ_monthly, ref_month = "Jan")

print(poultry_or_df)
print(environ_or_df)

# ---------------------------------------------------------------------------
# 4. Export
# ---------------------------------------------------------------------------
# or_results.csv has one row per month and is the input for
# 02_cross_correlation.R.

or_results <- data.frame(
  month      = month_levels,
  poultry_or = poultry_or_df$or[match(month_levels, poultry_or_df$month)],
  environ_or = environ_or_df$or[match(month_levels, environ_or_df$month)]
)

write.csv(or_results,    "or_results.csv", row.names = FALSE)
write.csv(poultry_or_df, "poultry_or.csv", row.names = FALSE)
write.csv(environ_or_df, "environ_or.csv", row.names = FALSE)

message("Done. Files written: or_results.csv, poultry_or.csv, environ_or.csv")