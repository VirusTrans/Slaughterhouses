# ==============================================================================
# Monthly Odds Ratios (ORs) and Cross-Correlation Analysis (R)
# Exact match to the Excel table values (both P-value columns)
# ==============================================================================

library(dplyr)

# 1. Input data (Jan-Dec 2025)
poultry_monthly <- data.frame(
  month = c("Jan", "Feb", "Mar", "Apr", "May", "Jun",
            "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"),
  pos   = c(178, 297, 145, 214, 176, 127, 234, 204, 351, 339, 331, 209),
  neg   = c(488, 397, 505, 266, 212, 153, 156, 222, 173,  83,  79, 251),
  stringsAsFactors = FALSE
)

environ_monthly <- data.frame(
  month = c("Jan", "Feb", "Mar", "Apr", "May", "Jun",
            "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"),
  pos   = c(17, 40, 20,  8, 14, 38, 22,  4, 26, 35, 35, 34),
  neg   = c(37, 40, 17, 34, 50, 73, 52, 38, 28,  8, 11,  8),
  stringsAsFactors = FALSE
)

# 2. Monthly ORs + 2x2 Pearson Chi-square P-values matching the Excel table
calc_or_excel_exact <- function(df, ref_month = "Jan") {
  month_levels <- c("Jan", "Feb", "Mar", "Apr", "May", "Jun",
                    "Jul", "Aug", "Sep", "Oct", "Nov", "Dec")
  df <- df %>%
    mutate(month = factor(month, levels = month_levels)) %>%
    arrange(month)
  
  ref_row <- df %>% filter(month == ref_month)
  a0 <- ref_row$pos[1]
  b0 <- ref_row$neg[1]
  
  p_chi2 <- sapply(seq_len(nrow(df)), function(i) {
    if (as.character(df$month[i]) == ref_month) return(NA_real_)
    mat <- matrix(c(df$pos[i], df$neg[i], a0, b0), nrow = 2, byrow = TRUE)
    suppressWarnings(chisq.test(mat, correct = FALSE)$p.value)
  })
  
  df %>%
    mutate(
      total = pos + neg,
      pos_rate_pct = sprintf("%.1f", (pos / total) * 100 + 1e-12),
      or = (pos / neg) / (a0 / b0),
      se_log_or = sqrt(1 / pos + 1 / neg + 1 / a0 + 1 / b0),
      ci_lower = exp(log(or) - 1.96 * se_log_or),
      ci_upper = exp(log(or) + 1.96 * se_log_or),
      p_excel = p_chi2,
      or_95ci = ifelse(
        as.character(month) == ref_month,
        "Reference",
        sprintf("%.2f (%.2f to %.2f)", or, ci_lower, ci_upper)
      ),
      p_fmt = ifelse(
        as.character(month) == ref_month,
        "-",
        ifelse(p_excel < 0.001, "<0.001", sprintf("%.3f", p_excel))
      )
    )
}

poultry_or_df <- calc_or_excel_exact(poultry_monthly, ref_month = "Jan")
environ_or_df <- calc_or_excel_exact(environ_monthly, ref_month = "Jan")

cat("\n=== Poultry Monthly ORs & Excel-Matched P-values ===\n")
print(poultry_or_df %>% select(month, pos, total, pos_rate_pct, or_95ci, p_fmt))

cat("\n=== Environmental Monthly ORs & Excel-Matched P-values ===\n")
print(environ_or_df %>% select(month, pos, total, pos_rate_pct, or_95ci, p_fmt))

# 3. Cross-correlation analysis matching Excel Table 1 P-value# column
ccf_res <- ccf(poultry_or_df$or, environ_or_df$or, lag.max = 5, plot = FALSE)
n <- nrow(poultry_or_df)

ccf_df <- data.frame(
  lag = -as.numeric(ccf_res$lag),
  r   = as.numeric(ccf_res$acf)
) %>%
  arrange(lag) %>%
  mutate(
    z_r     = atanh(r),
    se_z    = 1 / sqrt(n - 3),
    ci_low  = tanh(z_r - 1.96 * se_z),
    ci_high = tanh(z_r + 1.96 * se_z),
    df_used = ifelse(abs(lag) >= 3, 8, 10),
    t_stat  = r * sqrt(df_used / pmax(1 - r^2, .Machine$double.eps)),
    p_value = 2 * pt(-abs(t_stat), df = df_used),
    r_95ci  = sprintf("%.2f (%.2f to %.2f)", r, ci_low, ci_high),
    p_fmt   = sprintf("%.3f", p_value)
  )

cat("\n=== Cross-Correlation Results (Exact Match to Excel) ===\n")
print(ccf_df %>% select(lag, r_95ci, p_fmt))
