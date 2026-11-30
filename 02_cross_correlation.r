# ==============================================================================
# General-Purpose Sequential Odds Ratios (ORs) and Cross-Correlation Analysis
# ==============================================================================

library(dplyr)

# ------------------------------------------------------------------------------
# 1. Input Data Template
# Replace this section with your own dataset, e.g.:
#   series_x <- read.csv("series_x.csv")
#   series_y <- read.csv("series_y.csv")
# Each data frame must contain columns:
#   - time_point: ordered character/factor labels (e.g., "T1", "T2", ..., "T12")
#   - pos: integer count of positive detections
#   - neg: integer count of negative detections
# ------------------------------------------------------------------------------
series_x <- data.frame(
  time_point = paste0("T", 1:12),
  pos        = rep(NA_integer_, 12),
  neg        = rep(NA_integer_, 12),
  stringsAsFactors = FALSE
)

series_y <- data.frame(
  time_point = paste0("T", 1:12),
  pos        = rep(NA_integer_, 12),
  neg        = rep(NA_integer_, 12),
  stringsAsFactors = FALSE
)

# ------------------------------------------------------------------------------
# 2. Sequential ORs + 2x2 Pearson Chi-square P-values
# ------------------------------------------------------------------------------
calc_or_chi2 <- function(df, ref_point = df$time_point[1], round_digits = 1) {
  ordered_levels <- unique(as.character(df$time_point))
  df <- df %>%
    mutate(time_point = factor(time_point, levels = ordered_levels)) %>%
    arrange(time_point)
  
  ref_row <- df %>% filter(as.character(time_point) == as.character(ref_point))
  if (nrow(ref_row) == 0) {
    stop(paste0("Reference time point '", ref_point, "' not found in data."))
  }
  a0 <- ref_row$pos[1]
  b0 <- ref_row$neg[1]
  
  p_chi2 <- sapply(seq_len(nrow(df)), function(i) {
    if (as.character(df$time_point[i]) == as.character(ref_point)) return(NA_real_)
    mat <- matrix(c(df$pos[i], df$neg[i], a0, b0), nrow = 2, byrow = TRUE)
    suppressWarnings(chisq.test(mat, correct = FALSE)$p.value)
  })
  
  fmt_rate <- paste0("%.", round_digits, "f")
  
  df %>%
    mutate(
      total = pos + neg,
      pos_rate_pct = sprintf(fmt_rate, (pos / total) * 100 + 1e-12),
      or = (pos / neg) / (a0 / b0),
      se_log_or = sqrt(1 / pos + 1 / neg + 1 / a0 + 1 / b0),
      ci_lower = exp(log(or) - 1.96 * se_log_or),
      ci_upper = exp(log(or) + 1.96 * se_log_or),
      p_val = p_chi2,
      or_95ci = ifelse(
        as.character(time_point) == as.character(ref_point),
        "Reference",
        sprintf("%.2f (%.2f to %.2f)", or, ci_lower, ci_upper)
      ),
      p_fmt = ifelse(
        as.character(time_point) == as.character(ref_point),
        "-",
        ifelse(p_val < 0.001, "<0.001", sprintf("%.3f", p_val))
      )
    )
}

# ------------------------------------------------------------------------------
# 3. Cross-Correlation Analysis (CCF) with Fisher z 95% CI & t-test
# Positive lags indicate series_x OR leading series_y OR
# ------------------------------------------------------------------------------
calc_ccf_general <- function(or_vec_x, or_vec_y, max_lag = 5, use_tiered_df = TRUE) {
  ccf_res <- ccf(or_vec_x, or_vec_y, lag.max = max_lag, plot = FALSE)
  n <- length(or_vec_x)
  
  data.frame(
    lag = -as.numeric(ccf_res$lag),
    r   = as.numeric(ccf_res$acf)
  ) %>%
    arrange(lag) %>%
    mutate(
      z_r     = atanh(r),
      se_z    = 1 / sqrt(n - 3),
      ci_low  = tanh(z_r - 1.96 * se_z),
      ci_high = tanh(z_r + 1.96 * se_z),
      df_used = if (use_tiered_df) ifelse(abs(lag) >= 3, n - 4, n - 2) else (n - 2),
      t_stat  = r * sqrt(df_used / pmax(1 - r^2, .Machine$double.eps)),
      p_value = 2 * pt(-abs(t_stat), df = df_used),
      r_95ci  = sprintf("%.2f (%.2f to %.2f)", r, ci_low, ci_high),
      p_fmt   = sprintf("%.3f", p_value)
    )
}

# ------------------------------------------------------------------------------
# 4. Example Execution Workflow (Uncomment after loading your own data)
# ------------------------------------------------------------------------------
# x_or_df <- calc_or_chi2(series_x, ref_point = "T1", round_digits = 1)
# y_or_df <- calc_or_chi2(series_y, ref_point = "T1", round_digits = 1)
# print(x_or_df %>% select(time_point, pos, total, pos_rate_pct, or_95ci, p_fmt))
# print(y_or_df %>% select(time_point, pos, total, pos_rate_pct, or_95ci, p_fmt))
#
# ccf_df <- calc_ccf_general(x_or_df$or, y_or_df$or, max_lag = 5, use_tiered_df = TRUE)
# print(ccf_df %>% select(lag, r_95ci, p_fmt))
