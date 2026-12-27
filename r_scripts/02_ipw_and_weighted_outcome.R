# ==============================================================================
# 02_ipw_and_weighted_outcome.R
# Comprehensive IPW, Weighted Outcome Models (MSM), Diagnostics & Sensitivity
# Adapted for r-causal workflows (Chapters 8-11 & 16 style)
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
})

has_pkg <- function(pkg) requireNamespace(pkg, quietly = TRUE)

# ------------------------------------------------------------------------------
# 1. Simulate observational data with confounding (Z -> X, Z -> Y, X -> Y)
# ------------------------------------------------------------------------------
set.seed(42)
n <- 3000

sim_data <- tibble(
  z1 = rnorm(n),
  z2 = rnorm(n),
  x  = rbinom(n, size = 1, prob = plogis(-0.35 + 0.75 * z1 - 0.45 * z2))
) |>
  mutate(
    # True binary outcome with treatment effect on log-odds scale (~0.7)
    y_prob = plogis(-1.4 + 0.70 * x + 0.85 * z1 - 0.40 * z2),
    y      = rbinom(n, size = 1, prob = y_prob),
    # Continuous outcome (for linear MSM comparison)
    y_cont = 2.0 + 1.50 * x + 1.20 * z1 - 0.80 * z2 + rnorm(n, sd = 1.0)
  )

# ------------------------------------------------------------------------------
# 2. Propensity score model & positivity / overlap diagnostics
# ------------------------------------------------------------------------------
ps_fit <- glm(x ~ z1 + z2, data = sim_data, family = binomial())

df <- sim_data |>
  mutate(
    ps = pmin(pmax(predict(ps_fit, type = "response"), 1e-4), 1 - 1e-4),
    p_x = mean(x),
    # Unstabilized weights
    w_ate_raw = if_else(x == 1, 1 / ps, 1 / (1 - ps)),
    w_att_raw = if_else(x == 1, 1, ps / (1 - ps)),
    # Stabilized weights (Marginal Structural Model standard)
    w_ate_sw  = if_else(x == 1, p_x / ps, (1 - p_x) / (1 - ps)),
    w_att_sw  = if_else(x == 1, 1, (ps / (1 - ps)) * ((1 - p_x) / p_x))
  )

cat("=== Propensity Score Diagnostics ===\n")
print(summary(df$ps))
cat("Extreme weights (> 20) count (ATE raw): ", sum(df$w_ate_raw > 20), "\n")
cat("Effective Sample Size (ATE stabilized): ",
    round(sum(df$w_ate_sw)^2 / sum(df$w_ate_sw^2), 1), "\n\n")

# Standardized Mean Differences (SMD) before vs. after ATE weighting
calc_smd <- function(var, treat, weights = NULL) {
  if (is.null(weights)) {
    m1 <- mean(var[treat == 1]); m0 <- mean(var[treat == 0])
    s1 <- var(var[treat == 1]);  s0 <- var(var[treat == 0])
  } else {
    w1 <- weights[treat == 1]; w0 <- weights[treat == 0]
    m1 <- weighted.mean(var[treat == 1], w1)
    m0 <- weighted.mean(var[treat == 0], w0)
    s1 <- sum(w1 * (var[treat == 1] - m1)^2) / sum(w1)
    s0 <- sum(w0 * (var[treat == 0] - m0)^2) / sum(w0)
  }
  (m1 - m0) / sqrt((s1 + s0) / 2)
}

smd_table <- tibble(
  covariate = c("z1", "z2"),
  smd_unweighted = c(calc_smd(df$z1, df$x), calc_smd(df$z2, df$x)),
  smd_ate_sw     = c(calc_smd(df$z1, df$x, df$w_ate_sw), calc_smd(df$z2, df$x, df$w_ate_sw))
)
cat("=== Covariate Balance (|SMD| < 0.10 target) ===\n")
print(smd_table, digits = 3)
cat("\n")

# ------------------------------------------------------------------------------
# 3. Naive IPW estimators (ATE & ATT)
# ------------------------------------------------------------------------------
ate_ipw_diff <- with(df, weighted.mean(y[x == 1], w_ate_raw[x == 1]) -
                         weighted.mean(y[x == 0], w_ate_raw[x == 0]))
att_ipw_diff <- with(df, weighted.mean(y[x == 1], w_att_raw[x == 1]) -
                         weighted.mean(y[x == 0], w_att_raw[x == 0]))

cat("=== Raw IPW Risk Differences ===\n")
cat(sprintf("ATE (risk diff): %.4f\n", ate_ipw_diff))
cat(sprintf("ATT (risk diff): %.4f\n\n", att_ipw_diff))

# ------------------------------------------------------------------------------
# 4. Weighted Outcome Models (Marginal Structural Models / Chapter 11)
# ------------------------------------------------------------------------------
# 4a. Weighted linear outcome model (continuous Y -> ATE on mean difference)
msm_cont <- lm(y_cont ~ x, data = df, weights = w_ate_sw)

# 4b. Weighted logistic outcome model (binary Y -> marginal log-odds / OR)
msm_bin <- suppressWarnings(
  glm(y ~ x, data = df, weights = w_ate_sw, family = quasibinomial())
)

# 4c. Weighted linear probability model (binary Y -> marginal risk difference)
msm_rd <- lm(y ~ x, data = df, weights = w_ate_sw)

cat("=== Weighted Outcome Models (ATE via Stabilized IPW) ===\n")
cat(sprintf("Continuous MSM (beta_x, true = 1.50): %.4f\n", coef(msm_cont)[["x"]]))
cat(sprintf("Binary MSM RD  (beta_x):              %.4f\n", coef(msm_rd)[["x"]]))
cat(sprintf("Binary MSM OR  (exp(beta_x)):         %.4f\n", exp(coef(msm_bin)[["x"]])))

# Robust / sandwich SEs if sandwich + lmtest are installed
if (has_pkg("sandwich") && has_pkg("lmtest")) {
  cat("\n--- Sandwich / Cluster-Robust SEs (msm_rd) ---\n")
  print(lmtest::coeftest(msm_rd, vcov. = sandwich::vcovHC(msm_rd, type = "HC1")))
}

# ------------------------------------------------------------------------------
# 5. Nonparametric bootstrap CI for MSM Risk Difference & Odds Ratio
# ------------------------------------------------------------------------------
set.seed(123)
B <- 200
boot_stats <- replicate(B, {
  idx <- sample.int(n, size = n, replace = TRUE)
  d_b <- df[idx, ]
  ps_b <- glm(x ~ z1 + z2, data = d_b, family = binomial())
  p_hat <- pmin(pmax(predict(ps_b, type = "response"), 1e-4), 1 - 1e-4)
  px_b <- mean(d_b$x)
  sw_b <- ifelse(d_b$x == 1, px_b / p_hat, (1 - px_b) / (1 - p_hat))

  rd_b <- coef(lm(y ~ x, data = d_b, weights = sw_b))[["x"]]
  or_b <- exp(coef(suppressWarnings(glm(y ~ x, data = d_b, weights = sw_b, family = quasibinomial())))[["x"]])
  c(rd = rd_b, or = or_b)
})

cat("\n=== Bootstrap 95% CIs (B = 200) ===\n")
cat(sprintf("RD 95%% CI: [%.4f, %.4f]\n",
    quantile(boot_stats["rd", ], 0.025), quantile(boot_stats["rd", ], 0.975)))
cat(sprintf("OR 95%% CI: [%.4f, %.4f]\n\n",
    quantile(boot_stats["or", ], 0.025), quantile(boot_stats["or", ], 0.975)))

# ------------------------------------------------------------------------------
# 6. Sensitivity analysis for unmeasured confounding
# ------------------------------------------------------------------------------
cat("=== Sensitivity Analysis ===\n")
if (has_pkg("tipr")) {
  rr_est <- exp(coef(msm_bin)[["x"]])
  print(tipr::tip_rr(rr = rr_est))
} else {
  # Fallback E-value formula (VanderWeele & Ding) for RR >= 1
  rr <- max(exp(coef(msm_bin)[["x"]]), 1)
  e_val <- rr + sqrt(rr * (rr - 1))
  cat(sprintf("Approx. E-value (install 'tipr' for full sensitivity tools): %.3f\n", e_val))
}
