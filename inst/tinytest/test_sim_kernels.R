library(tinytest)

suppressMessages({
  library(nlme)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(purrr)
})

# sim_prepost() and sim_three_tp() are unexported functions defined
# in R/sim_kernels.R; tinytest::test_package()/run_test_dir() already
# make unexported package functions available in this file's
# evaluation environment, so no explicit source() is needed. The
# previous pkg_root-walk-and-source() approach broke under R CMD
# check: check runs tests against the *installed* package tree,
# which never contains R/*.R (installed packages ship a serialized
# lazy-load database, not the original source files), so the source()
# call failed with "No such file or directory" and errored the suite.

RNGkind("L'Ecuyer-CMRG")
set.seed(20260819)

# ---- sim_prepost(): ANCOVA/MMRM point-estimate equivalence ----
# This guards the paper's headline claim (Methods "Algebraic
# equivalence", Appendix A): the ANCOVA and MMRM point estimates
# should agree to within Monte Carlo noise on a small run, even
# though this test does not have the power to detect a subtle
# implementation bug in either fitting routine.
res_pp <- sim_prepost(
  n_per_arm = 25,
  gamma_true = 3,
  sigma1 = 10,
  sigma2 = 10,
  rho = 0.6,
  n_sims = 100
)

expect_true(
  all(c("sim", "method", "est", "se", "pval", "ci_lo", "ci_hi") %in%
    names(res_pp)),
  info = "sim_prepost() returns the documented columns"
)

pp_wide <- res_pp |>
  filter(!is.na(est)) |>
  select(sim, method, est) |>
  pivot_wider(names_from = method, values_from = est)

expect_true(
  nrow(pp_wide) >= 90,
  info = "at most a handful of gls() fits fail to converge at n=50"
)

max_gap <- max(abs(pp_wide$ANCOVA - pp_wide$MMRM))
expect_true(
  max_gap < 1e-3,
  info = paste(
    "sim_prepost(): ANCOVA and REML gls point estimates must agree",
    "to default gls() convergence tolerance per replication (max",
    "gap", signif(max_gap, 3), "), per the likelihood-factorization",
    "identity in report.Rmd Appendix A. A gap near 1 or larger",
    "would indicate a regression to the unconstrained cell-means",
    "specification (see roxygen note on sim_prepost())."
  )
)

expect_true(
  all(is.finite(res_pp$se[!is.na(res_pp$se)])),
  info = "sim_prepost() standard errors are finite where estimated"
)

expect_true(
  all(res_pp$ci_hi[!is.na(res_pp$ci_lo)] >
    res_pp$ci_lo[!is.na(res_pp$ci_lo)]),
  info = "sim_prepost() confidence intervals have positive width"
)

# ---- Appendix A: identity is exact under REML and ML ----
# Direct maximization of the ML and REML criteria for the
# baseline-constrained model, on a data set with a deliberate
# baseline imbalance. The fitted regression slope phi must equal
# the ANCOVA within-group slope, and gamma the ANCOVA coefficient,
# under both criteria (likelihood factorization, report.Rmd
# Appendix A). gls() itself is not used here: its optimizer stops
# short of this precision, which would confound the check.
n_imb <- 60
g_imb <- rep(0:1, each = n_imb / 2)
z_imb <- matrix(rnorm(n_imb * 2), ncol = 2) %*%
  chol(matrix(c(100, 60, 60, 100), 2))
y_imb <- cbind(
  50 + z_imb[, 1] + 4 * g_imb,
  50 + 3 * g_imb + z_imb[, 2]
)
an_imb <- coef(lm(y_imb[, 2] ~ g_imb + y_imb[, 1]))[[2]]
c0 <- y_imb[, 1] - ave(y_imb[, 1], g_imb)
c1 <- y_imb[, 2] - ave(y_imb[, 2], g_imb)
phi_imb <- sum(c0 * c1) / sum(c0^2)

crit_imb <- function(par, reml) {
  s1 <- exp(par[1])
  r <- par[2]
  se <- exp(par[3])
  v <- matrix(c(s1^2, r * s1^2, r * s1^2, r^2 * s1^2 + se^2), 2)
  vi <- solve(v)
  x_of <- function(gi) rbind(c(1, 0, 0), c(0, 1, gi))
  xtvx <- matrix(0, 3, 3)
  xtvy <- numeric(3)
  for (i in seq_len(n_imb)) {
    x <- x_of(g_imb[i])
    xtvx <- xtvx + t(x) %*% vi %*% x
    xtvy <- xtvy + t(x) %*% vi %*% y_imb[i, ]
  }
  b <- solve(xtvx, xtvy)
  q <- 0
  for (i in seq_len(n_imb)) {
    e <- y_imb[i, ] - x_of(g_imb[i]) %*% b
    q <- q + t(e) %*% vi %*% e
  }
  out <- -0.5 * (n_imb * log(det(v)) + q)
  if (reml) out <- out - 0.5 * log(det(xtvx))
  structure(as.numeric(out), b = b)
}

for (reml in c(TRUE, FALSE)) {
  obj <- function(p) -crit_imb(p, reml)
  o <- optim(c(log(10), 0.6, log(8)), obj, method = "BFGS",
    control = list(reltol = 1e-15, maxit = 1000))
  o <- optim(o$par, obj, method = "Nelder-Mead",
    control = list(reltol = 1e-16, maxit = 5000))
  o <- optim(o$par, obj, method = "BFGS",
    control = list(reltol = 1e-16))
  b_hat <- attr(crit_imb(o$par, reml), "b")
  lab <- if (reml) "REML" else "ML"
  expect_true(
    abs(o$par[2] - phi_imb) < 1e-6,
    info = paste(lab, "estimate of phi equals the ANCOVA slope")
  )
  expect_true(
    abs(b_hat[3] - an_imb) < 1e-6,
    info = paste(lab, "estimate of gamma equals the ANCOVA estimate")
  )
}

# ---- sim_prepost_inference(): small-sample add-on kernel ----
res_inf <- sim_prepost_inference(
  n_per_arm = 10,
  gamma_true = 3,
  sigma1 = 10,
  sigma2 = 10,
  rho = 0.6,
  n_sims = 20
)
expect_true(
  all(c("sim", "method", "est", "se", "df", "pval", "ci_lo",
    "ci_hi") %in% names(res_inf)),
  info = "sim_prepost_inference() returns the documented columns"
)
expect_true(
  all(res_inf$df[res_inf$method == "ANCOVA (t)"] == 17),
  info = "ANCOVA t reference uses n - 3 = 17 df at 10 per arm"
)
inf_wide <- res_inf |>
  filter(!is.na(est)) |>
  select(sim, method, est) |>
  pivot_wider(names_from = method, values_from = est)
expect_true(
  max(abs(inf_wide$`ANCOVA (z)` - inf_wide$`MMRM gls (z)`),
    na.rm = TRUE) < 1e-3,
  info = "add-on: gls and ANCOVA estimates agree per replication"
)
if (requireNamespace("mmrm", quietly = TRUE)) {
  expect_true(
    max(abs(inf_wide$`ANCOVA (z)` - inf_wide$`MMRM KR (t)`),
      na.rm = TRUE) < 1e-2,
    info = "add-on: mmrm and ANCOVA estimates agree per replication"
  )
}
ancova_t <- res_inf[res_inf$method == "ANCOVA (t)", ]
ancova_z <- res_inf[res_inf$method == "ANCOVA (z)", ]
expect_true(
  all(ancova_t$ci_hi - ancova_t$ci_lo >
    ancova_z$ci_hi - ancova_z$ci_lo),
  info = "t intervals are wider than z intervals for ANCOVA"
)

# ---- sim_three_tp(): output shape and non-degenerate estimates ----
# Guards against the earlier DGM/fitted-model mismatch (random
# intercept + slope fitted against a slope-only DGM), which drove
# non-convergence and NA output silently absorbed by tryCatch.
res_tp <- sim_three_tp(
  n_per_arm = 25,
  gamma_true = 2,
  sigma_b = 2,
  sigma_e = 4,
  n_sims = 100
)

expect_true(
  all(c("sim", "method", "est", "se", "pval", "ci_lo", "ci_hi") %in%
    names(res_tp)),
  info = "sim_three_tp() returns the documented columns"
)

n_na_re <- sum(is.na(res_tp$est[res_tp$method == "Random slopes"]))
expect_true(
  n_na_re <= 5,
  info = paste(
    "at most a handful of lme() fits fail to converge out of 100",
    "replications with the matched slope-only DGM/fit (observed",
    n_na_re, "NA)"
  )
)

re_est <- res_tp$est[
  res_tp$method == "Random slopes" & !is.na(res_tp$est)
]
expect_true(
  length(re_est) > 0 && sd(re_est) > 0,
  info = paste(
    "random-slopes estimates are not degenerate (would indicate a",
    "silently broken fit, as in the pre-remediation",
    "random-intercept-and-slope model fit against a slope-only DGM)"
  )
)

expect_equal(
  sum(res_tp$method == "Summary stat" & is.na(res_tp$est)),
  0L,
  info = "the lm()-based summary-statistic estimator never fails"
)

# Setting 2 identity: with equal spacing and complete data the
# summary-statistic and random-slopes estimates coincide exactly
# (Zyskind's condition; report.Rmd Methods "Setting 2").
tp_wide <- res_tp |>
  filter(!is.na(est)) |>
  select(sim, method, est) |>
  pivot_wider(names_from = method, values_from = est) |>
  filter(!is.na(`Random slopes`))
expect_true(
  max(abs(tp_wide$`Summary stat` - tp_wide$`Random slopes`)) < 1e-8,
  info = "Setting 2 point estimates are identical (GLS = OLS)"
)
