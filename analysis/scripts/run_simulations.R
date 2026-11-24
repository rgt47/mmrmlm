#!/usr/bin/env Rscript
# Regenerate the Monte Carlo simulation output that report.Rmd reads
# from analysis/data/derived_data/. Run from the repository root:
#
#   Rscript analysis/scripts/run_simulations.R
#
# Per Morris, White, and Crowther (2019) section 4.1, the RNG seed is
# set ONCE here, before either simulation grid runs, and the two
# simulation kernels (R/sim_kernels.R) do not call set.seed()
# themselves.

library(dplyr)
library(tidyr)
library(purrr)
library(tibble)
library(nlme)

here_root <- function() {
  d <- normalizePath(getwd())
  while (!file.exists(file.path(d, "DESCRIPTION")) && d != dirname(d)) {
    d <- dirname(d)
  }
  d
}
root <- here_root()
source(file.path(root, "R", "sim_kernels.R"))

RNGkind("L'Ecuyer-CMRG")
set.seed(20260417)

out_dir <- file.path(root, "analysis", "data", "derived_data")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

n_sims <- as.integer(
  Sys.getenv("MMRMLM_N_SIMS", unset = "2000")
)
cat("Running simulations with n_sims =", n_sims, "\n")

# Which blocks to run. Settings 1 and 2 share one RNG stream, so
# Setting 2 reproduces the shipped output only when Setting 1 runs
# first in the same session. The small-sample block reseeds itself.
settings <- strsplit(
  Sys.getenv("MMRMLM_SETTINGS", unset = "1,2,smalln"), ","
)[[1]]

# ---- Setting 1: two-timepoint ANCOVA vs MMRM -------------------
if ("1" %in% settings) {
t0 <- Sys.time()
scenarios <- expand_grid(
  rho = c(0.3, 0.6, 0.9),
  sigma_ratio = c(0.5, 1.0, 2.0)
)

sim_results <- pmap_dfr(
  scenarios,
  function(rho, sigma_ratio) {
    sim_prepost(
      n_per_arm = 30,
      gamma_true = 3,
      sigma1 = 10,
      sigma2 = 10 * sigma_ratio,
      rho = rho,
      n_sims = n_sims
    ) |>
      mutate(
        rho = rho,
        sigma_ratio = sigma_ratio
      )
  }
)
cat(
  "Setting 1 complete:",
  round(as.numeric(Sys.time() - t0, units = "secs"), 1),
  "sec\n"
)
saveRDS(
  sim_results,
  file.path(out_dir, "sim_results_prepost.rds")
)
}

# ---- Setting 2: three-timepoint summary stat vs random slopes --
if ("2" %in% settings) {
t0 <- Sys.time()
three_tp_results <- map_dfr(
  c(0.5, 2, 8),
  function(sb) {
    sim_three_tp(
      n_per_arm = 30,
      gamma_true = 2,
      sigma_b = sb,
      sigma_e = 4,
      n_sims = n_sims
    ) |>
      mutate(
        sigma_b = sb,
        sigma_e = 4,
        ratio = sb / 4
      )
  }
)
cat(
  "Setting 2 complete:",
  round(as.numeric(Sys.time() - t0, units = "secs"), 1),
  "sec\n"
)
saveRDS(
  three_tp_results,
  file.path(out_dir, "sim_results_three_tp.rds")
)
}

# ---- Setting 1 add-on: small-sample inference ------------------
# Added after the shipped Setting 1 and 2 output was generated. It
# has its own seed, so it neither disturbs nor depends on the
# stream used above.
if ("smalln" %in% settings) {
  RNGkind("L'Ecuyer-CMRG")
  set.seed(20261117)
  t0 <- Sys.time()
  smalln_results <- map_dfr(
    c(10, 15, 30),
    function(n_arm) {
      sim_prepost_inference(
        n_per_arm = n_arm,
        gamma_true = 3,
        sigma1 = 10,
        sigma2 = 10,
        rho = 0.6,
        n_sims = n_sims
      ) |>
        mutate(n_per_arm = n_arm)
    }
  )
  cat(
    "Small-sample block complete:",
    round(as.numeric(Sys.time() - t0, units = "secs"), 1),
    "sec\n"
  )
  saveRDS(
    smalln_results,
    file.path(out_dir, "sim_results_prepost_smalln.rds")
  )
}

# Record the session that produced the .rds output, so the
# manuscript can cite the actual R and package versions used.
writeLines(
  c(
    paste("Run finished:", format(Sys.time(), usetz = TRUE)),
    paste("Blocks run:", paste(settings, collapse = ",")),
    paste("n_sims:", n_sims),
    capture.output(sessionInfo())
  ),
  file.path(out_dir, "sim_session_info.txt")
)

cat("Saved to", out_dir, "\n")
