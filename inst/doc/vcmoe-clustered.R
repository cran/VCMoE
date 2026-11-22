## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(
  collapse = TRUE,
  comment = "#>",
  fig.width = 7,
  fig.height = 4.5,
  message = FALSE,
  warning = FALSE
)

## ----packages-----------------------------------------------------------------
library(VCMoE)

## ----simulate-----------------------------------------------------------------
set.seed(1)
n_donor <- 12L
cells <- 80L
donor <- rep(seq_len(n_donor), each = cells)
u <- ((seq_len(n_donor) - 1) / (n_donor - 1))[donor]
n <- length(donor)
marker <- rnorm(n)
component <- ifelse(rbinom(n, 1, plogis(-0.3 + 1.8 * marker + 0.8 * u)) == 1, 1L, 2L)
signal <- rnorm(n)
library_size <- exp(rnorm(n, 0, 0.3))
eta <- log(library_size) +
  ifelse(component == 1, 1 + 0.3 * u + 0.4 * signal, 0.2 - 0.5 * u - 0.2 * signal) +
  rnorm(n_donor, 0, 0.1)[donor]
dat <- data.frame(
  y = rnbinom(n, size = 6, mu = exp(eta)),
  log_library = log(library_size),
  u = u, donor = donor, marker = marker, signal = signal,
  noise1 = rnorm(n), noise2 = rnorm(n)
)

## ----fit----------------------------------------------------------------------
fit <- vcmoe_fit(
  y ~ offset(log_library) | marker,
  data = dat, u = "u", k = 2L, family = "negative-binomial",
  bandwidth = 0.3, u_grid = sort(unique(dat$u)),
  control = list(seed = 3, n_starts = 2, maxit = 300,
                 negbin_theta_ridge = 0.05, negbin_theta_target = 8)
)
fit <- vcmoe_refine(fit, tol = 1e-9, maxit = 2000)
head(vcmoe_diagnostics(fit)[, c("u", "converged", "stop_reason", "objective_delta", "refined")])

## ----cr2----------------------------------------------------------------------
band <- vcmoe_confband(
  fit, cluster = dat$donor[fit$rows_used], type = "simultaneous",
  coefficient_set = c("expert", "gating"),
  control = list(multiplier_B = 999L, seed = 1, path_tests = TRUE,
                 path_sets = list(interior = 2:11))
)
band
head(band$intervals[, c("u", "parameter", "estimate", "se", "df", "lower", "upper", "status")])
band$tests[, c("parameter", "path_set", "zero_p_value", "constancy_p_value")]

## ----screen-------------------------------------------------------------------
X <- as.matrix(dat[fit$rows_used, c("signal", "noise1", "noise2")])
screen <- vcmoe_gene_screen(fit, X, cluster = dat$donor[fit$rows_used],
                            grids = 2:11, B = 999L, seed = 2)
screen
screen$genes[, c("gene", "statistic", "p_value", "q_value", "argmax_component", "effect_per_sd", "status")]

