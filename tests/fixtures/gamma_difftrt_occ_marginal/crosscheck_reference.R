#!/usr/bin/env Rscript
# Reference values for psyrat_gamma_difftrt_occ_marginal.m (method B), and the
# accuracy evidence for method A (generate_reference.py).
#
# WHAT THIS COMPUTES
#   1. log m(S) for every case of reference_cases.json whose LKJ shape makes
#      NOCC - 2*lkj a nonnegative integer (all cases with lkj = 1), by ADAPTIVE
#      quadrature (stats::integrate, QUADPACK) in two dimensions, with the
#      correlation integrated in closed form through modified Bessel functions
#      of the second kind (base::besselK). This includes the nearly singular
#      cases that method A cannot resolve.
#   2. A direct numerical check of that closed form.
#   3. One case with lkj = 2 (no closed form) by three nested adaptive
#      integrations taken straight from the definition, as a check of method A
#      where method B does not apply.
#   4. Moments of the normalized priors, used by the importance-weighting test.
#
# INDEPENDENCE
#   No code is shared with the MATLAB file or with generate_reference.py. The
#   mathematics shared with the MATLAB file is the identity in item 2, which is
#   verified here numerically and is not used by method A at all.
#
# THE CLOSED FORM (derivation in the header of the MATLAB file)
#   With t_k = sqrt(S_kk)/s_k, A = t1^2 + t2^2, B = r*t1*t2, rho = tanh(z) and
#   m = NOCC - 2*lkj,
#     integral (1-rho^2)^(lkj-1-NOCC/2) exp(-trace(Sigma^-1 S)/2) d rho
#       = exp(-A/4) * integral cosh(z)^m exp(-c*cosh(2*(z - z0))) dz,
#     c = sqrt(A^2 - 4 B^2)/4,   cosh(2*z0) = A/(4c),
#   and for integer m >= 0
#     integral cosh(z)^m exp(-c*cosh(2*(z - z0))) dz
#       = 2^(-m) * sum_j choose(m, j) cosh((m - 2j) z0) K_{|m-2j|/2}(c).
#   For m = 0 this is K_0(c); for m = 1 it is cosh(z0) K_{1/2}(c).
#
# USAGE
#   python3 generate_reference.py --inputs-only   # first: reference_inputs.json
#   Rscript crosscheck_reference.R                # writes reference_method_b.json
# Requires R (>= 4.0) with jsonlite. Deterministic: no random numbers.

suppressPackageStartupMessages(library(jsonlite))

args <- commandArgs(trailingOnly = FALSE)
file_arg <- sub("^--file=", "", args[grepl("^--file=", args)])
here <- if (length(file_arg) == 1) dirname(normalizePath(file_arg)) else getwd()
spec <- fromJSON(file.path(here, "reference_cases.json"), simplifyVector = FALSE)

T_HI <- 14      # lower limit of s_k is sqrt(S_kk)/T_HI
TAIL_HI <- 3    # upper limit of s_k is TAIL_HI*tail_scale ...
HN_HI <- 12     # ... or HN_HI*scale for a half-normal core
REL_TOL <- 1e-10

log_core <- function(s, family, scale) {
  if (family == "halfnormal") return(-0.5 * (s / scale)^2)
  if (family == "halft3") return(-2 * log1p((s / scale)^2 / 3))
  stop("unknown family ", family)
}

# Sum of adaptive integrals over consecutive panels. Panels keep QUADPACK from
# missing a narrow feature inside a long interval.
panel_integrate <- function(f, breaks, rel.tol = REL_TOL, abs.tol = 0) {
  total <- 0
  for (i in seq_len(length(breaks) - 1)) {
    if (breaks[i + 1] <= breaks[i]) next
    res <- integrate(f, breaks[i], breaks[i + 1], rel.tol = rel.tol, abs.tol = abs.tol,
                     subdivisions = 2000L, stop.on.error = FALSE)
    total <- total + res$value
  }
  total
}

sd_upper <- function(family, scale, tail, k_tail, k_hn) {
  up <- k_tail * tail
  if (family == "halfnormal") up <- min(up, k_hn * scale)
  up
}

# Moments of the normalized prior of one SD: integral of g(s)*core(s)*exp(-(s/tail)^4).
sd_integral <- function(g, family, scale, tail) {
  up <- sd_upper(family, scale, tail, 4, 40)
  f <- function(s) g(s) * exp(log_core(s, family, scale) - (s / tail)^4)
  panel_integrate(f, seq(0, up, length.out = 81), rel.tol = 1e-13)
}
log_norm_sd <- function(family, scale, tail) log(sd_integral(function(s) 1, family, scale, tail))
log_norm_lkj <- function(eta) 0.5 * log(pi) + lgamma(eta) - lgamma(eta + 0.5)

# Closed form of the correlation integral, times exp(+A/4 + c) (scaled).
corr_integral_scaled <- function(cc, z0, m) {
  total <- 0
  for (j in 0:m) {
    k <- m - 2 * j
    total <- total + choose(m, j) * cosh(k * z0) * besselK(cc, abs(k) / 2, expon.scaled = TRUE)
  }
  total / 2^m
}

# S as three doubles and 1 - r^2 computed exactly from those doubles, both taken
# from reference_inputs.json (written by generate_reference.py --inputs-only),
# so that every implementation starts from identical numbers.
inputs <- fromJSON(file.path(here, "reference_inputs.json"), simplifyVector = FALSE)
build_S <- function(case) {
  z <- inputs[[case$id]]
  list(S11 = z$S11, S22 = z$S22, S12 = z$S12, r = z$S12 / sqrt(z$S11 * z$S22),
       omr2 = z$one_minus_r2)
}

# log m(S) by two nested adaptive integrations over (sigma, delta), where
# log t1 = sigma + delta/2 and log t2 = sigma - delta/2 (unit Jacobian). The
# ridge of a nearly singular S lies on delta = 0 and has width sqrt(1 - r^2),
# so the outer integral is broken at 0 and at geometrically spaced points.
logm_method_b <- function(case, core, tail, eta) {
  n <- case$nocc
  m <- n - 2 * eta
  stopifnot(m >= 0, abs(m - round(m)) < 1e-12)
  m <- as.integer(round(m))
  S <- build_S(case)
  a1 <- sqrt(S$S11); a2 <- sqrt(S$S22)
  w <- sqrt(S$omr2)
  # upper limit of the SDs for THIS core only (method A uses one box per set)
  s_hi <- sd_upper(core$family, core$scale, tail, TAIL_HI, HN_HI)
  lo1 <- log(a1 / s_hi); lo2 <- log(a2 / s_hi); hi <- log(T_HI)
  if (lo1 >= hi || lo2 >= hi) stop("empty box")

  log_integrand <- function(sigma, delta) {
    x1 <- sigma + delta / 2; x2 <- sigma - delta / 2
    t1 <- exp(x1); t2 <- exp(x2)
    s1 <- a1 / t1; s2 <- a2 / t2
    A <- t1^2 + t2^2
    # A^2 - 4 B^2 = (t1^2 - t2^2)^2 + 4 (1 - r^2) t1^2 t2^2, no cancellation
    cc <- sqrt((t1^2 - t2^2)^2 + 4 * S$omr2 * t1^2 * t2^2) / 4
    z0 <- 0.5 * acosh(pmax(A / (4 * cc), 1))
    log_core(s1, core$family, core$scale) - (s1 / tail)^4 +
      log_core(s2, core$family, core$scale) - (s2 / tail)^4 +
      (n - 1) * (x1 + x2) - A / 4 - cc + log(corr_integral_scaled(cc, z0, m))
  }
  # scale: largest log integrand on a coarse grid, so that tolerances are relative
  dg <- c(-rev(w * 10^seq(-1, 3, by = 0.5)), 0, w * 10^seq(-1, 3, by = 0.5))
  dg <- sort(unique(c(dg[abs(dg) < 12], seq(lo1 - hi, hi - lo2, length.out = 121))))
  top <- -Inf
  for (d in dg) {
    slo <- max(lo1 - d / 2, lo2 + d / 2); shi <- hi - abs(d) / 2
    if (shi <= slo) next
    top <- max(top, max(log_integrand(seq(slo, shi, length.out = 201), d)))
  }
  inner <- function(delta) {
    sapply(delta, function(d) {
      slo <- max(lo1 - d / 2, lo2 + d / 2); shi <- hi - abs(d) / 2
      if (shi <= slo) return(0)
      br <- seq(slo, shi, length.out = max(2L, ceiling((shi - slo) / 0.5) + 1L))
      panel_integrate(function(s) exp(log_integrand(s, d) - top), br, abs.tol = 1e-15)
    })
  }
  dmin <- lo1 - hi; dmax <- hi - lo2
  geo <- w * 10^seq(floor(log10(1e-3)), 4, by = 1)   # w*1e-3 ... w*1e4
  geo <- geo[geo < 1]
  br <- sort(unique(c(dmin, dmax, 0, -geo, geo, seq(-ceiling(-dmin), ceiling(dmax), by = 0.5))))
  br <- br[br >= dmin & br <= dmax]
  total <- panel_integrate(inner, br, abs.tol = 1e-15)
  (1 - n) * log(a1 * a2) + top + log(total) -
    2 * log_norm_sd(core$family, core$scale, tail) - log_norm_lkj(eta)
}

# log m(S) straight from the definition by three nested adaptive integrations
# over (log s1, log s2, atanh rho). Slow; used for one case without closed form.
logm_three_level <- function(case, core, tail, eta, rel.tol = 1e-8) {
  n <- case$nocc
  S <- build_S(case)
  a1 <- sqrt(S$S11); a2 <- sqrt(S$S22); r <- S$r
  s_hi <- sd_upper(core$family, core$scale, tail, TAIL_HI, HN_HI)
  lik_z <- function(z, s1, s2) {
    # (1-rho^2)^(eta-1-n/2) d rho = cosh(z)^(n-2 eta) dz;  trace(Sigma^-1 S)/2 below
    rho <- tanh(z)
    q <- (S$S11 / s1^2 - 2 * rho * S$S12 / (s1 * s2) + S$S22 / s2^2) * cosh(z)^2 / 2
    exp((n - 2 * eta) * log(cosh(z)) - q)
  }
  f2 <- function(x2, x1) {
    sapply(x2, function(xx2) {
      s1 <- exp(x1); s2 <- exp(xx2)
      inner <- panel_integrate(function(z) lik_z(z, s1, s2), seq(-10, 10, by = 2),
                               rel.tol = rel.tol, abs.tol = 1e-300)
      inner * exp(log_core(s2, core$family, core$scale) - (s2 / tail)^4 + (1 - n) * xx2)
    })
  }
  f1 <- function(x1) {
    sapply(x1, function(xx1) {
      s1 <- exp(xx1)
      br <- seq(log(a2 / T_HI), log(s_hi), length.out = 9)
      mid <- panel_integrate(function(x2) f2(x2, xx1), br, rel.tol = rel.tol, abs.tol = 1e-300)
      mid * exp(log_core(s1, core$family, core$scale) - (s1 / tail)^4 + (1 - n) * xx1)
    })
  }
  br <- seq(log(a1 / T_HI), log(s_hi), length.out = 9)
  total <- panel_integrate(f1, br, rel.tol = rel.tol, abs.tol = 1e-300)
  log(total) - 2 * log_norm_sd(core$family, core$scale, tail) - log_norm_lkj(eta)
}

out <- list(method = "B: nested adaptive quadrature (stats::integrate) with the Bessel closed form of the correlation integral",
            settings = list(t_hi = T_HI, tail_hi = TAIL_HI, hn_hi = HN_HI, rel_tol = REL_TOL),
            software = list(R = R.version.string, jsonlite = as.character(packageVersion("jsonlite"))))

# ---- item 2: the closed form against direct adaptive integration ------------
check <- list()
worst <- 0
for (m in 0:3) for (cc in c(1e-6, 1e-3, 0.05, 0.7, 4, 30)) for (z0 in c(0, 0.4, 2.5, 6)) {
  half <- acosh(1 + 60 / cc) / 2 + 1
  direct <- panel_integrate(function(z) cosh(z)^m * exp(-cc * (cosh(2 * (z - z0)) - 1)),
                            seq(z0 - half, z0 + half, length.out = 41), rel.tol = 1e-12)
  closed <- corr_integral_scaled(cc, z0, m)
  rel <- abs(direct / closed - 1)
  worst <- max(worst, rel)
  check[[length(check) + 1]] <- list(m = m, c = cc, z0 = z0, direct_scaled = direct,
                                     closed_scaled = closed, rel_diff = rel)
}
cat(sprintf("closed form of the correlation integral: largest relative difference %.2e\n", worst))
out$closed_form_check <- list(largest_relative_difference = worst, rows = check)

# ---- item 1: log m for every case with a closed form ------------------------
cases <- list()
for (case in spec$cases) {
  ps <- spec$prior_sets[[case$prior_set]]
  eta <- ps$lkj; tail <- ps$tail_scale
  m <- case$nocc - 2 * eta
  if (m < 0 || abs(m - round(m)) > 1e-12) next
  S <- build_S(case)
  vals <- sapply(ps$cores, function(core) logm_method_b(case, core, tail, eta))
  cases[[case$id]] <- list(S11 = S$S11, S22 = S$S22, S12 = S$S12, one_minus_r2 = S$omr2,
                           nocc = case$nocc, lkj = eta, tail_scale = tail,
                           family = sapply(ps$cores, function(z) z$family),
                           scale = sapply(ps$cores, function(z) z$scale),
                           logm = vals)
  cat(sprintf("%-22s %s\n", case$id, paste(sprintf("%.10f", vals), collapse = " ")))
}
out$cases <- cases

# ---- item 3: one case without closed form, from the definition --------------
three <- list()
for (cid in c("n2_typical_lkj2")) {
  case <- Filter(function(z) z$id == cid, spec$cases)[[1]]
  ps <- spec$prior_sets[[case$prior_set]]
  for (k in c(1, 3)) {            # fitted half-normal(0.15) and half-t(3, 0.35)
    core <- ps$cores[[k]]
    v <- logm_three_level(case, core, ps$tail_scale, ps$lkj)
    three[[length(three) + 1]] <- list(case = cid, family = core$family, scale = core$scale, logm = v)
    cat(sprintf("three-level %-18s %-10s %.2f  %.12f\n", cid, core$family, core$scale, v))
  }
}
out$three_level <- list(rel_tol = 1e-8, rows = three)

# ---- item 4: prior moments for the importance-weighting test ----------------
mom <- list()
for (set_name in names(spec$prior_sets)) {
  ps <- spec$prior_sets[[set_name]]
  rows <- list()
  for (core in ps$cores) {
    z <- sd_integral(function(s) 1, core$family, core$scale, ps$tail_scale)
    rows[[length(rows) + 1]] <- list(
      family = core$family, scale = core$scale,
      log_norm_sd = log(z),
      mean_s = sd_integral(function(s) s, core$family, core$scale, ps$tail_scale) / z,
      mean_s2 = sd_integral(function(s) s^2, core$family, core$scale, ps$tail_scale) / z,
      mean_s2_over_1_plus_s2 = sd_integral(function(s) s^2 / (1 + s^2), core$family, core$scale, ps$tail_scale) / z)
  }
  mom[[set_name]] <- list(tail_scale = ps$tail_scale, lkj = ps$lkj,
                          mean_rho2 = 1 / (2 * ps$lkj + 1),
                          log_norm_lkj = log_norm_lkj(ps$lkj), cores = rows)
}
out$prior_moments <- mom

out$session <- capture.output(print(sessionInfo()))
writeLines(toJSON(out, digits = NA, auto_unbox = TRUE, pretty = 1),
           file.path(here, "reference_method_b.json"))
cat("wrote reference_method_b.json\n")
