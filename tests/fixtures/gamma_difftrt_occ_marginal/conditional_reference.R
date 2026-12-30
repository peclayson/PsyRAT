#!/usr/bin/env Rscript
# Reference values for the CONDITIONAL REDRAW of
# psyrat_gamma_difftrt_occ_marginal.m (method B extended to the conditional
# distribution of theta = (s1, s2, rho) given S).
#
# WHAT THIS COMPUTES
#   1. "quantile map": for fixed S, a prior and fixed uniforms (u1, u2, u3), the
#      point (log s1, log s2, atanh rho) that the sequential inverse-CDF
#      transform assigns to them in the coordinates the MATLAB function
#      documents:
#        delta = log(t1/t2),  sigma = (log t1 + log t2)/2,  t_k = sqrt(S_kk)/s_k,
#        u1 = F(delta),  u2 = F(sigma | delta),  u3 = F(z | sigma, delta),
#        z = atanh(rho),
#      each F the exact conditional distribution function, increasing in its
#      argument. These are exact quantiles, with no Monte Carlo error, so the
#      MATLAB redraw at the same uniforms can be compared with them directly.
#   2. "detail": for one nearly singular S (method A cannot resolve it), the
#      same summary of the conditional distribution that generate_reference.py
#      writes for its detail cases: distribution functions of s1, s2 and rho at
#      fixed points, E[s1*s2*rho], and two joint probabilities.
#   3. Checks of this script against method A on a case both can compute, and
#      of its numerical correlation integral against the Bessel closed form.
#
# HOW
#   Nested adaptive quadrature (stats::integrate) over (sigma, delta) and root
#   finding (stats::uniroot) for the quantiles. The correlation integral is the
#   Bessel closed form where one exists (nocc - 2*lkj a nonnegative integer).
#   Where none exists (lkj = 2), and for integrals over part of the correlation
#   range, it is a composite Gauss-Legendre rule (12 panels of 24 nodes on the
#   range where the integrand exceeds exp(-60) of its peak), checked below
#   against the closed form. No code is shared with the MATLAB file, with
#   prototype_quadrature.py or with generate_reference.py.
#
# USAGE
#   Rscript conditional_reference.R                 # every task, in sequence (slow)
#   Rscript conditional_reference.R <task> [...]    # named tasks only
#   Rscript conditional_reference.R --list          # names of the tasks
#   Each task writes conditional_parts/<task>.json; assemble_reference.py
#   merges them into reference.json. Tasks are independent and may be run in
#   parallel processes.
# Requires R (>= 4.0) with jsonlite. Deterministic: no random numbers.

suppressPackageStartupMessages(library(jsonlite))
args <- commandArgs(trailingOnly = FALSE)
file_arg <- sub("^--file=", "", args[grepl("^--file=", args)])
here <- if (length(file_arg) == 1) dirname(normalizePath(file_arg)) else getwd()
targs <- commandArgs(trailingOnly = TRUE)
spec <- fromJSON(file.path(here, "reference_cases.json"), simplifyVector = FALSE)
inputs <- fromJSON(file.path(here, "reference_inputs.json"), simplifyVector = FALSE)

T_HI <- 14; TAIL_HI <- 3; HN_HI <- 12
REL_TOL <- 1e-9

log_core <- function(s, family, scale) {
  if (family == "halfnormal") return(-0.5 * (s / scale)^2)
  if (family == "halft3") return(-2 * log1p((s / scale)^2 / 3))
  stop("unknown family ", family)
}
logcosh <- function(z) abs(z) + log1p(exp(-2 * abs(z))) - log(2)
panel_integrate <- function(f, breaks, rel.tol = REL_TOL, abs.tol = 1e-14) {
  total <- 0
  for (i in seq_len(length(breaks) - 1)) {
    if (breaks[i + 1] <= breaks[i]) next
    total <- total + integrate(f, breaks[i], breaks[i + 1], rel.tol = rel.tol, abs.tol = abs.tol,
                               subdivisions = 2000L, stop.on.error = FALSE)$value
  }
  total
}
# Gauss-Legendre nodes and weights on [-1, 1] (Golub-Welsch).
gauss_legendre <- function(n) {
  i <- 1:(n - 1); b <- i / sqrt(4 * i^2 - 1)
  J <- matrix(0, n, n); J[cbind(i, i + 1)] <- b; J[cbind(i + 1, i)] <- b
  e <- eigen(J, symmetric = TRUE)
  o <- order(e$values)
  list(x = e$values[o], w = 2 * e$vectors[1, o]^2)
}
GL <- gauss_legendre(24)

# Closed form of the correlation integral (integer m >= 0), times exp(+c).
corr_closed_scaled <- function(cc, z0, m) {
  total <- 0
  for (j in 0:m) {
    k <- m - 2 * j
    total <- total + choose(m, j) * cosh(k * z0) * besselK(cc, abs(k) / 2, expon.scaled = TRUE)
  }
  total / 2^m
}
# Numerical correlation integral, any m, over z in (-Inf, zc]:
#   integral w(z) (cosh z / cosh z0)^m exp(-c (cosh(2 (z - z0)) - 1)) dz,
# w = 1 or tanh(z). Vectorized over cc (z0 a scalar or of the same length).
corr_num <- function(cc, z0, m, zc = Inf, rho_weight = FALSE) {
  W <- acosh(1 + (60 + 20 * abs(m)) / cc) / 2
  lo <- z0 - W
  hi <- pmin(z0 + W, zc)
  out <- numeric(length(cc))
  npan <- 12
  for (p in 1:npan) {
    a <- lo + (hi - lo) * (p - 1) / npan
    b <- lo + (hi - lo) * p / npan
    z <- outer((a + b) / 2, rep(1, length(GL$x))) + outer((b - a) / 2, GL$x)
    f <- exp(m * (logcosh(z) - logcosh(z0)) - cc * (cosh(2 * (z - z0)) - 1))
    if (rho_weight) f <- f * tanh(z)
    out <- out + (b - a) / 2 * as.vector(f %*% GL$w)
  }
  out[hi <= lo] <- 0
  out
}

# Everything that depends on the case and the prior, as closures.
setup <- function(case, core, tail, eta) {
  n <- case$nocc
  m <- n - 2 * eta
  closed <- (m >= 0) && abs(m - round(m)) < 1e-12
  z <- inputs[[case$id]]
  a1 <- sqrt(z$S11); a2 <- sqrt(z$S22)
  omr2 <- z$one_minus_r2
  r <- z$S12 / (a1 * a2)
  up <- TAIL_HI * tail
  if (core$family == "halfnormal") up <- min(up, HN_HI * core$scale)
  lo1 <- log(a1 / up); lo2 <- log(a2 / up); hi <- log(T_HI)
  geom <- function(sigma, delta) {
    t1 <- exp(sigma + delta / 2); t2 <- exp(sigma - delta / 2)
    A <- t1^2 + t2^2
    cc <- sqrt((t1^2 - t2^2)^2 + 4 * omr2 * t1^2 * t2^2) / 4
    # z0 = atanh(2 r t1 t2 / A)/2, written without cancellation
    z0 <- sign(r) * 0.25 * log((cosh(delta) + abs(r)) /
                               (2 * sinh(delta / 2)^2 + omr2 / (1 + abs(r))))
    list(t1 = t1, t2 = t2, A = A, cc = cc, z0 = z0, s1 = a1 / t1, s2 = a2 / t2)
  }
  # log of prior * Jacobian * exp(-A/4 - c), WITHOUT the correlation integral
  log_outer <- function(sigma, delta) {
    g <- geom(sigma, delta)
    log_core(g$s1, core$family, core$scale) - (g$s1 / tail)^4 +
      log_core(g$s2, core$family, core$scale) - (g$s2 / tail)^4 +
      (n - 1) * 2 * sigma - g$A / 4 - g$cc
  }
  # log of the scaled correlation integral (the factor exp(-c) is in log_outer)
  log_corr <- function(sigma, delta) {
    g <- geom(sigma, delta)
    if (closed) log(corr_closed_scaled(g$cc, g$z0, as.integer(round(m))))
    else m * logcosh(g$z0) + log(corr_num(g$cc, g$z0, m))
  }
  sig_range <- function(d) c(max(lo1 - d / 2, lo2 + d / 2), hi - abs(d) / 2)
  w <- sqrt(omr2)
  dmin <- lo1 - hi; dmax <- hi - lo2
  geo <- w * 10^seq(-3, 4, by = 1); geo <- geo[geo < 1]
  br <- sort(unique(c(dmin, dmax, 0, -geo, geo, seq(-ceiling(-dmin), ceiling(dmax), by = 0.5))))
  br <- br[br >= dmin & br <= dmax]
  # scale: largest log integrand on a coarse grid
  dg <- sort(unique(c(-geo, 0, geo, seq(dmin, dmax, length.out = 121))))
  top <- -Inf
  for (d in dg) {
    rg <- sig_range(d)
    if (rg[2] <= rg[1]) next
    sg <- seq(rg[1], rg[2], length.out = 201)
    top <- max(top, max(log_outer(sg, d) + log_corr(sg, d)))
  }
  list(n = n, m = m, a1 = a1, a2 = a2, r = r, geom = geom, log_outer = log_outer,
       log_corr = log_corr, sig_range = sig_range, breaks = br, top = top)
}

# integral over sigma at fixed delta of exp(log_outer + log_corr - top) * extra,
# with an optional lower limit on sigma
slice <- function(su, d, extra = NULL, sig_lower = -Inf) {
  rg <- su$sig_range(d)
  rg[1] <- max(rg[1], sig_lower)
  if (rg[2] <= rg[1]) return(0)
  br <- seq(rg[1], rg[2], length.out = max(2L, ceiling((rg[2] - rg[1]) / 0.5) + 1L))
  f <- function(s) {
    v <- exp(su$log_outer(s, d) + su$log_corr(s, d) - su$top)
    if (!is.null(extra)) v <- v * extra(s, d)
    v
  }
  panel_integrate(f, br)
}
# double integral; lower(d) gives the lower limit of sigma at delta = d
double_integral <- function(su, extra = NULL, lower = function(d) -Inf, more_breaks = numeric(0),
                            rel.tol = REL_TOL) {
  br <- sort(unique(c(su$breaks, more_breaks[more_breaks > min(su$breaks) & more_breaks < max(su$breaks)])))
  panel_integrate(function(dv) sapply(dv, function(d) slice(su, d, extra, lower(d))), br, rel.tol = rel.tol)
}

# ---- quantile map ----------------------------------------------------------
quantile_map <- function(case, core, tail, eta, U) {
  su <- setup(case, core, tail, eta)
  g <- function(dv) sapply(dv, function(d) slice(su, d))
  br <- su$breaks
  pm <- sapply(seq_len(length(br) - 1), function(k)
    integrate(g, br[k], br[k + 1], rel.tol = REL_TOL, abs.tol = 1e-14, subdivisions = 2000L,
              stop.on.error = FALSE)$value)
  cum <- c(0, cumsum(pm)); tot <- cum[length(cum)]
  out <- matrix(NA_real_, nrow(U), 3)
  check <- numeric(nrow(U))
  for (i in seq_len(nrow(U))) {
    # delta
    target <- U[i, 1] * tot
    k <- min(max(findInterval(target, cum), 1), length(pm))
    fd <- function(d) cum[k] + integrate(g, br[k], d, rel.tol = REL_TOL, abs.tol = 1e-15,
                                         subdivisions = 2000L, stop.on.error = FALSE)$value - target
    dstar <- uniroot(fd, c(br[k], br[k + 1]), tol = 1e-13, maxiter = 200)$root
    check[i] <- abs(fd(dstar)) / tot
    # sigma given delta
    rg <- su$sig_range(dstar)
    bs <- seq(rg[1], rg[2], length.out = max(2L, ceiling((rg[2] - rg[1]) / 0.25) + 1L))
    lt <- su$log_outer(seq(rg[1], rg[2], length.out = 401), dstar) +
      su$log_corr(seq(rg[1], rg[2], length.out = 401), dstar)
    tp <- max(lt)
    h <- function(s) exp(su$log_outer(s, dstar) + su$log_corr(s, dstar) - tp)
    ps <- sapply(seq_len(length(bs) - 1), function(j)
      integrate(h, bs[j], bs[j + 1], rel.tol = 1e-11, abs.tol = 1e-16, stop.on.error = FALSE)$value)
    cs <- c(0, cumsum(ps)); ts <- cs[length(cs)]
    tg <- U[i, 2] * ts
    j <- min(max(findInterval(tg, cs), 1), length(ps))
    fs <- function(s) cs[j] + integrate(h, bs[j], s, rel.tol = 1e-11, abs.tol = 1e-16,
                                        stop.on.error = FALSE)$value - tg
    sstar <- uniroot(fs, c(bs[j], bs[j + 1]), tol = 1e-13, maxiter = 200)$root
    # z given both
    gm <- su$geom(sstar, dstar)
    W <- acosh(1 + (60 + 20 * abs(su$m)) / gm$cc) / 2
    bz <- seq(gm$z0 - W, gm$z0 + W, length.out = 25)
    kz <- function(zz) exp(su$m * (logcosh(zz) - logcosh(gm$z0)) - gm$cc * (cosh(2 * (zz - gm$z0)) - 1))
    pz <- sapply(seq_len(length(bz) - 1), function(q)
      integrate(kz, bz[q], bz[q + 1], rel.tol = 1e-11, abs.tol = 1e-16, stop.on.error = FALSE)$value)
    cz <- c(0, cumsum(pz)); tz <- cz[length(cz)]
    tgz <- U[i, 3] * tz
    q <- min(max(findInterval(tgz, cz), 1), length(pz))
    fz <- function(zz) cz[q] + integrate(kz, bz[q], zz, rel.tol = 1e-11, abs.tol = 1e-16,
                                         stop.on.error = FALSE)$value - tgz
    zstar <- uniroot(fz, c(bz[q], bz[q + 1]), tol = 1e-13, maxiter = 200)$root
    out[i, ] <- c(log(su$a1) - (sstar + dstar / 2), log(su$a2) - (sstar - dstar / 2), zstar)
  }
  list(values = out, max_residual_delta_cdf = max(check))
}

# ---- conditional summary at fixed points ("detail") --------------------------
detail <- function(case, core, tail, eta, pts, rel.tol = 1e-8) {
  su <- setup(case, core, tail, eta)
  stopifnot(su$m == 0)       # the partial correlation integrals below are written for m = 0
  low1 <- function(a) function(d) log(su$a1 / a) - d / 2     # s1 <= a
  low2 <- function(b) function(d) log(su$a2 / b) + d / 2     # s2 <= b
  both <- function(a, b) function(d) max(log(su$a1 / a) - d / 2, log(su$a2 / b) + d / 2)
  kink <- function(a, b) log(su$a1 / a) - log(su$a2 / b)
  # share of the correlation integral below z = zc, and its rho-weighted mean
  share <- function(zc) function(s, d) {
    g <- su$geom(s, d); corr_num(g$cc, g$z0, 0, zc) / corr_num(g$cc, g$z0, 0)
  }
  rho_mean <- function(s, d) {
    g <- su$geom(s, d)
    g$s1 * g$s2 * corr_num(g$cc, g$z0, 0, rho_weight = TRUE) / corr_num(g$cc, g$z0, 0)
  }
  tot <- double_integral(su, rel.tol = rel.tol)
  list(
    s1_points = pts$s1, s2_points = pts$s2, rho_points = pts$rho,
    s1_cdf = sapply(pts$s1, function(a) double_integral(su, lower = low1(a), rel.tol = rel.tol) / tot),
    s2_cdf = sapply(pts$s2, function(b) double_integral(su, lower = low2(b), rel.tol = rel.tol) / tot),
    rho_cdf = sapply(pts$rho, function(cv) double_integral(su, extra = share(atanh(cv)), rel.tol = rel.tol) / tot),
    mean_s1_s2_rho = double_integral(su, extra = rho_mean, rel.tol = rel.tol) / tot,
    cross_a = pts$a, cross_b = pts$b, cross_c = pts$c,
    p_s1_le_a_and_s2_le_b = double_integral(su, lower = both(pts$a, pts$b),
                                            more_breaks = kink(pts$a, pts$b), rel.tol = rel.tol) / tot,
    p_s2_le_b_and_rho_le_c = double_integral(su, extra = share(atanh(pts$c)), lower = low2(pts$b),
                                             rel.tol = rel.tol) / tot)
}

# ---- tasks ---------------------------------------------------------------
case_by_id <- function(id) Filter(function(z) z$id == id, spec$cases)[[1]]
core_of <- function(case, k) spec$prior_sets[[case$prior_set]]$cores[[k]]
read_uniforms <- function(rows) {
  con <- file(file.path(here, "uniforms.bin"), "rb")
  x <- readBin(con, "numeric", n = 60000, size = 4, endian = "little"); close(con)
  matrix(x, 20000, 3)[rows, , drop = FALSE]
}
# Uniforms of the quantile-map test: the first eight stored rows, then four rows
# placed to reach the tails of the first two coordinates. The third coordinate
# stays inside (0.1, 0.9) in the designed rows so that atanh(rho) remains
# representable from a double-precision rho when S is nearly singular.
U_MAP <- rbind(read_uniforms(1:8),
               c(0.01, 0.5, 0.5), c(0.99, 0.5, 0.5), c(0.5, 0.01, 0.9), c(0.5, 0.99, 0.1))

map_task <- function(id, priors, rows = seq_len(nrow(U_MAP))) { force(id); force(priors); force(rows); function() {
  case <- case_by_id(id); ps <- spec$prior_sets[[case$prior_set]]
  res <- list()
  for (k in priors) {
    core <- core_of(case, k)
    qm <- quantile_map(case, core, ps$tail_scale, ps$lkj, U_MAP[rows, , drop = FALSE])
    res[[length(res) + 1]] <- list(prior = k, family = core$family, scale = core$scale,
                                   log_s1 = qm$values[, 1], log_s2 = qm$values[, 2],
                                   atanh_rho = qm$values[, 3],
                                   max_residual_delta_cdf = qm$max_residual_delta_cdf)
    cat(sprintf("map %-20s prior %d done\n", id, k))
  }
  list(kind = "quantile_map", case = id, uniforms = U_MAP[rows, , drop = FALSE], priors = res)
} }
NS_POINTS <- list(s1 = c(0.05, 0.08, 0.12, 0.18, 0.30), s2 = c(0.05, 0.08, 0.12, 0.18, 0.30),
                  rho = c(-0.5, 0.3, 0.8, 0.97, 0.999), a = 0.12, b = 0.12, c = 0.8)
detail_task <- function(id, k) { force(id); force(k); function() {
  case <- case_by_id(id); ps <- spec$prior_sets[[case$prior_set]]
  core <- core_of(case, k)
  d <- detail(case, core, ps$tail_scale, ps$lkj, NS_POINTS)
  cat(sprintf("detail %-20s prior %d done\n", id, k))
  list(kind = "detail", case = id, prior = k, family = core$family, scale = core$scale, values = d)
} }
# Check of this script against method A on a case both compute.
check_task <- function() {
  A <- fromJSON(file.path(here, "reference_method_a.json"), simplifyVector = FALSE)
  case <- case_by_id("n2_typical"); ps <- spec$prior_sets[[case$prior_set]]
  worst <- 0
  for (k in c(1, 2, 7)) {
    a <- A$cases$n2_typical$priors[[k]]
    pts <- list(s1 = unlist(a$s1_points), s2 = unlist(a$s2_points), rho = unlist(a$rho_points),
                a = a$cross_a, b = a$cross_b, c = a$cross_c)
    d <- detail(case, core_of(case, k), ps$tail_scale, ps$lkj, pts)
    worst <- max(worst, abs(d$s1_cdf - unlist(a$s1_cdf)), abs(d$s2_cdf - unlist(a$s2_cdf)),
                 abs(d$rho_cdf - unlist(a$rho_cdf)), abs(d$mean_s1_s2_rho - a$mean_s1_s2_rho),
                 abs(d$p_s1_le_a_and_s2_le_b - a$p_s1_le_a_and_s2_le_b),
                 abs(d$p_s2_le_b_and_rho_le_c - a$p_s2_le_b_and_rho_le_c))
    cat(sprintf("check against method A, prior %d: largest difference so far %.2e\n", k, worst))
  }
  # numerical correlation integral against the closed form
  wc <- 0
  for (m in 0:1) for (cc in c(1e-8, 1e-6, 1e-3, 0.05, 0.7, 4, 30)) for (z0 in c(0, 0.4, -2.5, 6)) {
    num <- corr_num(cc, z0, m) * cosh(z0)^m
    wc <- max(wc, abs(num / corr_closed_scaled(cc, z0, m) - 1))
  }
  cat(sprintf("numerical correlation integral against the closed form: %.2e\n", wc))
  list(kind = "check", detail_vs_method_a_max_abs_difference = worst,
       corr_num_vs_closed_form_max_relative_difference = wc)
}

TASKS <- list(
  check = check_task,
  map_n2_typical = map_task("n2_typical", 1:7),
  map_n2_near_singular_8 = map_task("n2_near_singular_8", 1:7),
  map_n2_near_singular_4 = map_task("n2_near_singular_4", 1:7),
  map_n2_large_r0 = map_task("n2_large_r0", 1:7),
  map_n3_typical = map_task("n3_typical", 1:7),
  map_n2_typical_lkj2 = map_task("n2_typical_lkj2", c(1, 2, 7)))
for (k in 1:7) TASKS[[sprintf("detail_n2_near_singular_4_p%d", k)]] <- detail_task("n2_near_singular_4", k)

if (length(targs) == 1 && targs[1] == "--list") {
  cat(names(TASKS), sep = "\n")
  quit(save = "no")
}
todo <- if (length(targs)) targs else names(TASKS)
dir.create(file.path(here, "conditional_parts"), showWarnings = FALSE)
for (nm in todo) {
  if (is.null(TASKS[[nm]])) stop("unknown task ", nm)
  t0 <- Sys.time()
  res <- TASKS[[nm]]()
  res$software <- R.version.string
  res$seconds <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  writeLines(toJSON(res, digits = NA, auto_unbox = TRUE, pretty = 1),
             file.path(here, "conditional_parts", paste0(nm, ".json")))
  cat(sprintf("wrote conditional_parts/%s.json (%.0f s)\n", nm, res$seconds))
}
