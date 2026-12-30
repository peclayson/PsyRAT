# Reference constants quoted in tests/TestGamma1516Prior.m and
# tests/TestGamma1516Generator.m, and the sizes of the deliberately wrong
# inputs those tests use.
#
#   Rscript tests/fixtures/gamma1516/reference_constants.R
#
# Purpose. The two test classes compare MATLAB helpers with reference values.
# Where a reference value is a number typed into a test, this script is where
# the number came from, computed in R (base R only), apart from the MATLAB
# code. It also holds ports of the sampling algorithms of the helpers, so that
# their logic can be checked against R's own distribution functions on a
# machine without MATLAB. Nothing here reads data, and nothing here is used
# when the MATLAB tests run. Run time: about six minutes (section 14 takes
# over two of them). The output of the run
# of 2026-11-19 (R 4.4.2) is kept beside this file as reference_constants.txt;
# the simulated rows of sections 4 to 6 change a little with the R version's
# random number streams, the quadrature rows do not.
#
# Sections
#   1. SD priors: CDF at the scale, medians
#   2. Distances between the stated prior and deliberately wrong ones
#   3. LKJ: normalizers, determinant CDF of a uniform 4 x 4 correlation matrix
#   4. Ports of the samplers (Gamma, tempered SD, C-vine LKJ) against R
#   5. Reference trial counts: expected proportions and number of scores
#   6. Generator: what the PIT and moment checks detect
#   7. Hand-worked anchor for the effect-to-row mapping
#   8. Resolution of the marginal checks; total variation distances
#   9. Tail counts above the 0.999 quantile
#  10. Joint structure: rank correlations, triangle products, covariance power
#  11. Pooled PIT and moment checks over twenty datasets
#  12. Reference counts by reading
#  13. Moderators with seven significant digits
#  14. False-failure rate of the pooled checks of section 11 (200 replicates)
#  15. Rank correlation of absolute deviations from the median

set.seed(20261119)

ks_stat <- function(x, cdf) {                 # one-sample Kolmogorov-Smirnov statistic
  x <- sort(x); n <- length(x); F <- cdf(x)
  max(max(F - (0:(n - 1)) / n), max((1:n) / n - F))
}
ks_crit <- function(n, alpha) sqrt(log(2 / alpha) / (2 * n))   # 2 * exp(-2 n d^2) = alpha

# ---------------------------------------------------------------------------
# 1. SD priors: density proportional to core(s) * exp(-(s / tail)^4), s > 0
# ---------------------------------------------------------------------------
kern <- function(s, family, scale, tail) {
  core <- if (family == "halft3") exp(-2 * log1p((s / scale)^2 / 3)) else exp(-s^2 / (2 * scale^2))
  core * exp(-(s / tail)^4)
}
integral <- function(upper, family, scale, tail)
  integrate(kern, 0, upper, family = family, scale = scale, tail = tail,
            rel.tol = 1e-13, abs.tol = 0, subdivisions = 5000)$value
cdf_exact <- function(x, family, scale, tail = 1) integral(x, family, scale, tail) / integral(5.3 * tail, family, scale, tail)
prior_median <- function(family, scale, tail = 1)
  uniroot(function(x) cdf_exact(x, family, scale, tail) - 0.5, c(1e-6, 5), tol = 1e-14)$root
configs <- list(c("halft3", 0.35), c("halft3", 0.5), c("halfnormal", 0.15), c("halft3", 0.25),
                c("halft3", 0.30), c("halft3", 0.15), c("halft3", 0.10), c("halfnormal", 0.25))
cat("1. SD priors with tail constant 1: CDF at the scale, and median\n")
for (cfg in configs) {
  s <- as.numeric(cfg[2])
  cat(sprintf("   %-10s scale %.2f   CDF(scale) = %.10f   median = %.10f\n",
              cfg[1], s, cdf_exact(s, cfg[1], s), prior_median(cfg[1], s)))
}
cat(sprintf("   normal: P(N(1.70475, 0.5) <= 2) = %.10f\n", pnorm((2 - 1.70475) / 0.5)))

# The cumulative Simpson table that the MATLAB test builds, here in R, to show
# that the table agrees with adaptive quadrature.
cdf_table <- function(family, scale, tail) {
  upper <- 5.3 * tail; M <- ceiling(upper / (scale / 400)); h <- upper / (2 * M)
  x <- (0:(2 * M)) * h; f <- kern(x, family, scale, tail)
  inc <- h / 3 * (f[seq(1, 2 * M - 1, 2)] + 4 * f[seq(2, 2 * M, 2)] + f[seq(3, 2 * M + 1, 2)])
  cum <- c(0, cumsum(inc))
  fun <- splinefun(x[seq(1, 2 * M + 1, 2)], cum / cum[length(cum)], method = "monoH.FC")
  function(q) ifelse(q >= upper, 1, fun(q))
}
worst <- 0
for (cfg in configs) {
  s <- as.numeric(cfg[2]); F <- cdf_table(cfg[1], s, 1)
  for (q in c(0.5, 1, 2, 4) * s) worst <- max(worst, abs(F(q) - cdf_exact(q, cfg[1], s)))
}
cat(sprintf("   largest difference between the Simpson table and adaptive quadrature: %.1e\n", worst))

# ---------------------------------------------------------------------------
# 2. Distances sup |F_wrong - F_right| (the KS check needs more than 0.0156)
# ---------------------------------------------------------------------------
supdist <- function(Fa, Fb, upper) { x <- seq(0, upper, length.out = 200001); max(abs(Fa(x) - Fb(x))) }
core_cdf <- function(family, scale) if (family == "halft3") function(x) 2 * pt(x / scale, 3) - 1 else function(x) 2 * pnorm(x / scale) - 1
cat("2. Distances between the stated prior and deliberately wrong ones\n")
cat(sprintf("   KS critical value, n = 100000, level 0.001 / 100: %.5f\n", ks_crit(1e5, 1e-5)))
cat(sprintf("   occasion SD, half-normal 0.25 for 0.15: %.4f\n",
            supdist(cdf_table("halfnormal", 0.25, 1), cdf_table("halfnormal", 0.15, 1), 3)))
for (cfg in configs[1:7]) {
  s <- as.numeric(cfg[2])
  cat(sprintf("   quartic factor omitted, %-10s scale %.2f: %.5f\n", cfg[1], s,
              supdist(core_cdf(cfg[1], s), cdf_table(cfg[1], s, 1), 60)))
}
for (s in c(0.35, 0.5, 0.25, 0.3, 0.15, 0.10))
  cat(sprintf("   half-normal core for half-t(3), scale %.2f: %.4f\n", s,
              supdist(cdf_table("halfnormal", s, 1), cdf_table("halft3", s, 1), 5.3)))
cat(sprintf("   half-t(3) core for half-normal, scale 0.15: %.4f\n",
            supdist(cdf_table("halft3", 0.15, 1), cdf_table("halfnormal", 0.15, 1), 5.3)))
cat(sprintf("   person scales exchanged, 0.35 and 0.5: %.4f\n",
            supdist(cdf_table("halft3", 0.35, 1), cdf_table("halft3", 0.5, 1), 5.3)))
u <- seq(0, 1, length.out = 200001); z <- seq(-3, 3, 1e-4)
cat(sprintf("   LKJ(2) for LKJ(1): 2 x 2 correlation %.4f; 4 x 4 correlation %.4f\n",
            max(abs(pbeta(u, 2, 2) - u)), max(abs(pbeta(u, 3, 3) - pbeta(u, 2, 2)))))
cat(sprintf("   normal coefficient, SD 0.25 for 0.5: %.4f\n", max(abs(pnorm(z / 0.5) - pnorm(z / 0.25)))))

# ---------------------------------------------------------------------------
# 3. LKJ
# ---------------------------------------------------------------------------
lkj_log_normalizer <- function(K, eta) sum(sapply(1:(K - 1), function(j) {
  b <- eta + (K - 1 - j) / 2; (K - j) * ((2 * b - 1) * log(2) + lbeta(b, b)) }))
cat("3. LKJ normalizers (volume of the set of correlation matrices at shape 1)\n")
cat(sprintf("   K = 2: %.8f (2); K = 3: %.8f (pi^2 / 2 = %.8f); K = 4: %.8f (32 pi^2 / 27 = %.8f); K = 2, shape 2: %.8f (4/3)\n",
            exp(lkj_log_normalizer(2, 1)), exp(lkj_log_normalizer(3, 1)), pi^2 / 2,
            exp(lkj_log_normalizer(4, 1)), 32 * pi^2 / 27, exp(lkj_log_normalizer(2, 2))))
# det of a uniform 4 x 4 correlation matrix = A * B * C with A ~ Beta(1, 1.5),
# B ~ Beta(1.5, 1), C ~ Beta(2, 0.5) (see localDeterminantCdf in the MATLAB test).
J <- function(k) ifelse(k >= 1, 0, { kk <- pmin(k, 1); (1 - kk)^1.5 - 3 * kk * sqrt(1 - kk) + 3 * kk^1.5 * atan(sqrt((1 - kk) / kk)) })
det_cdf_closed <- function(x) sapply(x, function(xx)
  integrate(function(s) (1 - J(xx / (1 - s^2))) * 1.5 * (1 - s^2), 0, 1, rel.tol = 1e-12, abs.tol = 0, subdivisions = 2000)$value)
det_cdf_midpoint <- function(x, m = 1500) {        # two-dimensional midpoint rule, no closed form
  v <- (seq_len(m) - 0.5) / m; p <- outer(qbeta(v, 2, 0.5), v^(1 / 1.5))
  sapply(x, function(xx) mean(pbeta(pmin(1, xx / p), 1, 1.5)))
}
xs <- c(0.05, 0.1, 0.2, 0.3, 0.5)
cat("   determinant CDF at 0.05, 0.1, 0.2, 0.3, 0.5\n")
cat("     closed form:        ", sprintf("%.10f", det_cdf_closed(xs)), "\n")
cat("     2-D midpoint rule:  ", sprintf("%.6f", det_cdf_midpoint(xs)), "\n")
prod_sim <- rbeta(4e6, 1, 1.5) * rbeta(4e6, 1.5, 1) * rbeta(4e6, 2, 0.5)
cat("     4e6 simulated products:", sprintf("%.4f", sapply(xs, function(x) mean(prod_sim <= x))), "\n")

# ---------------------------------------------------------------------------
# 4. Ports of the samplers
# ---------------------------------------------------------------------------
gamma_unit <- function(shape) {               # Marsaglia and Tsang (2000), as in PsyRATGamma1516Prior.gammaUnit
  g <- numeric(length(shape)); small <- shape < 1
  a <- shape; a[small] <- a[small] + 1
  d <- a - 1 / 3; cc <- 1 / sqrt(9 * d)
  todo <- seq_along(shape)
  while (length(todo) > 0) {
    x <- rnorm(length(todo)); uu <- runif(length(todo))
    v <- (1 + cc[todo] * x)^3
    ok <- v > 0; acc <- rep(FALSE, length(todo))
    acc[ok] <- log(uu[ok]) < 0.5 * x[ok]^2 + d[todo[ok]] - d[todo[ok]] * v[ok] + d[todo[ok]] * log(v[ok])
    g[todo[acc]] <- d[todo[acc]] * v[acc]
    todo <- todo[!acc]
  }
  if (any(small)) g[small] <- g[small] * runif(sum(small))^(1 / shape[small])
  g
}
tempered <- function(n, family, scale, tail) {  # rejection from the core
  out <- numeric(n); todo <- seq_len(n)
  while (length(todo) > 0) {
    m <- length(todo)
    s <- if (family == "halft3") { zz <- matrix(rnorm(4 * m), m, 4); scale * abs(zz[, 1]) / sqrt(rowSums(zz[, 2:4, drop = FALSE]^2) / 3) }
         else scale * abs(rnorm(m))
    acc <- runif(m) < exp(-(s / tail)^4)
    out[todo[acc]] <- s[acc]; todo <- todo[!acc]
  }
  out
}
lkj <- function(n, K, eta) {                   # C-vine in Cholesky form
  L <- array(0, c(n, K, K)); L[, 1, 1] <- 1
  for (i in 2:K) {
    rem <- rep(1, n)
    for (j in 1:(i - 1)) {
      b <- eta + (K - 1 - j) / 2
      g1 <- gamma_unit(rep(b, n)); g2 <- gamma_unit(rep(b, n)); zz <- 2 * g1 / (g1 + g2) - 1
      L[, i, j] <- zz * sqrt(rem); rem <- rem * (1 - zz^2)
    }
    L[, i, i] <- sqrt(rem)
  }
  L
}
n <- 100000
cat("4. Ports of the samplers against R (KS statistics; critical value ", sprintf("%.5f", ks_crit(n, 1e-5)), ")\n", sep = "")
for (a in c(0.05, 0.6, 1, 9, 5000)) cat(sprintf("   Gamma shape %7.2f: %.5f\n", a, ks_stat(gamma_unit(rep(a, n)), function(x) pgamma(x, a))))
for (cfg in configs[c(1, 2, 3, 7)]) { s <- as.numeric(cfg[2])
  cat(sprintf("   tempered %-10s scale %.2f: %.5f\n", cfg[1], s, ks_stat(tempered(n, cfg[1], s, 1), cdf_table(cfg[1], s, 1)))) }
det_fun <- local({ g <- seq(0, 1, length.out = 401)^2; splinefun(g, det_cdf_closed(g), method = "monoH.FC") })
brute <- local({                               # uniform over the cube (-1, 1)^6, keep positive definite
  m <- 600000; r <- matrix(runif(6 * m, -1, 1), m, 6)   # r12 r13 r14 r23 r24 r34
  d2 <- 1 - r[, 1]^2; l32 <- (r[, 4] - r[, 2] * r[, 1]) / sqrt(d2); d3 <- 1 - r[, 2]^2 - l32^2
  l42 <- (r[, 5] - r[, 3] * r[, 1]) / sqrt(d2); l43 <- (r[, 6] - r[, 3] * r[, 2] - l42 * l32) / sqrt(pmax(d3, 1e-300))
  d4 <- 1 - r[, 3]^2 - l42^2 - l43^2; ok <- d3 > 0 & d4 > 0
  list(det = (d2 * d3 * d4)[ok], squares = rowSums(r^2)[ok], fraction = mean(ok)) })
cat(sprintf("   brute force: kept fraction %.4f (volume / 64 = %.4f), %d matrices\n",
            brute$fraction, exp(lkj_log_normalizer(4, 1)) / 64, length(brute$det)))
two_sample <- function(x, y) as.numeric(suppressWarnings(ks.test(x, y)$statistic))
for (eta in c(1, 2)) {
  L <- lkj(n, 4, eta)
  R <- function(a, b) rowSums(matrix(L[, a, ], n, 4) * matrix(L[, b, ], n, 4))
  marg <- c(); squares <- 0
  for (a in 1:3) for (b in (a + 1):4) { r <- R(a, b); squares <- squares + r^2
    marg <- c(marg, ks_stat((r + 1) / 2, function(x) pbeta(x, 2, 2))) }
  det <- (L[, 2, 2] * L[, 3, 3] * L[, 4, 4])^2
  cat(sprintf("   C-vine LKJ(%g), K = 4, against LKJ(1) references: marginals %.4f to %.4f; determinant CDF %.4f; brute force: determinant %.4f, sum of squares %.4f (two-sample critical value %.4f)\n",
              eta, min(marg), max(marg), ks_stat(det, det_fun), two_sample(det, brute$det), two_sample(squares, brute$squares),
              sqrt(log(2 / 1e-5) / 2 * (n + length(brute$det)) / (n * length(brute$det)))))
}

# ---------------------------------------------------------------------------
# 5. Reference trial counts (Draft 7, section 6; aggregates.txt lines 5 and 10)
# ---------------------------------------------------------------------------
refq <- function(uu, e) approx(c(0, .1, .25, .5, .75, .9, 1),
                               if (e == 1) c(6, 21, 31, 49, 71, 88, 133) else c(155, 266, 306, 341, 368, 384, 404), uu)$y
draw_counts <- function(nsub, nocc, e) pmax(1, round(refq(runif(nsub), e) * exp(0.2 * matrix(rnorm(nsub * nocc), nsub, nocc))))
cat("5. Reference counts under the generator's count rule\n")
c1 <- draw_counts(1e7, 1, 1); c2 <- draw_counts(1e7, 1, 2)
cat(sprintf("   P(count <= 49), event 1: %.4f; P(count <= 341), event 2: %.4f; P(count < 21), event 1: %.4f\n",
            mean(c1 < 49.5), mean(c2 < 341.5), mean(c1 < 21)))
total <- replicate(2000, sum(draw_counts(151, 2, 1)) + sum(draw_counts(151, 2, 2)))
cat(sprintf("   scores at the reference size (151 participants, 2 occasions): mean %.0f, SD %.0f\n", mean(total), sd(total)))

# ---------------------------------------------------------------------------
# 6. Generator: what the checks detect (port of the generator, correlations 0,
#    hyperparameters at the medians of the realistic-region priors)
# ---------------------------------------------------------------------------
med <- function(family, scale) prior_median(family, scale)
sdm <- list(id = c(med("halft3", .25), med("halft3", .25), med("halft3", .3), med("halft3", .3)), trl = rep(med("halft3", .15), 2),
            occ = rep(med("halfnormal", .15), 2), tid = rep(med("halft3", .15), 2), oid = rep(med("halft3", .15), 2), to = rep(med("halft3", .10), 2))
b <- c(1.70475, 1.70475); bs <- c(0.606136, 0.606136)
simulate <- function(counts, present, family = "gamma", variance_factor = c(1, 1)) {
  nsub <- dim(counts)[1]; nocc <- dim(counts)[2]; ntrl <- max(counts)
  P <- sapply(1:4, function(k) rnorm(nsub) * sdm$id[k]); O <- sapply(1:2, function(k) rnorm(nocc) * sdm$occ[k]); T <- sapply(1:2, function(k) rnorm(ntrl) * sdm$trl[k])
  PO <- array(rnorm(nsub * nocc * 2), c(nsub, nocc, 2)); PT <- array(rnorm(nsub * ntrl * 2), c(nsub, ntrl, 2)); OT <- array(rnorm(ntrl * nocc * 2), c(ntrl, nocc, 2))
  for (e in 1:2) { PO[, , e] <- PO[, , e] * sdm$oid[e]; PT[, , e] <- PT[, , e] * sdm$tid[e]; OT[, , e] <- OT[, , e] * sdm$to[e] }
  lapply(1:2, function(e) { pit <- c(); zz <- c(); shape <- c()
    for (p in 1:nsub) for (o in 1:nocc) if (present[p, o]) { t <- 1:counts[p, o, e]
      mu <- exp(b[e] + P[p, e] + O[o, e] + T[t, e] + PO[p, o, e] + PT[p, t, e] + OT[t, o, e]); sg <- exp(bs[e] + P[p, e + 2])
      sgd <- sg * sqrt(variance_factor[e])                       # SD used for the data
      y <- if (family == "gamma") rgamma(length(t), shape = (mu / sgd)^2, rate = mu / sgd^2)
           else { s2 <- log1p((sgd / mu)^2); exp(log(mu) - s2 / 2 + sqrt(s2) * rnorm(length(t))) }
      y <- as.numeric(sprintf("%.6e", y))                        # seven significant digits
      pit <- c(pit, pgamma(y, shape = (mu / sg)^2, rate = mu / sg^2)); zz <- c(zz, (y - mu) / sg); shape <- c(shape, (mu / sg)^2) }
    list(ks_ratio = ks_stat(pit, function(q) q) / ks_crit(length(pit), 0.001 / 6), n = length(pit),
         variance_z = sum(zz^2 - 1) / sqrt(sum(2 + 6 / shape))) })
}
s3 <- function() { counts <- array(0, c(24, 2, 2)); counts[, , 1] <- sample(25:75, 48, TRUE); counts[, , 2] <- sample(100:200, 48, TRUE)
  present <- matrix(TRUE, 24, 2); present[20:24, 2] <- FALSE; list(counts = counts, present = present) }
base_cell <- function() { counts <- array(0, c(80, 2, 2)); for (e in 1:2) counts[, , e] <- draw_counts(80, 2, e); list(counts = counts, present = matrix(TRUE, 80, 2)) }
show <- function(label, x) cat(sprintf("   %-58s %.2f to %.2f (median %.2f)\n", label, min(x), max(x), median(x)))
cat("6. Generator checks: PIT statistic over its critical value, and variance statistic (limit 3.93)\n")
reps <- 20
r <- replicate(reps, { d <- s3(); o <- simulate(d$counts, d$present); c(o[[1]]$ks_ratio, o[[2]]$ks_ratio, o[[2]]$variance_z, o[[2]]$n) })
show("S3, correct: PIT ratio, event 1", r[1, ]); show("S3, correct: PIT ratio, event 2", r[2, ]); show("S3, correct: variance statistic, event 2", r[3, ]); show("S3: scores in event 2", r[4, ])
for (f in c(2, 1.25, 1.1)) {
  r <- replicate(reps, { d <- s3(); o <- simulate(d$counts, d$present, variance_factor = c(1, f)); c(o[[1]]$ks_ratio, o[[2]]$ks_ratio, o[[2]]$variance_z) })
  show(sprintf("S3, variance x %.2f in event 2: PIT ratio, event 2", f), r[2, ]); show(sprintf("S3, variance x %.2f in event 2: variance statistic", f), r[3, ])
  if (f == 2) show("S3, variance x 2.00 in event 2: PIT ratio, event 1", r[1, ])
}
r <- replicate(8, { d <- s3(); o <- simulate(d$counts, d$present, family = "lognormal"); d2 <- base_cell(); o2 <- simulate(d2$counts, d2$present, family = "lognormal")
  c(o[[2]]$ks_ratio, o2[[1]]$ks_ratio, o2[[2]]$ks_ratio, o2[[2]]$n) })
show("lognormal through the Gamma PIT: S3, event 2", r[1, ]); show("lognormal through the Gamma PIT: base cell, event 1", r[2, ])
show("lognormal through the Gamma PIT: base cell, event 2", r[3, ]); show("base cell: scores in event 2", r[4, ])
cv <- 1 / 3; s2 <- log1p(cv^2); zz <- (exp(-s2 / 2 + sqrt(s2) * rnorm(4e6)) - 1) / cv
cat(sprintf("   lognormal at coefficient of variation 1/3: skewness %.3f (Gamma %.3f); SD of z^3 %.2f, so SE of its mean over 53,000 scores %.3f\n",
            (cv^2 + 3) * cv, 2 * cv, sd(zz^3), sd(zz^3) / sqrt(53000)))
cat(sprintf("   two-sided normal critical values: level 0.001 / 12: %.4f; 0.001 / 34: %.4f; 0.001 / 4: %.4f\n",
            qnorm(1 - 0.001 / 24), qnorm(1 - 0.001 / 68), qnorm(1 - 0.001 / 8)))

# ===========================================================================
# Sections 7 to 13 were added after the statistical review of 2026-11-19
# (UNIT12A_REVIEW_STATS.md). Sections 1 to 6 above are unchanged, and because
# the new sections come after them their simulated rows are unchanged too.
# ===========================================================================

# ---------------------------------------------------------------------------
# 7. Hand-worked anchor for the effect-to-row mapping (review finding M2)
# ---------------------------------------------------------------------------
# Two participants, two occasions, moderator values -1 and 1 set by hand.
# Every number below is typed, not drawn. Each row's log mean and log SD are
# written as the sum of their terms, read from the model block of the Stan
# program (golden lines 426 to 449 and 490):
#   log mu    = b[e] + b_dim[e] * z[p] + person[p, e] + occasion[o, e] + trial[t, e]
#             + personOccasion[p, o, e] + personTrial[p, t, e] + trialOccasion[t, o, e]
#   log sigma = b_sigma[e] + b_sigma_dim[e] * z[p] + person[p, e + 2]
#   score ~ Gamma(shape = (mu / sigma)^2, rate = mu / sigma^2)
cat("7. Hand-worked anchor (rows in the order participant, occasion, event, trial)\n")
anchor <- local({
  b <- c(1.6, 1.2); bs <- c(0.5, 0.2); bd <- c(0.3, -0.2); bsd <- c(0.1, 0.05); z <- c(-1, 1)
  person <- rbind(c(0.11, 0.12, 0.13, 0.14), c(-0.21, -0.22, -0.23, -0.24))        # [p, column]
  occasion <- rbind(c(0.01, 0.02), c(-0.03, -0.04))                                 # [o, e]
  trial <- rbind(c(0.05, 0.06), c(-0.07, -0.08))                                    # [t, e]
  # The three grids hold irregular values, so that no exchange of two indices,
  # two grids, or two events leaves every row sum unchanged.
  po <- array(c(0.011, 0.024, 0.017, 0.012, 0.026, 0.013, 0.021, 0.029), c(2, 2, 2))  # [p, o, e]
  pt <- array(c(0.031, 0.038, 0.045, 0.036, 0.048, 0.041, 0.033, 0.049), c(2, 2, 2))  # [p, t, e]
  to <- array(c(0.052, 0.063, 0.069, 0.055, 0.067, 0.058, 0.054, 0.061), c(2, 2, 2))  # [t, o, e]
  counts <- array(c(2, 1, 1, 2, 1, 2, 2, 1), c(2, 2, 2))                              # [p, o, e]
  y <- c(4.5, 5.25, 3.75, 6.5, 2.5, 3.25, 2.75, 1.5, 2.25, 3.5, 4.25, 1.75)
  rows <- NULL
  for (p in 1:2) for (o in 1:2) for (e in 1:2) for (t in seq_len(counts[p, o, e]))
    rows <- rbind(rows, data.frame(p = p, o = o, e = e, t = t,
      logmu = b[e] + bd[e] * z[p] + person[p, e] + occasion[o, e] + trial[t, e] + po[p, o, e] + pt[p, t, e] + to[t, o, e],
      logsigma = bs[e] + bsd[e] * z[p] + person[p, e + 2]))
  rows$y <- y
  rows$shape <- exp(2 * (rows$logmu - rows$logsigma)); rows$rate <- exp(rows$logmu - 2 * rows$logsigma)
  rows$logdensity <- dgamma(rows$y, shape = rows$shape, rate = rows$rate, log = TRUE)   # R's own Gamma density
  rows
})
for (i in seq_len(nrow(anchor))) with(anchor[i, ], cat(sprintf(
  "   row %2d  p%d o%d e%d t%d  y %-5s log mu %.3f  log sigma %.2f  shape %.12f  rate %.12f  log density %.12f\n",
  i, p, o, e, t, format(y), logmu, logsigma, shape, rate, logdensity)))
cat(sprintf("   log likelihood: total %.12f; event 1 %.12f; event 2 %.12f\n",
            sum(anchor$logdensity), sum(anchor$logdensity[anchor$e == 1]), sum(anchor$logdensity[anchor$e == 2])))
# The fifteen exchanges that the MATLAB test asserts (second review, finding
# F4). Each is one wrong reading of the inputs; the number printed is the
# largest change of a row's log mean (or, where marked, log SD) that it
# causes. No random number is used here, so the sections below are unchanged.
anchor_inputs <- list(b = c(1.6, 1.2), bs = c(0.5, 0.2), bd = c(0.3, -0.2), bsd = c(0.1, 0.05), z = c(-1, 1),
  person = rbind(c(0.11, 0.12, 0.13, 0.14), c(-0.21, -0.22, -0.23, -0.24)),
  occasion = rbind(c(0.01, 0.02), c(-0.03, -0.04)), trial = rbind(c(0.05, 0.06), c(-0.07, -0.08)),
  po = array(c(0.011, 0.024, 0.017, 0.012, 0.026, 0.013, 0.021, 0.029), c(2, 2, 2)),
  pt = array(c(0.031, 0.038, 0.045, 0.036, 0.048, 0.041, 0.033, 0.049), c(2, 2, 2)),
  to = array(c(0.052, 0.063, 0.069, 0.055, 0.067, 0.058, 0.054, 0.061), c(2, 2, 2)))
anchor_rows <- function(a) { counts <- array(c(2, 1, 1, 2, 1, 2, 2, 1), c(2, 2, 2)); out <- NULL
  for (p in 1:2) for (o in 1:2) for (e in 1:2) for (t in seq_len(counts[p, o, e]))
    out <- rbind(out, c(a$b[e] + a$bd[e] * a$z[p] + a$person[p, e] + a$occasion[o, e] + a$trial[t, e] + a$po[p, o, e] + a$pt[p, t, e] + a$to[t, o, e],
                        a$bs[e] + a$bsd[e] * a$z[p] + a$person[p, e + 2]))
  out }
stopifnot(max(abs(anchor_rows(anchor_inputs) - cbind(anchor$logmu, anchor$logsigma))) < 1e-15)
swap <- function(a, f1, f2) { b <- a; b[[f1]] <- a[[f2]]; b[[f2]] <- a[[f1]]; b }
change <- function(a, f, g) { b <- a; b[[f]] <- g(a[[f]]); b }
tr <- function(x) aperm(x, c(2, 1, 3)); ev3 <- function(x) x[, , 2:1]; ev2 <- function(x) x[, 2:1]
exchanges <- list(
  "participant and occasion exchanged in the person-by-occasion grid" = change(anchor_inputs, "po", tr),
  "participant and trial exchanged in the person-by-trial grid"       = change(anchor_inputs, "pt", tr),
  "trial and occasion exchanged in the trial-by-occasion grid"        = change(anchor_inputs, "to", tr),
  "person-by-occasion and person-by-trial grids exchanged"            = swap(anchor_inputs, "po", "pt"),
  "person-by-occasion and trial-by-occasion grids exchanged"          = swap(anchor_inputs, "po", "to"),
  "person-by-trial and trial-by-occasion grids exchanged"             = swap(anchor_inputs, "pt", "to"),
  "trial and occasion effects exchanged"                              = swap(anchor_inputs, "trial", "occasion"),
  "events exchanged in the person-by-occasion grid"                   = change(anchor_inputs, "po", ev3),
  "events exchanged in the person-by-trial grid"                      = change(anchor_inputs, "pt", ev3),
  "events exchanged in the trial-by-occasion grid"                    = change(anchor_inputs, "to", ev3),
  "events exchanged in the trial effects"                             = change(anchor_inputs, "trial", ev2),
  "events exchanged in the occasion effects"                          = change(anchor_inputs, "occasion", ev2),
  "log-mean columns of the person block exchanged"                    = change(anchor_inputs, "person", function(x) x[, c(2, 1, 3, 4)]),
  "log-SD columns of the person block exchanged (log SD)"             = change(anchor_inputs, "person", function(x) x[, c(1, 2, 4, 3)]),
  "moderator coefficients of the two events exchanged"                = change(anchor_inputs, "bd", rev))
cat("   largest change of a row caused by each of fifteen exchanges:\n")
for (k in seq_along(exchanges)) { d <- abs(anchor_rows(exchanges[[k]]) - anchor_rows(anchor_inputs))
  cat(sprintf("     %2d  %-66s %.3f\n", k, names(exchanges)[k], max(d))) }

# ---------------------------------------------------------------------------
# 8. Resolution of the marginal checks (review finding m1)
# ---------------------------------------------------------------------------
# The bound "distance 0.0156 is detected with probability at least 1 - 1e-5"
# is a guarantee, not the resolution. Detection rates by simulation follow.
cat("8. Detection rate of the KS check at n = 100000 (critical value 0.00781), 100 replicates each\n")
n <- 100000; crit <- ks_crit(n, 1e-5); reps <- 100
ks_fast <- function(x, cdf) { x <- sort(x); F <- cdf(x); max(pmax(F - (0:(n - 1)) / n, (1:n) / n - F)) }
for (d in c(1.02, 1.03, 1.04)) cat(sprintf("   normal scale x %.2f: %.2f\n", d, mean(replicate(reps, ks_fast(rnorm(n, 0, d), pnorm) > crit))))
for (d in c(0.015, 0.02, 0.025)) cat(sprintf("   normal mean shifted by %.3f SD: %.2f\n", d, mean(replicate(reps, ks_fast(rnorm(n, d, 1), pnorm) > crit))))
for (d in c(1.015, 1.02, 1.03)) cat(sprintf("   half-t(3) scale x %.3f: %.2f\n", d, mean(replicate(reps, ks_fast(d * abs(rt(n, 3)), function(q) 2 * pt(q, 3) - 1) > crit))))
for (eta in c(1.05, 1.10)) cat(sprintf("   2 x 2 correlation drawn with LKJ shape %.2f: %.2f\n", eta, mean(replicate(reps, ks_fast(rbeta(n, eta, eta), punif) > crit))))
cat("   quartic factor omitted (draws from the plain core against the stated prior):\n")
for (cfg in configs[c(6, 7, 3)]) { s <- as.numeric(cfg[2]); F <- cdf_table(cfg[1], s, 1)
  draw <- function() if (cfg[1] == "halft3") s * abs(rt(n, 3)) else s * abs(rnorm(n))
  cat(sprintf("     %-10s scale %.2f: %.2f\n", cfg[1], s, mean(replicate(60, ks_fast(draw(), F) > crit)))) }
# Total variation distance between the prior with and without the factor
# (how much the factor changes the prior at all).
dens <- function(family, scale, tail) { Z <- if (is.finite(tail)) integral(5.3 * tail, family, scale, tail) else (if (family == "halft3") scale * sqrt(3) * pi / 4 else scale * sqrt(pi / 2))
  function(s) kern(s, family, scale, tail) / Z }
cat("   total variation distance between the SD prior with and without the quartic factor:\n")
for (cfg in configs[1:7]) { s <- as.numeric(cfg[2]); f1 <- dens(cfg[1], s, 1); f0 <- dens(cfg[1], s, Inf)
  tv <- 0.5 * (integrate(function(q) abs(f1(q) - f0(q)), 0, 5.3, rel.tol = 1e-10, subdivisions = 5000)$value +
               integrate(f0, 5.3, Inf, rel.tol = 1e-10)$value)
  cat(sprintf("     %-10s scale %.2f: %.5f\n", cfg[1], s, tv)) }

# ---------------------------------------------------------------------------
# 9. Tail-count statistic: draws above the 0.999 quantile of the stated prior
# ---------------------------------------------------------------------------
# The count among n draws is Binomial(n, 0.001) under the stated prior. The
# test rejects when either binomial tail probability is below 0.5e-5.
upper_mass <- function(x, family, scale, tail) {       # P(s > x) under core * factor (tail = Inf: plain core)
  if (is.finite(tail)) 1 - cdf_exact(x, family, scale, tail)
  else if (family == "halft3") 2 * pt(x / scale, 3, lower.tail = FALSE) else 2 * pnorm(x / scale, lower.tail = FALSE)
}
q999 <- function(family, scale) uniroot(function(x) cdf_exact(x, family, scale, 1) - 0.999, c(scale * 0.5, 5.2), tol = 1e-13)$root
tail_power <- function(q, n = 1e5, p0 = 0.001, alpha = 1e-5) {   # probability that the count test rejects when the true mass is q
  k <- 0:n
  reject <- pbinom(k, n, p0) < alpha / 2 | pbinom(k - 1, n, p0, lower.tail = FALSE) < alpha / 2
  sum(dbinom(k[reject], n, q))
}
cat("9. Tail counts at n = 100000 (expected count 100 under the stated prior)\n")
show_tail <- function(label, x, family, scale, tail) { q <- upper_mass(x, family, scale, tail)
  cat(sprintf("   %-58s mass %.6f  expected count %7.1f  rejection probability %.4f\n", label, q, 1e5 * q, tail_power(q))) }
for (cfg in configs[1:7]) { s <- as.numeric(cfg[2]); x <- q999(cfg[1], s)
  cat(sprintf("   %s scale %.2f: 0.999 quantile %.6f\n", cfg[1], s, x))
  show_tail("     quartic factor omitted", x, cfg[1], s, Inf) }
show_tail("occasion SD drawn with half-normal 0.25 (reference 0.15)", q999("halfnormal", 0.15), "halfnormal", 0.25, 1)
show_tail("occasion SD drawn with half-t(3) 0.15 (reference half-normal)", q999("halfnormal", 0.15), "halft3", 0.15, 1)
show_tail("trial SD drawn with half-normal 0.35 (reference half-t(3))", q999("halft3", 0.35), "halfnormal", 0.35, 1)
show_tail("person SD drawn with scale 0.5 (reference 0.35)", q999("halft3", 0.35), "halft3", 0.5, 1)
show_tail("person SD drawn with scale 0.35 (reference 0.5)", q999("halft3", 0.5), "halft3", 0.35, 1)

# ---------------------------------------------------------------------------
# 10. Joint structure (review finding M3)
# ---------------------------------------------------------------------------
cat("10. Joint structure\n")
for (pairs in c(820, 378)) cat(sprintf("   rank correlations: %d pairs at simultaneous level 0.001, n = 100000: critical |rho| %.5f; 90%% power at |rho| %.5f\n",
  pairs, qnorm(1 - 0.001 / pairs / 2) / sqrt(1e5 - 1), (qnorm(1 - 0.001 / pairs / 2) + qnorm(0.9)) / sqrt(1e5 - 1)))
# Third-order dependence inside the 4 x 4 block: E[r12 * r13 * r23] = E[z^2]^2
# with z a tree-1 partial correlation, E[z^2] = 1 / (2 * beta_1 + 1), beta_1 = eta + 1.
tri <- local({ m <- 3000000; r <- matrix(runif(6 * m, -1, 1), m, 6)
  d2 <- 1 - r[, 1]^2; l32 <- (r[, 4] - r[, 2] * r[, 1]) / sqrt(d2); d3 <- 1 - r[, 2]^2 - l32^2
  l42 <- (r[, 5] - r[, 3] * r[, 1]) / sqrt(d2); l43 <- (r[, 6] - r[, 3] * r[, 2] - l42 * l32) / sqrt(pmax(d3, 1e-300))
  ok <- d3 > 0 & (1 - r[, 3]^2 - l42^2 - l43^2) > 0
  r[ok, 1] * r[ok, 2] * r[ok, 4] })                      # r12 * r13 * r23 over uniform positive definite matrices
cat(sprintf("   triangle product r12 * r13 * r23 under LKJ(1), K = 4: theory %.4f; brute force %.4f (SE %.4f); SD of one product %.4f; under LKJ(2): theory %.4f\n",
            (1 / 5)^2, mean(tri), sd(tri) / sqrt(length(tri)), sd(tri), (1 / 7)^2))
# Pairwise, the correlations of one LKJ matrix are independent (derivation in
# the MATLAB test); the dependence inside a block starts at third order. A
# brute-force check of the pair without a common variable, on squares, where
# dependence through the positive-definite constraint would show:
pw <- NULL
for (chunk in 1:3) { m <- 8000000; r <- matrix(runif(6 * m, -1, 1), m, 6)
  d2 <- 1 - r[, 1]^2; l32 <- (r[, 4] - r[, 2] * r[, 1]) / sqrt(d2); d3 <- 1 - r[, 2]^2 - l32^2
  l42 <- (r[, 5] - r[, 3] * r[, 1]) / sqrt(d2); l43 <- (r[, 6] - r[, 3] * r[, 2] - l42 * l32) / sqrt(pmax(d3, 1e-300))
  ok <- d3 > 0 & (1 - r[, 3]^2 - l42^2 - l43^2) > 0
  pw <- rbind(pw, r[ok, c(1, 2, 6)]); rm(r) }
cat(sprintf("   brute force, %d uniform positive definite matrices: correlation of r12^2 with r34^2 %.5f and with r13^2 %.5f (SE %.5f)\n",
            nrow(pw), cor(pw[, 1]^2, pw[, 3]^2), cor(pw[, 1]^2, pw[, 2]^2), 1 / sqrt(nrow(pw))))
rm(pw)
# Power of the effect covariance test: z = (s_ij - S_ij) / sqrt((S_ii * S_jj + S_ij^2) / (n - 1)).
lim39 <- qnorm(1 - 0.001 / 39 / 2)
cat(sprintf("   effect covariance test, 39 statistics at level 0.001: limit %.4f\n", lim39))
for (nlev in c(300, 1200, 20000, 40000, 60000)) { v <- (lim39 + qnorm(0.9)) * sqrt(2 / (nlev - 1))
  cat(sprintf("     %6d levels: 90%% power at a relative error of %.1f%% in a variance (%.1f%% in an SD) and %.3f in a correlation of 0.3\n",
              nlev, 100 * v, 100 * (sqrt(1 + v) - 1), (lim39 + qnorm(0.9)) * sqrt((1 + 0.3^2) / (nlev - 1)))) }

# ---------------------------------------------------------------------------
# 11. Pooled PIT and moment checks over 20 datasets of the S3 size (finding M4)
# ---------------------------------------------------------------------------
pooled <- function(ndata, family = "gamma", variance_factor = c(1, 1), mean_factor = c(1, 1)) {
  pit <- list(c(), c()); zz <- list(c(), c()); shape <- list(c(), c())
  for (k in seq_len(ndata)) { d <- s3(); nsub <- 24; nocc <- 2; ntrl <- max(d$counts)
    P <- sapply(1:4, function(j) rnorm(nsub) * sdm$id[j]); O <- sapply(1:2, function(j) rnorm(nocc) * sdm$occ[j]); T <- sapply(1:2, function(j) rnorm(ntrl) * sdm$trl[j])
    for (e in 1:2) for (p in 1:nsub) for (o in 1:nocc) if (d$present[p, o]) { t <- 1:d$counts[p, o, e]
      mu <- exp(b[e] + P[p, e] + O[o, e] + T[t, e] + rnorm(1) * sdm$oid[e] + rnorm(length(t)) * sdm$tid[e] + rnorm(length(t)) * sdm$to[e]); sg <- exp(bs[e] + P[p, e + 2])
      mud <- mu * mean_factor[e]; sgd <- sg * sqrt(variance_factor[e])
      y <- as.numeric(sprintf("%.6e", rgamma(length(t), shape = (mud / sgd)^2, rate = mud / sgd^2)))
      pit[[e]] <- c(pit[[e]], pgamma(y, shape = (mu / sg)^2, rate = mu / sg^2)); zz[[e]] <- c(zz[[e]], (y - mu) / sg); shape[[e]] <- c(shape[[e]], (mu / sg)^2) } }
  sapply(1:2, function(e) c(n = length(pit[[e]]), pit_ratio = ks_stat(pit[[e]], function(q) q) / ks_crit(length(pit[[e]]), 0.001 / 4),
                            mean_z = sum(zz[[e]]) / sqrt(length(zz[[e]])), variance_z = sum(zz[[e]]^2 - 1) / sqrt(sum(2 + 6 / shape[[e]]))))
}
cat("11. Twenty pooled S3 datasets at the medians of the realistic-region priors (15 replicates of the pooled check)\n")
cat(sprintf("   moment limit, 4 statistics at level 0.001: %.4f\n", qnorm(1 - 0.001 / 8)))
summarize_pooled <- function(label, ...) { extra <- list(...)                        # passed on by name; replicate() does not forward "..."
  r <- replicate(15, do.call(pooled, c(list(20), extra)))                               # 4 x 2 x 15
  cat(sprintf("   %s\n", label))
  for (e in 1:2) cat(sprintf("     event %d (about %6.0f scores): PIT ratio %.2f to %.2f; mean statistic %.2f to %.2f; variance statistic %.2f to %.2f\n",
    e, mean(r["n", e, ]), min(r["pit_ratio", e, ]), max(r["pit_ratio", e, ]), min(r["mean_z", e, ]), max(r["mean_z", e, ]), min(r["variance_z", e, ]), max(r["variance_z", e, ]))) }
summarize_pooled("correct generator")
summarize_pooled("variance x 1.10 in event 2", variance_factor = c(1, 1.10))
summarize_pooled("variance x 1.05 in event 2", variance_factor = c(1, 1.05))
summarize_pooled("mean x 1.01 in event 1", mean_factor = c(1.01, 1))
for (N in c(43000, 129000)) cat(sprintf("   %6d pooled scores at shape 9: 90%% power of the variance statistic at a variance error of %.1f%%, of the mean statistic at a mean error of %.2f%%\n",
  N, 100 * (qnorm(1 - 0.001 / 8) + qnorm(0.9)) * sqrt((2 + 6 / 9) / N), 100 * (qnorm(1 - 0.001 / 8) + qnorm(0.9)) / sqrt(N) / 3))

# ---------------------------------------------------------------------------
# 12. Reference counts: exact expectations under the generator's reading and
#     under the readings it was chosen over (review finding m5)
# ---------------------------------------------------------------------------
# P(count <= c) = E over the occasion factor of P(Q(U) < (c + 0.5) / factor),
# and P(Q(U) < q) is the inverse of the piecewise linear quantile function.
knots <- c(0, .1, .25, .5, .75, .9, 1)
vals <- list(c(6, 21, 31, 49, 71, 88, 133), c(155, 266, 306, 341, 368, 384, 404))
base_cdf <- function(q, e) approx(vals[[e]], knots, q, rule = 2)$y
p_below <- function(cc, e, logsd = 0.2, mean_one = FALSE) {      # trapezoid rule on a fine grid (the integrand has kinks)
  zv <- seq(-8, 8, by = 1e-4); f <- exp(logsd * zv - if (mean_one) logsd^2 / 2 else 0)
  g <- base_cdf((cc + 0.5) / f, e) * dnorm(zv); sum((head(g, -1) + tail(g, -1)) / 2) * 1e-4 }
mean_base <- sapply(1:2, function(e) sum(diff(knots) * (head(vals[[e]], -1) + tail(vals[[e]], -1)) / 2))
cat("12. Reference counts: expected values by reading\n")
for (alt in list(list("generator's reading (median-one factor, log SD 0.2)", 0.2, FALSE), list("mean-one factor, log SD 0.2", 0.2, TRUE), list("median-one factor, log SD 0.4", 0.4, FALSE)))
  cat(sprintf("   %-52s P(count <= 49 | event 1) %.4f; P(count <= 341 | event 2) %.4f; P(count <= 20 | event 1) %.4f; mean count %.2f and %.2f; SD of the log ratio of two occasions %.4f\n",
              alt[[1]], p_below(49, 1, alt[[2]], alt[[3]]), p_below(341, 2, alt[[2]], alt[[3]]), p_below(20, 1, alt[[2]], alt[[3]]),
              mean_base[1] * exp(if (alt[[3]]) 0 else alt[[2]]^2 / 2), mean_base[2] * exp(if (alt[[3]]) 0 else alt[[2]]^2 / 2), alt[[2]] * sqrt(2)))
cc <- matrix(draw_counts(2e6, 2, 2), ncol = 2)          # draw_counts returns the counts of both occasions as one vector
cat(sprintf("   simulated SD of counts: event 1 %.2f, event 2 %.2f; simulated SD of log(count ratio), event 2: %.4f\n", sd(draw_counts(2e6, 1, 1)), sd(cc[, 1]), sd(log(cc[, 1] / cc[, 2]))))

# ---------------------------------------------------------------------------
# 13. Moderators with seven significant digits (review finding m3)
# ---------------------------------------------------------------------------
# Largest change of a log mean when a standardized moderator is rounded to
# seven significant digits: |b_dim| * |z| * 5e-7 per term.
cat(sprintf("13. Rounding a moderator to seven digits moves a log mean by at most |coefficient| * |z| * 5e-7: %.1e for a coefficient of 0.5 at |z| = 3\n", 0.5 * 3 * 5e-7))
# Effect on the log likelihood, by simulation: two moderators and their product
# with coefficients of the size used in the tests, person effects only.
r7 <- function(v) as.numeric(sprintf("%.6e", v))
rounding_effect <- function(nsub, nper) {
  cm <- c(.18, -.10, .07, .09, .04, -.03); cs <- c(-.12, .16, .06, -.05, -.02, .04)
  z1 <- as.numeric(scale(rnorm(nsub))); z2 <- as.numeric(scale(rnorm(nsub)))
  P <- cbind(rnorm(nsub) * .18, rnorm(nsub) * .24, rnorm(nsub) * .22, rnorm(nsub) * .30)
  par <- function(za, zb, e) list(mu = exp(c(log(8), log(6))[e] + cm[e] * za + cm[2 + e] * zb + cm[4 + e] * za * zb + P[, e]),
                                   sg = exp(c(log(1.8), log(1.4))[e] + cs[e] * za + cs[2 + e] * zb + cs[4 + e] * za * zb + P[, e + 2]))
  change <- 0; total <- 0
  for (e in 1:2) { a <- par(z1, z2, e); r <- par(r7(z1), r7(z2), e)
    for (p in 1:nsub) { y <- r7(rgamma(nper, (a$mu[p] / a$sg[p])^2, a$mu[p] / a$sg[p]^2))
      l0 <- sum(dgamma(y, (a$mu[p] / a$sg[p])^2, a$mu[p] / a$sg[p]^2, log = TRUE))
      change <- change + sum(dgamma(y, (r$mu[p] / r$sg[p])^2, r$mu[p] / r$sg[p]^2, log = TRUE)) - l0; total <- total + l0 } }
  c(abs(change), abs(total))
}
for (cfg in list(c(24, 150, 200), c(151, 390, 40))) { a <- replicate(cfg[3], rounding_effect(cfg[1], cfg[2]))
  cat(sprintf("   %d participants, %d scores: change of the log likelihood, median %.1e, largest of %d datasets %.1e (log likelihood about %.0f in size)\n",
              cfg[1], 2 * cfg[1] * cfg[2], median(a[1, ]), cfg[3], max(a[1, ]), median(a[2, ]))) }

# ---------------------------------------------------------------------------
# 14. False-failure rate of the pooled checks of section 11 (second review, F5)
# ---------------------------------------------------------------------------
# In section 11 one of 15 replicates of the CORRECT generator reached a PIT
# ratio of 1.02 in event 1. Under a correct generator the PIT values are
# independent and uniform whatever the parameters are, so the statistic has
# Kolmogorov's distribution and exceeds its critical value with probability
# 2.5e-4 per test (0.001 over the four PIT tests of the MATLAB test). Here the
# same function is run 200 more times with the correct generator, and the 400
# PIT statistics and 800 moment statistics are compared with what those
# distributions predict over their whole range, not only above the critical
# value, where 200 replicates cannot resolve a rate of 0.001.
kolmogorov_p <- function(d, n) { x <- sqrt(n) * d; k <- 1:20          # P(sqrt(n) * D > x), limiting series
  pmin(1, sapply(x, function(v) 2 * sum((-1)^(k - 1) * exp(-2 * k^2 * v^2)))) }
cat("14. Pooled checks with the correct generator: 200 replicates of 20 pooled S3 datasets\n")
null14 <- replicate(200, pooled(20))                                  # 4 x 2 x 200
crit14 <- ks_crit(null14["n", , ], 0.001 / 4)
pit_p <- kolmogorov_p(as.vector(null14["pit_ratio", , ] * crit14), as.vector(null14["n", , ]))
moment <- c(as.vector(null14["mean_z", , ]), as.vector(null14["variance_z", , ]))
lim14 <- qnorm(1 - 0.001 / 8)
cat(sprintf("   PIT statistics above their critical value: %d of %d (event 1: %d, event 2: %d); replicates with one or more: %d of 200\n",
            sum(null14["pit_ratio", , ] > 1), length(pit_p), sum(null14["pit_ratio", 1, ] > 1), sum(null14["pit_ratio", 2, ] > 1),
            sum(apply(null14["pit_ratio", , ] > 1, 2, any))))
cat(sprintf("   largest PIT ratio: event 1 %.2f, event 2 %.2f\n", max(null14["pit_ratio", 1, ]), max(null14["pit_ratio", 2, ])))
cat(sprintf("   Kolmogorov p-values of the %d PIT statistics: below 0.10: %d (expected %.0f); below 0.05: %d (%.0f); below 0.01: %d (%.0f); smallest %.5f\n",
            length(pit_p), sum(pit_p < 0.10), 0.10 * length(pit_p), sum(pit_p < 0.05), 0.05 * length(pit_p), sum(pit_p < 0.01), 0.01 * length(pit_p), min(pit_p)))
cat(sprintf("   uniformity of those p-values (Kolmogorov-Smirnov): statistic %.4f, p = %.3f\n",
            ks_stat(pit_p, function(q) q), kolmogorov_p(ks_stat(pit_p, function(q) q), length(pit_p))))
cat(sprintf("   moment statistics beyond the limit %.4f: %d of %d; mean %.3f, SD %.3f; beyond 1.960: %d (expected %.0f); beyond 2.576: %d (%.0f); largest %.2f\n",
            lim14, sum(abs(moment) > lim14), length(moment), mean(moment), sd(moment), sum(abs(moment) > 1.960), 0.05 * length(moment),
            sum(abs(moment) > 2.576), 0.01 * length(moment), max(abs(moment))))
cat(sprintf("   probability that a correct generator fails one PIT test at its critical value (Kolmogorov): %.6f; over the four PIT tests at most %.6f\n",
            kolmogorov_p(ks_crit(43000, 0.001 / 4), 43000), 4 * kolmogorov_p(ks_crit(43000, 0.001 / 4), 43000)))
cat(sprintf("   probability of one or more PIT ratios above 1 among the 30 statistics of section 11: %.4f\n", 1 - (1 - 0.001 / 4)^30))

# ---------------------------------------------------------------------------
# 15. Rank correlation of absolute deviations from the median (second review, F3)
# ---------------------------------------------------------------------------
# A coupling that is symmetric in sign (the size of one quantity tied to the
# size of another, with independent signs) leaves the rank correlation of the
# two quantities at zero. The rank correlation of |x - median(x)| sees it.
# Under independence the two columns of absolute deviations are independent
# and exchangeable, so this rank correlation has the same null distribution
# as the plain one: mean 0 and SD 1 / sqrt(n - 1).
cat("15. Rank correlation of absolute deviations from the median, n = 100000\n")
n <- 100000
spearman <- function(a, b) cor(rank(a), rank(b)); absdev <- function(x) abs(x - median(x))
cat(sprintf("   820 pairs at simultaneous level 0.001: critical |rho| %.6f; 90%% power at |rho| %.5f\n",
            qnorm(1 - 0.001 / 820 / 2) / sqrt(n - 1), (qnorm(1 - 0.001 / 820 / 2) + qnorm(0.9)) / sqrt(n - 1)))
z15 <- replicate(40000, { a <- rnorm(2000); b <- rexp(2000); spearman(absdev(a), absdev(b)) }) * sqrt(1999)
cat(sprintf("   null distribution at n = 2000, 40000 replicates, in units of 1 / sqrt(n - 1): mean %.3f (SE %.3f), SD %.3f (SE %.4f), share beyond 3: %.4f (normal %.4f)\n",
            mean(z15), 1 / sqrt(length(z15)), sd(z15), 1 / sqrt(2 * length(z15)), mean(abs(z15) > 3), 2 * pnorm(-3)))
r15 <- replicate(200, { a <- rnorm(n); b <- sample(c(-1, 1), n, TRUE) * abs(a); c(spearman(a, b), spearman(absdev(a), absdev(b))) })
cat(sprintf("   size copied with an independent sign, 200 replicates: plain rho SD %.5f (theory sqrt(1.8 / n) = %.5f), largest |plain rho| %.4f; rho of absolute deviations %.4f to %.4f\n",
            sd(r15[1, ]), sqrt(1.8 / n), max(abs(r15[1, ])), min(r15[2, ]), max(r15[2, ])))
for (g in c(0.03, 0.05, 0.10)) { r15 <- replicate(30, { a <- rnorm(n); b <- rnorm(n); w <- log(abs(a)); w <- (w - mean(w)) / sd(w); b2 <- b * exp(g * w)
    c(spearman(a, b2), spearman(absdev(a), absdev(b2)), ks_stat(b2, pnorm)) })
  cat(sprintf("   scale of one normal quantity multiplied by exp(%.2f * z), z the standardized log size of another, 30 replicates: plain rho %.4f to %.4f; rho of absolute deviations %.4f to %.4f; distance of the marginal %.4f to %.4f\n",
              g, min(r15[1, ]), max(r15[1, ]), min(r15[2, ]), max(r15[2, ]), min(r15[3, ]), max(r15[3, ]))) }
