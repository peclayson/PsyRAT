#!/usr/bin/env Rscript
# Generator for the fixtures of tests/TestGammaDifftrtGate.m, the tests of the
# convergence and precision gate of the Gamma analyses 15/16
# (subroutines/estimation/psyrat_gamma_difftrt_gate.m).
#
# Purpose
#   The gate tests build synthetic results of analyses 15/16 whose stored
#   draws are known chain by chain. Two kinds of draws are used.
#
#   (1) "Special" columns, written here as special_draws.bin. Each is one
#       stored parameter with a property a test needs (a heavy right tail, an
#       autocorrelated chain, extreme values that come in one run, a mean near
#       zero). They are planted, unchanged, as a stored parameter of a
#       synthetic result. Because a planted column IS a gated quantity (a
#       sampled hyperparameter is gated from its own draws), R package
#       'posterior' can state what the gate's table must contain for it:
#       R-hat, bulk and tail effective sample size, the Monte Carlo standard
#       error of the mean, the effective sample size of the indicator at each
#       interval endpoint, and the right-tail k. Those reference values are
#       written to expected.csv, with the decision each criterion of the gate
#       must reach. They are computed without any input from the MATLAB code.
#
#   (2) The "base" draws of every other stored parameter. They are not stored
#       in a file. tests/helpers/PsyRATGammaGateFixture.m generates them with
#       a small linear congruential generator that uses only operations that
#       IEEE 754 arithmetic defines exactly (integer products below 2^53, one
#       division, sums in a fixed order), so MATLAB and R produce the same
#       doubles. This script repeats that generator, checks that every base
#       stream satisfies every criterion of the gate at the three interval
#       widths the tests use, and writes base_check.csv (first value, last
#       value, and sum of every stream). The MATLAB test compares its own
#       streams with base_check.csv exactly, which shows that the base draws
#       it uses are the draws this script verified.
#
# What this script does NOT establish
#   The quantities the calculators derive from the stored parameters (variance
#   components, coefficients, participant values) are not computed here, so
#   nothing in this folder says what the gate reports for them.
#
# How to run (from any directory; output goes next to this script)
#   Rscript tests/fixtures/gamma_difftrt_gate/generate_gate_fixtures.R
#
# What it writes
#   special_draws.bin   IEEE 754 float64, little endian, column major:
#                       iterations x chains x columns, columns in the order of
#                       columns.csv
#   columns.csv         name, class and construction of every special column
#   expected.csv        one row per special column and interval width, and
#                       one per derived row "exp:<column>" and width
#   base_check.csv      one row per base seed and stream
#   manifest.json       versions, sessionInfo(), seeds, verified properties,
#                       and SHA-256 of every file written
#
# Reproducibility
#   Every column sets its own seed. No timestamp is written, so a rerun under
#   the same R and package versions reproduces every file byte for byte.
#
# The thresholds below are those of the specification of the gate
# (R4_SPEC_CONSOLIDATED.md, section 3.2). They are written out here, and not
# read from psyrat_gamma_difftrt_policy.m, so that the expected decisions are
# independent of the MATLAB code.

suppressPackageStartupMessages({
  library(posterior)
  library(jsonlite)
  library(digest)
})

stopifnot(as.character(packageVersion("posterior")) == "1.6.0")

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
stopifnot(length(script_arg) == 1)
outdir <- dirname(normalizePath(sub("^--file=", "", script_arg)))

# ---------------------------------------------------------------------------
# Thresholds of the gate (specification, section 3.2)
# ---------------------------------------------------------------------------
RHAT_MAX <- 1.01          # Part 1: rank-normalized split R-hat below 1.01
ESS_MIN <- 400            # Part 1: bulk and tail ESS of at least 400
REL_TOL <- 0.05           # Part 2: MCSE at most 5% of the mean and of the SD
ENDPOINT_ESS_MIN <- 1000  # Part 2: indicator ESS at each printed endpoint
KHAT_MAX <- 0.5           # Part 2: estimated upper-tail k below 0.5
WIDTHS <- c(0.90, 0.95, 0.99)

ITERATIONS <- 1000
CHAINS <- 4

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

# The interval endpoints as the toolbox computes them. MATLAB's quantile()
# places the sorted draws at the probabilities (i - 0.5) / n and interpolates
# linearly, which is definition 5 of Hyndman and Fan (1996), R's type = 5.
# The probabilities are formed as the toolbox forms them: (1 - ci) / 2 and
# 1 - (1 - ci) / 2.
endpoints <- function(x, ci) {
  edge <- (1 - ci) / 2
  unname(quantile(as.vector(x), c(edge, 1 - edge), type = 5))
}

# Position of an endpoint among the sorted draws, n * p + 0.5. An endpoint is
# safe to compare across languages when it lies strictly between two order
# statistics: a difference in the last bit of the interpolation then cannot
# change which draws the indicator x <= endpoint counts.
endpoint_is_interior <- function(x, ci) {
  s <- sort(as.vector(x))
  n <- length(s)
  edge <- (1 - ci) / 2
  ok <- TRUE
  for (p in c(edge, 1 - edge)) {
    pos <- n * p + 0.5
    lo <- floor(pos)
    frac <- pos - lo
    ok <- ok && frac > 0.25 && frac < 0.75 && s[lo + 1] > s[lo]
  }
  ok
}

# Three ways to compute the median of an even number of draws. The folded
# split R-hat ranks |x - median|, and the two middle draws tie at that
# distance in exact arithmetic, so a one-bit difference in the median can
# reorder them. Each column must be insensitive to the formula (the same
# requirement as in tests/fixtures/mc_precision/).
median_formulas_agree <- function(x) {
  s <- sort(as.vector(x))
  n <- length(s)
  stopifnot(n %% 2 == 0)
  a <- s[n / 2]
  b <- s[n / 2 + 1]
  m <- c(median(x), a + (b - a) / 2, (a + b) / 2)
  all(m == m[1])
}

# Share of the sum of positive draws that the largest 1% of draws contribute
# (PsyRAT's own descriptive rule; see psyrat_mcmc_precision.m).
top1_share <- function(x) {
  v <- sort(as.vector(x), decreasing = TRUE)
  m <- ceiling(length(v) / 100)
  positive_total <- sum(v[v > 0])
  if (positive_total <= 0) return(NA_real_)
  sum(pmax(v[seq_len(m)], 0)) / positive_total
}

khat_right <- function(x) {
  as.numeric(suppressWarnings(pareto_khat(x, tail = "right")))
}

# A criterion outcome in the gate's words. The comparison is written in the
# positive form, as in the gate, so a missing value is never "passed".
outcome <- function(value_ok, available = TRUE) {
  if (!isTRUE(available)) return("unavailable")
  if (isTRUE(value_ok)) "passed" else "failed"
}

# Reference values and expected decisions for one column at one width.
# 'class' is the class the gate assigns to the stored parameter the column is
# planted as: "positive" or "signed". The endpoint decisions are those the
# gate reaches when the endpoint rule applies to the quantity (it applies
# only where the toolbox prints an interval; the MATLAB test accounts for
# that).
reference_row <- function(name, class, x, ci) {
  thr <- endpoints(x, ci)
  m <- mean(x)
  s <- sd(as.vector(x))
  se <- mcse_mean(x)
  k <- if (class == "positive") khat_right(x) else NA_real_
  ess_lo <- ess_basic((x <= thr[1]) * 1)
  ess_hi <- ess_basic((x <= thr[2]) * 1)
  data.frame(
    name = name,
    class = class,
    ci = ci,
    iterations = nrow(x),
    chains = ncol(x),
    draw_mean = m,
    draw_sd = s,
    rhat = rhat(x),
    ess_bulk = ess_bulk(x),
    ess_tail = ess_tail(x),
    ess_mean = ess_mean(x),
    mcse_mean = se,
    thr_lower = thr[1],
    thr_upper = thr[2],
    ess_lower = ess_lo,
    ess_upper = ess_hi,
    khat_right = k,
    top1_share = if (class == "positive") top1_share(x) else NA_real_,
    d_rhat = outcome(rhat(x) < RHAT_MAX),
    d_ess_bulk = outcome(ess_bulk(x) >= ESS_MIN),
    d_ess_tail = outcome(ess_tail(x) >= ESS_MIN),
    d_mcse_rel_mean = if (class == "positive")
      outcome(se <= REL_TOL * abs(m)) else "not_applicable",
    d_mcse_rel_sd = outcome(se <= REL_TOL * s),
    d_ess_lower = outcome(ess_lo >= ENDPOINT_ESS_MIN),
    d_ess_upper = outcome(ess_hi >= ENDPOINT_ESS_MIN),
    d_khat = if (class == "positive")
      outcome(k < KHAT_MAX, is.finite(k)) else "not_applicable",
    # What a relative-to-mean rule WOULD say for a signed quantity. The gate
    # must not apply it (Ruling 1); the test uses this column to show that
    # the rule would have failed the quantity had it been applied.
    rel_mean_rule_would_pass = se <= REL_TOL * abs(m),
    stringsAsFactors = FALSE
  )
}

# ---------------------------------------------------------------------------
# Special columns
# ---------------------------------------------------------------------------
columns <- list()
add_column <- function(name, class, base_seed, build, accept, construction,
                       max_tries = 200) {
  for (offset in seq_len(max_tries) - 1) {
    set.seed(base_seed + offset)
    x <- build()
    stopifnot(is.matrix(x), nrow(x) == ITERATIONS, ncol(x) == CHAINS,
              all(is.finite(x)))
    usable <- median_formulas_agree(x) &&
      all(sapply(WIDTHS, function(ci) endpoint_is_interior(x, ci)))
    if (usable && accept(x)) {
      columns[[name]] <<- list(x = x, class = class, seed = base_seed + offset,
                               seeds_tried = offset + 1,
                               construction = construction)
      return(invisible(NULL))
    }
  }
  stop("No accepted seed for column ", name)
}

part1_ok <- function(x) {
  rhat(x) < RHAT_MAX && ess_bulk(x) >= ESS_MIN && ess_tail(x) >= ESS_MIN
}
endpoints_ok <- function(x, ci) {
  thr <- endpoints(x, ci)
  ess_basic((x <= thr[1]) * 1) >= ENDPOINT_ESS_MIN &&
    ess_basic((x <= thr[2]) * 1) >= ENDPOINT_ESS_MIN
}
all_widths_ok <- function(x) all(sapply(WIDTHS, function(ci) endpoints_ok(x, ci)))
pareto <- function(n, shape) runif(n)^(-1 / shape)

# 1. A light-tailed positive parameter that passes every criterion.
add_column("pos_light", "positive", 2026111000,
  function() matrix(0.25 * rgamma(ITERATIONS * CHAINS, shape = 20, rate = 20),
                    ITERATIONS, CHAINS),
  function(x) part1_ok(x) && all_widths_ok(x) &&
    mcse_mean(x) <= REL_TOL * abs(mean(x)) &&
    mcse_mean(x) <= REL_TOL * sd(as.vector(x)) && khat_right(x) < 0.3,
  "0.25 * Gamma(shape 20, rate 20), independent")

# 2. THE CENTRAL CASE. A positive parameter with a heavy right tail: Pareto
#    with shape 1.25 (population mean finite, variance infinite; population
#    tail shape 0.8). R-hat and the rank-based effective sample sizes are
#    excellent, the Monte Carlo standard error is far above 5% of the mean,
#    and the estimated tail k is far above 0.5. The scale 0.002 keeps the
#    largest draw near 1, so that the calculators that exponentiate squared
#    log-scale SDs stay finite.
add_column("pos_heavy_mean", "positive", 2026112000,
  function() matrix(0.002 * pareto(ITERATIONS * CHAINS, 1.25),
                    ITERATIONS, CHAINS),
  function(x) part1_ok(x) && all_widths_ok(x) && max(x) < 3 &&
    mcse_mean(x) > 2 * REL_TOL * abs(mean(x)) && khat_right(x) > 0.7,
  "0.002 * Pareto(minimum 1, shape 1.25), independent")

# 3. A positive parameter that fails ONLY the tail-k criterion: a constant
#    plus a small heavy-tailed part. The tail fit is made on the largest
#    draws minus their cutoff, so the shift does not change k, while the
#    Monte Carlo standard error is a negligible share of the mean.
add_column("pos_konly", "positive", 2026113000,
  function() matrix(0.15 + 0.0005 * pareto(ITERATIONS * CHAINS, 1.25),
                    ITERATIONS, CHAINS),
  function(x) part1_ok(x) && all_widths_ok(x) && max(x) < 3 &&
    mcse_mean(x) <= 0.5 * REL_TOL * abs(mean(x)) &&
    mcse_mean(x) <= 0.5 * REL_TOL * sd(as.vector(x)) && khat_right(x) > 0.7,
  "0.15 + 0.0005 * Pareto(minimum 1, shape 1.25), independent")

# 4. A signed parameter whose most extreme draws come in one run. The twelve
#    smallest draws are placed in consecutive iterations of chain 1 and the
#    twelve largest in consecutive iterations of chain 3; every other draw is
#    independent. The indicator at a 99% endpoint (20 draws beyond it, twelve
#    of them in one run) then has an effective sample size below 1,000, while
#    the indicators at the 90% and 95% endpoints stay above it. R-hat, bulk
#    and tail ESS, and the standard error of the mean are unaffected.
add_column("signed_cluster", "signed", 2026114000,
  function() {
    w <- matrix(rnorm(ITERATIONS * CHAINS), ITERATIONS, CHAINS)
    v <- sort(as.vector(w))
    n <- length(v)
    low <- v[1:12]
    high <- v[(n - 11):n]
    middle <- sample(v[13:(n - 12)])
    out <- matrix(NA_real_, ITERATIONS, CHAINS)
    out[301:312, 1] <- low
    out[701:712, 3] <- high
    out[is.na(out)] <- middle
    0.10 + 0.02 * out
  },
  function(x) part1_ok(x) &&
    mcse_mean(x) <= 0.5 * REL_TOL * sd(as.vector(x)) &&
    endpoints_ok(x, 0.90) && endpoints_ok(x, 0.95) && {
      thr <- endpoints(x, 0.99)
      ess_basic((x <= thr[1]) * 1) < 0.8 * ENDPOINT_ESS_MIN &&
        ess_basic((x <= thr[2]) * 1) < 0.8 * ENDPOINT_ESS_MIN
    } && {
      thr <- endpoints(x, 0.90)
      ess_basic((x <= thr[1]) * 1) > 1.3 * ENDPOINT_ESS_MIN &&
        ess_basic((x <= thr[2]) * 1) > 1.3 * ENDPOINT_ESS_MIN
    } && max(abs(x)) < 0.2,
  paste("0.10 + 0.02 * standard normal; the 12 smallest draws in iterations",
        "301-312 of chain 1, the 12 largest in iterations 701-712 of chain 3"))

# 5. A strongly autocorrelated signed parameter (stationary AR(1), coefficient
#    0.95). Its effective sample sizes are far below 400 in chain order and
#    near the number of draws when the draws are shuffled, which is what the
#    chain-order tests rely on.
ar1_chain <- function(n, phi) {
  e <- rnorm(n)
  out <- numeric(n)
  out[1] <- e[1]
  for (t in 2:n) out[t] <- phi * out[t - 1] + sqrt(1 - phi^2) * e[t]
  out
}
add_column("signed_ar1", "signed", 2026115000,
  function() 1.2 + 0.05 * sapply(seq_len(CHAINS),
                                 function(chain) ar1_chain(ITERATIONS, 0.95)),
  function(x) ess_bulk(x) < 0.6 * ESS_MIN && ess_mean(x) < 0.6 * ESS_MIN,
  "1.2 + 0.05 * stationary AR(1) with coefficient 0.95")

# 6. A signed parameter with a mean near zero (a correlation). It passes the
#    signed rules. A relative-to-mean rule would fail it, which is why the
#    gate must not apply one (Ruling 1).
add_column("signed_zero", "signed", 2026116000,
  function() matrix(0.04 * rnorm(ITERATIONS * CHAINS), ITERATIONS, CHAINS),
  function(x) part1_ok(x) && all_widths_ok(x) &&
    mcse_mean(x) <= 0.5 * REL_TOL * sd(as.vector(x)) &&
    mcse_mean(x) > 4 * REL_TOL * abs(mean(x)) && max(abs(x)) < 0.2,
  "0.04 * standard normal, independent")

# 7. A healthy signed scalar on the scale of a log likelihood.
add_column("signed_loglik", "signed", 2026117000,
  function() matrix(-1000 + 5 * rnorm(ITERATIONS * CHAINS), ITERATIONS, CHAINS),
  function(x) part1_ok(x) && all_widths_ok(x) &&
    mcse_mean(x) <= 0.5 * REL_TOL * sd(as.vector(x)),
  "-1000 + 5 * standard normal, independent")

# 8. A healthy signed parameter for a correlation that no table row prints.
add_column("signed_direct", "signed", 2026118000,
  function() matrix(0.05 + 0.02 * rnorm(ITERATIONS * CHAINS), ITERATIONS, CHAINS),
  function(x) part1_ok(x) && all_widths_ok(x) &&
    mcse_mean(x) <= 0.5 * REL_TOL * sd(as.vector(x)) && max(abs(x)) < 0.17,
  "0.05 + 0.02 * standard normal, independent")

# 9. A log-scale parameter whose exponential fails ONLY the tail-k criterion.
#    It is planted as a log residual-SD intercept (b_sigma). The variance
#    table prints that parameter twice: as the signed row logsigma_k(0) and,
#    exponentiated, as the positive row sigma_k(0), which is a quantity the
#    toolbox DERIVES from the stored parameter. The reference values of the
#    derived row are computed below from exp(column) (rows "exp:<name>").
add_column("logsd_heavy", "signed", 2026119000,
  function() matrix(log(0.7 + 0.01 * pareto(ITERATIONS * CHAINS, 1.25)),
                    ITERATIONS, CHAINS),
  function(x) {
    e <- exp(x)
    part1_ok(x) && all_widths_ok(x) &&
      mcse_mean(x) <= 0.5 * REL_TOL * sd(as.vector(x)) &&
      max(e) < 12 && khat_right(e) > 0.7 &&
      mcse_mean(e) <= 0.5 * REL_TOL * abs(mean(e)) &&
      mcse_mean(e) <= 0.5 * REL_TOL * sd(as.vector(e)) &&
      all(sapply(WIDTHS, function(ci) endpoint_is_interior(e, ci)))
  },
  "log(0.7 + 0.01 * Pareto(minimum 1, shape 1.25)), independent")

# ---------------------------------------------------------------------------
# Expected values and the properties the tests rely on
# ---------------------------------------------------------------------------
expected <- do.call(rbind, lapply(names(columns), function(name) {
  col <- columns[[name]]
  do.call(rbind, lapply(WIDTHS, function(ci) reference_row(name, col$class, col$x, ci)))
}))

# Derived rows: the exponential of a planted log-scale column, as the positive
# class. R-hat, the bulk and tail effective sample sizes and the indicator
# effective sample sizes are unchanged by the monotone map; the mean, the SD,
# the standard error, the endpoints and the tail k are those of exp(column).
# The third is the case that PASSES every criterion: a light-tailed,
# well-mixed log-scale column whose exponential is a healthy positive quantity.
DERIVED_EXP <- c("logsd_heavy", "signed_ar1", "signed_direct")
for (name in DERIVED_EXP) {
  e <- exp(columns[[name]]$x)
  stopifnot(median_formulas_agree(e),
            all(sapply(WIDTHS, function(ci) endpoint_is_interior(e, ci))))
  expected <- rbind(expected, do.call(rbind, lapply(WIDTHS, function(ci)
    reference_row(paste0("exp:", name), "positive", e, ci))))
}

row_of <- function(name, ci) expected[expected$name == name & expected$ci == ci, ]

# The central case fails through the mean rule and the tail rule, and through
# nothing else.
r <- row_of("pos_heavy_mean", 0.95)
stopifnot(r$d_rhat == "passed", r$d_ess_bulk == "passed", r$d_ess_tail == "passed",
          r$d_mcse_rel_mean == "failed", r$d_khat == "failed",
          r$d_ess_lower == "passed", r$d_ess_upper == "passed")
# The tail-only case fails through k alone.
r <- row_of("pos_konly", 0.95)
stopifnot(r$d_rhat == "passed", r$d_ess_bulk == "passed", r$d_ess_tail == "passed",
          r$d_mcse_rel_mean == "passed", r$d_mcse_rel_sd == "passed",
          r$d_ess_lower == "passed", r$d_ess_upper == "passed", r$d_khat == "failed")
# The clustered case passes at 90% and 95% and fails at 99%.
for (ci in c(0.90, 0.95)) {
  r <- row_of("signed_cluster", ci)
  stopifnot(r$d_ess_lower == "passed", r$d_ess_upper == "passed")
}
r <- row_of("signed_cluster", 0.99)
stopifnot(r$d_ess_lower == "failed", r$d_ess_upper == "failed",
          r$d_rhat == "passed", r$d_ess_bulk == "passed", r$d_ess_tail == "passed",
          r$d_mcse_rel_sd == "passed")
# The near-zero correlation passes the signed rules; a relative rule would not.
r <- row_of("signed_zero", 0.95)
stopifnot(r$d_mcse_rel_sd == "passed", !r$rel_mean_rule_would_pass)
# The exponential of the log-scale heavy column fails through k alone, and
# the exponential of the autocorrelated column fails Part 1.
r <- row_of("exp:logsd_heavy", 0.95)
stopifnot(r$d_rhat == "passed", r$d_ess_bulk == "passed", r$d_ess_tail == "passed",
          r$d_mcse_rel_mean == "passed", r$d_mcse_rel_sd == "passed",
          r$d_ess_lower == "passed", r$d_ess_upper == "passed", r$d_khat == "failed")
r <- row_of("exp:signed_ar1", 0.95)
stopifnot(r$d_ess_bulk == "failed", r$d_mcse_rel_sd == "failed")
# The exponential of the light-tailed column passes every criterion of the
# positive class at every width.
for (ci in WIDTHS) {
  r <- row_of("exp:signed_direct", ci)
  stopifnot(r$d_rhat == "passed", r$d_ess_bulk == "passed", r$d_ess_tail == "passed",
            r$d_mcse_rel_mean == "passed", r$d_mcse_rel_sd == "passed",
            r$d_ess_lower == "passed", r$d_ess_upper == "passed", r$d_khat == "passed",
            r$khat_right < 0.3)
}
# The healthy columns pass everything at every width.
for (name in c("pos_light", "signed_zero", "signed_loglik", "signed_direct")) {
  for (ci in WIDTHS) {
    r <- row_of(name, ci)
    stopifnot(r$d_rhat == "passed", r$d_ess_bulk == "passed",
              r$d_ess_tail == "passed", r$d_mcse_rel_sd == "passed",
              r$d_ess_lower == "passed", r$d_ess_upper == "passed",
              r$d_mcse_rel_mean %in% c("passed", "not_applicable"),
              r$d_khat %in% c("passed", "not_applicable"))
  }
}

# ---------------------------------------------------------------------------
# Base draws: the generator of tests/helpers/PsyRATGammaGateFixture.m
# ---------------------------------------------------------------------------
# A Lehmer generator, state <- (48271 * state) mod (2^31 - 1), started at the
# seed. Every product is below 2^47 and so exact in a double. A uniform value
# is state / (2^31 - 1). One approximately standard normal value is the sum of
# twelve consecutive uniforms minus six (variance 12 * 1/12 = 1, range -6 to
# 6), accumulated from zero in the order the uniforms are produced. The
# values fill a draws-by-streams matrix row by row: all streams of draw 1,
# then all streams of draw 2. Rows are draws in chain-major order (the
# iterations of chain 1, then those of chain 2, and so on).
LCG_MODULUS <- 2147483647
LCG_MULTIPLIER <- 48271
BASE_STREAMS <- 64
base_normal <- function(seed, ndraws, nstreams = BASE_STREAMS) {
  stopifnot(seed >= 1, seed < LCG_MODULUS, seed == floor(seed))
  state <- seed
  z <- matrix(0, ndraws, nstreams)
  for (t in seq_len(ndraws)) {
    for (j in seq_len(nstreams)) {
      acc <- 0
      for (r in 1:12) {
        state <- (LCG_MULTIPLIER * state) %% LCG_MODULUS
        acc <- acc + state / LCG_MODULUS
      }
      z[t, j] <- acc - 6
    }
  }
  z
}

# A base stream must satisfy every criterion of the gate, for each use the
# helper makes of it. Every use is a positive affine map a + c * z with
# c > 0. R-hat, the effective sample sizes, the ratio of the standard error
# to the SD, and the right-tail k are unchanged by such a map. The ratio of
# the standard error to the mean is not, so it is checked for the map with
# the largest relative spread the helper uses for a positive parameter,
# 1 + 0.08 * z.
base_stream_ok <- function(z) {
  x <- matrix(z, ITERATIONS, CHAINS)
  pos <- 1 + 0.08 * x
  part1_ok(x) && all_widths_ok(x) &&
    mcse_mean(x) <= REL_TOL * sd(as.vector(x)) &&
    mcse_mean(pos) <= REL_TOL * abs(mean(pos)) &&
    khat_right(pos) < KHAT_MAX && all(pos > 0) &&
    median_formulas_agree(x) &&
    all(sapply(WIDTHS, function(ci) endpoint_is_interior(x, ci)))
}

# Seeds the helper uses: one per stratum of a synthetic result. A seed is
# accepted by a fixed rule (the first seed at or after the base whose 64
# streams, and the sum of streams 48 and 49 that forms the joint log
# likelihood, all pass), so the choice is reproducible and visible.
find_base_seed <- function(base_seed, max_tries = 50) {
  for (offset in seq_len(max_tries) - 1) {
    seed <- base_seed + offset
    z <- base_normal(seed, ITERATIONS * CHAINS)
    ok <- all(apply(z, 2, base_stream_ok)) && base_stream_ok(z[, 48] + z[, 49])
    if (ok) return(list(seed = seed, seeds_tried = offset + 1, z = z))
  }
  stop("No accepted base seed from ", base_seed)
}
base <- list(stratum1 = find_base_seed(20261101),
             stratum2 = find_base_seed(20261201))
base_check <- do.call(rbind, lapply(names(base), function(label) {
  z <- base[[label]]$z
  data.frame(label = label, seed = base[[label]]$seed,
             ndraws = nrow(z), stream = seq_len(ncol(z)),
             first = z[1, ], last = z[nrow(z), ], total = colSums(z),
             stringsAsFactors = FALSE)
}))

# ---------------------------------------------------------------------------
# Write the files
# ---------------------------------------------------------------------------
fmt17 <- function(v) ifelse(is.na(v), "NaN", sprintf("%.17g", v))

bin_path <- file.path(outdir, "special_draws.bin")
con <- file(bin_path, "wb")
for (name in names(columns)) {
  writeBin(as.vector(columns[[name]]$x), con, size = 8, endian = "little")
}
close(con)
con <- file(bin_path, "rb")
back <- readBin(con, "double", n = ITERATIONS * CHAINS * length(columns),
                size = 8, endian = "little")
close(con)
stopifnot(identical(back, unlist(lapply(columns, function(col) as.vector(col$x)),
                                 use.names = FALSE)))

columns_table <- data.frame(
  index = seq_along(columns),
  name = names(columns),
  class = sapply(columns, function(col) col$class),
  iterations = ITERATIONS,
  chains = CHAINS,
  seed = sapply(columns, function(col) col$seed),
  seeds_tried = sapply(columns, function(col) col$seeds_tried),
  construction = sapply(columns, function(col) col$construction),
  stringsAsFactors = FALSE
)
write.csv(columns_table, file.path(outdir, "columns.csv"), row.names = FALSE,
          quote = TRUE)

numeric_columns <- sapply(expected, is.numeric)
expected_text <- expected
for (name in names(expected)[numeric_columns]) {
  expected_text[[name]] <- fmt17(expected[[name]])
}
write.csv(expected_text, file.path(outdir, "expected.csv"), row.names = FALSE,
          quote = FALSE)

base_text <- base_check
for (name in c("first", "last", "total")) base_text[[name]] <- fmt17(base_check[[name]])
write.csv(base_text, file.path(outdir, "base_check.csv"), row.names = FALSE,
          quote = FALSE)

files <- c("special_draws.bin", "columns.csv", "expected.csv", "base_check.csv")
sha <- sapply(files, function(f) digest(file.path(outdir, f), algo = "sha256",
                                        file = TRUE))
info <- sessionInfo()
manifest <- list(
  generator = "generate_gate_fixtures.R",
  r_version = R.version.string,
  platform = info$platform,
  posterior_version = as.character(packageVersion("posterior")),
  thresholds = list(rhat_max = RHAT_MAX, ess_min = ESS_MIN, rel_tol = REL_TOL,
                    endpoint_ess_min = ENDPOINT_ESS_MIN, khat_max = KHAT_MAX),
  widths = WIDTHS,
  quantile_definition = "Hyndman-Fan definition 5 (R type = 5), as MATLAB quantile()",
  special_columns = lapply(columns, function(col)
    list(class = col$class, seed = col$seed, seeds_tried = col$seeds_tried,
         construction = col$construction)),
  derived_rows = paste0("exp:", DERIVED_EXP),
  base_generator = list(modulus = LCG_MODULUS, multiplier = LCG_MULTIPLIER,
                        streams = BASE_STREAMS, uniforms_per_value = 12,
                        seeds = lapply(base, function(b)
                          list(seed = b$seed, seeds_tried = b$seeds_tried))),
  sha256 = as.list(sha)
)
writeLines(toJSON(manifest, auto_unbox = TRUE, pretty = TRUE, digits = NA),
           file.path(outdir, "manifest.json"))

cat("Wrote", length(files) + 1, "files to", outdir, "\n")
print(expected[, c("name", "ci", "rhat", "ess_bulk", "ess_tail", "mcse_mean",
                   "ess_lower", "ess_upper", "khat_right")], digits = 5)
