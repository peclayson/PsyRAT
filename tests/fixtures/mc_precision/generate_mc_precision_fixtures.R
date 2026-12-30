#!/usr/bin/env Rscript
# Generator for the Monte Carlo precision fixtures in tests/fixtures/mc_precision/.
#
# Purpose
#   psyrat_mcmc_precision.m and psyrat_pareto_khat.m are checked against an
#   established package. This script draws a small set of seeded chains, asks
#   R package 'posterior' (version 1.6.0 is required and asserted below) for
#   the reference diagnostics, and writes the draws and the expected values.
#
# How to run (from any directory; output goes next to this script)
#   Rscript tests/fixtures/mc_precision/generate_mc_precision_fixtures.R
#
# What it writes
#   <case>.csv            draws, iterations in rows and chains in columns
#   <case>.bin            the same doubles: IEEE 754 float64, little endian,
#                         column major. The MATLAB tests read this file.
#   ar1_permutation.csv   one fixed within-chain reordering for case 'ar1'
#   dimensions.csv        rows and columns of every .bin file
#   expected.csv          reference values, one row per case
#   manifest.json         versions, sessionInfo(), seeds, verified properties,
#                         and SHA-256 of every file written
#
# Reproducibility
#   Every case sets its own seed. No timestamp is written, so a rerun under the
#   same R and package versions reproduces every file byte for byte.
#
# Why the draws are rounded to 10 significant digits
#   A draw with at most 15 significant decimal digits is recovered exactly by
#   any correctly rounding decimal parser, so the .csv and the .bin hold the
#   same doubles. The script asserts this for R; TestMcmcPrecision asserts it
#   for MATLAB.

suppressPackageStartupMessages({
  library(posterior)
  library(jsonlite)
  library(digest)
})

stopifnot(as.character(packageVersion("posterior")) == "1.6.0")

# ---------------------------------------------------------------------------
# Output directory: the directory that holds this script.
# ---------------------------------------------------------------------------
script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
stopifnot(length(script_arg) == 1)
outdir <- dirname(normalizePath(sub("^--file=", "", script_arg)))

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

# Round to 10 significant digits through a decimal string, so that the stored
# double is the double nearest to a 10-digit decimal.
round10 <- function(x) {
  y <- as.numeric(sprintf("%.9e", x))
  dim(y) <- dim(x)
  y
}

# Three ways to compute the median of an even number of draws. The folded
# split R-hat ranks |x - median|, and the two middle draws are tied at that
# distance in exact arithmetic. A one-unit-in-the-last-place difference in the
# median can therefore reorder them. Each case must be insensitive to the
# formula, so the expected R-hat does not depend on how a platform averages
# the two middle values.
median_formulas_agree <- function(x) {
  s <- sort(as.vector(x))
  n <- length(s)
  stopifnot(n %% 2 == 0)
  a <- s[n / 2]
  b <- s[n / 2 + 1]
  m <- c(median(x), a + (b - a) / 2, (a + b) / 2)
  all(m == m[1])
}

# Share of the sum of positive draws that the largest 1% of draws contribute.
# This is PsyRAT's own descriptive rule (see psyrat_mcmc_precision.m), computed
# here independently of the MATLAB code. It is not a 'posterior' function.
top1_share <- function(x) {
  v <- sort(as.vector(x), decreasing = TRUE)
  m <- ceiling(length(v) / 100)
  positive_total <- sum(v[v > 0])
  if (positive_total <= 0) return(NA_real_)
  sum(pmax(v[seq_len(m)], 0)) / positive_total
}

# Largest number of consecutive, exactly equal draws within any one chain
# (1 when no draw repeats its predecessor). This is PsyRAT's own descriptive
# rule, computed here with rle() independently of the MATLAB code.
longest_repeat_run <- function(x) {
  max(apply(x, 2, function(chain) max(rle(chain)$lengths)))
}

# Reference values for one draws matrix.
#   thr          two stated indicator thresholds (lower, upper)
#   tail_pinned  an explicitly pinned tail length for pareto_khat
reference_row <- function(name, x, thr, tail_pinned) {
  n_total <- length(x)
  q <- unname(quantile(as.vector(x), c(0.025, 0.975), type = 7))
  ess_q <- unname(ess_quantile(x, c(0.025, 0.975)))

  # Package default: r_eff = ess_tail / ndraws, tail length from that r_eff.
  r_eff_default <- ess_tail(x) / n_total
  ndraws_tail_default <- posterior:::ps_tail_length(n_total, r_eff_default)

  # Pinned tail length. cutoff and sigma are not returned by pareto_khat, so
  # they come from the package's own internal fit on the same tail.
  s <- sort(as.vector(x))
  ids <- (n_total - tail_pinned + 1):n_total
  cutoff_pinned <- s[n_total - tail_pinned]
  fit_pinned <- posterior:::gpdfit(s[ids] - cutoff_pinned, sort_x = FALSE)
  k_pinned <- suppressWarnings(
    pareto_khat(x, tail = "right", ndraws_tail = tail_pinned))
  stopifnot(identical(as.numeric(fit_pinned$k), as.numeric(k_pinned)))

  data.frame(
    name = name,
    iterations = nrow(x),
    chains = ncol(x),
    draw_mean = mean(x),
    draw_sd = sd(as.vector(x)),
    rhat = rhat(x),
    ess_bulk = ess_bulk(x),
    ess_tail = ess_tail(x),
    ess_mean = ess_mean(x),
    mcse_mean = mcse_mean(x),
    thr_lo = thr[1],
    thr_hi = thr[2],
    ess_ind_lo = ess_basic((x <= thr[1]) * 1),
    ess_ind_hi = ess_basic((x <= thr[2]) * 1),
    q025 = q[1],
    q975 = q[2],
    ess_q025 = ess_q[1],
    ess_q975 = ess_q[2],
    r_eff_default = r_eff_default,
    ndraws_tail_default = ndraws_tail_default,
    khat_right_default = suppressWarnings(pareto_khat(x, tail = "right")),
    khat_left_default = suppressWarnings(pareto_khat(x, tail = "left")),
    khat_both_default = suppressWarnings(pareto_khat(x, tail = "both")),
    khat_right_reff1 = suppressWarnings(
      pareto_khat(x, tail = "right", r_eff = 1)),
    ndraws_tail_pinned = tail_pinned,
    khat_right_pinned = k_pinned,
    cutoff_right_pinned = cutoff_pinned,
    sigma_right_pinned = fit_pinned$sigma,
    top1_share = top1_share(x),
    longest_repeat_run = longest_repeat_run(x),
    stringsAsFactors = FALSE
  )
}

# Write one draws matrix as .csv and .bin and confirm they hold equal doubles.
write_case <- function(name, x) {
  csv_path <- file.path(outdir, paste0(name, ".csv"))
  bin_path <- file.path(outdir, paste0(name, ".bin"))
  text <- matrix(sprintf("%.10g", x), nrow(x), ncol(x))
  write.table(text, csv_path, sep = ",", quote = FALSE,
              row.names = FALSE, col.names = FALSE)
  con <- file(bin_path, "wb")
  writeBin(as.vector(x), con, size = 8, endian = "little")
  close(con)
  # colClasses keeps integer-valued cases (the Poisson counts) as doubles.
  back_csv <- as.matrix(read.csv(csv_path, header = FALSE,
                                 colClasses = "numeric"))
  con <- file(bin_path, "rb")
  back_bin <- readBin(con, "double", n = length(x), size = 8, endian = "little")
  close(con)
  stopifnot(identical(as.vector(unname(back_csv)), as.vector(x)))
  stopifnot(identical(back_bin, as.vector(x)))
}

# ---------------------------------------------------------------------------
# Cases
# ---------------------------------------------------------------------------
cases <- list()
seeds <- list()
add_case <- function(name, seed, build, thr, tail_pinned = 100) {
  set.seed(seed)
  x <- round10(build())
  stopifnot(all(is.finite(x)), median_formulas_agree(x))
  cases[[name]] <<- list(x = x, thr = thr, tail_pinned = tail_pinned)
  seeds[[name]] <<- seed
}

# Some cases need a property that holds for only part of the seeds (a frozen
# stretch that the convergence diagnostics miss; a tail shape on a chosen
# side of 0.5). For those the seed is found by a fixed rule, so the choice is
# reproducible and visible: start at base_seed and take the first seed whose
# draws satisfy accept(). The seed used and the number tried go into the
# manifest.
seed_search <- list()
add_case_first_seed <- function(name, base_seed, build, accept, thr,
                                tail_pinned = 100, max_tries = 50) {
  for (offset in seq_len(max_tries) - 1) {
    set.seed(base_seed + offset)
    x <- round10(build())
    if (median_formulas_agree(x) && accept(x)) {
      add_case(name, base_seed + offset, build, thr, tail_pinned)
      seed_search[[name]] <<- list(base_seed = base_seed,
                                   seeds_tried = offset + 1)
      return(invisible(NULL))
    }
  }
  stop("No accepted seed for case ", name)
}
khat_right <- function(x) suppressWarnings(pareto_khat(x, tail = "right"))

# 1. Well-mixed standard normal chains.
add_case("normal_iid", 2026111901,
         function() matrix(rnorm(2000), 500, 4), thr = c(-1.9, 1.9))

# 2. Strongly autocorrelated stationary AR(1) chains, coefficient 0.9.
ar1_chain <- function(n, phi) {
  e <- rnorm(n)
  out <- numeric(n)
  out[1] <- e[1]
  for (t in 2:n) out[t] <- phi * out[t - 1] + sqrt(1 - phi^2) * e[t]
  out
}
add_case("ar1", 2026111902,
         function() sapply(1:4, function(chain) ar1_chain(1000, 0.9)),
         thr = c(-1.9, 1.9))

# 3. Tail-driven positive case: independent Pareto draws with minimum 1 and
#    shape 1.25, so the population mean exists (5) and the variance does not.
#    The population generalized-Pareto shape of the upper tail is 1/1.25 = 0.8.
add_case("heavy_positive", 2026111903,
         function() matrix(runif(4000)^(-1 / 1.25), 1000, 4),
         thr = c(1.02, 19))

# 4. Light-tailed positive case: independent gamma draws, shape 4 and rate 2.
add_case("light_positive", 2026111904,
         function() matrix(rgamma(2000, shape = 4, rate = 2), 500, 4),
         thr = c(0.55, 4.4))

# 5. Exact ties on a grid of 0.1. Both thresholds are values on the grid, so
#    the indicator convention (x <= t, not x < t) is exercised.
add_case("ties_fine", 2026111905,
         function() matrix(round(rnorm(2000) * 10) / 10, 500, 4),
         thr = c(-1.9, 1.9))

# 6. Coarse ties: Poisson counts. More than a quarter of the upper tail is tied
#    with the tail cutoff, so the generalized-Pareto profile is undefined.
add_case("ties_poisson", 2026111906,
         function() matrix(rpois(2000, 3), 500, 4), thr = c(0, 7))

# 7. Bounded case in (0, 1): independent Beta(8, 2) draws.
add_case("bounded01", 2026111907,
         function() matrix(rbeta(2000, 8, 2), 500, 4), thr = c(0.48, 0.97))

# 8. Chains with different locations: chain 4 is shifted by 1.5.
add_case("shifted_chains", 2026111908, function() {
  x <- matrix(rnorm(2000), 500, 4)
  x[, 4] <- x[, 4] + 1.5
  x
}, thr = c(-1.7, 2.7))

# 9. One stuck chain: chain 3 sits at the pooled median of the other chains.
add_case("stuck_chain", 2026111909, function() {
  x <- matrix(rnorm(2000), 500, 4)
  x[, 3] <- median(x[, -3])
  x
}, thr = c(-1.9, 1.9))

# 10. Short case: 200 draws, the branch of the default tail-length rule for
#     at most 225 draws. 200 is divisible by 5 (see the README).
add_case("short_exp", 2026111910,
         function() matrix(rexp(200), 50, 4), thr = c(0.03, 3.5),
         tail_pinned = 30)

# 11. Odd iteration count: stationary AR(1), coefficient 0.7, 501 iterations.
#     Splitting a chain of odd length leaves its middle draw out.
add_case("odd_ar1", 2026111913,
         function() sapply(1:4, function(chain) ar1_chain(501, 0.7)),
         thr = c(-1.9, 1.9))

# 12. Antithetic case: within each chain every even draw is the negative of
#     the draw before it. The autocorrelation sum is far below 1, so the
#     effective sample size reaches its cap of N * log10(N).
add_case("antithetic", 2026111914, function() {
  x <- matrix(rnorm(800), 200, 4)
  x[seq(2, 200, 2), ] <- -x[seq(1, 199, 2), ]
  x
}, thr = c(-1.9, 1.9), tail_pinned = 50)

# 13. Alternating case: every chain alternates between about 6 and about 4
#     (noise SD 0.001). The lag-1 autocorrelation is so close to -1 that no
#     lag pair beyond lags 0 and 1 is examined, and the package's value for
#     the mean is N / 2. The lower stated threshold, 5, separates the two
#     levels, so its indicator alternates exactly. The offset of 5 keeps the
#     two middle draws on the same side of zero for the median check.
add_case("alternating", 2026111915, function() {
  5 + matrix(rep(c(1, -1), 100) + rnorm(800, sd = 1e-3), 200, 4)
}, thr = c(5, 6.0005), tail_pinned = 50)

# 14. Frozen stretch: standard normal draws with chain 3 held at its 400th
#     draw for iterations 401 to 500 (the last 20%). The accepted seed is the
#     first for which R-hat and bulk and tail ESS all stay on the passing side
#     of the usual thresholds, which is the situation the run length is for.
add_case_first_seed("frozen_tail", 2026111916, function() {
  x <- matrix(rnorm(2000), 500, 4)
  x[401:500, 3] <- x[400, 3]
  x
}, accept = function(x) {
  rhat(x) < 1.01 && ess_bulk(x) >= 400 && ess_tail(x) >= 400
}, thr = c(-1.9, 1.9))

# 15, 16. Tail shape near the decision line: independent Pareto draws with
#     minimum 1 and shape 2 (population k = 0.5), 250 by 4. One accepted
#     seed has its default k between 0.4 and 0.5, the other between 0.5
#     and 0.6.
pareto_shape2 <- function() matrix(runif(1000)^(-1 / 2), 250, 4)
add_case_first_seed("khat_below_half", 2026111930, pareto_shape2,
                    accept = function(x) {
                      k <- khat_right(x)
                      k > 0.4 && k < 0.5
                    }, thr = c(1.02, 6), tail_pinned = 60)
add_case_first_seed("khat_above_half", 2026111931, pareto_shape2,
                    accept = function(x) {
                      k <- khat_right(x)
                      k > 0.5 && k < 0.6
                    }, thr = c(1.02, 6), tail_pinned = 60)

# Fixed within-chain reordering for the autocorrelated case. Each column is a
# permutation of 1..1000 and reorders the matching chain.
set.seed(2026111911)
ar1_perm <- sapply(1:4, function(chain) sample.int(1000))
seeds[["ar1_permutation"]] <- 2026111911
x_ar1 <- cases[["ar1"]]$x
x_ar1_perm <- sapply(1:4, function(chain) x_ar1[ar1_perm[, chain], chain])
stopifnot(median_formulas_agree(x_ar1_perm))

# ---------------------------------------------------------------------------
# Reference values
# ---------------------------------------------------------------------------
# posterior warns when it caps an effective sample size. Two cases are built
# to reach the cap, so that one warning is expected and is muffled; any
# other warning is still shown.
muffle_cap_warning <- function(expr) {
  withCallingHandlers(expr, warning = function(w) {
    if (grepl("ESS has been capped", conditionMessage(w), fixed = TRUE)) {
      invokeRestart("muffleWarning")
    }
  })
}
rows <- lapply(names(cases), function(name) {
  muffle_cap_warning(
    with(cases[[name]], reference_row(name, x, thr, tail_pinned)))
})
rows[[length(rows) + 1]] <- reference_row(
  "ar1_permuted", x_ar1_perm, cases[["ar1"]]$thr, cases[["ar1"]]$tail_pinned)
expected <- do.call(rbind, rows)
rownames(expected) <- expected$name
value <- function(name, column) expected[name, column]

# ---------------------------------------------------------------------------
# Properties each case was built to have. A failure stops the script, so a
# regenerated fixture cannot silently lose the property a test relies on.
# ---------------------------------------------------------------------------
rel_mcse <- function(name) {
  value(name, "mcse_mean") / abs(value(name, "draw_mean"))
}

# Tail-driven case: unremarkable by R-hat and bulk ESS, imprecise in the mean.
stopifnot(value("heavy_positive", "ess_bulk") > 2000,
          value("heavy_positive", "rhat") < 1.01,
          rel_mcse("heavy_positive") > 0.05,
          value("heavy_positive", "khat_right_default") >= 0.5)
# Light-tailed positive case: precise mean, small k.
stopifnot(value("light_positive", "khat_right_default") < 0.25,
          rel_mcse("light_positive") < 0.05)
# Autocorrelated case: reordering within chains removes the autocorrelation.
stopifnot(value("ar1", "ess_mean") < 400,
          value("ar1_permuted", "ess_mean") > 5 * value("ar1", "ess_mean"))
# Different locations: R-hat fails.
stopifnot(value("shifted_chains", "rhat") > 1.1)
# Stuck chain: the package returns finite values, and several look acceptable.
stopifnot(is.finite(value("stuck_chain", "rhat")),
          value("stuck_chain", "ess_bulk") > 400,
          value("stuck_chain", "mcse_mean") <
            0.05 * value("stuck_chain", "draw_sd"))
# Coarse ties: the package reports an infinite k for the undefined profile.
stopifnot(is.infinite(value("ties_poisson", "khat_right_default")))
# Short case: the default tail length is exactly ndraws / 5 = 40.
stopifnot(value("short_exp", "ndraws_tail_default") == 40)

# Odd case: the iteration count is odd, so the middle draw is left out.
stopifnot(value("odd_ar1", "iterations") %% 2 == 1)
# Antithetic case: bulk and mean ESS sit at the cap N * log10(N).
cap_800 <- 800 * log10(800)
stopifnot(abs(value("antithetic", "ess_bulk") / cap_800 - 1) < 1e-12,
          abs(value("antithetic", "ess_mean") / cap_800 - 1) < 1e-12)
# Alternating case: the mean ESS and the ESS of the exactly alternating
# indicator are N / 2; neither is at the cap.
stopifnot(value("alternating", "ess_mean") == 400,
          value("alternating", "ess_ind_lo") == 400)
# Frozen stretch: the run is the 400th draw and its 100 repeats, and the
# convergence diagnostics are on the passing side.
stopifnot(value("frozen_tail", "longest_repeat_run") == 101,
          value("frozen_tail", "rhat") < 1.01,
          value("frozen_tail", "ess_bulk") >= 400,
          value("frozen_tail", "ess_tail") >= 400)
# Continuous cases have no repeated draw; the stuck chain is one long run.
stopifnot(value("normal_iid", "longest_repeat_run") == 1,
          value("heavy_positive", "longest_repeat_run") == 1,
          value("stuck_chain", "longest_repeat_run") == 500,
          value("ties_poisson", "longest_repeat_run") > 1)
# Tail shape on each side of the decision line.
stopifnot(value("khat_below_half", "khat_right_default") > 0.4,
          value("khat_below_half", "khat_right_default") < 0.5,
          value("khat_above_half", "khat_right_default") > 0.5,
          value("khat_above_half", "khat_right_default") < 0.6)
# The pinned tail length differs from the default one in every case, so a
# test at the pinned length is not also a test at the default length.
stopifnot(all(expected$ndraws_tail_default != expected$ndraws_tail_pinned))

# Swapping whole chains leaves the mean diagnostics unchanged up to rounding.
x_swapped <- x_ar1[, c(3, 1, 4, 2)]
swap_rel_diff <- max(
  abs(ess_mean(x_swapped) / value("ar1", "ess_mean") - 1),
  abs(mcse_mean(x_swapped) / value("ar1", "mcse_mean") - 1))
stopifnot(swap_rel_diff < 1e-12)

# A documented difference from the package, recorded for the README: with at
# most 225 draws and a count not divisible by 5, the package's default tail
# length is fractional and its index arithmetic leaves the largest draw out
# of the tail.
set.seed(2026111912)
x_quirk <- matrix(rexp(202), 101, 2)
quirk <- list(
  seed = 2026111912,
  ndraws = 202,
  package_default_tail_length = posterior:::ps_tail_length(202, 1),
  khat_package_default = pareto_khat(x_quirk, tail = "right"),
  khat_top_40_including_maximum =
    pareto_khat(x_quirk, tail = "right", ndraws_tail = 40)
)
seeds[["short_sample_quirk_illustration"]] <- 2026111912

# ---------------------------------------------------------------------------
# Write files
# ---------------------------------------------------------------------------
for (name in names(cases)) write_case(name, cases[[name]]$x)

write.table(ar1_perm, file.path(outdir, "ar1_permutation.csv"), sep = ",",
            quote = FALSE, row.names = FALSE, col.names = FALSE)

dimensions <- data.frame(
  name = names(cases),
  rows = vapply(cases, function(case) nrow(case$x), 1L),
  columns = vapply(cases, function(case) ncol(case$x), 1L))
write.csv(dimensions, file.path(outdir, "dimensions.csv"),
          row.names = FALSE, quote = FALSE)

# expected.csv: 17 significant digits recover a double exactly. Missing values
# are written as NaN and infinities as Inf, which MATLAB readtable accepts.
format_value <- function(v) {
  if (is.character(v)) return(v)
  out <- sprintf("%.17g", v)
  out[is.na(v)] <- "NaN"
  out[is.infinite(v) & v > 0] <- "Inf"
  out[is.infinite(v) & v < 0] <- "-Inf"
  out
}
expected_text <- as.data.frame(lapply(expected, format_value),
                               stringsAsFactors = FALSE)
write.csv(expected_text, file.path(outdir, "expected.csv"),
          row.names = FALSE, quote = FALSE)

# ---------------------------------------------------------------------------
# Manifest
# ---------------------------------------------------------------------------
written <- c(paste0(names(cases), ".csv"), paste0(names(cases), ".bin"),
             "ar1_permutation.csv", "dimensions.csv", "expected.csv")
sha256 <- vapply(written, function(f) {
  digest(file.path(outdir, f), algo = "sha256", file = TRUE)
}, "")

properties <- lapply(expected$name, function(name) {
  list(
    rhat = value(name, "rhat"),
    ess_bulk = value(name, "ess_bulk"),
    ess_tail = value(name, "ess_tail"),
    ess_mean = value(name, "ess_mean"),
    mcse_mean_over_abs_mean = rel_mcse(name),
    mcse_mean_over_sd = value(name, "mcse_mean") / value(name, "draw_sd"),
    khat_right_default = value(name, "khat_right_default"),
    ndraws_tail_default = value(name, "ndraws_tail_default"),
    top1_share = value(name, "top1_share"),
    longest_repeat_run = value(name, "longest_repeat_run"))
})
names(properties) <- expected$name

manifest <- list(
  generator = "generate_mc_precision_fixtures.R",
  r_version = R.version.string,
  rng_kind = RNGkind(),
  package_versions = list(
    posterior = as.character(packageVersion("posterior")),
    matrixStats = as.character(packageVersion("matrixStats")),
    checkmate = as.character(packageVersion("checkmate")),
    jsonlite = as.character(packageVersion("jsonlite")),
    digest = as.character(packageVersion("digest"))),
  reference_functions = c(
    "posterior::rhat", "posterior::ess_bulk", "posterior::ess_tail",
    "posterior::ess_mean", "posterior::mcse_mean", "posterior::ess_basic",
    "posterior::ess_quantile", "posterior::pareto_khat",
    "posterior:::ps_tail_length", "posterior:::gpdfit",
    "stats::quantile (type 7)"),
  binary_format = list(dtype = "IEEE754 float64", byte_order = "little endian",
                       array_order = "column major"),
  draw_rounding = "10 significant decimal digits",
  seeds = seeds,
  seed_search = seed_search,
  verified_properties = properties,
  chain_swap_max_relative_difference = swap_rel_diff,
  short_sample_quirk_illustration = quirk,
  sha256 = as.list(sha256),
  session_info = capture.output(sessionInfo())
)
writeLines(toJSON(manifest, auto_unbox = TRUE, pretty = TRUE, digits = NA,
                  na = "string"),
           file.path(outdir, "manifest.json"))

cat("Wrote", length(written) + 1, "files to", outdir, "\n")
