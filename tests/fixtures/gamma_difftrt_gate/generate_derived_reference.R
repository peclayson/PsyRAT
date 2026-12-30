#!/usr/bin/env Rscript
# Reference diagnostics for CALCULATOR-DERIVED quantities of the Gamma 15/16
# gate tests (tests/TestGammaDifftrtGate.m, testDerivedVectorsAgreeWithPosterior).
#
# Purpose
#   generate_gate_fixtures.R gives reference values for stored parameters and
#   for the exponential of one. It cannot give them for a quantity that only
#   the toolbox's calculators can form (a coefficient of the group surface, a
#   cross-event covariance, a difference variance), because R has no copy of
#   those calculators. For such quantities the per-draw vectors are exported
#   from MATLAB instead, in chain order, by
#       PsyRATGammaGateFixture.exportDerived()
#   (tests/helpers/PsyRATGammaGateFixture.m), which writes
#       derived_draws.bin     float64, little endian, column major:
#                             iterations x chains x quantities
#       derived_columns.csv   index, name, class, iterations, chains
#   This script reads those two files and writes derived_expected.csv: for
#   each vector, R-hat, bulk and tail effective sample size, the Monte Carlo
#   standard error of the mean, the interval endpoints at the 95% width as
#   the toolbox computes them, the indicator effective sample size at each
#   endpoint, the right-tail k for the positive class, and the decision of
#   every criterion of the gate, from R package posterior 1.6.0.
#
# What this establishes, and what it does not
#   The gate's table must hold these numbers for these quantities. That checks
#   that the gate brings a calculator-derived vector into chain order and
#   applies the right estimators and rules to it. It does NOT check the
#   calculators: R is handed their output.
#
# How to run (after the MATLAB export; output goes next to this script)
#   Rscript tests/fixtures/gamma_difftrt_gate/generate_derived_reference.R
#
# The thresholds are those of the specification of the gate
# (R4_SPEC_CONSOLIDATED.md, section 3.2), written out here so that the
# expected decisions are independent of the MATLAB code.

suppressPackageStartupMessages({
  library(posterior)
  library(jsonlite)
  library(digest)
})
stopifnot(as.character(packageVersion("posterior")) == "1.6.0")

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
stopifnot(length(script_arg) == 1)
outdir <- dirname(normalizePath(sub("^--file=", "", script_arg)))

RHAT_MAX <- 1.01          # Part 1
ESS_MIN <- 400            # Part 1, bulk and tail
MCSE_ABS_MAX <- 0.005     # Part 2, bounded
REL_TOL <- 0.05           # Part 2, positive and signed
ENDPOINT_ESS_MIN <- 1000  # Part 2, positive and signed
KHAT_MAX <- 0.5           # Part 2, positive
CI <- 0.95                # the width of PsyRATGammaGateFixture.DerivedSel

cols_path <- file.path(outdir, "derived_columns.csv")
bin_path <- file.path(outdir, "derived_draws.bin")
if (!file.exists(cols_path) || !file.exists(bin_path)) {
  stop("derived_columns.csv and derived_draws.bin are missing. Run ",
       "PsyRATGammaGateFixture.exportDerived() in MATLAB first.")
}
cols <- read.csv(cols_path, stringsAsFactors = FALSE)
stopifnot(nrow(cols) >= 1, length(unique(cols$iterations)) == 1,
          length(unique(cols$chains)) == 1,
          all(cols$class %in% c("bounded", "positive", "signed")))
iterations <- cols$iterations[1]
chains <- cols$chains[1]
n <- iterations * chains * nrow(cols)
con <- file(bin_path, "rb")
draws <- readBin(con, "double", n = n + 1, size = 8, endian = "little")
close(con)
stopifnot(length(draws) == n, all(is.finite(draws)))
draws <- array(draws, c(iterations, chains, nrow(cols)))

# MATLAB's quantile() is definition 5 of Hyndman and Fan (R's type = 5).
endpoints <- function(x, ci) {
  edge <- (1 - ci) / 2
  unname(quantile(as.vector(x), c(edge, 1 - edge), type = 5))
}
top1_share <- function(x) {
  v <- sort(as.vector(x), decreasing = TRUE)
  m <- ceiling(length(v) / 100)
  positive_total <- sum(v[v > 0])
  if (positive_total <= 0) return(NA_real_)
  sum(pmax(v[seq_len(m)], 0)) / positive_total
}
outcome <- function(value_ok, available = TRUE) {
  if (!isTRUE(available)) return("unavailable")
  if (isTRUE(value_ok)) "passed" else "failed"
}
na <- "not_applicable"

reference_row <- function(name, class, x) {
  thr <- endpoints(x, CI)
  m <- mean(x)
  s <- sd(as.vector(x))
  se <- mcse_mean(x)
  k <- if (class == "positive")
    as.numeric(suppressWarnings(pareto_khat(x, tail = "right"))) else NA_real_
  ess_lo <- ess_basic((x <= thr[1]) * 1)
  ess_hi <- ess_basic((x <= thr[2]) * 1)
  rel <- class %in% c("positive", "signed")
  data.frame(
    name = name, class = class, ci = CI,
    iterations = nrow(x), chains = ncol(x),
    draw_mean = m, draw_sd = s,
    rhat = rhat(x), ess_bulk = ess_bulk(x), ess_tail = ess_tail(x),
    ess_mean = ess_mean(x), mcse_mean = se,
    thr_lower = thr[1], thr_upper = thr[2],
    ess_lower = ess_lo, ess_upper = ess_hi,
    khat_right = k,
    top1_share = if (class == "positive") top1_share(x) else NA_real_,
    d_rhat = outcome(rhat(x) < RHAT_MAX),
    d_ess_bulk = outcome(ess_bulk(x) >= ESS_MIN),
    d_ess_tail = outcome(ess_tail(x) >= ESS_MIN),
    d_mcse_abs = if (class == "bounded") outcome(se <= MCSE_ABS_MAX) else na,
    d_mcse_rel_mean = if (class == "positive") outcome(se <= REL_TOL * abs(m)) else na,
    d_mcse_rel_sd = if (rel) outcome(se <= REL_TOL * s) else na,
    d_ess_lower = if (rel) outcome(ess_lo >= ENDPOINT_ESS_MIN) else na,
    d_ess_upper = if (rel) outcome(ess_hi >= ENDPOINT_ESS_MIN) else na,
    d_khat = if (class == "positive") outcome(k < KHAT_MAX, is.finite(k)) else na,
    stringsAsFactors = FALSE
  )
}

expected <- do.call(rbind, lapply(seq_len(nrow(cols)), function(j)
  reference_row(cols$name[j], cols$class[j], draws[, , j])))

fmt17 <- function(v) ifelse(is.na(v), "NaN", sprintf("%.17g", v))
text <- expected
for (name in names(expected)[sapply(expected, is.numeric)]) {
  text[[name]] <- fmt17(expected[[name]])
}
# Names hold commas (sigma_p,12(0)), so text fields are quoted.
write.csv(text, file.path(outdir, "derived_expected.csv"), row.names = FALSE,
          quote = which(sapply(expected, is.character)))

manifest <- list(
  generator = "generate_derived_reference.R",
  r_version = R.version.string,
  posterior_version = as.character(packageVersion("posterior")),
  ci = CI,
  sha256 = list(
    derived_draws.bin = digest(bin_path, algo = "sha256", file = TRUE),
    derived_columns.csv = digest(cols_path, algo = "sha256", file = TRUE),
    derived_expected.csv = digest(file.path(outdir, "derived_expected.csv"),
                                  algo = "sha256", file = TRUE)))
writeLines(toJSON(manifest, auto_unbox = TRUE, pretty = TRUE, digits = NA),
           file.path(outdir, "derived_manifest.json"))
cat("Wrote derived_expected.csv for", nrow(cols), "vectors\n")
print(expected[, c("name", "class", "rhat", "ess_bulk", "mcse_mean", "khat_right")], digits = 5)
