# Monte Carlo precision reference fixtures

Reference arrays and expected values for `psyrat_mcmc_precision.m` and
`psyrat_pareto_khat.m` (both in `subroutines/estimation/`). The tests are in
`tests/TestMcmcPrecision.m`. `psyrat_nuts_diag.m` is tested on hand-computed
arrays and has no fixture here.

The expected values are produced by R package `posterior` 1.6.0 through the
generator in this folder, which takes no input from the MATLAB code. They are
an external reference and are never adjusted to the MATLAB output. Agreement
shows that the same estimators were implemented. It does not show that any
fit is adequate or that any threshold is the right one.

## Files

| File | Content |
|---|---|
| `generate_mc_precision_fixtures.R` | Seeded generator. Writes every other file except this README. |
| `<case>.bin` | Draws as IEEE 754 float64, little endian, column major. The tests read these. |
| `<case>.csv` | The same draws as text, iterations in rows and chains in columns, no header. |
| `dimensions.csv` | Rows and columns of each `.bin` file. |
| `ar1_permutation.csv` | A fixed reordering for case `ar1`: each column is a permutation of 1 to 1000 that reorders the matching chain. |
| `expected.csv` | One row of reference values per case, 17 significant digits. |
| `manifest.json` | R and package versions, `sessionInfo()`, seeds, the seed-search record, the verified properties below, and the SHA-256 of every file written. |

Draws are rounded to 10 significant digits before anything is computed, so
that the `.csv` and `.bin` copies hold identical doubles under any correctly
rounding decimal parser. The generator asserts this for R. A separate check
with Python 3 (`float`, which rounds correctly) confirmed it for all sixteen
cases when the fixtures were generated. `TestMcmcPrecision` asserts it for
MATLAB.

## Regenerating

```
Rscript tests/fixtures/mc_precision/generate_mc_precision_fixtures.R
```

The script needs R with `posterior` 1.6.0 (it stops on any other version),
`jsonlite`, and `digest`. It writes next to itself. It writes no timestamp,
so a rerun under the same R and package versions reproduces every file byte
for byte; compare the SHA-256 values in `manifest.json`. The fixtures here
were generated with R 4.4.2 on aarch64 macOS, with `matrixStats` 1.4.1 and
`checkmate` 2.3.2 as the versions `posterior` used.

Do not edit `expected.csv` by hand, and do not regenerate it to make a
failing MATLAB test pass. A disagreement is a finding to investigate.

## What defines the expected values

| Column of `expected.csv` | Source |
|---|---|
| `draw_mean`, `draw_sd` | `mean`, `sd` over all draws |
| `rhat` | `posterior::rhat` (rank-normalized split R-hat, larger of bulk and folded) |
| `ess_bulk`, `ess_tail`, `ess_mean` | `posterior::ess_bulk`, `ess_tail`, `ess_mean` |
| `mcse_mean` | `posterior::mcse_mean` |
| `thr_lo`, `thr_hi` | Two stated thresholds per case, short decimals chosen near the 2.5% and 97.5% points |
| `ess_ind_lo`, `ess_ind_hi` | `posterior::ess_basic` of the indicator `x <= threshold` at the stated thresholds |
| `q025`, `q975` | `stats::quantile`, type 7, of the pooled draws |
| `ess_q025`, `ess_q975` | `posterior::ess_quantile` at 0.025 and 0.975, the second reference for the indicator ESS |
| `r_eff_default` | `ess_tail / ndraws`, the package default relative efficiency |
| `ndraws_tail_default` | `posterior:::ps_tail_length(ndraws, r_eff_default)` |
| `khat_right_default`, `khat_left_default`, `khat_both_default` | `posterior::pareto_khat` with only `tail` given |
| `khat_right_reff1` | `pareto_khat(tail = "right", r_eff = 1)` |
| `ndraws_tail_pinned`, `khat_right_pinned` | `pareto_khat(tail = "right", ndraws_tail = ...)` |
| `cutoff_right_pinned`, `sigma_right_pinned` | The cutoff and the scale from `posterior:::gpdfit` on the pinned tail. `pareto_khat` does not return them; the generator asserts that this fit reproduces `khat_right_pinned` exactly. |
| `top1_share` | Not a package value. PsyRAT's own rule (share of the sum of positive draws held by the `ceiling(N/100)` largest draws), computed in R independently of the MATLAB code. |
| `longest_repeat_run` | Not a package value. The largest number of consecutive, exactly equal draws within any one chain, computed in R with `rle` independently of the MATLAB code. |

The conventions in the MATLAB code were confirmed by reading the installed
source of `posterior` 1.6.0 (printed with `Rscript -e`): `rhat.default`,
`.rhat`, `ess_bulk.default`, `ess_tail.default`, `ess_mean.default`,
`ess_basic.default`, `ess_quantile.default`, `.ess_quantile`,
`mcse_mean.default`, `.ess`, `.split_chains`, `z_scale`,
`backtransform_ranks`, `fold_draws`, `should_return_NA`, `is_constant`,
`autocovariance`, `pareto_khat.default`, `pareto_smooth.default`,
`.pareto_smooth_tail`, `ps_tail_length`, `gpdfit`, and `pareto_diags_na`;
and `stats:::quantile.default` (type 7) and `stats::median.default` in
R 4.4.2.

## Cases

All cases have four chains. The properties were computed by the generator
and are asserted in it, so a regenerated fixture cannot lose them unnoticed.
Values are rounded here; `expected.csv` and `manifest.json` have full
precision. "Relative MCSE" is `mcse_mean / abs(mean)`.

| Case | Draws | Construction | R-hat | Bulk ESS | Tail ESS | Mean ESS | Relative MCSE | MCSE / SD | k (right, default) | Default tail length |
|---|---|---|---|---|---|---|---|---|---|---|
| `normal_iid` | 500 x 4 | Independent standard normal | 1.0012 | 2057 | 1895 | 2056 | not meaningful (mean near 0) | 0.022 | 0.035 | 138 |
| `ar1` | 1000 x 4 | Stationary AR(1), coefficient 0.9 | 1.0488 | 199 | 481 | 199 | not meaningful (mean near 0) | 0.071 | -0.269 | 548 |
| `ar1_permuted` | 1000 x 4 | `ar1` reordered within chains by `ar1_permutation.csv` | 1.0047 | 3634 | 3864 | 3636 | not meaningful | 0.017 | -0.265 | 194 |
| `heavy_positive` | 1000 x 4 | Independent Pareto, minimum 1, shape 1.25 | 0.9998 | 3849 | 3815 | 4031 | 0.134 | 0.016 | 0.880 | 195 |
| `light_positive` | 500 x 4 | Independent gamma, shape 4, rate 2 | 1.0007 | 1943 | 1892 | 1990 | 0.011 | 0.022 | 0.032 | 138 |
| `ties_fine` | 500 x 4 | Standard normal rounded to one decimal | 1.0008 | 1818 | 1888 | 1818 | not meaningful | 0.023 | -0.158 | 139 |
| `ties_poisson` | 500 x 4 | Independent Poisson, mean 3 | 1.0017 | 2003 | 1858 | 1997 | 0.013 | 0.022 | Inf | 140 |
| `bounded01` | 500 x 4 | Independent Beta(8, 2) | 1.0006 | 2166 | 1970 | 2207 | 0.003 | 0.021 | -0.388 | 136 |
| `shifted_chains` | 500 x 4 | Standard normal, chain 4 shifted by 1.5 | 1.2336 | 13 | 41 | 12 | 0.936 | 0.287 | -0.296 | 933 |
| `stuck_chain` | 500 x 4 | Standard normal, chain 3 fixed at the pooled median of the others | 1.5258 | 2110 | 1867 | 2096 | not meaningful | 0.022 | 0.007 | 139 |
| `short_exp` | 50 x 4 | Independent exponential, rate 1 | 0.9988 | 205 | 192 | 200 | 0.072 | 0.071 | 0.260 | 40 |
| `odd_ar1` | 501 x 4 | Stationary AR(1), coefficient 0.7 | 1.0165 | 322 | 675 | 320 | not meaningful | 0.056 | -0.119 | 232 |
| `antithetic` | 200 x 4 | Standard normal; each even draw is the negative of the draw before it | 0.9993 | 2322.47 | 857 | 2322.47 | not meaningful (mean 0) | 0.021 | -0.220 | 82 |
| `alternating` | 200 x 4 | 5 plus alternating +1, -1, noise SD 0.001 | 1.0020 | 2322.47 | 865 | 400 | 0.010 | 0.050 | -0.052 | 82 |
| `frozen_tail` | 500 x 4 | Standard normal; chain 3 held at its 400th draw for iterations 401 to 500 | 1.0035 | 1335 | 1946 | 1329 | not meaningful | 0.027 | -0.022 | 137 |
| `khat_below_half` | 250 x 4 | Independent Pareto, minimum 1, shape 2 | 1.0016 | 946 | 952 | 989 | 0.031 | 0.032 | 0.447 | 98 |
| `khat_above_half` | 250 x 4 | Independent Pareto, minimum 1, shape 2 | 0.9993 | 1038 | 1035 | 1048 | 0.043 | 0.031 | 0.560 | 94 |

`longest_repeat_run` is 1 for every case except `ties_fine` (2),
`ties_poisson` (5), `frozen_tail` (101), and `stuck_chain` (500).

What each case is for:

- `heavy_positive` is the tail-driven case. Its bulk ESS exceeds 2,000 and its
  R-hat is below 1.01, so rank-based diagnostics do not flag it. Its MCSE is
  13.4% of its mean and its k is 0.88, so the mean rule and the tail rule do.
  Its MCSE is 1.6% of its SD, so a rule relative to the SD does not flag it
  either: the SD is inflated by the same draws. The top 1% of draws (40
  draws) hold 34.6% of the total. The population mean of this distribution is
  5 and its variance is infinite; the population tail shape is 0.8.
- `light_positive` is the contrast: MCSE 1.1% of the mean, k 0.03, top 1% of
  draws 2.8% of the total.
- `ar1` and `ar1_permuted` show that the precision of the mean depends on the
  order of the draws within chains: the mean ESS is 199 in sampling order and
  3636 after reordering, with the same values. Swapping whole chains changed
  `ess_mean` and `mcse_mean` by at most 1.6e-15 relative in R.
- `ties_fine` has both stated thresholds on its grid of 0.1, so the indicator
  convention `x <= t` matters. Its 2.5% and 97.5% type-7 quantiles are
  exactly -2 and 2.
- `ties_poisson` has a tail in which more than a quarter of the draws equal
  the cutoff. The package returns `Inf` for k. PsyRAT returns NaN with reason
  `degenerate_tail_fit`.
- `shifted_chains` fails R-hat.
- `stuck_chain` is the case PsyRAT refuses. The package returns finite values,
  and its bulk ESS, tail ESS, mean ESS, and MCSE all look acceptable; only the
  folded R-hat is large (the bulk R-hat alone is 1.0004). PsyRAT returns NaN
  diagnostics with reason `constant_chain`. The package values are kept in
  `expected.csv` to document that difference; the test asserts the refusal.
- `short_exp` has 200 draws, which takes the branch of the default
  tail-length rule for at most 225 draws.
- `odd_ar1` has an odd number of iterations, so splitting each chain leaves
  out its middle draw. Every other case has an even count, and a split that
  dropped a different draw would agree with all of them.
- `antithetic` reaches the cap on the effective sample size: bulk and mean ESS
  equal `800 * log10(800) = 2322.47`. No other case reaches it. Its tail ESS
  (857) is not at the cap.
- `alternating` reaches the corner in which no lag pair beyond lags 0 and 1 is
  examined: one plus the lag-1 autocorrelation is about -1e-4, and the
  package returns `N / 2 = 400` for the mean ESS. The lower stated threshold,
  5, separates the two levels, so its indicator alternates exactly and its
  ESS is 400 as well. The bulk ESS of this case is at the cap.
- `frozen_tail` has one chain frozen for its last 20%: 5% of all draws are one
  repeated value. R-hat (1.0035), bulk ESS (1335), tail ESS (1946), the ESS at
  both stated thresholds (1986, 1906), and the MCSE (2.7% of the SD) all stay
  on the passing side of the usual thresholds. `longest_repeat_run` is 101.
- `khat_below_half` and `khat_above_half` are two samples from one
  distribution whose population tail shape is 0.5. Their default estimates
  are 0.447 and 0.560, one on each side of the line. They exercise the
  estimator near 0.5; they also show that the estimate has sampling error of
  about that size at 1,000 draws, so 0.5 is not a sharp boundary.

## Cases whose seed is searched for

Three cases need a property that holds for only part of the seeds. Their seed
is chosen by a fixed rule in the generator: start at a base seed and take the
first seed whose draws satisfy the stated condition (and the median condition
below). `manifest.json` records the base seed and the number of seeds tried
under `seed_search`.

| Case | Condition | Base seed | Seeds tried | Seed used |
|---|---|---|---|---|
| `frozen_tail` | R-hat < 1.01, bulk ESS >= 400, tail ESS >= 400 | 2026111916 | 3 | 2026111918 |
| `khat_below_half` | default k between 0.4 and 0.5 | 2026111930 | 1 | 2026111930 |
| `khat_above_half` | default k between 0.5 and 0.6 | 2026111931 | 6 | 2026111936 |

For `frozen_tail` this means the fixture shows that a frozen stretch can pass
those diagnostics, not how often it does: two of the first three seeds failed
the R-hat condition.

## Fixture design constraints

- **Median formula.** The folded R-hat ranks `abs(x - median(x))`. With an
  even number of draws the two middle draws are equally far from the median
  in exact arithmetic, so a difference of one unit in the last place in the
  median can reorder them and change R-hat beyond the test tolerance. The
  generator asserts, for every case and for `ar1_permuted`, that R's `median`,
  `a + (b - a) / 2`, and `(a + b) / 2` give the same double for the two
  middle draws `a` and `b`. The expected R-hat therefore does not depend on
  which formula a platform uses. This is a property of the fixtures. On
  other data the folded R-hat can differ between platforms in about the
  fifth decimal for the same reason. `alternating` is offset by 5 because
  its two middle draws would otherwise lie on opposite sides of zero, where
  the three formulas did not agree.
- **Pinned tail length.** The generator asserts that the pinned tail length
  differs from the default one in every case.
- **Thresholds.** The stated thresholds are short decimals. In `ties_fine`
  they equal draws exactly, which the test asserts after reading the file.

## Differences between PsyRAT and posterior 1.6.0, by design

These are stated in the headers of the two MATLAB files and exercised by the
tests. None changes a value in a case that both implementations assess here.

1. One chain, a chain that never moves, and fewer than 12 iterations per
   chain are refused by `psyrat_mcmc_precision` (NaN with a reason). The
   package returns numbers.
2. Constant input and constant tails are detected by exact equality in
   PsyRAT and by an absolute tolerance of about 2.2e-16 in the package.
3. `longest_repeat_run` and `top1_share` have no counterpart in the package.
4. Where the package returns `Inf` for k (undefined likelihood profile),
   PsyRAT returns NaN with reason `degenerate_tail_fit`.
5. With `tail = "both"`, the package returns the k of the remaining tail if
   one tail cannot be fitted. PsyRAT returns NaN.
6. With at most 225 draws and a count not divisible by 5, the package's
   default tail length `ndraws / 5` is fractional, and its index arithmetic
   leaves the largest draw out of the tail. PsyRAT fits the `floor(N / 5)`
   largest draws. `manifest.json` records an illustration with 202
   exponential draws: the package default gives k = 0.2195, and the 40
   largest draws give k = 0.3716. `short_exp` has 200 draws, where the two
   rules coincide.
7. With at most 225 draws the package's default tail length does not use
   `r_eff`, so the package returns a k even when the tail ESS is unavailable.
   PsyRAT requires a finite, positive `r_eff` at every N unless the tail
   length is supplied, and returns NaN with reason `r_eff_unavailable`
   otherwise.
8. A tail length that leaves no draw below the tail gives NaN with reason
   `tail_longer_than_draws`. The package has no defined behavior for it.

One package convention is kept although it is an artifact of how R evaluates
the index range `1:0`: when no lag pair beyond lags 0 and 1 is examined, the
effective sample size is `N / 2`. `alternating` is the reference for it.
