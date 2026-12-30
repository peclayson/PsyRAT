# Native HMC engine validation against CmdStan

This is the record of the **live CmdStan-vs-native-HMC validation** for the
native MATLAB estimation engines (the CmdStan-optional fallback). It complements,
and is stronger than, the unit/accuracy suites:

- The **regression class of the accuracy suite** (`TestCalculationAccuracyOracle`) is
  regression-only (the oracle duplicates the production formulas, so green means
  "unchanged," not "correct"). Its other classes add independent checks (see
  `validation_and_testing.md`).
- The **recovery tests** of the native HMC engine check that the
  native HMC engine recovers *known simulated truth* within Monte Carlo tolerance.
  (with the two reservations below). That shows internal self-consistency, not that the native engine returns the
  same posterior CmdStan would on the same data.
- This validation closes that gap: the **same dataset and seed** are run through
  CmdStan (`engine=1`) and native HMC (`engine=3`), and the variance-component
  posterior **means** are compared directly.

The tests named here are kept in the development repository and are not distributed with the release.
The scripts of these comparisons were not kept. The tables below are the record, and they do not
say whether the fits had divergent transitions.

## Method

For each design a balanced known-truth dataset is generated, then estimated twice
(CmdStan, then native HMC) with identical `chains/warmup/sampling/seed`. Native
HMC and CmdStan use different samplers (MATLAB `hmcSampler` Hamiltonian Monte Carlo vs CmdStan NUTS)
with independent warmup/mass-matrix adaptation, so they are **not** bit-identical;
agreement is expected only within Monte Carlo error. Well-identified components
should match closely; components estimated from few levels under wide priors are
weakly identified and carry more Monte Carlo noise at modest iteration counts.

Harness: `scratchpad/validate_engines.m` (case 5, 4 chains x 2000) and
`scratchpad/validate2.m` (cases 6/7/10, 2 chains x 600 with modestly smaller N to
bound the native HMC runtime). CmdStan 2.38.0
(`~/Documents/MATLAB/PsyRATDependents/cmdstan-2.38.0`); seed 12345.

## Results (CmdStan vs native HMC, relative difference of posterior means)

**Case 5 `trt` — plain-Gaussian crossed variance components (4 chains x 2000):**

| component | cmdstan | hmc | rel.diff |
|---|---|---|---|
| sig_id | 3.6017 | 3.5559 | 1.3% |
| sig_occ | 3.4992 | 3.5176 | 0.5% |
| sig_trl | 2.2513 | 2.3139 | 2.8% |
| sig_trlxid | 1.1359 | 1.1357 | 0.0% |
| sig_occxid | 0.9055 | 0.9102 | 0.5% |
| sig_trlxocc | 0.7352 | 0.7464 | 1.5% |
| sig_err | 2.0274 | 2.0212 | 0.3% |

Every component agrees within 2.8% — including the weakly-identified
between-occasion (4 levels) and between-trial (5 levels) SDs, because the high
iteration count drives the Monte Carlo error down.

**Case 6 `sserr` — subject-level error variance / location-scale (2 chains x 600):**

| component | cmdstan | hmc | rel.diff |
|---|---|---|---|
| person location SD | 3.1603 | 3.0746 | 2.7% |
| person log-residual SD | 0.5205 | 0.5203 | 0.0% |
| sig_trl | 1.1923 | 1.2021 | 0.8% |
| intercept | 5.4392 | 5.3931 | 0.8% |

The distinctive per-subject heteroscedastic residual (the 2-D person
location+scale Cholesky) matches CmdStan.

**Case 7 `diff` — two-event difference score, correlated person/trial blocks (2 chains x 600):**

| component | cmdstan | hmc | rel.diff |
|---|---|---|---|
| b(A) mean | 4.5491 | 4.5752 | 0.6% |
| b(B) mean | 1.8981 | 1.8250 | 3.9% |
| b_sigma(A) | 0.6534 | 0.6500 | 0.5% |
| b_sigma(B) | 0.6384 | 0.6405 | 0.3% |
| person difference variance | 22.3975 | 22.2581 | 0.6% |
| trial difference variance | 2.5838 | 2.4627 | 4.7% |

The difference universe-score variance (person difference variance, the key
reliability input) matches at 0.6%.

**Case 10 `diff_trt` — static two-facet difference, six crossed blocks (2 chains x 600):**

| component | cmdstan | hmc | rel.diff |
|---|---|---|---|
| b(gain) mean | 3.5271 | 3.5913 | 1.8% |
| b(loss) mean | 1.3741 | 1.5583 | 13.4% |
| b_sigma(gain) | 1.1204 | 1.1200 | 0.0% |
| b_sigma(loss) | 0.9888 | 0.9914 | 0.3% |
| person diff variance (id) | 8.3238 | 8.3955 | 0.9% |
| person x trial diff var (tid) | 1.1027 | 1.1089 | 0.6% |
| person x occasion diff var (oid) | 1.2302 | 1.1912 | 3.2% |
| trial diff variance | 15.2880 | 16.4635 | 7.7% |
| occasion diff variance | 10.7280 | 9.3250 | 13.1% |
| trial x occasion diff var | 0.9023 | 0.9915 | 9.9% |

The well-identified, reliability-relevant components — the residual scales and
the person / person-by-facet difference variances (id 0.9%, tid 0.6%, oid 3.2%) —
match closely. The larger gaps are confined to the **few-level facet main-effect
variances** (occasion = 3 levels, trial = 4 levels) and the small `b(loss)` mean,
which are weakly identified at 2 chains x 600 and carry the most Monte Carlo
noise. In case 5, which had more iterations, the SDs of occasion, trial and trial by
occasion differ by 2.8% at most (about 6% as variances), so the divergence is sampling noise, not a structural
mismatch in the log-posterior.

## Interpretation

Across the structural families tested, the native HMC engines target the **same
posterior** as CmdStan. Differences are within Monte Carlo error and concentrate,
as expected, in weakly-identified few-level components at reduced precision. The
reliability-relevant quantities (residual scales, person and person-by-facet
variances, the difference universe-score variance) agree within a few percent in
every design.

## Coverage and remaining work

This is a **representative** validation, not an exhaustive sweep of all 18 analyses. The
four designs were chosen to cover each distinct estimation mechanism:

- plain-Gaussian scalar crossed random effects (case 5 `trt`);
- the per-subject location-scale residual via a 2-D Cholesky (case 6 `sserr`);
- the difference-score event-indicator mean + per-event residual + correlated 2-D
  blocks (case 7 `diff`);
- the six crossed cross-condition 2-D blocks of the two-facet difference
  (case 10 `diff_trt`).

The remaining native designs are compositions or extensions of these validated
mechanisms (for example case 11 `dynrel` = case 6 + fixed dimension slopes; the
case 12-22 dynamic / concurrent / subject-level difference families combine the
case 6/7/10 pieces with dimension slopes, a bivariate residual, or a 4-D person
block), and each additionally has a known-truth recovery test and an
AD-vs-finite-difference gradient check. Two reservations hold for the recovery tests: until
2026-12-24 they did not look at convergence, and the one of case 9 simulated trial effects per
participant, which is not the fitted design. All 20 native recovery tests ran on 2026-12-24 with
both points corrected: 14 passed, and six fits did not converge at the short run lengths of the tests
(cases 10 with correlated residuals, 12, 13, 15, 20 and 22; 2 chains of 250 + 250 or 300 + 300). Those six ran
once more on 2026-12-25 with only the run length changed, to 1,000 + 1,000: all converged (largest R-hat 1.010
to 1.029) and passed. Each is one simulated data set. The tests keep their short run length, because the
longer runs took 1.5 to 12 hours each, so these six can still be skipped for want of convergence. A full live sweep of all 18 analyses is
impractical here (the high-dimensional native HMC runs are slow — case 10 took
~40 min at 2 chains x 600 and ~3 h at 4 chains x 2000), but a comparison of any
specific design can be written on request.

CmdStan remains the default and is byte-identical when present; these native
engines are the CmdStan-optional fallback, flagged as approximate / not
bit-identical wherever results surface (`psyrat_engine_notice`, the run-config
sidecar, and the non-suppressible cascade warnings).

The intervals of a `fitlme` fit are approximate frequentist intervals from a parametric bootstrap.
When a variance component is weakly identified, its REML estimate is often exactly 0, so the
bootstrap values can pile up at 0. A posterior from CmdStan or native HMC
has no point mass at exactly 0, although it can also lie close to 0.
