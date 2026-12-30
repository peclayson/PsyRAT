# Priors and prior sensitivity (test-retest occasion effects)

Methodology note for the variance-component priors used in CmdStan estimation,
the SCI-004 change to the test-retest occasion priors, and a sensitivity
analysis quantifying its effect. This note may be folded into future user
documentation.

## Measurement-scale assumption

The default priors are weakly informative **on the ERP microvolt scale**. They
are not scale-free. Scores on a very different scale (for example standardized
values, or other modalities) can make these priors informative. For ERP
amplitudes in microvolts the defaults are appropriate, with exceptions that
[Section 15.6 of the manual](manual/15_advanced-designs.md#156-priors-and-what-they-assume-about-your-scale)
describes: dependability of a single event in analysis 9 with few trials, G and
D of a difference score with few trials or participants, and dependability
across few occasions. Gaussian scores that average far from zero, such as
latencies and reaction times, usually need a number subtracted first. The gamma
family is different: its priors live on log scales, and the centers for the mean
score and the residual SD come from the scores (see "The prior center of the
mean score").

## SCI-004: widened test-retest occasion priors

The crossed test-retest model (Persons x Trials x Occasions) estimates seven
variance components. Two of the occasion-related standard deviations previously
carried near-zero half-Cauchy priors that forced them toward zero:

| Component | Meaning | Old prior | New prior |
| --- | --- | --- | --- |
| `sig_occ` | occasion main effect (sigma_o) | `cauchy(0, 0.05)` | `cauchy(0, 5)` |
| `sig_trlxocc` | trial x occasion (sigma_oi) | `cauchy(0, 0.05)` | `cauchy(0, 1)` |

The old priors effectively encoded the assumption that occasion-to-occasion
variance (beyond person x occasion) was negligible. For **absolute-decision**
(dependability) test-retest coefficients, the occasion main effect enters the
absolute error term, so pinning it near zero removed a real source of
measurement error and inflated those coefficients. The widened priors let the
data inform these components. The occasion SD (`sig_occ`), however, has only as
many levels as there are occasions, so with few occasions (for example two) its
posterior can depend strongly on its prior. Read the sensitivity analysis below
with that in mind.

For the worked Gamma and Gaussian examples and their interpretation, see [Appendix E](manual/appendix-e_two-occasion-dependability.md).

## Sensitivity analysis

Estimated on the `trt_time` integration scenario (derived from a development
fixture that is not distributed with the release), 4 chains, 1000 warmup,
1000 sampling, seed 12345.
Coefficients evaluated at 30 trials and 2 occasions. This is an illustrative
single dataset; the magnitude of the shift depends on how much real occasion
variance is present.

Posterior means of the affected components moved from near zero to substantial,
while the other components changed only modestly:

| Component | Old mean | New mean |
| --- | --- | --- |
| `sig_occ` | 0.16 | 3.24 |
| `sig_trlxocc` | 0.20 | 1.37 |
| `sig_id` | 2.16 | 2.26 |
| `sig_trl` | 1.65 | 1.53 |
| `sig_occxid` | 1.50 | 1.33 |
| `sig_err` | 4.69 | 4.46 |
| `sig_trlxid` | 1.02 | 1.08 |

Reliability coefficients (point estimate; 95% credible interval), old vs new:

| Coefficient | Dependability old | Dependability new | Generalizability old | Generalizability new |
| --- | --- | --- | --- | --- |
| CE (equivalence) | 0.827 [0.278, 0.992] | 0.824 [0.270, 0.993] | 0.854 [0.323, 0.994] | 0.859 [0.344, 0.995] |
| CS (stability) | 0.582 [0.019, 0.984] | **0.415** [0.004, 0.971] | 0.589 [0.020, 0.985] | 0.627 [0.026, 0.989] |
| CES (trial equiv. + stability) | 0.550 [0.005, 0.979] | **0.399** [0.001, 0.966] | 0.571 [0.005, 0.984] | 0.606 [0.008, 0.989] |

Interpretation:

- The **dependability** coefficients that include the occasion main effect in
  absolute error (CS, CES) dropped substantially (about -0.15 to -0.17). CE
  dependability, which does not include the occasion main effect, was essentially
  unchanged.
- The **generalizability** coefficients, which use relative error and exclude the
  occasion main effect, were essentially unchanged (small increases attributable
  to modest posterior shifts in the person-interaction components).

On these constructed occasions, widening the two priors increased the
posterior occasion SD and lowered CS and CES dependability. The occasion main
effect does not enter the formula for G, although estimates of its other
components can change when priors change.

## Configuring priors (SCI-003)

Most population-level priors are user-configurable. Four Gaussian non-difference builders keep
their population intercept, between-person SD and log-residual constants fixed, and each exposes a
narrower set. The one-facet subject-level (sserr) model
exposes only `priors.sserr.sig_trl`. The one-facet dynamic model exposes `priors.dynrel.b`,
`priors.dynrel.b_sigma` and `priors.dynrel.sig_trl`. The test-retest dynamic model exposes
`priors.dynrel.b` and `priors.dynrel.b_sigma` with the `priors.trt` facet SDs. The test-retest
subject-level model exposes the `priors.trt` facet SDs and no `priors.sserr` field. Other prior
choices cannot be reached by any field. The Student-t degrees of freedom are fixed. The Gaussian test-retest models (analysis 5, and the
test-retest nonparallel splits model, analysis 24) place a normal prior with SD `priors.trt.mu`
around the average of the scores on the population intercept. The LKJ shape on the Gaussian person, trial and
residual correlation matrices is fixed (1 in the four builders above, 2 in the difference models);
only `priors.dod.lkj` and the gamma `lkj` fields expose one.
The four-event difference-of-differences model (analysis 9,
`psyrat_build_stan_dodiff`, and its native HMC twin) used to hard-code brms-style
constants that no `'priors'` override could reach; since 2026-09-05 (owner
ruling) they are exposed as `priors.dod`, at the same values except for `b_cell`
(next section): `b_cell ~ normal(0, b_cell)` with `b_cell = 100`,
`b_sigma_cell ~ student_t(10, 0, b_sigma_cell)` with `b_sigma_cell = 2`,
`sd_id ~ student_t(10, 0, sd_id)` with `sd_id = 2` (the eight person SDs of the
location and scale block), `sd_trial ~ student_t(10, 0, sd_trial)` with
`sd_trial = 2` (the eight trial SDs), and `lkj_corr_cholesky(lkj)` with
`lkj = 2` on both correlation matrices. `b_cell` and the first four of the
eight person SDs and trial SDs are on the microvolt scale of the four cells;
`b_sigma_cell` and the other four SDs are on the log scale of the residual SD.
The student-t degrees of freedom stay fixed at 10. For every design,
`psyrat_default_priors`
returns the documented ERP-scale defaults; the values are exposed on
`psyrat_prefs.proc.priors` and accepted as a `'priors'` name-value by
`psyrat_run` and by `psyrat_computevarcomp` (merged over the defaults, so
partial overrides are safe). `psyrat_run` stops when a name is unknown; a
direct `psyrat_computevarcomp` call ignores such a name, and the export header lists it as
not known to PsyRAT and not used. A run started through `psyrat_run` records the
merged prior set in its run-config sidecar, so a replay in the same PsyRAT version
reproduces the same model. For example, to widen the between-person prior for a
larger-scale measure:

```matlab
pr = psyrat_default_priors;
pr.single.sig_u = 200;      % wider half-Cauchy scale
psyrat_run('file', 'mydata.csv', 'priors', pr, ...
    'savepath', pwd, 'savename', 'wide_priors.psyrat');
```

The same struct is accepted by a direct `psyrat_computevarcomp` call
(`'priors', pr`) for callers working below the scripted runner.

With the defaults, most priors are the ones that earlier releases hard-coded.
The exceptions are the Gaussian priors for averages (next section) and, in the
gamma family, the prior centers of the intercepts, which now come from the
scores (see the sections below). The structural
non-centered `normal(0,1)` priors are not exposed. The Gaussian-family LKJ
correlation priors are fixed, except the difference-of-differences shape
`priors.dod.lkj`; the gamma family exposes its two LKJ shapes as
`priors.gamma.lkj` and `priors.gamma.modular_lkj`. For gamma analysis 18,
`priors.gamma.sig_u`, `sig_trl`, `sig_occ`, `sig_trlxid`, `sig_occxid` and `sig_trlxocc`
must be above 0 and below 0.5. At 0.5 or more the averages of its raw variances need not
be finite, and the run stops with `psyrat:gamma18PriorScale`.

## Which settings each analysis reads

A setting that an analysis does not read changes nothing in it, also when the
exported header says "custom". The tables were taken from the program builders.

| Gaussian analyses | Settings |
| --- | --- |
| 1 to 4, 23 | `single` (all 4); 23 also `splits.sig_splitxid` |
| 5, 24 | `trt` (all 8); 24 also `splits.sig_posxid` |
| 6 | `sserr.sig_trl` |
| 7, 8 | `diff.b`, `b_sigma`, `sd_id`, `sd_trl`; 8 also `sd_id_sigma`, `rescor_mu`, `sd_rescor` (the last two act only when the residual covariance is estimated) |
| 9 | `dod` (all 5) |
| 10 | `diff_trt` (all 8) |
| 11, 26 | `dynrel` (all 3) |
| 14, 25, 27 | `trt.sig_occ`, `sig_trl`, `sig_trlxid`, `sig_occxid`, `sig_trlxocc`; 14 and 27 also `dynrel.b`, `b_sigma` |
| 12, 13, 17, 19, 21, 28 | `dynrel.b`, `b_sigma`; `diff.b`, `b_sigma`, `sd_id`, `sd_trl`; all but 12 and 17 also `diff.sd_id_sigma`; 21 also `diff.rescor_mu`, `sd_rescor` |
| 15, 18 | `dynrel.b`, `b_sigma`; `diff_trt` (all 8) |
| 16, 20, 22 | `dynrel.b`, `b_sigma`; `diff_trt` without `sd_id`; `diff.sd_id`, `sd_id_sigma`; 22 also `diff.rescor_mu`, `sd_rescor` |
| 29 | `dynrel.b`, `b_sigma`; `diff.b`, `b_sigma`, `sd_id`, `sd_id_sigma`; `diff_trt.sd_trl`, `sd_occ`, `sd_tid`, `sd_oid`, `sd_to` |

For the gamma family, "core" stands for `mu_center`, `mu_sd`, `sig_u`, `sig_trl`
and `lkj`, and "occasion SDs" for `sig_occ`, `sig_trlxid`, `sig_occxid` and
`sig_trlxocc`. The remaining gamma fields, such as the priors on the log mean and
on log nu, are explained in the comments beside them in
`psyrat_default_priors.m` (`edit psyrat_default_priors` opens it).

| Gamma analyses | Settings in `gamma` |
| --- | --- |
| 1 to 5 | core, `nu_center`, `nu_sd`, `sig_nu`; 5 also the occasion SDs |
| 6, 25, and 7 to 10 with separate trials | core, `sigma_center`, `sigma_sd`, `sig_sd` (under log-nu the three of 1 to 5 instead); 10 and 25 also the occasion SDs |
| 7, 8, 10 with the same trials | core, `nu_center`, `nu_sd`, `rescor_sd`; 8 also `sig_nu_copula` (7 and 10 only with `dispersion` at 1); 10 also the occasion SDs |
| 11 to 14, 26, 27 | as 6, and the slopes `b` and `b_sigma` (under log-nu, which 13 refuses, `b_nu`); 14 and 27 also the occasion SDs |
| 15, 16 | `mu_sd`, `sig_u`, `sig_trl`, `lkj`, `sigma_sd`, `sig_sd`, `b`, `b_sigma`, `nu_center`, the occasion SDs without `sig_occ`, and the three `dynamic_trt_` settings |
| 17, 18 | core, `nu_center`, `nu_sd`, `rescor_sd`, `b`, `b_nu`; 18 also the occasion SDs |
| 19, 20, 21, 28, 29 | the eight `modular_` settings and `nu_center`; the prior of the correlation in 19 and 20 is fixed, so they do not read `rescor_sd` |

## Priors for averages in the Gaussian family

Changed in version 0.1.2-beta (owner ruling of 2026-12-23). In a difference
score, the prior for each event's average was normal around zero with an SD of 5
(10 in analysis 9). Averages of scalp ERPs can lie several times farther from
zero: 142 published averages, collected for this change, range from -18.0 to
34.2 microvolts (K-complexes in sleep, -55 to 122, are not counted). The SD is
now 100, the value that analyses 1 to 4 and 23 already had (`priors.single.mu`).

| Field | Analyses | Before | Now |
| --- | --- | --- | --- |
| `diff.b` | 7, 8, 12, 13, 17, 19, 21, 28, 29 | `normal(0, 5)` | `normal(0, 100)` |
| `diff_trt.b` | 10, 15, 16, 18, 20, 22 | `normal(0, 5)` | `normal(0, 100)` |
| `dod.b_cell` | 9 | `normal(0, 10)` | `normal(0, 100)` |
| `trt.mu` (new) | 5, 24 | flat | `normal(average of the scores, 100)` |

**Difference scores.** When an average lies far outside its prior, part of the
distance is estimated as differences between occasions, trials, or participants.
With two to four occasions D across occasions then comes out too low. With one
occasion D can come out too low or, with few participants, G and D too high;
averages in the hundreds can make either error large. The table gives the mean
posterior D of the difference score in simulated data with 32 participants and,
unless stated, 30 trials per event. The posteriors were calculated without
PsyRAT, from the same model, for 24 data sets per row (120 in the row with 8
trials, 20 in the last row).

| Simulated data | True D | Old prior | New prior |
| --- | --- | --- | --- |
| Two occasions, averages of 0 and 0 microvolts | .57 | .41 | .38 |
| Two occasions, 11.3 and 9.5 microvolts | .57 | .32 | .38 |
| Two occasions, 15 and 10 microvolts | .57 | .26 | .38 |
| Two occasions, 40 and 30 microvolts | .57 | .05 | .38 |
| One occasion, 8 trials, 15 and 10 microvolts | .38 | .44 | .44 |
| One occasion, 40 trials, 350 and 300 ms | .67 | .91 | .69 |
| Two occasions, 350 and 300 ms | .46 | .04 | .48 |
| Four events (analysis 9), one occasion, 15 trials, 300 to 350 ms | .42 | .61 | .44 |

In the two rows with latencies from one occasion, chains with the old prior
usually disagreed, so PsyRAT would have reported that the fit did not converge.
G across occasions stays the same. In the first row the new prior gives a lower
D, because the narrow one also held down the occasion SD; the distance to the
true value that remains comes mainly from the prior on that SD
(`priors.diff_trt.sd_occ`). With an SD of 100, D holds for averages up to about
400 units, or 300 when occasions differ much.
[Section 15.6 of the manual](manual/15_advanced-designs.md#156-priors-and-what-they-assume-about-your-scale)
advises subtracting a number from about 200 units on, where analyses 1 to 4 and
23 begin to depend on the same prior.

With 8 trials D is too high with either prior, and it was .53 with 12
participants instead of 32. Part of this comes from the LKJ(2) prior on the
correlation between the two events, which pulls it toward zero and has no
setting in the two-event models: with a uniform prior, D was .40 with 32 participants and .49 with 12.

Analyses 7, 9 (one occasion), and 10 were calculated, with complete data and
equal trial counts. The other difference-score analyses have the same prior, so
the same is expected of them.

**Analyses 5 and 24.** The flat prior did not distort D or G; it was replaced
because it gave impossible averages the same weight as plausible ones. The new
prior sits at the average of the scores in each fit, so it follows a shift of
the scores. It changed D and G by less than .01 on average and by .03 at most in
a single simulated data set. The interval of the population mean, which a
criterion cutoff uses, becomes narrower when occasions differ much; D for a
cutoff changed by .011 at most on average and by .03 at most in a single data
set. A very large `priors.trt.mu` gives practically the flat prior of earlier
versions.

**Analyses 6, 11, 14, and 25 to 27.** Here the prior for the average is fixed
(Student t with 3 df around 15.7, scale 12.4) and has not changed. The same scale
of 12.4 also applies to the SD of the participants' log residual SDs, which has no microvolt unit, so
there it is very wide. With one
occasion it hardly matters. With several occasions, D across occasions can come
out too low when an average lies more than about 50 units from zero; G stays the
same. The error is largest with two occasions and when occasions differ much. The
prior is centered at 15.7, so a negative average loses a little more at the same
distance from zero: with two occasions and an occasion SD of up to 3 units, D is .04
to .05 lower at -50 and .02 to .03 lower at 50. In simulated data with 32
participants and 30 trials, D at averages of 16 and 100 ms was .73 and .64 with
two occasions and an occasion SD of 3 ms (true value .75), and .55 and .44 with
three occasions and an occasion SD of 30 ms (true value .49).

**Results and run configurations of earlier versions.** A saved result keeps its
values. Its export header names the prior that was fitted, for example
`Priors: PsyRAT defaults before version 0.1.2-beta (mean of each event: normal with mean 0 and SD 5)`.
A run configuration holds the earlier SD for difference scores, so a replay fits
the earlier model. It holds no `trt.mu`, so a replay of analysis 5 or 24 uses
the new prior.

## Reproduction

The component draws for the old (pre-SCI-004) priors are frozen in a
baseline file of the development repository, which is not distributed with the
release. The comparison re-runs the scenario
with the current priors and computes the coefficients with `psyrat_rel_trt`.
Because priors are now configurable, the same comparison can run both settings
programmatically by passing different `'priors'` structs.

## Splits reliability priors (nonparallel observed-design models)

The nonparallel data-splits designs (Rocha Tables 4/5; estimation cases 23
`ic_splits` and 24 `trt_splits`) reuse their single-occasion and test-retest
donor priors unchanged: `priors.single` for case 23 and `priors.trt` for case
24. Each split-mean model adds one explicit interaction component on top of the
donor, exposed under `priors.splits`:

| Component | Meaning | Prior | Case |
| --- | --- | --- | --- |
| `sig_splitxid` | person x split, sigma_ps | `cauchy(0, 5)` (half) | 23 (p x (i:s)) |
| `sig_posxid` | person x occasion x split, sigma_pos | `cauchy(0, 5)` (half) | 24 (p x o x (i:s)) |

Both default to a half-Cauchy scale of 5, matching the microvolt-scale crossed
interaction defaults `priors.trt.sig_trlxid` / `priors.trt.sig_occxid`. They are
merged over the defaults like every other family, so partial overrides via the
`'priors'` name-value are safe (see "Configuring priors" above). The parallel
splits path (`splits=2`) carries no splits-specific priors: it reuses the
one-facet / test-retest models unchanged, so the standard `priors.single` /
`priors.trt` apply.

**Modeling assumption (SD-scaling residual).** The input is one row per split,
where `meas` is the mean of `weight` (= n_i) items. Each split mean of n_i items
carries sampling variance sigma_err^2 / n_i, baked into the model as
`sig_obs = sig_err ./ sqrt(weight)`. The per-item residual `sig_err` and the
per-row person-by-split (or person-by-occasion-by-split) interaction are
identified **only** by variation in n_i across splits; near-equal n_i collapses
them. The preflight therefore errors on all-equal n_i and warns on low n_i
coefficient of variation under `splits=3`.

**Relative coefficients from split means.** With common ordinal split weights
in analysis 23, the unidentified item main effect yields a population lower
bound for G and an upper bound for relative SEM under the fitted item variance
model. Unequal observed split counts can leave split main effects in participant
contrasts. Analysis 23 then reports conventional G and relative SEM. Analysis
24 uses the conventional relative partition for CE, CS, and CES. Its absolute
error refers to the stated score and the fitted shared-ordinal model.

## Gamma location-scale priors (`gammascale = 2`)

> **MIGRATION NOTE (2026-08-07): `gammascale = 2` is now the DEFAULT** on every
> design that supports it — analyses 6, 7, 8, 9, 10, 11, 12, 13, 14, 25, 26 and
> 27 — by owner rulings 33–36. It was previously `1` everywhere.
>
> **What this means for you.** A gamma run on one of those designs that does not
> name `gammascale` now fits the location-scale model and therefore a *different
> estimand* than the same script did before this date. The two are not
> comparable. **To reproduce earlier results, pass `gammascale = 1` explicitly**
> (CLI), or select "Log-nu (relative dispersion / CV)" in the GUI's new
> **Gamma scale parameterization** control. Analyses 15, 16, 19, 20, 28 and 29 are
> location-scale-only designs and also default to 2. They, analysis 13 and analysis 21
> (which needs an explicit 2) have no supported log-nu form and reject an explicit
> `gammascale = 1`.
>
> **What is unaffected.** Analyses 1–5 have no location-scale variant and still
> default to log-nu, as do the static concurrent (correlated-residual) difference
> designs, which reject `gammascale = 2` outright. Analyses 17 and 18 gained their gamma
> arm later, and it is log-nu only. Gaussian runs are untouched.
>
> **Replaying an old run-config sidecar — read this before you do.** Runs made
> from **2026-08-03** onward stamp the *resolved* `gammascale` into both the saved
> result and the sidecar, so replaying one of those uses the same parameterization. **A
> sidecar written before that date carries no `gammascale` at all**, and replaying
> it today re-derives the *current* default — so a movable gamma design that
> originally ran log-nu will silently replay as location-scale. **Pass
> `gammascale = 1` explicitly when replaying a pre-2026-08-03 config.** The same
> applies to a sidecar produced by calling `psyrat_write_runconfig` directly
> rather than through the normal run path, which records `[]` by design.
>
> **Why now.** The change was gated on every supported design being validated
> first (ruling 31); case 13 completed that in 2026-08. The rationale is that a
> log-nu contrast blends amplitude with residual SD and so cannot support the
> absolute-precision reading most users take from output labeled "error variance"
> or "dependability".

The location-scale parameterization replaces the log-nu scale submodel with a
direct log residual-SD submodel. This block serves analyses 6, 7, 8, 9, 10, 11,
12, 13, 14, 25, 26 and 27; scope was widened beyond the original two dynamic
designs by owner ruling H (2026-08-04). Analyses 19, 20, 28 and 29 do not draw on
it: they read the separate modular margin priors (`priors.gamma.modular_*`), and
their data-derived residual-SD offset also uses `priors.gamma.nu_center`. The
static
designs (subject-level 6/25, difference 7/8/9/10) use `sigma_center`, `sigma_sd`
and `sig_sd` but carry no dimension slope, so `b_sigma` is simply unused there
rather than taking a separate default. Priors are **not** invariant under that
reparameterization, so four new defaults were derived rather than copied, using
the exact relation

```
log sigma = log mu + 0.5*log(2) - 0.5*log(nu)
```

| Prior | Default | How it was obtained |
|---|---|---|
| `gamma.sigma_center` | empty: `mu_center + 0.5*(log(2) - nu_center)` | reproduces exactly `nu = 18` at the reference point, matching `nu_center`; see "The prior center of the mean score" |
| `gamma.sigma_sd` | 0.5 | `nu_sd = 0.75` implies ~0.375 after the 0.5 coefficient; widened to 0.5 to stay weakly informative and match `mu_sd` |
| `gamma.sig_sd` | 0.5 | `sig_nu = 1.0` halved by the same coefficient |
| `gamma.b_sigma` | 0.25 | **not** a translation, see below |

`b_sigma` cannot be derived from `b_nu`. The slope relation `b_nu = 2*b - 2*b_sigma`
is not invertible into a prior, because `b` and `b_nu` are specified
independently above (and the induced value would be ~0.56). The default is chosen
for interpretability on its own scale: `N(0, 0.25)` allows a one-SD change in the
predictor to shift log-sigma by up to ~+/-0.5 in the 95% prior interval, i.e. a
residual-SD change of up to ~1.65x per z-SD. That is generous for a precision
effect without being unbounded.

**Status: `sigma_sd`, `sig_sd` and `b_sigma` are owner-unconfirmed and no
sensitivity analysis has been run for them.** (The rule for `sigma_center` was decided on
2026-12-23; the table in "The prior center of the mean score" shows what moving both
centers does.) `b_sigma` is the one most worth checking, because it is a judgment
call rather than a derivation and it is the slope the parameterization exists to
make interpretable. The owner's Stan reference bundle uses 0.35 for the comparable
quantities (`student_t(3, 0, 0.35)` for the person log-sigma SD and
`normal(0, 0.35)` for the scale slopes). The default prior for the person SD (0.5)
is wider than that, and the default prior for the scale slopes (0.25) is narrower.
Override per run via the `priors` input.

## Stan console messages during estimation

Two message families commonly appear in the console near the start of sampling.
Both are expected, and neither reflects a problem with the model or the reported
estimates. They appear with "Verbose Stan output" on or off, because CmdStan sends
them to its error stream; the setting controls only the compile output and the
iteration log.

**LKJ correlation warmup rejections.** Runs of the location-scale, difference-
score, dynamic-reliability, and residual-correlation designs may print repeated
lines of the form:

```
Informational Message: The current Metropolis proposal is about to be rejected ...
Exception: lkj_corr_cholesky_lpdf: Random variable[k] is 0, but must be positive!
```

These designs estimate a correlation matrix through its Cholesky factor. CmdStan
initializes parameters by default from a uniform draw on the unconstrained scale
(`init=2`), and an occasional early-warmup draw pushes a diagonal element of that
factor to underflow to zero, which the LKJ prior density rejects. The sampler
discards that single proposal and continues; adaptation quickly moves
initialization away from the boundary. Some gamma designs start closer to the
center (`init=0.5` for concurrent analyses 7 and 8, `init=0.1` for analyses 10,
15, 16 and 18) or from values computed from the data (analysis 17), and can
print the same lines. As CmdStan's own text states, sporadic
rejections of this kind (here confined to early warmup) mean the sampler is fine;
rejections that persisted throughout sampling would instead point to an
ill-conditioned or misspecified model. The messages have no effect on the
reported variance components, generalizability or dependability coefficients,
SEMs, or convergence diagnostics (R-hat, effective sample size), all of which are
computed from the retained post-warmup draws. Plain Gaussian one-facet and test-retest
models do not carry a correlation Cholesky and do not produce these lines. A
future opt-in initialization setting will allow starting from the identity
correlation matrix, which removes the messages; it is not the default because a
fixed common start reduces the diagnostic value of dispersed multi-chain
initialization.

**RDump data-format deprecation.** CmdStan may print:

```
Warning: file '.../temp.data.R' is being read as an 'RDump' file.
This format is deprecated and will not receive new features.
Consider saving your data in JSON format instead.
```

The bundled MatlabStan writes each model's data to CmdStan in the legacy R
"dump" format. The deprecation notice appeared in earlier captures and in
CmdStan 2.40.0 development checks. A migration of the data writer to JSON is
planned (tracked in the development repository).


## Gamma dynamic two-facet priors (analyses 15/16)

In 400 simulated data sets with two occasions, group D for a score from both occasions averaged 0.55 for a planted 0.43 and 0.61 for a planted 0.66. For group D, the manual describes a data-only cross-check that requires a balanced design at the target moderator. [Recovery evidence](gamma_dynamic_twofacet_validation.md) · [Arithmetic group D](manual/15_advanced-designs.md#arithmetic-cross-check-for-balanced-group-d)

These two new location-scale read-outs share one Stan likelihood, including
person-specific log residual SDs in both. They retain the form and the SDs of
the existing Gamma normal fixed-effect priors, with data-derived intercept
centers (below), and the LKJ correlation priors. Every random-effect SD has a
core density multiplied by `exp(-(SD/c)^4)`, with fixed positive
`c = priors.gamma.dynamic_trt_tail_scale` (default 1). This covers four person
SDs and two SDs in each of the five other crossed blocks. The core is
half-Student-t for every SD except the two occasion SDs, whose core is
half-normal (next subsection). The same normalizing
constant is omitted only because its hyperparameters are fixed in a fit; that
omission cannot be ignored when comparing marginal likelihoods across priors.

### Occasion SD (owner ruling R1, 2026-11-16)

| Field | Default | Meaning |
|---|---|---|
| `gamma.dynamic_trt_occ_sd_family` | `'halfnormal'` | core of the prior on both occasion SDs: `'halfnormal'` or `'halft3'` |
| `gamma.dynamic_trt_occ_sd_scale` | 0.15 | scale of that core, on the log scale |
| `gamma.dynamic_trt_tail_scale` | 1 | `c` in `exp(-(SD/c)^4)`, all six blocks |

With two occasions the data carry one degree of freedom about the occasion
variance, so the posterior of the occasion SD stays close to its prior, and the
coefficients that involve the occasion variance (most of all the absolute-error
stability coefficient) move with it. The prior is therefore a statement about how
large a session-wide shift in the mean is plausible. Half-normal(0, 0.15) puts
the median ratio of two session means near 1.08 and its 97.5th percentile near
1.8; the earlier half-Student-t(3, 0, 0.35) core put that percentile near 4.2.
A prior concentrated on small occasion variance raises the stability
dependability coefficient: if session-to-session shifts in a laboratory are
larger than the prior allows, the reported coefficient is too high. Refit with a
wider scale (for example 0.25) when the cap, amplifier, or reference changed
between sessions. When a fitted stratum of a 15/16 result has fewer than five
occasion levels, the exported table headers and the files `psyrat_report` writes
carry a few-occasion notice, the viewer shows a short form of it, and the fit
prints a note in the Command Window. When the result has several strata, the
notice names each stratum below five and only those. The count is the number of
occasion levels in the fitted data, not the D-study occasion count n' that a
summary projects to. Five is a precautionary disclosure threshold, not an
established boundary. When a saved result holds no fitted occasion count that
can be read and matched to its strata, the headers and the viewer say that the
check is unavailable. With so few levels the
occasion SDs, the cross-event occasion correlation, and the occasion main-effect
variance components can be weakly determined by the data, and the occasion SDs
and the coefficients and SEMs that depend on occasion variance can depend
strongly on this prior. The cross-event occasion correlation has its own prior,
LKJ(1) by default (`priors.gamma.lkj`). That separate prior does not imply that
the correlation's posterior is insensitive to the occasion-SD prior; joint
posterior dependence can transmit such sensitivity. The notice does not name the
correlation among the prior-sensitive quantities only because that sensitivity
was not established by the analysis behind the notice.

`gamma.sig_occ`, which scales the occasion SD of the older Gamma designs, is not
read by analyses 15/16. Setting the family to `'halft3'` with scale 0.35 restores
the occasion-SD prior that was fitted before the ruling.

### Intercept prior centers (owner ruling R2, 2026-11-16)

The four intercept priors of analyses 15/16 (a log-mean intercept and a log
residual-SD intercept for each event) keep their normal form and their SDs
(`gamma.mu_sd`, `gamma.sigma_sd`). Their centers are derived from the data of
each fitted stratum and passed to Stan as data:

| Stan data | Value | Center of |
|---|---|---|
| `mu_prior_center[e]` | log of the sample mean of event `e` | log-mean intercept of event `e` |
| `log_sigma_prior_center[e]` | `mu_prior_center[e] + 0.5*(log(2) - gamma.nu_center)` | log residual-SD intercept of event `e` |

The second row places the residual SD at the reference dispersion (`nu = 18` by
default). Analyses 19 and 20 already use this convention. The mean is taken over
rows, so participants with more trials weigh more. The centers a fit used are
stored with the result and listed in its provenance, with the seven significant
digits that CmdStan received.

A fixed center ties the prior to the measurement units. With two occasions a
center far from the data can be absorbed by the occasion effects, which inflates
the occasion SD and the coefficients that depend on it, and it moves the
intercept, on which the observed-scale mean components depend. In the four
archived two-occasion fits (the archived draws are not part of the toolbox),
shifting the centers by one log unit (importance reweighting of the saved
draws) changed the posterior median of the occasion SD
by a factor of up to 1.7 and the stability dependability coefficient by up to
0.10. With data-derived centers, multiplying every score by a constant shifts
the four centers by the log of that constant and leaves the rest of the prior,
which is stated on the log scale, unchanged.

The centers have limits.

- A center is a location for the prior, not an estimate. It differs from the
  log-mean intercept by about half the variance of the log-mean random effects
  (positive), by a term from unequal trial counts (either sign), and, when
  strata are fitted separately, by the moderator effect at the stratum's mean
  moderator value, because moderators are standardized over the whole sample.
- The data enter once in the prior location and once in the likelihood. The
  intercept is drawn toward its center by about the ratio of its posterior
  variance to its prior variance (0.25) times the distance between the center
  and the value the data alone would give. The observed-scale mean components
  scale with the exponential of twice the intercept and the observation variance
  does not, so the coefficients move in the same direction. The size of this
  effect has not been measured by a fit.
- The log residual-SD center assumes the reference dispersion. When the
  within-cell coefficient of variation of the data differs from `sqrt(2/nu)`
  (one third by default), that center can sit more than one prior SD from the
  estimate. The residual-SD intercept is well identified, so the data override
  it.
- Each stratum's prior is located at its own data, so strata do not share an
  intercept prior. A comparison between strata compares posteriors under
  stratum-specific priors, and the pull described above differs between strata
  of different size and composition.

`gamma.mu_center` and `gamma.sigma_center` are not read by analyses 15/16. A
value set by the user raises the warning `psyrat:gammaDiffTrtCentersIgnored` and makes
the provenance read "Priors: custom", although the fit equals the default fit.
The centers cannot be changed through `priors`; a sensitivity check on them
requires running the emitted program with other values in the two data vectors.

Simulation-based calibration of these programs is valid only with centers that
do not depend on the simulated data: the emitted program is run with fixed
values in the two data vectors. A calibration that passes each simulated
dataset through `psyrat_computevarcomp` uses data-dependent centers and need not
give uniform ranks even for a correct program.

Chains start near an approximate mode that the program computes from the scores,
in any units; that is a change of coordinates and does not alter the posterior.
The recorded programs of 2026 are tied to each other: supplying the earlier
constants (1.70475 and 0.606136) as the two data vectors, together with the
earlier occasion-SD prior, gives the density of the program fitted before the
rulings, up to an additive constant. An integration test checks this for analysis
15 on the archived programs. The program that is fitted now is compared with the
model definition on compiled programs. Both tests are kept in the development
repository and are not distributed with the release.

A result fitted before this ruling stores no centers; its provenance names the
fixed centers it used and does not read "PsyRAT defaults".

### The prior center of the mean score (gamma analyses other than 15, 16, 19 to 21, 28, and 29)

`gamma.mu_center` and `gamma.sigma_center` are empty by default, and PsyRAT then
takes the centers from the scores, separately for each event in each fitted
group. The prior of an event's log-mean intercept is centered at the log of the
mean of its scores, and that of its log residual SD at this value plus
`0.5*(log(2) - nu_center)`. Analyses 15 and 16 have followed the same rule since
2026-11-16. Multiplying all scores by a constant moves the prior with the
scores, so G and D keep their values, and the prior of one event does not depend
on the other events or groups in the file. (Moderators are still standardized
over the whole file, so in a dynamic analysis the result of one group can still
depend on the others.)

The result stores the numbers used (`gamma_prior_centers`), and every exported
table names them as scores. The run configuration stores the empty entries, so it
can be used for other data. A number that you pass yourself is kept and serves
every event and group. When both events come from the same trials, the mean is that
of the pairs that are fitted.

The prior SD of each event's log mean is 0.5, so 95% of that prior lies between
0.38 and 2.7 times the mean score. The scores are thus used twice, once for the
center and once in the likelihood; the list "The centers have limits" above,
written for analyses 15 and 16, applies here too. The center follows the mean of
all scores, so one participant with scores about 50 times those of the others or
more pulls it upward; in a calculation for two occasions and 24 participants the
average D was then .05 lower. In 1,300 simulated data sets for analyses 10 and
18, with event means between 4 and 8 on average and between 3 and 12 in single
data sets, the average G and D differed by less than .01 from those with the fixed
center, and the share of 95% intervals that held the planted value by at most 1.0
percentage points.

The unit still matters for reading the tables, which print SDs and SEMs with two
decimals. For events from the same trials the residual variance of an event also
has a lower limit. It was 2.2e-16 in the unit of the scores, so mean scores
below about 1e-7, such as power in volts squared, gave wrong values for the
single events in versions up to 0.1.1-beta. It is now that number times the
squared mean score.

Most programs start their chains at random between -2 and 2 on the log scale.
For mean scores in the millions, or as small as power in volts squared, that is
far from the data, and a chain can need more of its warmup or fail the first
convergence check. A scripted run then repeats the fit with more iterations, and
the GUI offers to. (With simulated scores multiplied by 1e-12 and chains of 1,000 +
1,000 iterations, 2 of 60 runs needed one repeat, both for test-retest designs.) One
constant that brings the scores to an ordinary size avoids this.

Versions up to 0.1.1-beta used the fixed centers `log(5.5)` and `log(1.8333)`,
so their estimates depended on the unit of the scores. The table gives the
average change of the posterior mean of D and G (in this order) with these fixed
centers in the present models when all scores are divided or multiplied by 10,
3, and 2. The simulated event means lay between 4 and 8 on average, and between 3
and 12 in single data sets.

| Analysis | Occasions fitted | Score | ÷10 | ÷3 | ÷2 | ×2 | ×3 | ×10 |
|---|---:|---|---|---|---|---|---|---|
| 10, separate trials | 2 | average of occasions | −.27, −.31 | too few draws | −.03, −.01 | −.01, −.01 | too few draws | −.24, −.33 |
| 10, separate trials | 2 | one occasion | −.18, −.23 | too few draws | −.02, −.01 | .00, −.01 | too few draws | −.16, −.24 |
| 10, separate trials | 2 | within one occasion | +.27, +.29 | too few draws | +.04, +.05 | −.02, −.02 | too few draws | −.11, −.11 |
| 10, separate trials | 4 | average of occasions | −.37, −.32 | −.02, .00 | −.01, .00 | .00, −.01 | −.01, −.01 | −.22, −.22 |
| 10, separate trials | 4 | one occasion | −.17, −.19 | −.01, .00 | .00, .00 | .00, −.01 | −.01, −.01 | −.11, −.14 |
| 10, separate trials | 4 | within one occasion | +.28, +.30 | +.03, +.03 | +.01, +.02 | −.01, −.01 | −.01, −.02 | −.02, −.03 |
| 10, separate trials | 20 | average of occasions | .00, +.01 | .00, .00 | .00, .00 | .00, .00 | .00, .00 | .00, .00 |
| 10, separate trials | 20 | one occasion | .00, +.01 | .00, .00 | .00, .00 | .00, .00 | .00, .00 | .00, .00 |
| 10, separate trials | 20 | within one occasion | +.01, +.01 | .00, .00 | .00, .00 | .00, .00 | .00, .00 | −.01, −.01 |
| 10, same trials | 3 | average of occasions | −.39, −.45 | −.09, −.07 | −.03, −.01 | .00, .00 | −.03, −.03 | −.28, −.30 |
| 10, same trials | 3 | one occasion | −.26, −.37 | −.07, −.07 | −.02, −.02 | .00, .00 | −.03, −.03 | −.20, −.26 |
| 10, same trials | 3 | within one occasion | +.02, +.01 | .00, .00 | .00, .00 | .00, .00 | .00, .00 | +.01, .00 |
| 10, same trials | 20 | average of occasions | −.05, −.03 | not run | not run | not run | not run | −.02, −.01 |
| 10, same trials | 20 | one occasion | −.03, −.02 | not run | not run | not run | not run | −.01, −.01 |
| 10, same trials | 20 | within one occasion | −.07, −.05 | not run | not run | not run | not run | −.03, −.02 |
| 18 | 2 | average of occasions | −.17, −.20 | −.03, −.03 | −.02, −.01 | −.01, −.01 | −.04, −.03 | −.15, −.17 |
| 18 | 2 | one occasion | −.12, −.20 | −.02, −.03 | −.02, −.01 | −.01, −.01 | −.03, −.03 | −.11, −.17 |
| 18 | 2 | within one occasion | +.01, .00 | .00, .00 | .00, .00 | .00, .00 | .00, .00 | .00, .00 |
| 18 | 20 | average of occasions | −.01, .00 | not run | not run | not run | not run | .00, −.01 |
| 18 | 20 | one occasion | .00, .00 | not run | not run | not run | not run | .00, −.01 |
| 18 | 20 | within one occasion | −.02, −.01 | not run | not run | not run | not run | −.01, .00 |

"Average of occasions" is the average of four occasions for separate trials (15
trials; of two where two were fitted), of three for the same trials (12 trials),
and of two for analysis 18 (20 trials). Entries for a factor of ten come from
refits of two to eight data sets, and so do those for a factor of three with
events from the same trials and for analysis 18, and that for a third with
separate trials and four occasions. The other entries come from 200 to 500 data
sets for each design, whose posterior draws were reweighted to the shifted
centers; on the data sets that were also refitted, reweighting and refit agreed
within Monte Carlo error. "Too few draws": for too many data sets fewer than 400
effective draws were left. At a third of the unit, the 92 of 200 data sets with
two occasions and separate trials that had enough gave G and D within one
occasion .09 higher. Divided to an average of 1, as power divided by its
baseline has (8 data sets for each of four designs with two to four occasions),
the scores gave D across occasions .05 to .25 lower and G .02 to .22 lower, and
with separate trials G and D within one occasion .09 to .24 higher.

With few occasions the occasion effects take up the distance. In the refits with
two to four occasions and a factor of ten, the SDs of the occasion effects grew
by a factor of 1.6 to 24.3, and the posterior median of every other log-scale SD
changed by at most .012. The model cannot tell a wrong center from a shift that
all scores of an occasion share. One session needs a larger distance to do harm,
and the error can go the other way. In one simulated data set (32 participants,
15 trials) analyzed with 11 designs with one session, a factor of ten changed G
and D by at most .03. A factor of a hundred, about that of reaction times in
milliseconds, changed them by at most .02 in the analyses of single events (1,
3, 6 and 11). For difference scores from separate trials it raised D from
between .75 and .84 to between .89 and 1.00, and G and D of the single events in
analyses 7 and 8 by .03 to .07, because the model took the distance for a
difference between participants. With both events from the same trials, analysis
7 did not converge at a hundredth of the original unit; a hundred times was not
tested there. With only eight trials a factor of a hundred lowered G of a single
event from .91 to .01, and D cannot be higher than G; every participant fell
below the cutoff. There the model took the distance for a difference between
trials.

To repeat an analysis of an earlier version, replay its run configuration, which
holds the fixed numbers, or pass `gamma.mu_center = log(5.5)` and
`gamma.sigma_center = log(5.5) + 0.5*log(2/18)`. To use such a configuration for
other data, delete the two entries from it.

### Quartic tail

The quartic tail is a substantive choice. Plain half-t log-SD tails can give infinite
posterior means for the exponentially transformed observed-scale variance
components; the new quartic tails ensure finite positive moments under the
stated finite-design Gamma model. See the separate proofs in
[the derivation](gamma_dynamic_twofacet_derivation.md). The older models keep their
half-t priors for the SDs. For the crossed test-retest models (analyses 5, 10, 14, 25 and 27)
this was worked out on 2026-12-23. The posterior means of the observed-scale variance
components and of the pooled residual, and those of the SDs and SEMs formed from them, are
infinite whatever the data and the number of occasions, so PsyRAT withholds them and reports
the intervals. The residual SD at z = 0, sigma(0), has a finite mean; it leaves out the
highest-order remainder, so its square is not the pooled residual variance. Gamma 20, a
Development-only model, also has half-t priors on its log-scale SDs and still shows these
averages. Gamma 29 has a rule of its own.

The same argument holds for the gamma models with one session and half-t priors on the log-scale
SDs: strictly, the posterior means of their observed-scale variances are infinite too. Analysis 17
shows intervals only, and the others show the averages. In practice these are stable there. In a
calculation with independent draws and known effects, at least 20 participants with a log-scale SD
up to .7 and at least 8 trials with one up to .35, at most 2 of 1,000 averages lay more than 20%
above the usual value. With 12 participants and an SD of .7 about one in eight did.

Prospective sensitivity values are c = .75, 1, 1.5. The following moments describe the half-t cores, not the half-normal occasion SDs. For a half-t distribution with 3 degrees of freedom and core scale .5,
independent quadrature gives prior `E[exp(2*SD^2)]` of about 1.369, 1.738, and 7.455
respectively. At c = 1.5 the corresponding `E[exp(4*SD^2)]` is about 3.36 million.
Finite moments therefore do not guarantee negligible sensitivity or good
finite-chain precision. Compare every observed-scale variance component,
residual target and coefficient, with quantity-specific MCSE and intervals,
when varying this fixed tail scale. The [validation record](gamma_dynamic_twofacet_validation.md)
reports executed sensitivity separately from this prospective specification.
