# Native REML bootstrap results

The native `fitlme` engine fits by REML and simulates a parametric bootstrap on
the observed incidence design. It reports approximate frequentist intervals. Each new native G or D point evaluates the coefficient at the
variance components from the original fit, using the same stratum, score
weights and trial and occasion counts as its interval. The lower and upper
limits are percentiles of the aligned successful bootstrap coefficients. The
point can fall outside those limits. The SEM and variance-component points use bootstrap means. A cutoff based on the displayed point uses
the original-fit coefficient curve. That changes the required trial count when the
two point estimates cross the cutoff at different counts. The interval at the
selected count and the participants retained by that rule can therefore change.
Intervals at the same trial count, occasion count and score weights keep the
same bootstrap endpoints.

Original fits and refits use the same validity rule: recognized optimizer
warnings or nonfinite/complex estimates invalidate the fit. Zero variance
components remain admissible. MATLAB's **last** warning ID and message are
recorded for each fit/refit; this is not a complete optimizer warning history.
Thrown refit errors are recorded too. Failed refits are omitted, never replaced
with the fitted point. All components within a fit retain the same mask.

The approved adequacy floor is unchanged: at least 90% of requested refits must
succeed, and at least 200 successes are required if 200 or more were requested.
The floor applies to each independent fit. It does not establish interval
coverage or remove failure-selection bias. An invalid original fit remains
invalid even if its subsequent bootstrap passes the count floor. Such a result
can be saved when the rerun is declined. G and D for that fit are then the means
of its bootstrap refits. The refits are simulated from the failed estimates, so
these means do not repair the fit. The viewer names the fit in a notice, and the
exported header adds the point method.

## Draw access and compatibility

For analyses 1–5 and 23/24, independent output columns remain numeric when their
successful-draw counts are equal. When they differ, each cell contains the
complete numeric vector for one fit. Read either representation with:

```matlab
person_sd = psyrat_draw_column(REL.out.sig_u, column);
trial_sd = psyrat_draw_column(REL.out.sig_trl, column);
residual_sd = psyrat_draw_column(REL.out.sig_e, column);
```

These field names belong to analyses 1–4. Analysis 23 stores the residual SD as
`sig_err`. Analyses 5 and 24 store the person SD as `sig_id` and the residual SD
as `sig_err`.

Joint components within one fit are aligned by successful replicate index.
Equal row numbers in different independent fits do not establish joint
cross-fit uncertainty. No values are padded, resampled, or discarded to obtain
a rectangular array. External scripts directly indexing `REL.out.x(:,k)` need
the accessor for unequal-size results. Existing equal-size numeric results and
their scientific summaries keep their representation.

## Evidence in saved results and exports

`REL.engine_meta.fits(k)` records the output label, design, seed, formula,
original point/validity, requested/successful/failed counts, success mask,
retained indices and per-replicate warning/error records. Top-level counts sum
over fits. `draw_layout` and `draw_dependence` identify the storage contract.

The JSON sidecar retains `estimation.bootstrap_reps` as the **per-fit replay
setting**. `bootstrap_requested_total`, `bootstrap_ok` and `bootstrap_failed`
describe all fits, as stated by `bootstrap_counts_scope`; `bootstrap_fits`
retains individual records. New native results record the G/D point method in
`REL.engine_meta.coefficient_point_estimator` and the run-config
`estimation.coefficient_point_estimator`. A saved result without the field
retains its historical bootstrap-mean point. Replaying a sidecar that
identifies the native engine restores that run's recorded point method,
including the bootstrap mean for historical sidecars. Viewer notices and exported headers report counts
by fit. MCMC trace plots are unavailable for bootstrap results; bootstrap
replicates must not be reshaped as chains.

Exported provenance identifies the interval method. Design 24 results that
can use both methods label the confidence level and record the absolute SEM
interval method for each row. Other native results use the bootstrap label. It records Bayesian priors
and MCMC chain/warmup/sampling settings as not used. Sidecars keep those
configured values for later Bayesian replay, with `priors_applied=false` and
`mcmc_settings_applied=false`. Saved diagnostic thresholds describe original-fit
validity and the per-fit 90%/conditional-200 success floor; the internal Rhat/ESS
compatibility row is not a measured MCMC diagnostic. Plot window titles use the
requested interval percentage. Bayesian controls retain credible-interval
wording. These presentation changes do not alter interval endpoints or draws.
The fitlme `REL.out.conv.thresholds` record replaces `rhat_less_than` and
`ess_at_least` with the bootstrap criteria; external consumers of those fields
must use the engine-appropriate threshold record.

For historical native results, complete original/replicate validity records and
all aligned draws, if available, can support reassessment and re-summary under
the same validity rule and success floor. Refit when necessary records or
discarded draws cannot be recovered, or the original fit or success floor fails.
Saved draws alone do not identify which earlier refits emitted warnings, and
absent warning records cannot be reconstructed. Historical native ML results
still require REML refitting.

Re-display/re-summary/table export updates presentation labels. Explicitly
regenerate the run-config sidecar with `psyrat_write_runconfig` to add its
application flags; table exports do not write that sidecar. To refresh historical
threshold/scope metadata, assign the result of `psyrat_checkconv`, resave it,
then regenerate its sidecar.
That recheck does not recover missing original/refit validity history or rerun
diagnostic parsing/classification; it is not new scientific validation.

## Repeated-dataset evidence

The December 2026 fresh Gaussian validation used 400 independent datasets in
each of eight settings spanning designs 1, 2, 5, 23 and 24. Original-fit G/D
reduced the equally setting-weighted average absolute bias from .0630 to .0352
and mean absolute error from .0971 to .0908. Across 34 coefficient and stratum
comparisons, 18 passed the ±.05 point-bias criterion, 14 were inconclusive,
and two failed. The failures were group 2 D in the near-zero trial-variance
setting and combined G in the two-occasion design 5 setting. Stability D in
that two-occasion setting had higher mean absolute error under the new point
method (increase .0262).

All 3,200 datasets ultimately received intervals. Seven first scheduled
assignments stopped before MATLAB generated a dataset and were recovered on
their assigned seeds. All 3,600 original fits and all 3,600,000 refits succeeded
once invoked. The bootstrap intervals for G/D covered their targets in 361 to
393 of 400 datasets per comparison. Twenty-seven comparisons passed the
prespecified coverage criterion and seven were inconclusive. For five-occasion
design 24, the absolute SEM intervals for equivalence and stability covered
343/400 and 329/400 respectively, below the criterion. These results apply to
the simulated settings and fixed score projections. The effect of dropping a
naturally failed refit remains unmeasured in this cohort. The study is archived
as `fitlme-point-fresh-20261207`.

## Absolute SEM on a complete design 24 panel

New native Gaussian fits use a generalized pivotal interval for the 95%
absolute standard error of measurement for equivalence (CE) and stability
(CS) when all participants have the same occasions and ordinal splits and
the summary uses the observed score. There must be at least two levels on
each facet. The lower and upper limits are the 1st and 96th percentiles
of the pivot on the SEM scale. The SEM point remains the mean of the
successful bootstrap SEMs. The original fit and bootstrap must still pass
their checks; after a failed original fit, the limits are bootstrap percentiles.

The method uses the focal-facet and person-by-facet observed mean squares.
The focal facet is split for CE and occasion for CS. In a complete Gaussian
panel the appropriate weighted expectations sum to the absolute error variance.
The coverage of this interval has been checked only by simulation (below).
Heterogeneous item counts can affect the chi-square approximation and the
independence of the mean squares.

The second, independent 400-panel study compared the methods on complete
14-person, five-occasion, five-split panels. The bootstrap percentiles covered
339/400 CE targets and 351/400 CS targets. The generalized intervals covered
377/400 and 381/400. Empirical coverage varies with the design. Seven additional
complete-panel settings tested fitted-score variance structures, participant
and facet counts, and item-count patterns in data-only simulations.

The native result and replay sidecar record `case24_observed_sem_interval`.
The coefficient table includes absolute SEM limits and the method used for
each row. New results record `generalized_pivotal_01_96` as the eligible
observed-score policy. Irregular panels, numeric score projections, other
confidence levels, CES, relative SEM, G/D intervals, and strata whose original
fit failed the validity check use bootstrap percentiles. Historical native
results and sidecars retain their original bootstrap intervals. Bayesian
analyses use their saved posterior draws.
The follow-up audit is archived as `fitlme-bias-sem-20261207`.
