# Running an analysis

A scripted analysis is three calls. `psyrat_run` estimates the variance
components and saves the result, `psyrat_relsummary` turns them into
reliability coefficients and trial-count cutoffs, and `psyrat_report` assembles
the tables and writes them to disk. Chapter 14 and Appendix D of the
[user manual](../manual/index.md) walk through the sequence; the entries below
are the lookup for each call. `psyrat_start` opens the graphical interface
instead.

## psyrat_computevarcomp

### Description

Estimates the variance components for one prepared data table, with CmdStan or
one of the native engines. This is the estimation function that `psyrat_run`
and the graphical interface both call. Call it directly only when you need
something `psyrat_run` does not expose; `psyrat_run` adds the data loading,
the convergence reruns, the saved `.psyrat` file, and the run-config sidecar.

For gamma analyses 15 and 16, every fitted group must have at least two
occasions. Its moderators must vary, and neither they nor their product may be
an exact combination of the others. Participants, occasions and trials must be
crossed well enough to tell their variance components apart. These checks run
before any group is fitted, and a failure stops the run with a message. Passing
them does not show that the data are informative enough for precise estimates.

Convergence monitoring for these two designs includes the sampled coordinates,
the correlation factors and the population mean of each event over the
occasions, because the intercepts and the occasion and person effects are drawn
afterwards, and fresh draws cannot show whether the chains mixed. Only the
entries of a correlation matrix or of its Cholesky factor that are constant by
definition are exempt.

The two-occasion G and D recovery studies for Gamma location-scale analyses
15/16 used four chains, 1,000 warmup and 2,000 retained iterations per chain,
`adapt_delta=.95`, `max_treedepth=12`, and one thread per chain. The earlier
qualification profile used 4,000 retained iterations per chain. The
model-specific defaults for acceptance target and depth are .95 and 12.
Supply `warmup` and `sampling` explicitly to reproduce either profile;
`psyrat_run` uses 1,000 and 2,000 for these two analyses when you pass neither. Group G
and the mean of participant G in analysis 16 have scoped recovery evidence.
In the dedicated D study one fit missed the point-error tolerance and one
was refused because of a software error, since corrected. In 400 simulated data sets
with two occasions, group G for the average of both was within .10 of its planted value
in 79% to 84%, and D over occasions was not recovered. With only two fitted occasions, CS or CES dependability can be
sensitive to the occasion prior. [Chapter 15 of the manual](../manual/15_advanced-designs.md)
gives the design, results, and arithmetic group-D cross-check.
With one occasion, use the corresponding one-facet model (12/13 for these
independent-residual dynamic differences); one occasion cannot identify the
separate occasion-related components or test-retest stability.

### Usage

```matlab
RELout = psyrat_computevarcomp('data', data, 'chains', chains, ...
    'warmup', warmup, 'sampling', sampling)
```

### Arguments

| Argument | Required or default | Description |
|---|---|---|
| `data` | required | Data table as prepared by `psyrat_loadfile`, with its column names. |
| `chains` | required | Number of chains. An integer of 1 or more; `psyrat_run` requires 3 or more. |
| `warmup` | required with `sampling` | Warmup iterations per chain. |
| `sampling` | required with `warmup` | Post-warmup sampling iterations per chain. |
| `iter` | alternative to `warmup` and `sampling` | Total iterations per chain, split evenly between warmup and sampling. Kept for older scripts, and ignored when `warmup` and `sampling` are given. |
| `verbose` | 1 | 1 does not print iterations, 2 prints them. |
| `showgui` | 1 | 1 shows no progress window, 2 shows one. |
| `cmdstanoutdir` | `~/Desktop/PsyRAT_CmdStan` | Folder where the generated model files and CmdStan output are written. Without a Desktop folder the default is the current folder. Runs from the GUI and `psyrat_run` pass a folder of their own inside this one. If you call this function yourself from several sessions at once, give each call its own folder, because the file names inside are fixed. |
| `seed` | 12345 | Random-number seed. |
| `sserrvar` / `ssubjrel` | 1 | Subject-level reliability: 1 off, 2 on. Two names for one setting; if both are passed and differ, `ssubjrel` is used, with a warning. |
| `diffest` | 1 | Difference scores: 1 off, 2 two-event difference, 3 four-event difference of differences. |
| `dodmap` | required when `diffest` is 3 | The four event labels of the difference of differences, in order. |
| `diffrescor` / `diffwpcov` | 1 | Residual covariance between co-occurring events of a difference score: 1 fixed at zero, 2 estimated. Two names for one setting; if both are passed and differ, `diffwpcov` is used without a warning. |
| `dynrel` | 1 | Dynamic (conditional) reliability: 1 off, 2 on. |
| `splits` | 1 | 1 single-trial data, 2 parallel splits, 3 nonparallel splits. |
| `ssrescor` | 1 | Residual correlation in the subject-level concurrent dynamic difference design: 1 one population value, 2 one per participant. |
| `family` | `'gaussian'` | Observation model: `'gaussian'` or `'gamma'`. |
| `dispersion` | set by design | Gamma concurrent difference designs: 1 one dispersion per participant and event, 2 one dispersion per event, with no participant-specific term. Gamma analyses 17 and 18 accept only 2; there the dispersion of each event also depends on the predictor. |
| `gammascale` | set by design | Gamma family: 1 log-nu dispersion, 2 log residual SD. The two are different estimands. |
| `engine` | 1 | 0 automatic, 1 CmdStan, 2 native fitlme, 3 native HMC. The default here is CmdStan; `psyrat_run` defaults to automatic. |
| `priors` | `psyrat_default_priors` | Prior structure. Fields left out fall back to the defaults. |
| `bootstrap_reps` | 1000 | Bootstrap resamples for the native fitlme engine. |
| `hmc_gradient` | `'auto'` | Gradient method for the native HMC engine: `'auto'`, `'ad'`, or `'numer'`. |
| `adapt_delta` | `[]` | Sampler target acceptance rate; empty keeps each model's own value. |
| `max_treedepth` | `[]` | Sampler maximum tree depth; empty keeps the default. |
| `withinchain` | 1 | Within-chain parallelization: 1 off, 2 on. |

Gamma analysis 21 needs at least two chains, 1 warmup and 64 sampling
iterations per chain, and it refuses `adapt_delta`, `max_treedepth` and
`withinchain` 2, because its method fixes those sampler settings (Section
15.5 of the manual).

### Value

`RELout`, the result structure that `psyrat_run` stores as `psyrat_data.rel`.
Its main fields are `analysis` (the design that was fitted), `events` and
`groups` (the labels), `data` (the tables passed to the engine), `nwarmup`,
`nsampling`, and `niter`, and `out`, which holds the posterior draws.

For the one-facet design `out` holds `mu` (means), `sig_u` (between-person
SD), `sig_e` (residual SD), and `sig_trl` (trial main-effect SD), one column
per group and event combination, with the column names in `out.labels`. Other
designs store their own components; the test-retest design, for example,
stores `sig_id`, `sig_occ`, `sig_trl`, `sig_trlxid`, `sig_occxid`,
`sig_trlxocc`, and `sig_err`. `out.conv` holds the convergence statistics.

### Details

The `sig_` components are stored as standard deviations, not variances. The
difference-score designs are the exception: they store `id_varcov` and
`trl_varcov` as variances and covariances and `b_sigma` as log residual SDs. A
label that combines an event and a group joins them with `_;_`.

The function does not check convergence by itself in a way a script can act
on, and it does not rerun. `psyrat_run` does both.

### See also

`psyrat_run`, `psyrat_loadfile`, `psyrat_checkconv`, `psyrat_default_priors`

## psyrat_relsummary

### Description

Computes the reliability summary for a one-facet or test-retest result: the
coefficients across trial counts, the trial-count cutoff for a chosen
reliability threshold, the participants who meet it, and the overall
coefficients. These are the coefficients expected for the fitted population at the mean (or
median) trial count of the retained participants, or of all participants in test-retest
difference scores. For
analyses 6 and 8 the overall table shows the average of the retained participants' own
coefficients. For analysis 8 the coefficient of the group at the retained mean count is kept as
well, and the plot marks it. Analysis 25 has no overall coefficient.

### Usage

```matlab
[psyrat_data, relerr] = psyrat_relsummary('psyrat_data', psyrat_data, ...
    'analysis', analysis, ...)
[psyrat_data, relerr] = psyrat_relsummary('psyrat_data', psyrat_data, ...
    'analysis', 'sing', 'depcutoff', .80, 'meascutoff', 2, 'depcentmeas', 1);
```

### Arguments

| Argument | Required or default | Description |
|---|---|---|
| `psyrat_data` | required | The structure returned by `psyrat_run` or loaded from a `.psyrat` file. |
| `analysis` | required | Which summary to compute: `'sing'`, `'sing_sserr'`, `'sing_diff'`, `'sing_diff_sserr'`, `'trt'`, `'trt_sserr'`, or `'trt_diff'`. This is not the string stored in `psyrat_data.rel.analysis`. |
| `depcutoff` | required on the `sing` routes and on `trt_sserr` | Reliability threshold. On the subject-level routes it decides which participants are retained; on the others it sets the trial-count cutoff. |
| `relcutoff` | required on `trt` and `trt_diff` | The same threshold, under the name those two routes use. |
| `meascutoff` | required | Which estimate is compared with the threshold: 1 lower interval limit, 2 point estimate, 3 upper interval limit. |
| `depcentmeas` | required on the `sing` routes | Central tendency of the trial counts used for the overall coefficient: 1 mean, 2 median. |
| `relcentmeas` | required on `trt` and `trt_diff` | The same choice, under the name those two routes use. |
| `gcoeff` | required on `trt` and `trt_diff`; otherwise 1 | 1 dependability, 2 generalizability. The `sing_diff` and `sing_diff_sserr` routes ignore it and use `diffgcoeff`. |
| `diffgcoeff` | 1 | Coefficient for the difference score on the difference routes: 1 dependability, 2 generalizability. |
| `reltype` | required on the `trt` routes | 1 equivalence, 2 stability, 3 equivalence and stability. |
| `noccmode` | 1 | Test-retest routes: 1 summarizes a score from a single occasion, 2 a score averaged over occasions. |
| `nocc` | number of observed occasions | Number of occasions averaged when `noccmode` is 2. |
| `CI` | .95 | Interval width, between 0 and 1. |
| `interactive` | the flag stored in the result, otherwise true | Whether a threshold failure may open a dialog. Pass `false` when summarizing a file saved by the graphical interface from a script. |

### Value

`psyrat_data`, with the summary added as `psyrat_data.relsummary`. The summary
is organized by group and then by event: `relsummary.group(g).event(e)` holds
the trial-count cutoff (`trlcutoff`), the coefficient at the cutoff, and the
overall coefficient for that group and event, and `relsummary.group(g)` holds
the retained, excluded, and observed participant IDs (`goodids`, `badids`,
`observedids`). `relsummary.ciperc` records the interval width. For gamma analyses 5, 10
and 25, `relsummary.component_mean_notice` says why averages are withheld: the posterior
means of the standard deviations and SEMs are infinite. Their limits are kept, and the
averages are `NaN`.

`relerr`, a structure of flags. `trlcutoff` is 1 when a cutoff could not be
found within the trial counts examined, and `trlmax` is 1 when a cutoff lies
beyond the largest trial count observed. `nogooddata` is 1 when the summary
stopped early because there was nothing to summarize. It is not the test for
whether any participant met the threshold: when none did, the summary still
finishes, `relsummary.group(g).goodids` is empty, and
`relsummary.group(g).event(e).summary_population` records that the values
describe the full sample.

### Details

The dynamic reliability, nonparallel data-splits, and difference-of-differences
designs do not use this function. Call `psyrat_report` directly on those
results. An `analysis` value outside the seven keys stops with an error that
lists them.

Argument names are checked against the names the function reads on any route.
A name outside that list, such as the misspelling `'gcoef'`, stops with an
error (`varargin:unknownOption`) that lists the accepted names; a misspelled
`psyrat_data` or `analysis` stops with its own error first. Names must be
character vectors (single quotes); a name in double quotes is refused. Case is
ignored in the names, except that `analysis` must be lower case. A name that belongs
to another route is accepted and not used. Each route reads only its own name
for the threshold, `depcutoff` or `relcutoff`, and stops with a
missing-argument error when given the other. Section 14.2 of the manual has a table of which arguments each
route needs.

The function does not refit anything, so it can be called again on the same
result with a different threshold or coefficient.

### See also

`psyrat_run`, `psyrat_report`, `psyrat_rel_sing`, `psyrat_rel_trt`

## psyrat_report

### Description

Assembles the results of an analysis into MATLAB tables and, when given a
folder, writes them to disk. It opens no window and does not refit or
recompute the summary.

### Usage

```matlab
report = psyrat_report(psyrat_data, ...)
report = psyrat_report(psyrat_data, 'outdir', outdir, 'format', '.csv');
```

### Arguments

| Argument | Required or default | Description |
|---|---|---|
| `psyrat_data` | required | A result structure. For the one-facet and test-retest designs it must already carry the summary from `psyrat_relsummary`. |
| `outdir` | `''` | Folder to write the tables into; it is created if needed. Left empty, nothing is written and the tables are only returned. |
| `format` | `'.xlsx'` | File format of the written tables: `'.xlsx'` or `'.csv'`. |
| `CI` | the summary's width, otherwise .95 | Interval width for the intervals this function computes. |
| `ntrials` | 50 | One-facet and test-retest designs: largest trial count in the reliability-by-trial-count table. |
| `reltype` | 3 | Two-facet dynamic reliability: 1 equivalence, 2 stability, 3 both. |
| `nocc` | `[]` | Two-facet dynamic reliability: number of occasions (empty means 1), or `'observed'`. Multi-occasion nonparallel splits: a number requests a projection to that many occasions. |
| `obs` | `[]` | Nonparallel splits: a number requests a projection to that many splits. Empty reports the observed design. Gamma analyses 17 and 18: the number of trial pairs, as one number or two equal ones. A non-empty value on any other result (one-facet, test-retest, their difference-score and subject-level forms, parallel splits, difference-of-differences, or another dynamic-reliability result) is an error (`psyrat_report:obsNotUsed`). |
| `ngrid` | 25 | Dynamic reliability: grid points per predictor. |
| `marginal` | 0 | Dynamic reliability, Gaussian non-difference designs: 0 typical person, 1 population average. |
| `surface_target` | `[]` | Dynamic reliability, gamma non-difference designs and gamma location-scale difference analyses 15 and 16: `'population_marginal'` or `'typical_person'`. |
| `evaluate_gate` | `false` | Has no effect in this version: the fit check of gamma analyses 15 and 16 is evaluated only when the model is fitted. A value that is not a logical scalar is an error (`psyrat_report:evaluateGate`). |

### Value

`report`, a structure.

- `tables`: the tables, which depend on the design. One-facet and test-retest
  results return `cutoff`, `overall`, and `curve`, with `diffcurve` for the
  test-retest difference design. Subject-level results return `variance` and
  `sscoeffs`, with `sscoeffs_diff` for the subject-level difference design.
  Nonparallel data-splits results return `coefficients` and `varcomp`. Dynamic reliability results return `surface` and `varcomp`,
  with `ssrel` for the subject-level variants. Gamma analysis 18 also returns
  `components`: for each source of variance at each grid point, the variance of
  each event, their covariance, and the variance of the difference. Gamma analyses 15 and 16 also
  return `sensitivity`: the prior-sensitivity rows of the occasion-SD prior
  (seven prior rows of fifteen cells per stratum, read from the record stored
  with the result), written as `<base>_sensitivity`; its header lines are in
  `sensitivity_note`. Difference-of-differences
  results return `dod_observed` and `dod_varcomp`. For gamma analyses 14, 25 and 27 the averages
  of variances, SDs and SEMs in the unit of the scores are withheld (except the residual SD
  at a moderator value of zero in analyses 14 and 27): `varcomp`, `ssrel`, and
  `sscoeffs` hold `NaN` there, `variance` holds text with the interval, and the files read `Withheld`.
  Gamma analysis 17 gives no averages of variances and covariances either. Neither does gamma
  analysis 18 when the prior of the saved fit cannot be verified. `varcomp` holds `NaN` there, and
  for analysis 18 so do the averages in `components`.
- `provenance`: the header lines written above every exported table (measure, seed,
  engine, priors, convergence). When an older result of gamma analyses 15 or 16 is
  reported with a newer version of the toolbox, the sensitivity table can be
  withheld; the main tables stay (Appendix E of the manual). The original
  export keeps the comparison checked when it was produced.
- `d_occasion_notes`: table-specific interpretation of D where the fitted occasion count and choice of coefficient warrant it. The written tables carry the same notes.
- `files`: the paths of the files written, empty when `outdir` was not given.
- `analysis` and `rel_analysis`: the family of tables that applied and the
  stored design string.
- Notes that apply to particular designs, such as `cutoff_note`,
  `retention_note`, `curve_note`, and `estimand_note`. Each is also written
  into the header of the exported tables.

### Details

Files are named after the result's save name and the table, for example
`study_overall.csv`, and a repeat call replaces an existing file of the same
name. A result with no save name is written as `psyrat_report_` followed by
the table name, and in that case an existing file stops the call.

Read `report.cutoff_note` before quoting a trial-count cutoff. It is returned
for the one-facet and test-retest families, is empty for a clean run, and
otherwise explains a cutoff that could not be calculated or one that
extrapolates beyond the observed trial counts.

### See also

`psyrat_relsummary`, `psyrat_dynrel_summary`, `psyrat_splits_summary`

## psyrat_reprocess_gamma_result

### Description

Brings a saved gamma-family result up to the current residual-target contract
without refitting. Appendix C of the manual explains when this is needed and
what changes.

### Usage

```matlab
[updated, record] = psyrat_reprocess_gamma_result(source, ...)
[updated, record] = psyrat_reprocess_gamma_result('study.psyrat', ...
    'output', 'study_v2.psyrat');
```

### Arguments

| Argument | Required or default | Description |
|---|---|---|
| `source` | required | A `psyrat_data` structure, a bare result (`rel`) structure, or the path of a `.psyrat` or `.mat` file that holds `psyrat_data`. |
| `output` | required for a file; otherwise none | Path of a new `.psyrat` or `.mat` file to write. It must not already exist. A structure given without `output` is returned and nothing is written. A bare result structure cannot be written. |
| `surface_target` | `'population_marginal'` | Dynamic non-difference designs only: `'population_marginal'` or `'typical_person'`. A target already stored in the result is kept when none is given. |

### Value

`updated`: a `psyrat_data` structure when `source` was a file or a
`psyrat_data` structure, or a result structure when `source` was one. It is
stamped with the target contract and, for the static subject-level test-retest
design, its residual encoding is reprocessed.

`record`: a structure describing the migration, including the versions it
moved between, the fields read and written, and its limitations. The record is
also stored inside the updated result, unless the result was already current.

### Details

The source file is never modified, and an existing destination is never
replaced. Spreadsheet and text exports are refused because they hold no
posterior draws. For the static subject-level test-retest design a summary
stored in the result is removed, so run `psyrat_relsummary` again afterward.

### See also

`psyrat_dynrel_summary`, `psyrat_report`

## psyrat_run

### Description

Runs a complete analysis from the command line: loads the data, estimates the
variance components, checks convergence, and saves the result. It follows the
same estimation path as the graphical interface.

### Usage

```matlab
psyrat_data = psyrat_run('file', file, 'savepath', savepath, ...
    'savename', savename, ...)
psyrat_data = psyrat_run('file', 'ern.csv', 'eventcol', 'event', ...
    'savepath', outdir, 'savename', 'ern.psyrat');
```

### Arguments

Supply exactly one of `file` and `data`.

| Argument | Required or default | Description |
|---|---|---|
| `file` | one data source required | Path to a long-format data file with one row per single-trial score. |
| `data` | one data source required | A long-format table already in the workspace. |
| `savepath` | required | Existing folder for the output. No spaces. |
| `savename` | required | Output file name. `.psyrat` is added unless the name ends in `.psyrat`, `.mat`, `.json` or `.lock`. No spaces. |
| `config` | `''` | Path of a `_runconfig.json` sidecar from an earlier run. Options not passed are filled in from it. |
| `idcol` | `'id'` | Participant ID column. |
| `meascol` | `'meas'` | Numeric score column to analyze. |
| `eventcol` | `''` | Event or condition column. Empty means one event. |
| `groupcol` | `''` | Between-person group column. Empty means one group. |
| `timecol` | `''` | Occasion column. Naming one selects a test-retest design. |
| `weightcol` | `''` | Column holding the number of trials in each split mean. Required for the splits designs. Pair it with `splits` 2 or 3; with `splits` 1 it is an error. |
| `dim1col`, `dim2col` | `''` | Continuous person-level predictor columns. Naming `dim1col` selects dynamic reliability. |
| `whichevents`, `whichgroups`, `whichtimes` | `{}` | Cell arrays of the labels to analyze, matched exactly, including letter case. Empty means all. A list without its column stops the call. |
| `chains` | 4 | Number of chains. An integer of 3 or more. |
| `warmup` | 5000 | Warmup iterations per chain. Gamma analyses 15 and 16 use 1,000 when you pass neither `warmup` nor `sampling`. |
| `sampling` | 5000 | Post-warmup sampling iterations per chain. Gamma analyses 15 and 16 use 2,000 when you pass neither `warmup` nor `sampling`. |
| `seed` | 12345 | Random-number seed. |
| `adapt_delta` | `[]` | Sampler target acceptance rate, between 0 and 1. Empty keeps each model's own value. |
| `max_treedepth` | `[]` | Sampler maximum tree depth, a positive integer. Empty keeps the default. |
| `verbose` | 2 | 1 quiet, 2 prints the sampler's iterations. |
| `withinchain` | 1 | Within-chain parallelization: 1 off, 2 on. |
| `priors` | `psyrat_default_priors` | Prior structure. A partial structure is merged over the defaults. A name that PsyRAT does not know stops the call. |
| `engine` | automatic | `'auto'`, `'cmdstan'`, `'fitlme'`, or `'hmc'` (or 0, 1, 2, 3). |
| `bootstrap_reps` | 1000 | Bootstrap resamples for the native fitlme engine. |
| `hmc_gradient` | `'auto'` | Gradient method for the native HMC engine: `'auto'`, `'ad'`, or `'numer'`. |
| `family` | `'gaussian'` | Observation model: `'gaussian'` or `'gamma'`. |
| `ssubjrel` | 1 | Subject-level reliability: 1 off, 2 on. |
| `sserrvar` | none | Older name for `ssubjrel`. |
| `diffest` | 1 | Difference scores: 1 off, 2 two-event difference, 3 four-event difference of differences. |
| `dodmap` | `{}` | The four event labels of a difference of differences, in order. Required when `diffest` is 3, an error otherwise (one that `config` restored is then not used). |
| `diffrescor` / `diffwpcov` | 1 | Residual covariance between co-occurring events of a difference score: 1 fixed at zero, 2 estimated. Two names for one setting. |
| `dynrel` | 1 | Dynamic reliability: 1 off, 2 on. Naming `dim1col` turns it on. |
| `splits` | 1 | 1 single-trial data, 2 parallel splits, 3 nonparallel splits. |
| `ssrescor` | 1 | Residual correlation in the subject-level concurrent dynamic difference design: 1 one population value, 2 one per participant. 2 also needs `dim1col`, `diffest` 2, `ssubjrel` 2 and `diffrescor` 2. |
| `dispersion` | set by design | Gamma concurrent difference designs: 1 one dispersion per participant and event, 2 one dispersion per event, with no participant-specific term. Gamma analyses 17 and 18 accept only 2; there the dispersion of each event also depends on the predictor. |
| `gammascale` | set by design | Gamma family: 1 log-nu dispersion, 2 log residual SD. The two are different estimands. |
| `interactive` | `false` | `true` allows the rerun dialog when a model does not converge. |

Each column can fill only one role. Naming the same column in two of `idcol`,
`meascol`, `eventcol`, `groupcol`, `timecol`, `weightcol`, `dim1col`, and
`dim2col` is an error (`psyrat_run:duplicateRole`); names are compared without
regard to case.

Gamma analysis 21 needs at least 1 warmup and 64 sampling iterations per
chain, and it refuses `adapt_delta`, `max_treedepth` and `withinchain` 2,
because its method fixes those sampler settings (Section 15.5 of the manual).
A `config` replay fills in the options a call leaves out, so pass `[]` to
clear a recorded `adapt_delta` or `max_treedepth`, `''` to clear a recorded
`groupcol` or `dim2col`, and `1` to clear a recorded `withinchain` 2.

### Value

`psyrat_data`, the result structure, which is also saved as the single
variable in the output file. `psyrat_data.rel` holds the variance-component
draws, the estimation settings, and the convergence diagnostics (see
`psyrat_computevarcomp`). `psyrat_data.proc` holds the column mapping, the
label selections, the output location, and the data as loaded.
`psyrat_data.raw` holds the input table and the name of the source file.

A `_runconfig.json` file is written next to the output, recording the settings
of the run.

### Details

One call analyzes one score column. Loop over calls to analyze several.

When a model does not converge and `interactive` is false, the run doubles the
warmup and sampling iterations and fits again, up to four more times, and then
stops with an error. Gamma analyses 15 and 16 have a stricter check and are fitted
again at most twice (Section 15.6 of the manual), and gamma analysis 21 is not
refitted this way (Section 15.5). The error message lists the entries that failed the
check (at most 10), with R-hat and effective sample size where a value exists. No `.psyrat` file and no
run-config file are written in that case.

Section 14.8 of the manual states the conditions attached to the design
options, and `help psyrat_run` prints the full notes.

### See also

`psyrat_relsummary`, `psyrat_report`, `psyrat_computevarcomp`, `psyrat_loadfile`

## psyrat_start

### Description

Opens the PsyRAT home screen, from which data are processed, imported and
scored, and viewed. If the toolbox folders are not yet on the MATLAB path it
adds them and saves the path. It also checks that the dependencies are
installed, and offers to install them in place of opening the home screen when
they are not.

### Usage

```matlab
psyrat_start
```

### Arguments

None.

### Value

Nothing is returned to the workspace.

### Details

`psyrat_start` checks at every launch that CmdStan is ready. The checks of the
other dependencies and the release check run once per MATLAB session and are
reused when the home screen is reopened. They are repeated automatically when the CmdStan
or MatlabStan installation in use changes, and
`psyrat_startgate_cache('clear')` makes the next call repeat them.

### See also

`psyrat_run`, `psyrat_startview`, `psyrat_installdependents`, `psyrat_startgate_cache`
