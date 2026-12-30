# Summaries, data, and checks

These functions sit one level below the three main calls. `psyrat_report`
calls the two summary functions for the designs that do not go through
`psyrat_relsummary`, and `psyrat_run` calls the loader, the validator, and the
convergence check. Each can also be called directly, which is useful for
inspecting a result or for checking a data file before a long run.

## psyrat_checkconv

### Description

Evaluates the convergence statistics stored in a result and records the
verdict.

### Usage

```matlab
RELout = psyrat_checkconv(REL)
```

### Arguments

| Argument | Required or default | Description |
|---|---|---|
| `REL` | required | A result structure from `psyrat_computevarcomp`, such as `psyrat_data.rel`. |

### Value

`RELout`: the same structure with `out.conv.converged` set to 1 when the fit
converged and 0 when it did not, and with the thresholds that were applied
recorded in `out.conv.thresholds`.

### Details

A fit counts as converged when every assessed parameter has a potential scale
reduction factor (R-hat) below 1.1 and an effective sample size of at least 10
times the number of chains. A diagnostic that is missing or not finite also
counts as not converged. For a result from the native fitlme engine the
recorded thresholds describe that engine's own validity rule instead.
`psyrat_run` applies this check itself, so a result it saved already carries
the verdict. For gamma analyses 15 and 16 it also applies a stricter check
(Section 15.6 of the manual).

### See also

`psyrat_run`, `psyrat_computevarcomp`

## psyrat_default_priors

### Description

Returns the default priors for the estimation models, as a structure that can
be edited and passed back through the `priors` option.

### Usage

```matlab
priors = psyrat_default_priors
```

### Arguments

None.

### Value

`priors`, a structure with one field per family of models. Most values inside
are the scale of the named prior. In the `gamma` field, the values whose names
end in `_center` are prior locations, and the fields named `lkj` (in `dod` and
`gamma`) and `modular_lkj` are shape parameters of correlation priors.

| Field | Models it applies to |
|---|---|
| `single` | One-facet models: `mu`, `sig_u`, `sig_trl`, `sig_e`. |
| `sserr` | The single-session subject-level model (analysis 6): `sig_trl`. |
| `dynrel` | Dynamic reliability models: `sig_trl`, `b`, `b_sigma`. |
| `trt` | Test-retest models: `mu` (analyses 5 and 24 only), `sig_id`, `sig_occ`, `sig_trl`, `sig_err`, `sig_trlxid`, `sig_occxid`, `sig_trlxocc`. |
| `diff` | Difference-score models: `b` (prior SD of each event's mean), `b_sigma`, `sd_id`, `sd_trl`, `sd_id_sigma`, `rescor_mu`, `sd_rescor`. |
| `diff_trt` | Two-facet difference-score models: `b` (prior SD of each event's mean), `b_sigma`, `sd_id`, `sd_trl`, `sd_occ`, `sd_tid`, `sd_oid`, `sd_to`. The person SDs of analyses 16, 20, 22, and 29 come from `diff.sd_id` and `diff.sd_id_sigma` instead, and analysis 29 also takes `b` and `b_sigma` from `diff`. |
| `dod` | Difference-of-differences model: `b_cell` (prior SD of each event's mean), `b_sigma_cell`, `sd_id`, `sd_trial`, `lkj`. |
| `splits` | Nonparallel splits models: `sig_splitxid`, `sig_posxid`. |
| `gamma` | Gamma-family models. |

### Details

The Gaussian-family defaults are weakly informative on the microvolt scale of
ERP scores. They are not scale-free, so scores on another scale need priors
matched to that scale. Section 15.6 of the manual shows how to set priors, and
the priors and sensitivity note that ships with the toolbox documents every
field.

In `gamma`, the prior centers `mu_center` and `sigma_center` are empty. Gamma
analyses 1 to 14, 17, 18, and 25 to 27 then take them from the scores of each
event in each fitted group. A number that you set serves every event and group of
these analyses. The other gamma analyses always take their centers from the
scores and do not use a number set here.

Gamma location-scale analyses 15 and 16 also use
`gamma.dynamic_trt_tail_scale` (default 1),
a fixed positive quartic-tail scale for all random-effect SD priors. This prior
choice makes observed-scale posterior moments finite and needs sensitivity
assessment; see the derivation note that ships with the toolbox
([gamma_dynamic_twofacet_derivation.md](../gamma_dynamic_twofacet_derivation.md)).
Their two occasion SDs have a half-normal core set by
`gamma.dynamic_trt_occ_sd_family` (default `'halfnormal'`) and
`gamma.dynamic_trt_occ_sd_scale` (default 0.15); `gamma.sig_occ` is not read by
these two analyses. Their intercept prior centers are derived from the data (the
log of each event's sample mean; that plus `0.5*(log(2) - gamma.nu_center)` for
the log residual SD), so `gamma.mu_center` and `gamma.sigma_center` are not read
by these two analyses either; a value that you set raises a warning.

To change one prior, edit the structure and pass it on:

```matlab
priors = psyrat_default_priors;
priors.single.sig_u = 80;   % wider than the default of 40
psyrat_data = psyrat_run('file', file, 'priors', priors, ...
    'savepath', outdir, 'savename', 'wide_prior.psyrat');
```

### See also

`psyrat_run`, `psyrat_computevarcomp`, `psyrat_defaults`

## psyrat_defaults

### Description

Returns the default processing and viewing settings that the graphical
interface starts from.

### Usage

```matlab
psyrat_prefs = psyrat_defaults
```

### Arguments

None.

### Value

`psyrat_prefs`, a structure with two parts. `psyrat_prefs.proc` holds the
estimation defaults, such as `nchains`, `nwarmup`, `nsampling`, `seed`,
`engine`, and `priors`. `psyrat_prefs.view` holds the defaults of the results
viewer, such as the reliability threshold (`depvalue`, `relvalue`), the
coefficient (`gcoeff`), and the trial count plotted (`ntrials`).

### Details

The file is meant to be edited by a user who wants different defaults in the
graphical interface. An update of the toolbox replaces it, so local edits have
to be applied again afterward.

`psyrat_run` mostly does not follow this file. Its chains, iterations, seed,
and design options have their own defaults, listed in its entry, and an edit
here does not change them. Only `priors`, `engine`, `bootstrap_reps`, and
`hmc_gradient` are taken from this file when a `psyrat_run` call leaves them
out.

### See also

`psyrat_default_priors`, `psyrat_run`

## psyrat_dynrel_summary

### Description

Summarizes a dynamic (conditional) reliability result into reliability
surfaces over the standardized predictors and a table of variance components,
for each group and event.

### Usage

```matlab
summary = psyrat_dynrel_summary(REL, ...)
summary = psyrat_dynrel_summary(psyrat_data.rel, 'CI', .95, 'ngrid', 25);
```

### Arguments

| Argument | Required or default | Description |
|---|---|---|
| `REL` | required | A dynamic reliability result, `psyrat_data.rel`. |
| `CI` | .95 | Interval width, between 0 and 1. |
| `ngrid` | 25 | Grid points per predictor. |
| `zpoints` | `[]` | Standardized predictor values to add to the grid, for example `[-1 0 1]`. Values outside the observed range are left out. |
| `obs` | `[]` | Number of trials at which the surface is evaluated. Empty uses each group and event's median trial count; on the non-concurrent dynamic difference designs it uses the median count of each event, when the result stores them. The non-concurrent difference designs also accept one value per event, and the difference-of-differences designs one value per cell. On Gamma analysis 21, empty (`''` and `""` included) scores every participant at 24 trial pairs, `'observed'` at each participant's own number of observed pairs, and one positive number at that length for everyone, rounded to a whole number of pairs (at least 1). |
| `marginal` | 0 | Gaussian non-difference designs: 0 typical person, 1 population average. |
| `surface_target` | `[]` | Gamma non-difference designs and gamma location-scale difference analyses 15 and 16: `'population_marginal'` or `'typical_person'`. Empty uses the target stored in the result, otherwise the population-marginal target. |
| `reltype` | 3 | Two-facet designs: 1 equivalence, 2 stability, 3 both. |
| `nocc` | `[]` | Two-facet designs: number of occasions, or `'observed'`. Empty means 1. |
| `remainder_scheme` | from the result | Gamma analysis 27 only; overrides the per-participant scheme recorded in the result. |
| `return_draws` | false | Gamma location-scale difference analyses 15 and 16 only: `true` adds `summary.strata(s).varcomp_draws`, a cell column aligned row for row with `varcomp` that holds the posterior draws each row's estimate and interval were reduced from, in the stored draw order. On every other design a valid value has no effect. On every design a value that is not a logical or numeric scalar, or is NaN, stops with the error `dynrel:badreturndraws`. |

### Value

`summary`, a structure. `summary.strata` has one element per group and event,
each with:

- `label`, and the trial count used, `obs`;
- `obs_ev`: the per-event or per-cell trial counts the surface was evaluated
  at, when the design resolved more than one (empty otherwise); `obs` is then
  their rounded mean. Among the gamma two-event difference designs, analyses 12,
  13, 15, 16, 17, and 19 always fill it. Analyses 18, 20, and 21 use one count of
  trial pairs and leave it empty.
  The Gaussian non-concurrent ones fill it from stored per-event counts or a
  two-value `obs`, and leave it empty for a scalar `obs` or a result that
  stores no per-event counts. For Gamma analysis 29 at unequal counts, `obs`
  and the `pt` of `G` and `D` are NaN;
- `z1` and, with two predictors, `z2`: the grid of standardized predictor
  values, spanning the observed range;
- `G` and `D`: generalizability and dependability over the grid, each with
  `pt`, `ll`, and `ul`;
- `ICCg` and `ICCd`: the corresponding intraclass correlations;
- `sige_pt`: the relative residual SD over the grid (empty for some designs);
- `varcomp`: a table of the variance components (for gamma analyses 14 and 27 the
  `estimate` of every variance is `NaN` and its limits are reported; the same
  holds for the variances and covariances of gamma analysis 17, and of gamma
  analysis 18 when the prior of the saved fit cannot be verified);
- `ssrel_table`: a per-participant table, for the subject-level designs (for gamma
  analysis 27 the averages of the SEMs are `NaN`);
- `varcomp_draws`: present only for gamma location-scale difference analyses 15 and 16 called with
  `return_draws` set to `true`; a cell column with one entry per `varcomp`
  row, holding the posterior draws that row was reduced from.

`summary.ndim`, `summary.dim_names`, `summary.ci`, and `summary.marginal`
record the settings. For Bayesian test–retest fits, `summary.d_occasion_notice`
holds guidance for the selected D if the stratum has two fitted occasions
(fewer than five in gamma analysis 18),
or conditional guidance if the relevant fitted count cannot be established.
`summary.component_mean_notice` is present only for gamma analyses 14 and 27. It says
why the averages named above, and `sige_pt`, are `NaN`: their posterior means are infinite.

Results of gamma analyses 15 and 16 additionally carry
`summary.gamma_difftrt_target` and
`summary.design_note`. Their participant table records `nocc_projection`, the
common D-study occasion count used in coefficients; observed `occs1`/`occs2`
are descriptive. A typical-person surface sets only the person observation
log-SD effect to zero, retaining population mean-surface components. Changing
that surface target does not change the participant table.

### Details

`surface_target` and `remainder_scheme` stop with an error on a design they do
not apply to; they are not ignored. There are two exceptions: gamma analysis 21
accepts both options without effect, and gamma analyses 11, 14, and 26 accept a
`remainder_scheme` that names the one scheme they have.

`psyrat_report` calls this function and flattens the surfaces into tables, so
most scripts do not need it. Call it directly to pass its output to
`psyrat_dynrelplot`, or to work with the surfaces as arrays.

### See also

`psyrat_report`, `psyrat_dynrelplot`, `psyrat_rel_dynrel`

## psyrat_loadfile

### Description

Reads a long-format data file and prepares the table that the estimation
function expects, with the standard column names.

### Usage

```matlab
dataout = psyrat_loadfile('file', file, ...)
dataout = psyrat_loadfile('file', 'ern.csv', ...
    'meascol', 'meas', 'eventcol', 'event');
```

### Arguments

| Argument | Required or default | Description |
|---|---|---|
| `file` | required | Path of the data file. |
| `idcol` | `'id'` | Participant ID column. |
| `meascol` | `'measurement'` | Numeric score column. This default differs from `psyrat_run`'s `'meas'`, so name the column explicitly. |
| `groupcol` | none | Group column. Left out, the file is treated as one group. |
| `whichgroups` | all | Cell array of the group labels to keep. |
| `eventcol` | none | Event column. Left out, the file is treated as one event. |
| `whichevents` | all | Cell array of the event labels to keep. |
| `timecol` | none | Occasion column. Left out, the file is treated as one occasion. |
| `whichtimes` | all | Cell array of the occasion labels to keep. |
| `weightcol` | none | Column holding the number of trials in each split mean, for the splits designs. |
| `dim1col`, `dim2col` | none | Continuous person-level predictor columns, for dynamic reliability. |
| `dataraw` | none | A table already read from the file, to avoid reading it again. |

### Value

`dataout`: a table with the columns `id` and `meas`, plus `group`, `event`,
`time`, `weight`, `dim1`, and `dim2` when the corresponding column was named.

### Details

The score column must be numeric and the ID and score columns must be present;
otherwise the function stops with an error. It also stops when two columns match
one header without regard to letter case, when a list of labels is given without
its column, and when a label in a list does not occur in the data (labels are
matched exactly, including letter case). `psyrat_run` calls this function,
so a script that uses `psyrat_run` does not call it.

The graphical interface calls it with its own `psyrat_prefs` and `psyrat_data`
structures in place of the options above.

### See also

`psyrat_run`, `psyrat_computevarcomp`, `psyrat_preflight_validate`

## psyrat_preflight_validate

### Description

Checks a data table and a set of design options against the rules the
estimation applies, and returns the problems it finds without starting a run.

### Usage

```matlab
report = psyrat_preflight_validate('datatable', datatable, ...)
report = psyrat_preflight_validate('datatable', tbl, 'diffest', 2);
```

### Arguments

| Argument | Required or default | Description |
|---|---|---|
| `datatable` | `[]` | The data table to check. |
| `idheader` | `'id'` | Name of the participant ID column in the table. |
| `measheader` | `'meas'` | Name of the score column. |
| `eventheader` | `'event'` | Name of the event column. |
| `groupheader` | `'group'` | Name of the group column. |
| `sserrvar`, `diffest`, `diffwpcov`, `diffrescor`, `dynrel`, `splits` | `[]` | The design options intended for the run, with the values they take in `psyrat_run`. The subject-level option is named `sserrvar` here; `ssubjrel` is not accepted. |
| `family` | `'gaussian'` | The observation model intended for the run. |
| `savename`, `savepath` | `''` | The intended output name and folder. |
| `requireSaveName`, `requireSavePath` | `false` | Whether a missing output name or folder counts as an error. |
| `checkGroupEventCells` | `true` | Whether to refuse a group that has no rows for an event or, with an occasion column, a group and event with only one occasion. |
| `checkOutputNames` | `false` | Whether to test, on the disk, that the output files can be created in `savepath`. |
| `checkdiffpairs` | none | Accepted for older scripts and ignored. |

### Value

`report`, a structure. `ok` is true when nothing blocking was found. `errors`
is a structure array with one element per problem, each with an identifier
(`id`), what was wrong (`what`), how to fix it (`howto`), and the full
`message`. `warnings` has the same fields and lists problems that do not block
a run, such as few participants, a low median trial count, or incomplete
event-by-occasion cells. Warnings do not change `ok`.

### Details

Option names are matched without regard to case. An option the function does
not know stops it with an error. The occasion column has no option: it is
looked for under the name `time`. `psyrat_run` runs the same checks before it
fits anything.

### See also

`psyrat_run`, `psyrat_loadfile`

## psyrat_splits_summary

### Description

Summarizes a nonparallel data-splits result into dependability and
generalizability coefficients, standard errors of measurement, and variance
components for the observed design.

### Usage

```matlab
summary = psyrat_splits_summary(REL, ...)
summary = psyrat_splits_summary(psyrat_data.rel, 'CI', .95);
```

### Arguments

| Argument | Required or default | Description |
|---|---|---|
| `REL` | required | A nonparallel splits result, `psyrat_data.rel`. |
| `CI` | .95 | Interval width, between 0 and 1. |
| `obs` | `[]` | A number of splits to project to. Empty summarizes the observed design. |
| `nocc` | `[]` | Multi-occasion design: a number of occasions to project to. Empty or `'observed'` summarizes the observed design. |

### Value

`summary`, a structure. For the multi-occasion design `summary.strata` has one
element per group and event; the single-occasion design has a single stratum,
labeled `measure`. Each stratum has a `label`, the reported coefficients in
`coef`, and a `varcomp` table of variance components. Each element of `coef` holds `D`
(dependability), `G` (generalizability), `SEM_abs`, and `SEM_rel`, each as
`[ll pt ul]`, with a `label`. The single-occasion design reports one set of
coefficients; the multi-occasion design reports three, for equivalence,
stability, and both. `summary.analysis` and `summary.ci` record the design and
the interval width, and `summary.gbias_note` carries the interpretation note
for the generalizability coefficient.

### Details

There is no trial-count cutoff for split data: split means do not carry the
trial-level information that a projection over trial counts would need.
Chapter 13 of the manual states what the coefficients mean and the
qualifications that apply to the multi-occasion design.

`psyrat_report` calls this function, so most scripts do not need it.

### See also

`psyrat_report`, `psyrat_run`
