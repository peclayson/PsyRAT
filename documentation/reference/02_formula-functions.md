# Formula functions

These functions compute a coefficient from variance-component draws. They are
what `psyrat_relsummary` and `psyrat_report` call internally, and they are
useful on their own when you want one coefficient at a trial count of your
choosing, or want to check a number by hand. The Formula Guide window
(`psyrat_formula_guide`) prints a ready-made call for each of them.

Unless an entry says otherwise, the inputs are standard deviations, which the
function squares internally. The two difference-score functions take variances
and covariances instead, and `psyrat_rel_dynrel` takes its residual intercept
and slopes on the log scale. Every function here except `psyrat_draw_column`
requires `CI`, the width of the interval as a proportion between 0 and 1.

A standard-deviation input is normally a vector of posterior draws. In
`psyrat_rel_sing`, `psyrat_cutscore_sing`, and `psyrat_cutscore_trt` the
between-person input `bp` sets the number of draws, and each other input must
have that many elements or be a single number. A single number for `bp`
therefore cannot be combined with vectors of draws in the other inputs.

## psyrat_cutscore_sing

### Description

Computes cut-score (criterion-referenced) dependability for a one-facet
design, from the formula in Table 2 of Rocha et al. (2026).

### Usage

```matlab
[ll, pt, ul] = psyrat_cutscore_sing('gcoeff', 1, 'bp', bp, 'wp', wp, ...
    'mu', mu, 'cut', cut, 'obs', obs, 'CI', CI)
```

### Arguments

| Argument | Required or default | Description |
|---|---|---|
| `gcoeff` | required | Must be 1. A cut-score coefficient is an absolute-error (dependability) quantity; 2 is rejected with an error. |
| `bp` | required | Between-person SD draws. |
| `wp` | required | Total within-person SD draws: the square root of the person-by-trial residual variance plus the trial main-effect variance. |
| `mu` | required | Draws of the mean. |
| `cut` | required | The criterion (cut) score, on the scale of the scores. |
| `obs` | required | Number of trials, as one number or as a `[min max]` range. |
| `CI` | required | Interval width, between 0 and 1. |

### Value

`ll`, `pt`, and `ul`: the lower limit, posterior mean, and upper limit of the
cut-score dependability. Each is one number for a scalar `obs`, and a row
vector with one element per trial count for a range.

### Details

`wp` is the total within-person SD, so the trial main effect is already in it
and there is no separate `i` argument. From a one-facet result, build it as
`sqrt(sig_e.^2 + sig_trl.^2)`. Passing the residual SD alone returns a
plausible number without an error, and that number is not the coefficient the
formula defines.

### See also

`psyrat_cutscore_trt`, `psyrat_rel_sing`, `psyrat_formula_guide`

## psyrat_cutscore_trt

### Description

Computes cut-score dependability for a persons by trials by occasions
(test-retest) design, from the formula in Table 3 of Rocha et al. (2026).

### Usage

```matlab
[ll, pt, ul] = psyrat_cutscore_trt('gcoeff', 1, 'reltype', reltype, ...
    'bp', bp, 'bo', bo, 'bt', bt, 'txp', txp, 'oxp', oxp, 'txo', txo, ...
    'err', err, 'mu', mu, 'cut', cut, 'obs', obs, 'CI', CI)
```

### Arguments

| Argument | Required or default | Description |
|---|---|---|
| `gcoeff` | required | Must be 1 (dependability); 2 is rejected with an error. |
| `reltype` | required | 1 equivalence, 2 stability, 3 equivalence and stability. |
| `bp` | required | Between-person SD draws. |
| `bo` | required | Between-occasion SD draws. |
| `bt` | required | Between-trial SD draws. |
| `txp` | required | Trial-by-person SD draws. |
| `oxp` | required | Occasion-by-person SD draws. |
| `txo` | required | Trial-by-occasion SD draws. |
| `err` | required | Residual SD draws. |
| `mu` | required | Draws of the mean. |
| `cut` | required | The criterion (cut) score. |
| `obs` | required | Number of trials, as one number or as a `[min max]` range. |
| `nocc` | 1 | Number of occasions. |
| `CI` | required | Interval width, between 0 and 1. |

### Value

`ll`, `pt`, and `ul`: the lower limit, point estimate, and upper limit of the
cut-score dependability, one element per trial count.

### See also

`psyrat_cutscore_sing`, `psyrat_rel_trt`

## psyrat_diffrel

### Description

Computes the reliability of a difference score between two events measured in
a single session, from the between-person and between-trial covariance draws
of a difference-score model.

### Usage

```matlab
diffscore = psyrat_diffrel('bp', bp, 'bt', bt, 'er_var', er_var, ...
    'obs', obs, 'est', est, 'CI', CI)
```

### Arguments

| Argument | Required or default | Description |
|---|---|---|
| `bp` | required | Between-person variance and covariance draws for the two events (stored as `id_varcov`). |
| `bt` | required | Between-trial variance and covariance draws for the two events (stored as `trl_varcov`). |
| `er_var` | required | Log residual SD draws, one column per event (stored as `b_sigma`). They are exponentiated and squared internally. |
| `obs` | required | Trial counts for the two events, `[n1 n2]`. |
| `est` | required | `'dep'` for dependability or `'gen'` for generalizability. |
| `CI` | required | Interval width, between 0 and 1. |
| `wp_cov` | 0 | Within-person (residual) covariance between the two events. Supply it only when the events were measured concurrently and the model estimated the covariance. Pass the covariance itself, not twice it. |
| `gaussian9` | `false` | Set to `true` only for draws from Gaussian analysis 9. It enables the analysis-specific reporting rules, including withholding D for unequal event trial counts. The summary code sets this from the fitted model. |

### Value

`diffscore`, a structure. `pt`, `ll`, and `ul` hold the difference-score
coefficient and its interval, and `est_type` names the coefficient. `icc_pt`,
`icc_ll`, and `icc_ul` hold the intraclass correlation. The remaining fields
summarize the components that went into it, each as a point estimate with
limits: the between-person covariance (`bp_cov_*`), the between-trial variance
of each event (`bt1_var_*`, `bt2_var_*`), the between-trial covariance
(`bt_cov_*`), and the within-person covariance (`wp_cov`, `wp_cov_ll`,
`wp_cov_ul`). `wp_cov_est` records whether a within-person covariance was
supplied, and `admissibility` records whether every quantity that must be a
variance came out as one.

### Details

Like `psyrat_diffrel_trt`, and unlike the other formula functions, this one
takes variances and covariances for `bp` and `bt` (they are stored that way by
the difference-score models) and log SDs for `er_var`.

### See also

`psyrat_diffrel_trt`, `psyrat_rel_sing`

## psyrat_diffrel_trt

### Description

Computes the reliability of a difference score for a two-facet (trials and
occasions) design.

### Usage

```matlab
[diffscore, draws] = psyrat_diffrel_trt('bp', bp, 'bpi', bpi, 'bpo', bpo, ...
    'bt', bt, 'bo', bo, 'boi', boi, 'er_var', er_var, 'obs', obs, ...
    'nocc', nocc, 'reltype', reltype, 'est', est, 'CI', CI)
```

### Arguments

| Argument | Required or default | Description |
|---|---|---|
| `bp` | required | Between-person variance and covariance draws, sized draws by 2 by 2. |
| `bpi` | required | Person-by-trial variance and covariance draws, draws by 2 by 2. |
| `bpo` | required | Person-by-occasion variance and covariance draws, draws by 2 by 2. |
| `bt` | required | Between-trial variance and covariance draws, draws by 2 by 2. |
| `bo` | required | Between-occasion variance and covariance draws, draws by 2 by 2. |
| `boi` | required | Trial-by-occasion variance and covariance draws, draws by 2 by 2. |
| `er_var` | required | Log residual SD draws, draws by 2. |
| `obs` | required | Trial counts for the two events, `[n1 n2]`. A single number applies to both. |
| `nocc` | required | Occasion counts for the two events, `[n1 n2]`. A single number applies to both. |
| `reltype` | required | 1 equivalence, 2 stability, 3 equivalence and stability. |
| `est` | required | `'dep'` for dependability or `'gen'` for generalizability. |
| `CI` | required | Interval width, between 0 and 1. |
| `er_cov` | 0 | Model-implied residual covariance between events. This can include a nonlinear highest-order mean covariance even with independent observation errors, as in gamma analyses 15 and 16. |
| `count_rule` | `'harmonic'` | Covariance scaling convention. `'nested_shared_trials'` uses the exact overlap of trial sets 1:n1 and 1:n2 and requires equal shared occasion counts. Gamma analyses 15 and 16 select this explicitly; existing calls retain harmonic scaling. Counts alone cannot establish physical overlap. |

### Value

`diffscore`, a structure laid out like the one `psyrat_diffrel` returns, with
the components of the two-facet design: the coefficient in `pt`, `ll`, and `ul`, with `est_type` and
`reltype`; the intraclass correlation in `icc_pt`, `icc_ll`, and `icc_ul`; a
point estimate with limits for each covariance that went into it (`bp_cov_*`,
`bpi_cov_*`, `bpo_cov_*`, `bt_cov_*`, `bo_cov_*`, `boi_cov_*`, and the
`wp_cov` fields); `wp_cov_est`; and `admissibility`.

`draws`, an optional second output, is a structure with the coefficient
(`coeff`) and the single-observation intraclass correlation (`icc`) for every
posterior draw, in input order.

### See also

`psyrat_diffrel`, `psyrat_rel_trt`

## psyrat_draw_column

### Description

Returns the draws for one fit from a stored block of draws, as a column
vector. Results store some blocks as a numeric matrix with one column per
fit and others as a cell array with one cell per fit; this function reads
either.

### Usage

```matlab
values = psyrat_draw_column(draws, column)
```

### Arguments

| Argument | Required or default | Description |
|---|---|---|
| `draws` | required | A numeric matrix with one column per fit, or a cell array with one vector per fit. |
| `column` | required | Which fit to read, as an index into the columns or cells. |

### Value

`values`: the selected draws as a numeric column vector. The function stops
with an error when the selection is not a numeric vector.

### See also

`psyrat_rel_sing`, `psyrat_computevarcomp`

## psyrat_rel_dynrel

### Description

Computes dynamic (conditional) one-facet reliability over a grid of
standardized predictor values, for the dynamic reliability model of Rast and
Clayson (in press).

### Usage

```matlab
out = psyrat_rel_dynrel('sig_p', sig_p, 'sig_log0', sig_log0, ...
    'b_sigma', b_sigma, 'sig_i', sig_i, 'ndim', ndim, 'z1', z1, ...
    'obs', obs, 'CI', CI)
```

### Arguments

| Argument | Required or default | Description |
|---|---|---|
| `sig_p` | required | Between-person SD draws. |
| `sig_log0` | required | Draws of the intercept of the log residual SD: the log residual SD at a standardized predictor value of 0. |
| `b_sigma` | required | Draws of the predictor slopes on the log residual SD, one column per term. |
| `sig_i` | required | Trial main-effect SD draws. |
| `ndim` | required | Number of predictors: 1 or 2. |
| `z1` | required | Standardized values of the first predictor at which to evaluate the coefficients. |
| `obs` | required | Number of trials at which to evaluate the coefficients (one number). |
| `CI` | required | Interval width, between 0 and 1. |
| `z2` | `[]` | Standardized values of the second predictor. Required when `ndim` is 2. |
| `sig_dp` | `[]` | Draws of the person SD of the log residual. Required only when `marginal` is 1. |
| `marginal` | 0 | 0 evaluates the coefficients for the typical person. 1 evaluates the population-average residual instead. |

### Value

`out`, a structure. `out.G` and `out.D` hold generalizability and
dependability over the grid, each with fields `pt`, `ll`, and `ul`. `out.ICCg`
and `out.ICCd` hold the corresponding single-observation intraclass
correlations. `out.z1` and, for two predictors, `out.z2` hold the grid axes,
and `out.sige_pt` holds the posterior mean of the residual SD over the grid.
`out.ndim`, `out.obs`, `out.marginal`, and `out.ci` echo the settings. With
one predictor the coefficient arrays have one element per `z1` value; with two
they are matrices whose rows follow `z1` and whose columns follow `z2`.

### Details

A predictor value of 0 is the mean of that predictor across the whole sample,
pooled over groups, because the predictors are standardized once before
estimation.

### See also

`psyrat_dynrel_summary`, `psyrat_dynrelplot`, `psyrat_rel_sing`

## psyrat_rel_sing

### Description

Computes one-facet dependability, generalizability, or the corresponding
intraclass correlation, from the formulas in Table 2 of Rocha et al. (2026).

### Usage

```matlab
[ll, pt, ul] = psyrat_rel_sing('gcoeff', gcoeff, 'metric', metric, ...
    'bp', bp, 'wp', wp, 'obs', obs, 'CI', CI)
```

### Arguments

| Argument | Required or default | Description |
|---|---|---|
| `gcoeff` | required | 1 for dependability (absolute error) or 2 for generalizability (relative error). |
| `metric` | required | `'global'` for the coefficient at `obs` trials, or `'icc'` for the single-observation intraclass correlation. |
| `bp` | required | Between-person SD draws (stored as `sig_u`). |
| `wp` | required | Total within-person SD draws: the square root of the person-by-trial residual variance plus the trial main-effect variance. |
| `obs` | required for `'global'` | Number of trials, as one number or as a `[min max]` range. Not used for `'icc'`. |
| `CI` | required | Interval width, between 0 and 1. |
| `i` | 0 | Trial main-effect SD draws (stored as `sig_trl`). The generalizability formulas subtract its square from the square of `wp` to recover the relative error. |

### Value

`ll`, `pt`, and `ul`: the lower limit, posterior mean, and upper limit of the
coefficient. Each is one number for a scalar `obs`, and a row vector with one
element per trial count for a range.

### Details

`wp` and `i` belong together. `wp` must be the total within-person SD, with
the trial main effect inside it, and `i` must be that same trial main effect.
From a one-facet result, build `wp` as `sqrt(sig_e.^2 + sig_trl.^2)` and pass
`sig_trl` as `i`. If the square of `i` exceeds the square of `wp` in any draw,
the function warns that the generalizability coefficient is not interpretable;
it does not clip the value. For dependability the value of `i` does not change
the result.

A `CI` below .50 draws a warning, in case a percentage was intended as a
proportion.

### See also

`psyrat_rel_trt`, `psyrat_cutscore_sing`, `psyrat_draw_column`

## psyrat_rel_trt

### Description

Computes dependability or generalizability for a persons by trials by
occasions (test-retest) design, as a coefficient of equivalence, of stability,
or of both, from the formulas in Table 3 of Rocha et al. (2026).

### Usage

```matlab
[ll, pt, ul] = psyrat_rel_trt('gcoeff', gcoeff, 'reltype', reltype, ...
    'bp', bp, 'bo', bo, 'bt', bt, 'txp', txp, 'oxp', oxp, 'txo', txo, ...
    'err', err, 'obs', obs, 'CI', CI)
```

### Arguments

| Argument | Required or default | Description |
|---|---|---|
| `gcoeff` | required | 1 for dependability or 2 for generalizability. |
| `reltype` | required | 1 coefficient of equivalence (internal consistency), 2 coefficient of stability (test-retest), 3 coefficient of equivalence and stability. |
| `bp` | required | Between-person SD draws (stored as `sig_id`). |
| `bo` | required | Between-occasion SD draws (`sig_occ`). |
| `bt` | required | Between-trial SD draws (`sig_trl`). |
| `txp` | required | Trial-by-person SD draws (`sig_trlxid`). |
| `oxp` | required | Occasion-by-person SD draws (`sig_occxid`). |
| `txo` | required | Trial-by-occasion SD draws (`sig_trlxocc`). |
| `err` | required | Residual SD draws (`sig_err`). |
| `obs` | required | Number of trials, as one number or as a `[min max]` range. |
| `nocc` | 1 | Number of occasions the score is averaged over. |
| `CI` | required | Interval width, between 0 and 1. |

### Value

`ll`, `pt`, and `ul`: the lower limit, posterior mean, and upper limit of the
coefficient, one element per trial count.

### See also

`psyrat_rel_sing`, `psyrat_cutscore_trt`, `psyrat_diffrel_trt`
