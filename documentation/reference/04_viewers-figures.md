# Viewers and figures

The functions in this group open windows. They can be started from the command
line, which is convenient for looking at a result a script has just produced,
but they are not suited to a session without a display, and `psyrat_startview`
can raise a dialog that waits for a click. For tables without windows, use
`psyrat_report`.

## psyrat_criterionfigures

### Description

Draws the criterion-score (cut-score) reliability figure and table for a
one-facet or test-retest result.

### Usage

```matlab
psyrat_criterionfigures('psyrat_data', psyrat_data, 'analysis', analysis, ...)
```

### Arguments

| Argument | Required or default | Description |
|---|---|---|
| `psyrat_data` | required | A result structure. |
| `analysis` | `'sing'` | `'sing'` for a one-facet result or `'trt'` for a test-retest result. |
| `psyrat_prefs` | `psyrat_defaults` | A preferences structure. The criterion score is read from `psyrat_prefs.view.criterioncutoff`, along with the other viewing settings. |

### Value

Nothing is returned. A figure and a table window open.

### Details

Criterion outputs are available for plain one-facet and plain test-retest
results only. A subject-level or difference-score result stops with an error.
There is no window-free version of the figure and table (Section 14.7 of the
manual); the coefficients themselves can be computed with
`psyrat_cutscore_sing` and `psyrat_cutscore_trt`.

To set the criterion score from the command line, start from the defaults:

```matlab
psyrat_prefs = psyrat_defaults;
psyrat_prefs.view.criterioncutoff = -5;
psyrat_criterionfigures('psyrat_data', psyrat_data, ...
    'psyrat_prefs', psyrat_prefs, 'analysis', 'sing');
```

### See also

`psyrat_cutscore_sing`, `psyrat_cutscore_trt`, `psyrat_startview`

## psyrat_dynrelplot

### Description

Plots the dynamic reliability surface from a dynamic reliability summary: a
curve with an interval band for one predictor, or a filled contour for two,
with one panel per group and event.

### Usage

```matlab
fh = psyrat_dynrelplot(summary, ...)
fh = psyrat_dynrelplot(summary, 'gcoeff', 1, 'cutoff', .70);
```

### Arguments

| Argument | Required or default | Description |
|---|---|---|
| `summary` | required | The structure returned by `psyrat_dynrel_summary`. The `report.strata` field that `psyrat_report` returns is only the per-stratum part of it and cannot be passed here. |
| `gcoeff` | 2 | 1 plots dependability, 2 plots generalizability. |
| `cutoff` | `[]` | A reliability value to mark, as a horizontal line (one predictor) or a highlighted contour (two predictors). |
| `rel` | `[]` | The fitted result for this summary (`psyrat_data.rel`). Supply it when available so the caption can use fitted design information. Gamma 15/16 captions give coefficient-specific evidence, and only with it does a figure of gamma analysis 20 say not to report the results. A projection count alone cannot establish how many occasions were fitted. |

### Value

`fh`: the handle of the figure.

### Details

The default here is generalizability, where most other functions default to
dependability. For the subject-level designs each participant's own
coefficient is overlaid as a point on the population curve or surface.

The figure can be saved from a script with MATLAB's `exportgraphics(fh, ...)`.

When a Gamma 15/16 figure is shared, retain the caption identifying the
coefficient and its recovery evidence. A D estimate based on two fitted
occasions and random occasions carries the corresponding prior warning.

### See also

`psyrat_dynrel_summary`, `psyrat_report`, `psyrat_rel_dynrel`

## psyrat_formula_guide

### Description

Opens the Formula Guide, a window that lists the reliability formulas the
toolbox implements and prints a runnable call for each.

### Usage

```matlab
psyrat_formula_guide(...)
psyrat_formula_guide('analysis', 'trt');
```

### Arguments

| Argument | Required or default | Description |
|---|---|---|
| `analysis` | `'all'` | Which family of formulas to list: `'all'`, `'sing'`, `'sing_diff'`, `'sing_sserr'`, `'trt'`, `'dynrel'`, or `'splits'`. |

### Value

Nothing is returned. The Formula Guide window opens.

### Details

Section 14.6 of the manual describes the window and its three buttons.

### See also

`psyrat_rel_sing`, `psyrat_rel_trt`, `psyrat_diffrel`

## psyrat_relfigures

### Description

Draws the figures and tables of the results viewer for a one-facet or
test-retest result. This is the function the viewer calls when Generate
Figures/Tables is clicked.

### Usage

```matlab
psyrat_relfigures('psyrat_data', psyrat_data, 'analysis', analysis, ...)
psyrat_relfigures('psyrat_data', psyrat_data, ...
    'analysis', 'sing', 'depcutoff', .70);
```

### Arguments

Settings can be given either as one `psyrat_prefs` structure or as individual
options. The individual options are read only when no `psyrat_prefs` is given,
and their names are matched exactly, including case.

| Argument | Required or default | Description |
|---|---|---|
| `psyrat_data` | required | A result structure. |
| `analysis` | required | `'sing'`, `'sing_sserr'`, `'sing_diff'`, `'sing_diff_sserr'`, `'trt'`, or `'trt_diff'`. |
| `psyrat_prefs` | none | A preferences structure, as returned by `psyrat_defaults`, holding every viewing setting. |
| `depcutoff` | .80 | One-facet routes: reliability threshold for the trial-count cutoff. |
| `relvalue` | .80 | Test-retest routes: the same threshold. |
| `relcutoff` | none | Test-retest routes: an alias of `relvalue`, the name `psyrat_relsummary` uses for this threshold on its test-retest routes. Giving both with different values is an error. |
| `noccmode` | 1 | Test-retest routes: 1 single-occasion score, 2 multi-occasion composite. |
| `nocc` | `[]` | Test-retest routes with `noccmode` 2: number of occasions in the composite. Empty means the number observed. |
| `meascutoff` | 2 | Estimate compared with the threshold: 1 lower limit, 2 point estimate, 3 upper limit. |
| `depcentmeas` | 1 | One-facet routes: 1 mean, 2 median of the trial counts for the overall coefficient. |
| `relcentmeas` | 1 | Test-retest routes: the same choice. |
| `gcoeff` | 1 | 1 dependability, 2 generalizability. |
| `diffgcoeff` | 1 | Difference routes: 1 dependability, 2 generalizability. |
| `reltype` | 1 | Test-retest routes: 1 equivalence, 2 stability, 3 equivalence and stability. |
| `plotdep` | 1 | One-facet routes: 1 draws the plot of reliability against trial count, 0 does not. |
| `plotrel` | 1 | Test-retest routes: the same plot. |
| `plotdepline` | 2 | One-facet routes: which estimate the plot shows, 1 lower limit, 2 point estimate, 3 upper limit. |
| `plotrelline` | 2 | Test-retest routes: the same choice. |
| `plotntrials` | 50 | Largest trial count on the plot. |
| `ploticc` | 1 | 1 draws the intraclass correlation plot, 0 does not. |
| `plotbetstddev` | 1 | 1 draws the between-person SD plot, 0 does not. |
| `plotwitstddev` | 0 | 1 draws the within-person SD plot, 0 does not. |
| `showinct` | 1 | 1 shows the table of trial-count cutoffs, 0 does not. |
| `showoverallt` | 1 | 1 shows the table of overall coefficients, 0 does not. |
| `showstddevt` | 1 | 1 shows the table of variance sources, 0 does not. |

### Value

Nothing is returned. The requested figure and table windows open. The tables
have buttons for saving them, and the overall table has a button for saving the
IDs of the participants to include and exclude.

### Details

The function computes the summary itself by calling `psyrat_relsummary`, so it
is not necessary to call that first. When a threshold cannot be met, or a
cutoff extrapolates beyond the observed trial counts, it raises a dialog, which
does not block. A script that needs the same numbers without windows should
call `psyrat_relsummary` and `psyrat_report` instead.

On the subject-level routes the per-participant table is shown unless
`psyrat_prefs.view.tablessrel` is 0. On `'sing_sserr'` and `'sing_diff_sserr'`
the options `plotdep` and `ploticc` draw the per-participant plots. For a
subject-level test-retest result those plots are shown unless
`psyrat_prefs.view.plotssrel` or `psyrat_prefs.view.plotssicc` is 0. These
settings have no individual option: to turn an output off, start from
`psyrat_defaults`, set the fields of `psyrat_prefs.view`, and pass the
structure.

### See also

`psyrat_startview`, `psyrat_relsummary`, `psyrat_report`

## psyrat_startview

### Description

Opens the results viewer for a saved result, choosing the viewer that matches
the design.

### Usage

```matlab
psyrat_startview(...)
psyrat_startview('file', '/path/to/study.psyrat');
```

### Arguments

| Argument | Required or default | Description |
|---|---|---|
| `file` | none | Path of a `.psyrat` file. Left out, a file dialog opens. |

### Value

Nothing is returned. The viewer window for the result opens.

### Details

When the result came from a native engine, or carries a convergence notice
that needs acknowledgment, a dialog reports it and waits to be dismissed
before the viewer opens. The function closes the home screen if it is open,
and canceling the file dialog returns to it. Chapter 9 of the manual describes
the viewers.

### See also

`psyrat_start`, `psyrat_relfigures`, `psyrat_report`
