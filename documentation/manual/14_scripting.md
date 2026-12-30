# 14. Scripting with psyrat_run

Almost everything the Process New Data screens do can also be done from a
script; Sections 14.3 and 14.7 name the exceptions. `psyrat_run` is the
command-line entry point. It accepts the same settings the
GUI collects, in the same units, with the same defaults, and it validates them
against the same rules.

## 14.1 Why script an analysis

If a study has eight measurement columns and two datasets, the GUI asks for
sixteen trips through the same screens. A loop asks once. Batch work is the
most common reason to move to the command line, and the saving compounds every
time a preprocessing change sends you back through all sixteen.

A script is also the record. It states the seed, the iteration counts, the
column mapping, and the design flags in a form a reviewer can read and a
collaborator can execute. Nothing has to be reconstructed from memory when the
revise-and-resubmit arrives eleven months later.

The third reason is hardware. A cluster node or a remote session with no
display cannot open a GUI at all. `psyrat_run` never opens one unless you ask
it to.

The script builds a preferences structure and calls the shared loader and
estimation wrapper. Record the actual engine, inputs and diagnostics for
each run. Shared code alone cannot establish matching draws, warnings or
saved results across the two routes.

What a script needs installed is what the GUI needs installed, and nothing more:
a MATLAB release the toolbox runs on, a working CmdStan for the full Bayesian
path, and the patched MatlabStan that ships inside `bundled_dependents/`
([Chapter 3](03_installation.md)). The scripted path adds no requirement of its
own, and it removes none either.

Before scripting, get the toolbox on the MATLAB path by running `psyrat_start`
once in the session. That adds the toolbox root, `subroutines/`, and
`bundled_dependents/` and saves the path, so later sessions find the toolbox
without it; where the saved path cannot be written, as on some shared or
cluster installs, it warns, and you will need to run it again in each session.
It also opens the home screen and
runs the dependency and release checks, so on a machine with no display add
the same three locations yourself instead: `addpath(root)`, then
`addpath(genpath(fullfile(root,'subroutines')))` and
`addpath(genpath(fullfile(root,'bundled_dependents')))`. Do not use
`addpath(genpath(...))` on the whole toolbox folder. Otherwise, stale copies sitting in tooling or artifact folders can
shadow the real files, and you will be running code you cannot locate.

One more thing to know before the first call: `psyrat_run` analyzes one
measurement column per call. The GUI can queue several measurements behind a
single press. A script loops instead, which is what Section 14.3 shows.

This chapter works through one design, the single-session analysis of
Tutorial 1. [Appendix D](appendix-d_command-line.md) has a short script for
each of the other tutorial designs and for subject-level and dynamic
reliability, and a map of the structures the calls return.

## 14.2 Tutorial 1 as a script

Tutorial 1 ([Chapter 10](10_tutorial-single-session.md)) walks the
single-session ERN dataset through the GUI, and the script below runs that same
analysis. Start with this preamble, because every block after it reuses these
variables.

```matlab
% Locate the toolbox root from a file that lives in it, rather than hardcoding
% a path. which() reports where MATLAB actually found psyrat_run; it returns
% '' when the toolbox is not on the path, and the failure then arrives at the
% psyrat_run call below rather than here.
psyratroot = fileparts(which('psyrat_run'));
datafile   = fullfile(psyratroot,'test_data','manual_ern_singlesession.csv');

% Output directory. It must already exist when psyrat_run is called: the
% toolbox writes into it, but it does not create it for you.
outdir = fullfile(tempdir,'psyrat_manual');
if ~exist(outdir,'dir')
    mkdir(outdir);
end

% CmdStan rejects whitespace anywhere in the output path or the output
% filename. Check here rather than after a failed model compile.
if any(isspace(outdir))
    error('Choose an output directory with no spaces in it: %s', outdir);
end
```

The estimation call comes next. The tutorial dataset uses the canonical column
names (`id`, `meas`, plus `group` and `event`), so `idcol` and `meascol` could
both be omitted. They are written out once here so the mechanism is visible:
any file whose id or score column is named something else needs these two
arguments, and most real files do.

```matlab
psyrat_data = psyrat_run( ...
    'file',     datafile, ...    % long format: one row per single-trial score
    'idcol',    'id', ...        % participant id column (this IS the default)
    'meascol',  'meas', ...      % numeric score column to analyze (also default)
    'groupcol', 'group', ...     % between-person grouping column
    'eventcol', 'event', ...     % condition column
    'whichevents', {'inc_err', 'inc_cor'}, ...
    ...                          % the two events Tutorial 1 selects
    'savepath', outdir, ...      % must exist, and must contain no whitespace
    'savename', 'manual_ern.psyrat', ... % '.psyrat' is added if you omit it
    'chains',   4, ...           % default 4; 3 is the enforced floor for R-hat
    'warmup',   5000, ...        % default
    'sampling', 5000, ...        % default
    'seed',     12345);          % default; fix it, and report it in the paper
```

Success! Two files now exist in `outdir` and one structure exists in the
workspace. `manual_ern.psyrat` holds the estimated result,
`manual_ern_runconfig.json` records the settings that produced it (Section
14.4), and
the returned `psyrat_data.rel` holds the variance components and the
convergence diagnostics. Reopen the saved file later with the GUI View Results
button, or read it back in a script. It is a MAT-file under a different
extension, and it contains one variable:

```matlab
S = load(fullfile(outdir,'manual_ern.psyrat'), '-mat');
psyrat_data = S.psyrat_data;
```

Budget for every call to include compile time. Each generated model is
compiled before it is sampled, and because the toolbox names every model
uniquely, a later call compiles again rather than reusing the binary; a run
that fits its events in separate models compiles one per event
([Chapter 3](03_installation.md) records the measured compile time). Sampling time after that scales with the data and the iteration
counts. The `psyrat_relsummary` and `psyrat_report` steps below add seconds
rather than minutes, because neither one samples.

Two variations on the input are worth having before the first real dataset.
Passing `data` with a table already in the workspace replaces `file`; supply
exactly one of the two, never both. This is the route to take when the scores
are built or filtered in MATLAB rather than read from disk, and it is the shortest route from the `psyrat_import_proc_table` that the
import and scoring screens leave in the workspace to an analysis
([Chapter 8](08_import-score.md)).

```matlab
tbl = readtable(datafile);      % or any long-format table you built yourself
psyrat_data = psyrat_run('data', tbl, ...
    'groupcol', 'group', ...     % name every facet column you want modeled
    'eventcol', 'event', ...
    'whichevents', {'inc_err', 'inc_cor'}, ...
    'savepath', outdir, ...
    'savename', 'manual_ern_inmemory.psyrat');
```

A group, event or occasion column that is not named is not modeled: its rows
are pooled. Every run prints one line that begins `PsyRAT design:`, naming the
column in each role and the input columns that were not used, so a facet left
out by accident is visible before the fit starts.

The second is `timecol`, which is the argument that selects a test-retest
design. Naming an occasion column declares the occasion facet, and the analysis
changes accordingly; the tutorial file here is single-occasion, so the examples
in this chapter stay one-facet. On a repeated-measures file the change is
`'timecol','session'` if the occasion column is named `session`. In the
[Tutorial 2 workflow](11_tutorial-test-retest.md), the column is `time`.
The fitted example there is historical.

Estimation stops at the variance components. Two more calls turn those into the
tables the results viewer shows, and both run headlessly. `psyrat_relsummary`
is the compute layer for the one-facet and test-retest families: it runs the
decision study (D-study) and applies the trial-count cutoff, which determines the participants
and conditions that clear the threshold, and the estimand choices for those
families are made there, not later. Data splits, dynamic reliability, and
difference of differences skip it: `psyrat_report` computes their coefficients
itself, and its own options (`reltype`, `nocc`, `marginal`,
`surface_target`, `CI`, and `obs` for nonparallel splits and gamma analyses 17 and
18) choose their estimands.

`psyrat_report` then assembles the result into MATLAB tables and, when given
an `outdir` (created if it does not exist), writes them to disk. It never
re-estimates and never re-runs the D-study; nothing it does opens a window.
Every exported table carries a header recording the measure, the numbers of chains and
iterations, the seed, the analysis, the
engine, the priors preference, the early-workflow check verdict with the
readiness and diagnostic-source lines, the largest R-hat and the smallest effective
sample size, and the divergent transition count, so
a saved table can be read on its own. Tables built from a summary also record
the interval width the summary was built at; the families that never build one
(data splits, dynamic reliability, difference-of-differences) get a width line
naming the width this report applied, labeled Credible interval, or on a native
fitlme run Bootstrap interval (Confidence interval for nonparallel splits over
occasions). `psyrat_report` computes its own tables at the
stored width unless you pass `'CI'` explicitly; an explicit width that differs
from the stored one is disclosed by an extra header note naming both.

```matlab
% Step 1: the D-study. 'analysis' is a dispatch key (see the table below), not
% the name of the analysis that was estimated.
[psyrat_data, relerr] = psyrat_relsummary('psyrat_data', psyrat_data, ...
    'analysis',    'sing', ... % one-facet route
    'depcutoff',   .70, ...    % Tutorial 1's Reliability Cutoff
    ...                        % (Section 10.5); the GUI default is .80
    'meascutoff',  2, ...      % 1 lower CI limit, 2 point estimate, 3 upper
    'depcentmeas', 1, ...      % 1 mean, 2 median, for the overall estimate
    'gcoeff',      1);         % 1 dependability, 2 generalizability

% Stop before reporting if the summary aborted. The GUI raises a dialog at
% that point; a script has to test the flag itself. Note the flag's scope:
% on most designs an empty threshold result no longer aborts (the summary
% returns in full with a console line and n Included 0 rows), so also check
% that someone was retained before treating the tables as informative.
if relerr.nogooddata == 1
    error('The summary aborted, so there is nothing to report.');
end
emptygrp = arrayfun(@(g) isempty(g.goodids), psyrat_data.relsummary.group);
if any(emptygrp)
    warning(['%d group(s) retained no participant; ' ...
        'the tables show dashes for them.'], nnz(emptygrp));
end

% Step 2: assemble and export. psyrat_report creates 'outdir' if it does not
% exist (psyrat_run does not). Omit 'outdir' to get the tables back without
% writing any files.
report = psyrat_report(psyrat_data, ...
    'outdir', fullfile(outdir,'tables'), ...
    'format', '.csv');          % '.xlsx' is the default

disp(report.tables.overall);    % also .cutoff and .curve for this family
```

At .80, the GUI default, the same call reproduces Section 10.8 instead, where
no participant in either group is retained.

A summary can also finish without aborting and still have no cutoff to report.
When no trial count in the projected range reaches the threshold, the event's
cutoff and coefficient cells print `-1`. When the cutoff lies beyond the
largest trial count observed for that group and event, the coefficient stays
numeric and carries the label "(projection beyond observed data)". The GUI
raises a dialog for each condition (Cutoff not calculable, Extrapolation beyond
data); a script sees no dialog, so `psyrat_report` returns the explanation in
`report.cutoff_note` and writes the same sentence into the header of every
table it exports. Read that note before quoting a cutoff; it is empty for a
clean run. A summary made by an earlier version can still hold `-1` where a
projection now belongs; rerun `psyrat_relsummary` on the saved result to
rebuild it from the fitted draws.

The design-maturity notice reaches a script the same way. Under the gamma
family, analyses 14, 25, and 27 (location-scale and log-nu alike) are Restricted
([Section 5.4](05_choosing-an-analysis.md#54-what-is-supported-and-what-carries-a-caveat)):
with few occasions, their variance components and pooled residual are not recovered
at level. With any number of occasions the posterior means of their variances, and of the
standard deviations and SEMs formed from them, are infinite; that of the residual standard
deviation sigma(0) is finite. The summaries and the tables that `psyrat_report` returns
hold `NaN` for the infinite ones and keep the limits where there are any;
only the group table of analysis 25 (`report.tables.variance`) holds text, such as
`Withheld CI [0.10 0.30]`. A summary gives the reason in `component_mean_notice`, a report
in the Restricted line of `report.provenance`. Exported files show `Withheld`. In the simulated datasets reviewed for this release, the
generalizability and dependability coefficients stayed within about .03 and
.06 of the true values for analyses 14 and 25; for analysis 27, both were
biased downward in the converged fits. These describe particular datasets, whose scores
averaged near 5.5 ([Section 15.6](15_advanced-designs.md#156-priors-and-what-they-assume-about-your-scale)),
and are not bounds. The GUI says so at Analyze and in the results viewer, but `psyrat_run`
and `psyrat_relsummary` print nothing about it. `psyrat_report` carries it as
the `Design maturity: RESTRICTED` line in `report.provenance` and in the header
of every table it writes, so check for that line before you report estimates
from those designs.

Each group in the summary carries three ID lists. `observedids` holds every
participant observed in the required events, `goodids` holds the participants
retained under the all-events rule of Section 9.1 (the cutoff met in every
required event, for test-retest data also at every visit; on the subject-level difference design, the difference-score
flag described below decides instead), and `badids` is the observed set minus
the retained one. The original trial counts of every cell are in
`event.observed_trlinfo` (not set on the subject-level routes), and
`event.cutoff_extrapolated` flags a cutoff
beyond them independently of the coefficient's value.

When the retained set is empty, the overall table shows dashes in the
coefficient and trial-summary cells and numeric included and excluded counts.
The values are still kept in the summary, tagged in `event.summary_population`,
and `report.retention_note` says which cells are full-sample references. The
difference-score coefficient of a group that retained nobody is evaluated at
the full sample's trial counts and labeled a full-sample reference. The GUI's
Save IDs export and criterion outputs follow the same conventions
([Chapter 9](09_viewing-results.md)).

A `.psyrat` file saved by the GUI carries no record of how it will be
summarized later, so `psyrat_relsummary` treats it as interactive; in the cases
where the summary still aborts (most designs now return in full with n Included
0), it can then raise the threshold-failure dialog. Inside a
batch loop, pass `'interactive', false` to `psyrat_relsummary`; the condition
is still reported through `relerr.nogooddata`, and files written by `psyrat_run`
already carry the headless flag.

### Which `analysis` value, and which arguments

`psyrat_relsummary`'s `analysis` argument is a dispatch key, and for most
designs it is not the string stored in `psyrat_data.rel.analysis`. Passing the
stored string instead of the key is the single most common scripted mistake.
The key must also be the one that belongs to the stored design: a valid key
that does not match `psyrat_data.rel.analysis` stops with the error
`relsummary:analysisMismatch`, which names the key and the stored label. A
result with no stored label is not checked. The mapping:

| `psyrat_data.rel.analysis` | Design | `analysis` to pass | Required arguments | Optional |
|---|---|---|---|---|
| `ic` (or field absent) | one-facet | `sing` | `depcutoff`, `meascutoff`, `depcentmeas` | `gcoeff` (1) |
| `ic_sserrvar` | one-facet, subject-level | `sing_sserr` | `depcutoff`, `meascutoff`, `depcentmeas` | `gcoeff` (1) |
| `ic_diff` | one-facet difference | `sing_diff` | `depcutoff`, `meascutoff`, `depcentmeas` | `diffgcoeff` (1) |
| `ic_diff_sserrvar` | one-facet difference, subject-level | `sing_diff_sserr` | `depcutoff`, `meascutoff`, `depcentmeas` | `diffgcoeff` (1) |
| `trt` | test-retest | `trt` | `gcoeff`, `reltype`, `relcutoff`, `meascutoff`, `relcentmeas` | `noccmode` (1), `nocc` |
| `trt_sserrvar` | test-retest, subject-level | `trt_sserr` | `reltype`, `depcutoff`, `meascutoff` | `gcoeff` (1), `noccmode` (1), `nocc` |
| `trt_diff` | test-retest difference | `trt_diff` | `gcoeff`, `reltype`, `relcutoff`, `meascutoff`, `relcentmeas` | `diffgcoeff` (1), `noccmode` (1), `nocc` |
| `ic_dodiff` | difference-of-differences | do not call | | |
| `ic_splits`, `trt_splits` | nonparallel data splits | do not call | | |
| the `*dynrel*` variants | dynamic/conditional reliability | do not call | | |

Read that table before writing the call. Its last two columns are where scripted
calls go wrong, and four of the entries there are worth spelling out.

`depcutoff` and `relcutoff` carry the same GUI input under two names, and each
branch accepts only its own spelling. Pass the wrong one and the branch errors
saying the argument was not specified (on the one-facet routes the message
calls it `depvalue`), which reads like a missing argument rather than a
misspelled one. The subject-level test-retest route is the odd case: it is a
two-facet design that takes `depcutoff` rather than `relcutoff`, because it
inherits the subject-level participant-inclusion contract instead of the
test-retest one.

`gcoeff` is required on the `trt` and `trt_diff` routes and defaults to 1
(dependability) everywhere else; on the two `sing_diff*` routes it is
overwritten by `diffgcoeff`, so pass `diffgcoeff` there. `depcentmeas` is required by all four `sing*`
routes, including `sing_sserr`, where the function's own help notes that its
value is never used. Omitting it there still errors. `CI` (default `.95`) is
accepted by every route.

The last three families never reach `psyrat_relsummary` at all.
Difference-of-differences, nonparallel data splits, and dynamic reliability read
`psyrat_data.rel` directly, so for those you call `psyrat_report` immediately
after `psyrat_run`. There is no branch in `psyrat_relsummary` for those strings. If you pass one,
`psyrat_relsummary` stops with an unrecognized-analysis-key error that lists
the dispatch mapping and sends you to `psyrat_report`. Parallel
splits are the exception inside the exception, because they reuse the one-facet
and test-retest models and therefore carry `rel.analysis` of `ic` or `trt` and
follow the ordinary two-step path above ([Chapter 13](13_tutorial-splits.md)).

Which tables come back depends on the family. The one-facet and test-retest
families return `.cutoff`, `.overall`, and `.curve`, with `.diffcurve` added for
`trt_diff`. The subject-level family returns `.variance` and `.sscoeffs`. The
subject-level difference design (`ic_diff_sserrvar`) also returns
`.sscoeffs_diff`, one row per participant in each group, with the
difference-score coefficient and its interval, the ICC at one observation per
event, the SEM, the relative error variance of the mean difference, the trial
count in each event, and the flag that decides retention. The rows are the stored values, unrounded
([Chapter 15](15_advanced-designs.md) says what each column means). Excluded
participants and participants whose values are NaN keep their rows. A group whose stored difference table has no
rows contributes none, and the header of the written file states that the
group's table is empty. `.sscoeffs` still holds the per-event rows, and their
flags compare each event's own coefficient with the cutoff, so on this design
they do not decide who is retained. If a stored difference table is missing or
malformed,
`psyrat_report` stops before it writes anything and names the group. Run
`psyrat_relsummary` again on the same result (no refit is needed), then repeat
the report. A saved result whose stored summary is intact needs only the report.

Data splits return `.coefficients` and `.varcomp`. The multi-occasion
nonparallel design (analysis 24) also returns `report.splits_design` and
`report.design_note`: by default each participant's score equally weights that
participant's available occasion means, and the universe-score and error
variances are averaged over participants before the coefficients are formed.
Numeric `obs` or `nocc` options request a balanced reference-design projection
instead, even when they match the observed counts, and the exports say which
mode produced them; the coefficient and component exports also carry the
observed counts and a JSON block of design metadata (participant identities,
row weights, split indices and incidence factors), and scalar counts are
labeled as reference counts. Analysis 23 returns no design fields
([Chapter 13](13_tutorial-splits.md), Section 13.6, states the qualifications).
Dynamic reliability returns
`.surface` and `.varcomp`, plus `.ssrel` for the subject-level variants, and
difference-of-differences returns `.dod_observed` and `.dod_varcomp`.

Keep the event selection explicit. Omitting `whichevents` in this example
selects all four events and can change the retention counts. Within-chain
parallelization can also affect reproducibility. Threaded models partition
their work with `reduce_sum`, and rounding can vary between runs.

### Historical wording about GUI and script agreement

**The following sentence is an archived claim. It does not apply to
Tutorial 2.** The September 2, 2026 comparison used all four events from
an earlier single-session file before the data were regenerated. It did
not test the two-event example above or the test-retest workflow.

> A GUI run and a `psyrat_run` call at identical settings produce
bit-identical posterior draws, because both surfaces call the same
estimation function.

The earlier observation applies only to the comparison performed. Do not
use this quotation as a guarantee for a new fit.

## 14.3 Running headless

`psyrat_run` defaults to `'interactive', false`, which means no dialogs, ever.
Nothing waits for a click. If a model does not converge, the run automatically
doubles both the warmup and the sampling iterations and fits again, up to four
automatic reruns, then stops with an error naming the measurement that failed.
Starting from the default 5,000 and 5,000, that means the last automatic attempt
runs at 80,000 and 80,000 (a `fitlme` fit is not repeated, because more iterations
do not change it), so budget the wall-clock time accordingly before
launching an overnight batch. Gamma analyses 15 and 16 start lower, have a
stricter check, and are fitted again at most twice
([Section 15.6](15_advanced-designs.md#run-length-and-fit-check-of-analyses-15-and-16)).
Gamma analysis 21 is not refitted this way (Section 15.5).

If that error fires, no `.psyrat` file is written. The error is raised before
the save, so a non-converged headless run leaves nothing behind that could later
be mistaken for a finished analysis. Three gamma analyses have rules of their own.
In analyses 15 and 16 a fit that passes the general check but not their stricter
one is saved without an error, so read its `Fit qualification` line (Section 15.6).
In analysis 21 its own checks decide, not the general one (Section 15.5). Pass
`'interactive', true` to opt back into the GUI rerun prompt, which offers the
choice to accept and save the non-converged fit instead. Trace-plot review stays
GUI-only on both settings.

A batch loop therefore needs one thing the GUI gives you for free: somewhere for
the failures to go. Wrap each call in `try/catch`, record which ones failed, and
report at the end rather than watching the console.

```matlab
% One entry per measurement column to analyze. The tutorial file has a single
% score column; a real study file usually has several, and the loop is the same.
meascols = {'meas'};
failed   = {};       % names that errored, reported once when the loop ends

for k = 1:numel(meascols)
    thiscol = meascols{k};
    try
        % Each measurement gets its own output file, so one failure cannot
        % overwrite or invalidate a run that already finished.
        psyrat_run('file', datafile, ...
            'meascol',  thiscol, ...
            'groupcol', 'group', ...
            'eventcol', 'event', ...
            'savepath', outdir, ...
            'savename', sprintf('batch_%s.psyrat', thiscol), ...
            'seed',     12345);
    catch ME
        % Non-convergence after the automatic reruns arrives here, as does any
        % data-validation rejection or a savename the folder cannot hold. Keep
        % going; report the whole set below.
        failed{end+1} = thiscol; %#ok<AGROW>
        fprintf('Skipped %s: %s\n', thiscol, ME.message);
    end
end

if isempty(failed)
    fprintf('All %d measurements finished.\n', numel(meascols));
else
    fprintf('%d of %d measurements failed: %s\n', ...
        numel(failed), numel(meascols), strjoin(failed, ', '));
end
```

You can also run several batches at once, each in its own MATLAB session. Give
each its own `savename`, and leave enough processor cores for every chain. One
exception: the first run after CmdStan was installed, and the first with
within-chain threads, also compiles files that all runs share. Let that run
start sampling before you start another. This advice is for `psyrat_run` and the
GUI. Scripts that call `psyrat_computevarcomp` directly share one CmdStan folder,
so run them one at a time or give each its own `cmdstanoutdir`.

Looping over files instead of columns takes the same shape: build a cellstr of
paths, and give each one its own `savename`. Data-level validation (numeric
measurement column, event counts, supported design combinations) is enforced by
the same validator the GUI uses, `psyrat_preflight_validate`, so a script and
the GUI reject the same inputs on the same rules. The wording can differ: the
Process New Data screens carry their own earlier copies of several checks so
they can warn before a run starts, and those speak in the GUI's voice
([Chapter 18](18_troubleshooting.md)).

## 14.4 Reproducing a run from its sidecar

Every run writes a `*_runconfig.json` sidecar next to its `.psyrat` output,
named after it, whether the run came from the GUI or from `psyrat_run`. The sidecar helps
you recover settings. It cannot certify agreement between runs.

The sidecar records the estimation settings (seed, chains, warmup, sampling,
total iterations, within-chain parallelization, verbosity, and the optional
`adapt_delta` and `max_treedepth` overrides), the design flags, the column
mapping, the priors structure, and the output location. The priors entry
records the full prior set the run actually fit: a partial override passed to
`psyrat_run` is merged over the defaults before fitting, and the merged result
is what the sidecar stores, so a replay in the same PsyRAT version reproduces the
same model (see [Chapter 15](15_advanced-designs.md) for setting priors).

The sidecar records both sampler overrides, for related but different reasons.
`adapt_delta` sets the dual-averaging target during warmup, so
raising it changes the step size the sampler settles on and therefore changes
the draws at a fixed seed. `max_treedepth` is a cap on the trajectory of the
No-U-Turn Sampler (NUTS) rather than an adaptation setting, so it changes the draws only when the cap
actually binds; when trajectories end on the U-turn criterion below the cap,
raising it changes nothing. Either way, neither is a cosmetic setting that can
be left out of a replay and reconstructed later, which is why the sidecar
restores both rather than reverting to the defaults.

The sidecar also records the provenance a reader needs to judge whether a
replay is really a replication: the PsyRAT and MATLAB versions, the CmdStan
version detected on the machine that ran it, the source filename with content
hashes of both the file and the table as read, and that table's row count
(before any `whichevents`, `whichgroups`, or `whichtimes` restriction is
applied). The engine appears twice, as the preference that was requested and
as the engine that actually ran.

A separate viewer block records the settings that select which coefficient the
output was reported under: `gcoeff`, `reltype`, `diffgcoeff`, `noccmode`, and
`nocc`, and the two viewer cutoffs. That block is record-only. `psyrat_run`
exposes no options for it, so a replay reads past it, and for a `psyrat_run`
result it holds the toolbox defaults, because the D-study settings are chosen
later in the `psyrat_relsummary` call and never written back. It is there for the
methods section and for anyone reconstructing what a saved table's numbers
actually were.

Replaying adds one argument, the sidecar path. The data source is still
required, because the sidecar records the file's name and hash rather than the
data. The output location is filled in from the sidecar like every other
option. When any part of it comes from the sidecar and the output file or its
run-config sidecar already exists there, the replay stops with
`psyrat_run:replayWouldOverwrite` before anything is fitted. Pass a new
`savename`, as below; to replace the original output on purpose, pass both
`savepath` and `savename`. A call without `config` names its own output and
still saves over an existing file:

```matlab
% Settings come from the sidecar. The data source is still supplied normally,
% so a recorded configuration can be pointed at new data without editing the
% JSON. savepath comes from the sidecar too, so a new savename is enough: the
% original output is kept, and running this call a second time stops rather
% than overwrite manual_ern_replay.psyrat.
psyrat_run('config', fullfile(outdir,'manual_ern_runconfig.json'), ...
    'file',     datafile, ...
    'savename', 'manual_ern_replay.psyrat');
```

Any option passed explicitly beats the recorded value, so one configuration can
be reused across datasets, or its iteration counts raised while everything else
stays fixed. The precedence runs the other way as well: an option
you do not pass is filled in from the sidecar, including options you may have
forgotten it recorded.

Five differences make a replay something less than a replication. The first
two raise a warning rather than stopping the run. If the CmdStan version detected here
differs from the recorded one, the warning names both versions; if no CmdStan
can be detected at all, it names the recorded one. Neither fires when the
sidecar recorded no CmdStan version. NUTS draws are not guaranteed identical
across CmdStan versions at a fixed seed, so treat a version mismatch as a
reason to re-estimate rather than to compare numbers across the two runs. The
second warning fires when the recorded run used a native engine under the
automatic preference, or when an engine you force differs from the one
recorded. A replay restores the engine preference, never the engine that ran,
and under the default automatic preference the cascade is re-derived from the
engines installed on this machine (Section 14.5). The other three raise no
warning. If the recorded run was saved after a failed convergence check, because Do Not Rerun was
chosen, a replay does not repeat it: `psyrat_run` works without a window by default, so it runs the
fit again with more iterations and then saves another fit or stops. The sidecar shows this case as
`converged` 0 under `diagnostics`. To repeat such a run, pass `'interactive', true` and choose Do
Not Rerun. (Gamma analyses 15, 16, and 21 have rules of their own.) A run made with within-chain parallelization cannot be replayed bit
for bit, because its draws are not reproducible even between two runs at the
same settings (Section 14.2). The PsyRAT version is recorded but not compared:
if an update has changed the Stan program of a design, a replay gives other draws
at the same seed. The current version does so for Gaussian analyses 5 and 24, whose average has a new prior
([Section 15.6](15_advanced-designs.md#156-priors-and-what-they-assume-about-your-scale)),
for gamma analysis 10, and for gamma
analyses 7 and 8 with residual covariance. For gamma analysis 10 with separate
trials it also computes G and D differently (the change log entry marked S14).

> CAUTION. Gamma-family sidecars written before August 3, 2026 need one
> argument on replay. The `gammascale` setting picks one of two
> parameterizations of the gamma dispersion submodel. The two are different
> estimands, and their variance components are not comparable. On the designs
> that support it, the default changed on August 7, 2026, from log-nu
> dispersion (1) to log residual SD (2).
>
> Runs from August 3, 2026 onward pin the resolved value into the sidecar, so
> replaying one of those uses the same parameterization. A sidecar written before
> that date carries no `gammascale` field, and the replay falls through to
> whichever default the running toolbox has. Pass `'gammascale', 1` explicitly
> when replaying one. Otherwise you will silently fit a different model from
> the one the sidecar describes, and two sets of numbers that are not
> comparable will look as though they are.
>
> Eight designs reject an explicit 1 because they are location-scale only: the
> subject-level one-facet dynamic difference (analysis 13), the dynamic
> test-retest differences (15 and 16), the subject-level dynamic concurrent
> differences at one and two facets (19 and 20) and with a residual correlation
> for each participant (21), and the person-specific dynamic difference of
> differences at one and two facets (28 and 29). None of it touches Gaussian runs.
> [Chapter 15](15_advanced-designs.md) covers the gamma family and what each
> parameterization means.

## 14.5 Choosing an engine when scripting

The `engine` option accepts `auto`, `cmdstan`, `fitlme`, or `hmc` (equivalently
0, 1, 2, or 3), and defaults to `auto`. Automatic tries CmdStan first, then the
native Hamiltonian Monte Carlo (HMC) engine, then the native fitlme engine, considering only engines
installed on this machine and warning loudly whenever it falls back from CmdStan.
When the required CmdStan (2.40.0 with verified build records) is found, the
cascade takes it silently and the run is exactly the CmdStan run. Without it, a
CmdStan of another version counts as absent, and `auto` falls back. If
`STAN_HOME` or a similar variable names a CmdStan that PsyRAT cannot use, if the
installation is incomplete, or if several installations match, `auto` neither
runs nor falls back. It stops and asks you to select the required CmdStan or to
choose a native engine, on the reasoning that quietly substituting an
approximate engine for one the user has chosen is the wrong default. Forcing
a native engine remains available.

Which engines are legal depends on the design, and that is the thing to settle
before reaching for the option at all:

| Design | Native engines that implement it |
|---|---|
| One-facet internal consistency, with or without group and event facets | fitlme only |
| Nonparallel data splits, single-occasion and test-retest | fitlme only |
| Plain test-retest | HMC and fitlme, cascade prefers HMC |
| Subject-level error variance, one facet (analyses 6 and 8) | HMC only |
| Subject-level test-retest (analysis 25) | none: CmdStan only |
| Dynamic/conditional reliability, group level and the subject-level difference variants | HMC only |
| Subject-level dynamic reliability without difference scores (analyses 26 and 27) | none: CmdStan only |
| Difference scores, the difference of differences (analysis 9), and their two-facet and dynamic variants | HMC only |
| Person-specific dynamic difference of differences (analyses 28 and 29) | none: CmdStan only |

Plain test-retest is the one design both native engines can fit, and the cascade
prefers HMC there because it is the more faithful fit and because fitlme is weak
when the between-occasion variance is poorly identified at small occasion
counts. Either stays reachable by forcing it. Any design absent from the table
has no native implementation and is CmdStan-only, and the gamma family is pinned
to CmdStan by the engine itself: forcing `fitlme` or `hmc` alongside
`'family', 'gamma'` is rejected outright rather than quietly fitting a Gaussian
model instead.

Forcing an engine is an explicit opt-in, and it errors naming the design if that
engine cannot fit it: `The native HMC engine does not yet implement this
analysis (design 'sing')`. It also errors if the engine's toolbox is not
installed. The native engines are not bit-identical to CmdStan, and the fitlme
engine's intervals are approximate frequentist intervals rather than
Bayesian credible intervals, which is why every fallback and every forced fitlme
run prints a banner saying so.

```matlab
% Force the native fitlme engine. The tutorial dataset is a plain one-facet
% design, so fitlme is its ONLY native option; forcing 'hmc' here would error.
% The parametric bootstrap dominates the runtime at 1000 resamples.
psyrat_data = psyrat_run('file', datafile, ...
    'groupcol', 'group', 'eventcol', 'event', ...
    'savepath', outdir, 'savename', 'manual_ern_fitlme.psyrat', ...
    'engine',         'fitlme', ...
    'bootstrap_reps', 1000);      % default; ignored by CmdStan and HMC
```

Chain c of a native HMC run uses the seed plus c minus 1. Two runs whose seeds differ by
less than the number of chains therefore share chains, and a comparison between them looks
better than it is. To check a result with another seed, move the seed by at least the number
of chains.

Forcing native HMC takes the same shape, `'engine','hmc'`, but it has to be
paired with a design HMC implements: on this tutorial dataset that means turning
on a design from the HMC-only rows of the table above, `'ssubjrel', 2` for
subject-level reliability being the shortest route. One companion option belongs
with it. `hmc_gradient` chooses how the sampler obtains gradients, and its
default of `auto` uses automatic differentiation when the Deep Learning Toolbox
is installed and drops to numerical gradients on its own when it is not, so
`auto` needs no help on a machine without that toolbox. Pass
`'hmc_gradient','numer'` to force the numerical path deliberately, or `'ad'` to
insist on automatic differentiation and get an error rather than a silent
fallback when the toolbox is missing. The CmdStan and fitlme engines ignore the
option entirely.

No worked HMC example is printed here, because the native sampler is far
slower per draw than CmdStan: at
the default four chains and 5,000 warmup and 5,000 sampling iterations a forced
HMC run is not a demonstration anyone would sit through. Budget for it on real
data.

A native-engine result feeds `psyrat_relsummary` and `psyrat_report` through the
same two-step chain and returns the same tables. The exported provenance header
names the engine that actually ran, so a saved table says on its face whether it
came from CmdStan. I would still use CmdStan whenever it is installed. The
native engines exist so that an analysis is possible without it, not because
they are as good.

## 14.6 The Formula Guide

Typing `psyrat_formula_guide` at the MATLAB prompt opens a window listing the
reliability formulas the toolbox implements, one row per formula, with the paper
table it comes from, the design, the coefficient, the decision type (absolute or
relative), the formula in plain text, the function that computes it, and the
place in the toolbox where it is reachable.

No button anywhere in the GUI opens this window. It is installed on the path and
runnable, and typing its name is the only way in. Select a row first; the three
buttons all act on the selection.

- Show Usage: fills the panel at the bottom of the window with a short label
  for the selected formula (its paper table, coefficient, and decision type)
  and a runnable command template beneath it.
- Run Formula: opens a small input form, runs the selected formula on the values
  entered, and replaces the panel text with the result.
- Copy Command: copies the most recent command to the system clipboard, the
  usage template after Show Usage or the call with your values after Run
  Formula.

  The rows for dynamic reliability and for nonparallel splits are for reading.
  Run Formula shows a message for them and computes nothing, because those
  coefficients come from a fitted result. Show Usage still shows the formula.

![The Formula Guide window, opened by typing psyrat_formula_guide. Selecting a row and clicking Show Usage fills the panel at the bottom with a runnable call.](images/formula_guide.png)

For the formula labeled Table 2 | Global Coefficient | Absolute, the one in
the figure's bottom panel, Show Usage prints this template. Its numbers are
illustrative inputs to replace with your own:

```matlab
[ll,pt,ul] = psyrat_rel_sing('gcoeff',1,'metric','global', ...
    'bp',0.50,'wp',1.00,'obs',20,'CI',0.95);
```

An optional argument narrows the list to one family, which is faster than
scrolling when you know what you are after:

```matlab
psyrat_formula_guide                        % every formula in the catalog
psyrat_formula_guide('analysis','trt')      % test-retest rows only
```

The accepted values are `all` (the default), `sing`, `sing_diff`, `sing_sserr`,
`trt`, `dynrel`, and `splits`. In the cut-score rows, the criterion score is
the argument named `cut`.

## 14.7 What a script cannot do

`psyrat_report` writes no criterion-score (cut-score) tables.
`psyrat_criterionfigures` draws the criterion figure and table, but it always
opens windows. `psyrat_cutscore_sing` and `psyrat_cutscore_trt` compute the
coefficients from the posterior draws without opening a window. The PsyRAT
Function Reference (`documentation/reference/`) shows the calls. Trace
plots stay in the GUI: `psyrat_run` pins the trace-plot preference off, so
it never renders them on either interactive setting (Section 14.3).
`psyrat_report` also cannot evaluate a difference-of-differences or
dynamic-reliability result at trial counts other than the defaults, as the
viewers can: it refuses `obs` on those results (gamma analyses 17 and 18
excepted), and the calls that take the counts are `psyrat_dod_varcompt` and `psyrat_dynrel_summary`. It also refuses
`obs` on one-facet, test-retest, subject-level, and parallel-splits results,
whose tables come from the stored summary; for one-facet and test-retest
results the report's curve table gives the per-condition coefficient by number
of trials, up to `ntrials`, and a two-facet difference result also has a
difference-score curve table. Almost everything
else in this manual can be produced from a script. The exception is the
difference-of-differences figures at trial counts you enter: only the viewer
draws them, and `psyrat_dod_varcompt` returns the coefficients, not the figures.

## 14.8 Option reference

`help psyrat_run` prints the authoritative list with the full reasoning behind
each entry, and the design flags in particular carry caveats no table can hold.
What follows is the working summary: every option `psyrat_run` accepts, what it
selects, and what it does when left out.

**Data source and output.** Supply exactly one data source, never both.

| Option | Meaning | Default |
|---|---|---|
| `file` | path to a long-format data file | (one source required) |
| `data` | long-format table in the workspace | (one source required) |
| `savepath` | existing output dir; no whitespace | (required, or from `config`) |
| `savename` | output filename; no whitespace; `.psyrat` is added unless the name ends in `.psyrat`, `.mat`, `.json` or `.lock`; refused before the fit, with `psyrat_data:savename`, when the save folder cannot hold it, its `_runconfig.json` sidecar or its `_error.txt` report, or already holds a folder of that name; on a `config` replay that took `savepath` or `savename` from the sidecar, an existing output or sidecar is refused with `psyrat_run:replayWouldOverwrite` (Section 14.4) | (required, or from `config`) |
| `config` | sidecar to replay; see Section 14.4 | `''` |

**Column mapping.** The empty default means the facet is absent, not that the
toolbox will guess at it.

| Option | Meaning | Default |
|---|---|---|
| `idcol` | participant id column | `'id'` |
| `meascol` | numeric score column to analyze | `'meas'` |
| `eventcol` | event/condition column | `''` (single event) |
| `groupcol` | between-person group column | `''` (single group) |
| `timecol` | occasion column; selects a test-retest design | `''` (one occasion) |
| `weightcol` | items-per-split (n_i) column | `''` |
| `dim1col`, `dim2col` | dynamic-reliability covariate columns | `''` |
| `whichevents`, `whichgroups`, `whichtimes` | restrict which labels are analyzed; letter case has to match, and the column has to be named | `{}` (all) |

**Estimation settings.**

| Option | Meaning | Default |
|---|---|---|
| `chains` | CmdStan chains; integer, 3 or higher | `4` |
| `warmup` | warmup iterations per chain | `5000` (gamma analyses 15 and 16: `1000` when you pass neither count) |
| `sampling` | post-warmup sampling iterations per chain | `5000` (gamma analyses 15 and 16: `2000` when you pass neither count) |
| `seed` | random-number seed; fix it and report it | `12345` |
| `adapt_delta` | NUTS target acceptance rate (`delta=`) | `[]` (the model's default, see Section 7.4) |
| `max_treedepth` | NUTS tree-depth cap (`max_depth=`) | `[]` (the model's default: CmdStan's 10; 12 on the gamma concurrent difference designs without a dimension column, analyses 7, 8 and 10, and on gamma analyses 15, 16 and 18) |
| `verbose` | 1 quiet, 2 print CmdStan iterations | `2` |
| `withinchain` | 1 off, 2 within-chain parallelization | `1` |
| `priors` | prior structure (see below) | `psyrat_default_priors` |
| `engine` | `auto`/`cmdstan`/`fitlme`/`hmc` (Section 14.5) | `auto` |
| `bootstrap_reps` | bootstrap resamples requested; fitlme only. Failed refits are dropped and the achieved count is disclosed in the export header and the runconfig sidecar; the run is refused below 90% successes (and below 200 when 200 or more were requested) | `1000` |
| `hmc_gradient` | `auto`/`ad`/`numer`; native HMC only | `auto` |
| `family` | `gaussian` or `gamma` | `gaussian` |

Gamma analysis 21 needs at least 1 warmup and 64 sampling iterations per
chain, and it refuses `adapt_delta`, `max_treedepth` and `withinchain` 2,
because its method fixes those sampler settings (Section 15.5). A `config`
replay fills in the options a call leaves out, so pass `[]` to clear a
recorded `adapt_delta` or `max_treedepth`, `''` to clear a recorded
`groupcol` or `dim2col`, and `1` to clear a recorded `withinchain` 2.

The priors defaults deserve a paragraph of their own, because they are the one
setting whose default is wrong for some perfectly ordinary data, and because
they are not all on one scale. The Gaussian-family defaults are weakly
informative on the ERP microvolt scale, and they are NOT scale-free, so data
on another measurement scale needs values matched to that scale. In most
Gaussian analyses, scores that average more than about 200 units from zero (50 in
analyses 14, 25, and 27), such as reaction times in milliseconds, need one number
subtracted first
([Section 15.6](15_advanced-designs.md#156-priors-and-what-they-assume-about-your-scale)).
The
gamma-family defaults are not microvolt priors at all: they live on the log
expected-score and log degrees-of-freedom scales. The centers for the mean score and
the residual SD come from the scores of each event
([Section 15.6](15_advanced-designs.md#156-priors-and-what-they-assume-about-your-scale));
the center for the degrees of freedom is 18 for all data.
A run configuration stores that rule, so it can be used for other data. One written by
version 0.1.1-beta or earlier stores the fixed numbers of that time; pass
`'priors', psyrat_default_priors()` with it to have the centers taken from the scores. The
dynamic-reliability dimension slopes are a third
case. Each is a change per SD of the predictor: in score units for the mean of
Gaussian scores, and in log units otherwise.
A name that PsyRAT does not know, such as `single.sigu` for `single.sig_u`, stops
the call with `psyrat_run:unknownPrior`; earlier versions ignored it.
[Chapter 15](15_advanced-designs.md) shows how to set priors, and
[the priors and sensitivity note](../priors_and_sensitivity.md) documents each
block and what moves when it changes.

**Design and analysis flags.** These select the model, so a wrong value here is
not a tuning mistake but a different analysis.

| Option | Meaning | Default |
|---|---|---|
| `ssubjrel` | subject-level reliability: 1 off, 2 on | `1` |
| `diffest` | difference scores: 1 off, 2 two-event, 3 difference-of-differences | `1` |
| `dodmap` | 1x4 cell of event labels in (ERP_1 - ERP_2) - (ERP_3 - ERP_4) order ([Chapter 7](07_processing.md)) | `{}` |
| `diffrescor` / `diffwpcov` | one setting, two names: residual covariance for co-occurring events, 1 off, 2 on | `1` |
| `dynrel` | dynamic/conditional reliability: 1 off, 2 on | `1`, or `2` via `dim1col` |
| `splits` | splits: 1 single-trial, 2 parallel, 3 nonparallel | `1` |
| `ssrescor` | residual correlation: 1 population, 2 per-subject | `1` |
| `dispersion` | copula dispersion: 1 per-person log-nu, 2 one per event (the only one for gamma analyses 17 and 18) | `[]` (per design) |
| `gammascale` | gamma dispersion: 1 log-nu, 2 log residual SD | `[]` (per design) |

Seven of those rows carry a condition the table cannot hold, and each one is a
real trap rather than a refinement.

`dynrel` cannot simply be switched on. Naming `dim1col` sets it to 2 by itself,
so the documented default of 1 is not the effective value whenever a dimension
column is named, and `'dynrel', 2` WITHOUT `dim1col` is an error rather than
a plain dynamic run. `dim2col` without `dim1col` is an error too: `dim1col` is
the one that switches the analysis on.

An explicit `'dynrel', 1` is a request for the static model, and a replay
honors it. When `config` restores a `dim1col` or `dim2col` and the call passes
`'dynrel', 1`, the restored columns are dropped with the warning
`psyrat_run:dynrelConfigOverride`, which names them, and the saved result and
its new sidecar record a static run. Passing `'dynrel', 1` together with a
non-empty `dim1col` or `dim2col` stops the call, plain or replayed, with
`psyrat_run:dynrelConflict` before anything is fitted. Passing both columns as
`''` with `'dynrel', 1` is a static request too, and warns about nothing.
In older versions, a restored `dim1col` won on a replay, so an explicit
`'dynrel', 1` could still produce a dynamic fit. Such a result was fitted as a
dynamic analysis, and its sidecar records `"dynrel": 2` with the dimension
column. This change does not by itself invalidate that fit; the usual model
assumptions and convergence diagnostics still apply to it. If a static
analysis was intended, it needs a new fit: re-exporting or re-summarizing a
saved result cannot change the model that was fitted.

`dodmap` is required when `diffest = 3` and is an error with any other
`diffest` (one that `config` restored is then not used), and `splits` values 2 and 3 both
require `weightcol`. The coupling runs both ways: naming `weightcol` while
`splits` is 1 is an error (`psyrat_run:weightcolWithoutSplits`), because a
weight column does not say which splits model applies. On a `config` replay,
an explicit `'splits', 1` drops a restored weight column with a warning.
Naming one column in two roles (for example as both `groupcol` and
`eventcol`) is also an error (`psyrat_run:duplicateRole`), as in the GUI. `ssubjrel` also answers to `sserrvar`, a legacy alias kept
for older scripts. The two are one setting, so an explicit `sserrvar` overrides
the `ssubjrel` a replay restores from the sidecar, with a warning when the two
differ. Passing both names with different values is an error.

`diffrescor` and `diffwpcov` are one setting under two names, so pass either and
the other follows. Passing both with contradictory values is an error, because
the two values select structurally different models and there is no safe way to
guess which was meant. The setting is meaningful only when `diffest = 2`; a
`diffest = 3` run rejects a concurrent request outright rather than ignoring it.

`ssrescor = 2` needs four other settings: `dim1col`, `diffest = 2`,
`ssubjrel = 2` and `diffrescor = 2`. Without one of them the call stops with
`psyrat_run:ssrescorIncomplete`, which names what is missing. A 2 that `config`
restored is set to 1 with a warning.

`gammascale` selects between two parameterizations that are DIFFERENT
ESTIMANDS, and their variance components are not comparable. Its default is
per design rather than global, and Section 14.4 covers what that means when
replaying an older sidecar.

**Execution control.**

| Option | Meaning | Default |
|---|---|---|
| `interactive` | allow the GUI rerun dialog on non-convergence | `false` |

`interactive` enables the rerun dialog and nothing else. It does not turn on
trace-plot review: `psyrat_run` pins that preference off and exposes no option
to change it, so trace plots stay GUI-only on both settings (Section 14.3).
`psyrat_relsummary` takes an option of the same name that governs its own
threshold-failure dialog (Section 14.2); it defaults to the flag the `.psyrat`
carries, and to interactive when the file was saved by the GUI.

**`psyrat_report` options.** The reporting call takes these options. Note the
export format: `.xlsx` is the default, so a script that wants CSV has to say so.

| Option | Meaning | Default |
|---|---|---|
| `outdir` | where to write tables; omit to return only | `''` |
| `format` | `.xlsx` or `.csv` | `.xlsx` |
| `CI` | credible-interval width | the summary's width, else `.95` |
| `marginal` | dynrel, Gaussian non-difference designs: 0 typical person, 1 population average; ignored under gamma, where 1 is forced to 0 with a warning | `0` |
| `surface_target` | dynrel, gamma non-difference designs (analyses 11, 14, 26, 27) and gamma analyses 15 and 16: `'population_marginal'` or `'typical_person'`; any other design or value is an error; never changes the per-participant table | `[]` (the stored target, else population-marginal) |
| `reltype` | dynrel two-facet: 1 equiv., 2 stability, 3 both | `3` |
| `nocc` | dynrel two-facet: occasion n', or `'observed'`; analysis 24 splits: numeric balanced projection | `[]` (dynrel: 1; splits: observed available occasions) |
| `obs` | nonparallel splits: numeric split-count projection; gamma analyses 17 and 18: number of trial pairs; an error on every other result (`psyrat_report:obsNotUsed`) | `[]` (observed) |
| `ngrid` | dynrel: grid points per dimension axis | `25` |
| `ntrials` | one-facet/test-retest: max trial count for the curve | `50` |

`psyrat_report` names each file after the result's save name and the table
(for example `manual_ern_overall.xlsx` or `manual_ern_cutoff.csv`), and a
repeat call replaces an existing file of that name outright: unlike the
viewers' .xlsx saves ([Chapter 9](09_viewing-results.md)), it keeps no copy
and reads nothing back. When the result has no save name, the files are named
`psyrat_report_*`, and an existing file of that name stops the report instead.
Write each run to its own folder if you need to keep earlier tables.
