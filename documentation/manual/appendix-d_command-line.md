# Appendix D. Command-line cookbook

[Chapter 14](14_scripting.md) explains the scripting interface, runs
Tutorial 1 as a script and lists every option. This appendix is the companion to it. It runs the
other tutorial designs from the command line, one short script each, shows
what the returned structures hold, and collects a few patterns that come up in
real batch work. It does not repeat the option tables; Section 14.8 has those,
and the function reference (`documentation/reference/index.md` in the toolbox
folder) has one entry for each function meant to be called directly.

The examples use simulated datasets from `test_data/`. Examine the settings,
returned structures and diagnostics. Tutorial 2 is a workflow example.
Do not try to match its historical numbers.

Run the scripts in order. Later sections read files that earlier ones write:
Sections D.8 and D.9 load the result of D.4, and Sections D.11 and D.12 load
the results of D.7 and D.10.

## D.1 Before you start

The toolbox has to be on the MATLAB path. Run `psyrat_start` once, or add the
three locations yourself as Section 14.1 describes. Then set up the variables
that every script in this appendix reuses.

```matlab
% Find the toolbox from a file that lives in it, rather than typing a path.
% which() returns '' when the toolbox is not on the path.
psyratroot = fileparts(which('psyrat_run'));
if isempty(psyratroot)
    error('PsyRAT is not on the MATLAB path. Run psyrat_start first.');
end
datadir    = fullfile(psyratroot, 'test_data');

% Output folder. psyrat_run writes into it but does not create it, and CmdStan
% does not accept a path with spaces in it.
outdir = fullfile(tempdir, 'psyrat_cookbook');
if ~exist(outdir, 'dir')
    mkdir(outdir);
end
if any(isspace(outdir))
    error('Choose an output folder with no spaces in it: %s', outdir);
end
```

The scripts leave the iteration counts at their defaults (four chains, 5,000
warmup and 5,000 sampling iterations, seed 12345) unless a design needs more,
and they say so where it does. Each `psyrat_run` call compiles its models
before sampling, so even the small tutorial files take a few minutes.

## D.2 The pattern every script follows

A scripted analysis is three calls, and the designs differ only in what you
pass to them. In outline, with the arguments that vary left out:

```
% 1. Estimate. Loads the data, fits the model, checks convergence, and saves
%    <savename>.psyrat plus a _runconfig.json record of the settings.
psyrat_data = psyrat_run('file', datafile, <design arguments>, ...
    'savepath', outdir, 'savename', 'name.psyrat');

% 2. Summarize. Turns the variance components into coefficients and
%    trial-count cutoffs. Nothing is refit, so this call takes seconds and can
%    be repeated with a different threshold.
[psyrat_data, relerr] = psyrat_relsummary('psyrat_data', psyrat_data, ...
    'analysis', <key>, <threshold arguments>);

% 3. Report. Builds the tables and, given a folder, writes them.
report = psyrat_report(psyrat_data, 'outdir', tabledir, 'format', '.csv');
```

Step 1 chooses the design through its column and flag arguments. Step 2
applies only to the one-facet and test-retest designs, with and without
difference scores and subject-level reliability; the `analysis` key you pass
there comes from the table in Section 14.2. Nonparallel data splits, dynamic
reliability, and the difference of differences skip step 2 and go straight
from `psyrat_run` to `psyrat_report`.

| Design | `psyrat_run` arguments that select it | `analysis` key for step 2 | Section |
|---|---|---|---|
| One-facet | none beyond the columns | `sing` | 14.2 |
| Test-retest | `timecol` | `trt` | D.3 |
| Difference score | `diffest`, 2 | `sing_diff` | D.4 |
| Subject-level | `ssubjrel`, 2 | `sing_sserr` | D.5 |
| Nonparallel splits | `weightcol` and `splits`, 3 | skip step 2 | D.6 |
| Dynamic reliability | `dim1col` | skip step 2 | D.7 |

## D.3 Test-retest

Naming an occasion column with `timecol` declares the occasion facet, and the
analysis becomes the persons by trials by occasions design of Tutorial 2
([Chapter 11](11_tutorial-test-retest.md)). The tutorial file has two
occasions and two events. The archived fit had divergences. Matching GUI
and script results have not been established for this example.

```matlab
% Example settings for the test-retest workflow in Section 11.4.
% Inspect the actual diagnostics before interpreting a summary.
psyrat_data = psyrat_run( ...
    'file',     fullfile(datadir, 'manual_ern_testretest.csv'), ...
    'timecol',  'time', ...      % the occasion column selects test-retest
    'eventcol', 'event', ...
    'warmup',   10000, ...
    'sampling', 10000, ...
    'savepath', outdir, ...
    'savename', 'cookbook_trt.psyrat');
```

If a result is returned, inspect its warnings and convergence information,
including `psyrat_data.rel.out.conv.ndivergent` when present. Keep the
messages, including warnings about few fitted occasions. A saved file
does not establish convergence. See Section 11.4 before interpreting
any table.

The summary step takes the test-retest spellings of its arguments. The
threshold is `relcutoff` here, not `depcutoff`, the central-tendency choice is
`relcentmeas`, and `gcoeff` and `reltype` are both required.

```matlab
% Coefficient of equivalence (internal consistency within an occasion),
% dependability, at a threshold of .70. These are the settings chosen in
% Section 11.5 and read in Section 11.6.
[psyrat_data, relerr] = psyrat_relsummary('psyrat_data', psyrat_data, ...
    'analysis',    'trt', ...
    'gcoeff',      1, ...    % 1 dependability, 2 generalizability
    'reltype',     1, ...    % 1 equivalence, 2 stability, 3 both
    'relcutoff',   .70, ...
    'meascutoff',  2, ...    % compare the point estimate with the threshold
    'relcentmeas', 1);       % 1 mean, 2 median trial count

report = psyrat_report(psyrat_data, ...
    'outdir', fullfile(outdir, 'trt_equivalence'), 'format', '.csv');
disp(report.tables.cutoff);
```

To examine stability on the same fit, change the coefficient type and use
.50 to illustrate the threshold control, as in Section 11.7. Neither this
value nor .70 above recommends a trial count. Write the second set of tables to a different folder, or
they replace the first.

```matlab
% Coefficient of stability at .50, from the same fitted result.
[psyrat_data, relerr] = psyrat_relsummary('psyrat_data', psyrat_data, ...
    'analysis', 'trt', 'gcoeff', 1, 'reltype', 2, 'relcutoff', .50, ...
    'meascutoff', 2, 'relcentmeas', 1);

report = psyrat_report(psyrat_data, ...
    'outdir', fullfile(outdir, 'trt_stability'), 'format', '.csv');
```

By default the summary describes a score from a single occasion. To describe a
score averaged over occasions instead, add `'noccmode', 2`, and `'nocc', k`
for a number of occasions other than the number observed
([Chapter 11](11_tutorial-test-retest.md), Section 11.5, explains the two
estimands).

A threshold that no trial count reaches does not stop the script. The cutoff
cells hold `-1`, `relerr.trlcutoff` is 1, and `report.cutoff_note` carries the
sentence the GUI would have put in a dialog. Check it before you read a
cutoff:

```matlab
if ~isempty(report.cutoff_note)
    fprintf('%s\n', report.cutoff_note);
end
```

## D.4 Difference scores

`'diffest', 2` fits the two-event difference-score model of Tutorial 3
([Chapter 12](12_tutorial-difference-scores.md)). The model needs exactly two
events, so name them with `whichevents` when the file holds more.

```matlab
psyrat_data = psyrat_run( ...
    'file',        fullfile(datadir, 'manual_ern_singlesession.csv'), ...
    'groupcol',    'group', ...
    'eventcol',    'event', ...
    'whichevents', {'inc_err', 'inc_cor'}, ...   % the two events to difference
    'diffest',     2, ...                        % 2 = two-event difference
    'savepath',    outdir, ...
    'savename',    'cookbook_diff.psyrat');

[psyrat_data, relerr] = psyrat_relsummary('psyrat_data', psyrat_data, ...
    'analysis',    'sing_diff', ...
    'depcutoff',   .70, ...
    'meascutoff',  2, ...
    'depcentmeas', 1, ...
    'diffgcoeff',  1);       % coefficient for every row: 1 dep., 2 gen.

report = psyrat_report(psyrat_data, ...
    'outdir', fullfile(outdir, 'diff'), 'format', '.csv');
disp(report.tables.overall);
```

The tables carry one row for each event and one for the difference score in
each group. The difference-score row is the one Chapter 12 is about. Its
coefficient is often below those of the two events it is built from, by an
amount that depends on how strongly the two events correlate (Section 12.1).
On this design `diffgcoeff` chooses the coefficient for every row, the event
rows included, and `gcoeff` is ignored.

The trial-count cutoff for a difference score often lies beyond the trial
counts in the data. When it does, the coefficient in the cutoff table is
labeled as a projection beyond the observed data, `relerr.trlmax` is 1, and
`report.cutoff_note` says so.

If the two events were recorded on the same trials, so that their residuals
can covary, add `'diffrescor', 2` to estimate that covariance (Section 15.5).

## D.5 Subject-level reliability

`'ssubjrel', 2` gives every participant their own error variance, and with it
their own coefficient (Section 15.1).

```matlab
psyrat_data = psyrat_run( ...
    'file',        fullfile(datadir, 'manual_ern_singlesession.csv'), ...
    'groupcol',    'group', ...
    'eventcol',    'event', ...
    'whichevents', {'inc_err', 'inc_cor'}, ...
    'ssubjrel',    2, ...                 % 2 = subject-level reliability
    'savepath',    outdir, ...
    'savename',    'cookbook_sserr.psyrat');

% depcentmeas is required on this route even though its value is not used.
[psyrat_data, relerr] = psyrat_relsummary('psyrat_data', psyrat_data, ...
    'analysis',    'sing_sserr', ...
    'depcutoff',   .70, ...
    'meascutoff',  2, ...
    'depcentmeas', 1);

report = psyrat_report(psyrat_data, ...
    'outdir', fullfile(outdir, 'sserr'), 'format', '.csv');
```

The tables are different for this family. `report.tables.variance` summarizes
the group-level components, and `report.tables.sscoeffs` has one row per
participant in each group and event, with that participant's trial count,
coefficient and interval, and a flag for whether the coefficient meets the
threshold. The table is an ordinary MATLAB table, so it can be filtered and
sorted like one:

```matlab
T = report.tables.sscoeffs;
disp(T.Properties.VariableNames);     % see what the columns are called
disp(head(T));
```

## D.6 Data splits

When the single-trial scores are gone and only split means remain, the file
has one row per split and a column holding the number of trials behind each
mean ([Chapter 13](13_tutorial-splits.md)). Name that column with `weightcol`
and say which kind of splits they are: `'splits', 2` when every split has the
same number of trials (parallel), `'splits', 3` when they differ
(nonparallel). Naming `weightcol` without `splits` 2 or 3 is an error. The
tutorial file is nonparallel.

```matlab
psyrat_data = psyrat_run( ...
    'file',      fullfile(datadir, 'manual_ern_splits.csv'), ...
    'weightcol', 'weight', ...   % trials per split mean; required for splits
    'splits',    3, ...          % 3 = nonparallel (unequal trials per split)
    'savepath',  outdir, ...
    'savename',  'cookbook_splits.psyrat');

% Nonparallel splits skip psyrat_relsummary.
report = psyrat_report(psyrat_data, ...
    'outdir', fullfile(outdir, 'splits'), 'format', '.csv');
disp(report.tables.coefficients);
fprintf('%s\n', report.gbias_note);
```

`report.tables.coefficients` holds dependability, generalizability, and the
two standard errors of measurement for the observed design, and
`report.tables.varcomp` holds the variance components. There is no trial-count
cutoff, because split means do not carry the trial-level information a cutoff
search needs. `report.gbias_note` states how to read the generalizability
coefficient on this design (Section 13.6); it is written into the exported
files too.

Parallel splits are the exception. They reuse the one-facet and test-retest
models, so a `'splits', 2` result goes through `psyrat_relsummary` with the
`sing` or `trt` key like any other. Its cutoff table counts splits where the
others count trials; the column of `report.tables.curve` is still named
`n_trials` and should be read as a number of splits.

## D.7 Dynamic reliability

Naming a person-level covariate with `dim1col` fits the dynamic reliability
model, in which the error variance, and so the reliability, changes with the
covariate (Section 15.2). The example file carries one questionnaire-style
score per participant in the column `worry`.

```matlab
psyrat_data = psyrat_run( ...
    'file',     fullfile(datadir, 'manual_ern_dynrel.csv'), ...
    'groupcol', 'group', ...
    'eventcol', 'event', ...
    'dim1col',  'worry', ...     % naming a covariate selects this design
    'savepath', outdir, ...
    'savename', 'cookbook_dynrel.psyrat');

% Dynamic reliability skips psyrat_relsummary.
report = psyrat_report(psyrat_data, ...
    'outdir', fullfile(outdir, 'dynrel'), 'format', '.csv');
fprintf('%s\n', report.estimand_note);
disp(head(report.tables.surface));
```

`report.tables.surface` is the reliability surface in long form: for each
group and event, one row per grid point of the standardized covariate, with
generalizability, dependability, and their intervals at that point. The
covariate is standardized across the whole sample before estimation, so a
value of 0 is the sample mean and 1 is one standard deviation above it.
`report.estimand_note` says which person the surface describes; by default it
is the typical person, and `'marginal', 1` asks for the population average
instead on this design.

`'ngrid'` sets the number of grid points along the covariate (25 by default).
The surface is evaluated at each group and event's median trial count. To
evaluate it at another trial count, call `psyrat_dynrel_summary` directly with
its `'obs'` option (Section D.12 shows the call).

## D.8 What comes back

Three structures come back from the three calls. This section says where
things are in them. To follow along, load a result that has all three; the
difference-score result of Section D.4 will do.

```matlab
S = load(fullfile(outdir, 'cookbook_diff.psyrat'), '-mat');
[psyrat_data, relerr] = psyrat_relsummary('psyrat_data', S.psyrat_data, ...
    'analysis', 'sing_diff', 'depcutoff', .70, 'meascutoff', 2, ...
    'depcentmeas', 1);
report = psyrat_report(psyrat_data);     % no outdir: nothing is written
```

**`psyrat_data`, from `psyrat_run`.** This is also the single variable stored
in the `.psyrat` file.

| Field | Holds |
|---|---|
| `psyrat_data.rel` | the fitted result: the settings, the labels, and the posterior draws |
| `psyrat_data.rel.analysis` | the design that was fitted, such as `ic`, `trt`, `ic_diff`, `ic_sserrvar`, `ic_splits`, or `ic_dynrel` |
| `psyrat_data.rel.out` | the posterior draws of the variance components |
| `psyrat_data.rel.out.labels` | which group and event each column of the draws belongs to |
| `psyrat_data.rel.out.conv` | the convergence record |
| `psyrat_data.rel.seed`, `.nchains`, `.nwarmup`, `.nsampling` | the settings of the run |
| `psyrat_data.rel.engine` | the engine that produced the result |
| `psyrat_data.proc` | the column mapping, the selections, the output location, and the data as loaded (`proc.data`) |
| `psyrat_data.raw` | the source file |
| `psyrat_data.ver` | the toolbox version that fit the model (export headers also print the version that computed the summary) |

What `rel.out` holds depends on the design. For the one-facet design it is
four matrices with one row per posterior draw and one column per group and
event: `mu`, `sig_u` (between-person), `sig_e` (residual), and `sig_trl`
(trial main effect). The test-retest design stores seven components instead
(`sig_id`, `sig_occ`, `sig_trl`, `sig_trlxid`, `sig_occxid`, `sig_trlxocc`,
`sig_err`). The difference-score, subject-level, and dynamic designs store
some or all of their draws in cell arrays, one cell per group or per group and
event, and a one-facet result does the same when its fits return different
numbers of draws. Print `rel.out` to see the layout of a particular result.

> CAUTION. In the one-facet and test-retest designs the stored components are
> standard deviations, not variances. Square them before you compare them
> with a variance in a table or a paper; the formula functions for those
> designs square them for you (Section D.11). The other designs differ. The
> difference-score designs store variances and covariances (`id_varcov`,
> `trl_varcov`) and a log residual SD (`b_sigma`), and the subject-level and
> dynamic designs store residual SDs on the log scale (`pop_sdlog`,
> `ind_sdlog`).

A `psyrat_run` call left at `'interactive', false` raises an error and saves
nothing when the fit fails the convergence check (Section 14.3), so a result
from such a call has passed it. A result saved from the GUI, or from a call
with `'interactive', true`, can be one whose rerun was declined, so check the
record of any file you did not produce that way. A gamma analysis 21 result
saved that way can carry a failed check, and its record names the stage that
failed (Section 15.5). Passing the check is an early
screen on R-hat and effective sample size, not a statement that the estimates
are final. Print the record in a log either way:

```matlab
conv = psyrat_data.rel.out.conv;
fprintf('converged: %d, divergent transitions: %g\n', ...
    conv.converged, conv.ndivergent);
```

**`psyrat_data.relsummary`, added by `psyrat_relsummary`.** It is organized by
group and then by event.

| Field | Holds |
|---|---|
| `relsummary.group(g).name` | the group label |
| `relsummary.group(g).goodids` | IDs of the participants retained |
| `relsummary.group(g).badids` | IDs of the participants excluded |
| `relsummary.group(g).observedids` | every participant observed |
| `relsummary.group(g).event(e).name` | the event label |
| `relsummary.group(g).event(e).trlcutoff` | the trial-count cutoff, or -1 when none was found |
| `relsummary.group(g).event(e).trlinfo` | trial-count statistics of the retained participants, or of everyone when nobody was retained and always for test-retest difference scores (`event(e).summary_population` says which). On the subject-level routes, of the participants whom that event included at the threshold, or of everyone when it included nobody |
| `relsummary.group(g).event(e).observed_trlinfo` | trial-count statistics of everyone observed; not present on the subject-level routes |
| `relsummary.ciperc` | the interval width the summary was built at |

The coefficients sit beside those fields, each as a small structure with a
point estimate `m` and limits `ll` and `ul`. Their names follow the route: on
the one-facet routes the overall coefficient is `event(e).dep`, and
`event(e).rel` there is the coefficient at the trial-count cutoff. On the
test-retest routes the overall coefficient is `event(e).rel` and the one at
the cutoff is `event(e).relcutoff`. The intraclass correlation is
`event(e).icc` on both. Rather than memorize the layout, print it:

```matlab
disp(psyrat_data.relsummary.group(1).event(1));
```

The second output, `relerr`, has three flags. `trlcutoff` is 1 when some
cutoff could not be found, and `trlmax` is 1 when some cutoff lies beyond the
observed trial counts. `nogooddata` is 1 when the summary stopped early with
nothing to summarize. A summary can finish with either of the first two set,
so a batch script should record all three.

None of the three says that a group retained nobody. When no participant in a
group meets the threshold, the summary still finishes, the group's `goodids`
is empty, and the tables show dashes for it (Section 14.2). Test for that
directly:

```matlab
emptygrp = arrayfun(@(g) isempty(g.goodids), psyrat_data.relsummary.group);
fprintf('%d group(s) retained no participant.\n', nnz(emptygrp));
```

**`report`, from `psyrat_report`.**

| Field | Holds |
|---|---|
| `report.tables` | the tables, as MATLAB tables; which ones depends on the design (Section 14.2) |
| `report.files` | the paths of the files written, empty when no `outdir` was given |
| `report.provenance` | the header lines written above every exported table |
| `report.analysis`, `report.rel_analysis` | the family of tables that applied, and the stored design |
| `report.retention_note` | says which values describe the full sample: always for test-retest difference scores, otherwise only when nobody was retained |
| `report.cutoff_note` | one-facet and test-retest families only: explains a cutoff that could not be found or that lies beyond the data; empty for a clean run |

Print `report.provenance` at least once. It records the measure, the seed, the
engine, whether the priors were the defaults, the convergence verdict, the largest
R-hat and the smallest effective sample size, and the number of divergent transitions, and it heads every file the report writes,
after the date, the version, and the table name.

```matlab
fprintf('%s\n', report.provenance{:});
```

## D.9 Coming back to a saved result

A `.psyrat` file is a MAT-file with a different extension, holding the one
variable `psyrat_data`. Load it, and everything after estimation is available
again without refitting.

```matlab
S = load(fullfile(outdir, 'cookbook_diff.psyrat'), '-mat');
psyrat_data = S.psyrat_data;

% The stored design tells you which summary key applies (Section 14.2).
disp(psyrat_data.rel.analysis);
```

The file is saved by `psyrat_run` before the summary step runs, so it holds
the fitted result and not the summary. Run `psyrat_relsummary` again after
loading.

A result saved from the GUI loads the same way. Pass `'interactive', false`
when you summarize one in a script, so that a summary that stops early sets
`relerr.nogooddata` and does not open a dialog. The argument does no harm on
a result from `psyrat_run`, which is what this example loads:

```matlab
[psyrat_data, relerr] = psyrat_relsummary('psyrat_data', psyrat_data, ...
    'analysis', 'sing_diff', 'depcutoff', .80, 'meascutoff', 2, ...
    'depcentmeas', 1, 'interactive', false);
```

You can save the summarized structure as well:

```matlab
save(fullfile(outdir, 'cookbook_diff_summarized.psyrat'), 'psyrat_data');
```

## D.10 A batch that runs unattended

Section 14.3 loops over measurement columns. The same shape handles a list of
files. Put the whole chain inside the `try` block, so that one bad file costs
one row of the log and nothing else. This version
collects a one-line outcome per job in a table and writes it at the end. Each
job here is a single event, so `report.cutoff_note` exists; it is present only
for the one-facet and test-retest families.

```matlab
% One row per analysis: a short name, the file, and the events to keep.
jobs = { ...
    'ern', fullfile(datadir, 'manual_ern_singlesession.csv'), {'inc_err'}; ...
    'crn', fullfile(datadir, 'manual_ern_singlesession.csv'), {'inc_cor'}};

% The log is named runlog because log is a MATLAB function.
runlog = table('Size', [size(jobs,1) 7], ...
    'VariableTypes', {'string', 'logical', 'double', 'double', ...
                      'logical', 'logical', 'string'}, ...
    'VariableNames', {'job', 'finished', 'retained', 'divergent', ...
                      'nocutoff', 'beyonddata', 'message'});
runlog.retained(:)  = NaN;     % NaN, not 0, for a job that never finished
runlog.divergent(:) = NaN;

for k = 1:size(jobs, 1)
    name = jobs{k, 1};
    runlog.job(k) = name;
    try
        % Each job gets its own output file and its own table folder.
        pd = psyrat_run('file', jobs{k, 2}, ...
            'groupcol', 'group', 'eventcol', 'event', ...
            'whichevents', jobs{k, 3}, ...
            'savepath', outdir, ...
            'savename', sprintf('batch_%s.psyrat', name));

        [pd, relerr] = psyrat_relsummary('psyrat_data', pd, ...
            'analysis', 'sing', 'depcutoff', .70, ...
            'meascutoff', 2, 'depcentmeas', 1);

        if relerr.nogooddata == 1
            error('The summary stopped early; there is nothing to report.');
        end
        % A group that retained nobody does not stop the summary, so count
        % the retained participants and keep the number in the log.
        nkept = sum(arrayfun(@(g) numel(g.goodids), pd.relsummary.group));

        report = psyrat_report(pd, ...
            'outdir', fullfile(outdir, ['batch_' name]), 'format', '.csv');

        runlog.finished(k)   = true;
        runlog.retained(k)   = nkept;
        runlog.divergent(k)  = pd.rel.out.conv.ndivergent;
        runlog.nocutoff(k)   = relerr.trlcutoff == 1; % some cutoff not found
        runlog.beyonddata(k) = relerr.trlmax == 1;    % some cutoff extrapolated
        runlog.message(k)    = string(report.cutoff_note);
    catch ME
        % Non-convergence after the automatic reruns, a rejected data file,
        % and an unusable output name all arrive here.
        runlog.finished(k) = false;
        runlog.message(k)  = string(ME.message);
    end
end

disp(runlog);
writetable(runlog, fullfile(outdir, 'batch_log.csv'));
```

A batch like this depends on a few habits. Give every job its own `savename`
and its own table folder, because both are overwritten without a prompt. Keep the seed fixed, which the default does, so that rerunning one job
later on the same CmdStan version reproduces it. Keep the `_runconfig.json` files that `psyrat_run`
writes beside each result: each one records the exact settings of its run and
can replay it (Section 14.4).

## D.11 Computing one coefficient yourself

The summary and the report compute coefficients for you, but sometimes you
want a single number at a trial count of your own choosing, or want to see
where a table entry comes from. The formula functions take the stored draws
directly. This example computes dependability for one group and event of a
one-facet result at 8 trials.

```matlab
S = load(fullfile(outdir, 'batch_ern.psyrat'), '-mat');
out = S.psyrat_data.rel.out;

% Find the column for the group and event you want. Print the labels first:
% a label names the event, the group, or both joined by '_;_', depending on
% what the run contained.
disp(out.labels);
col = find(contains(out.labels, 'GroupA'), 1);

sig_u   = psyrat_draw_column(out.sig_u,   col);   % between-person SD
sig_e   = psyrat_draw_column(out.sig_e,   col);   % residual SD
sig_trl = psyrat_draw_column(out.sig_trl, col);   % trial main-effect SD

% The function wants the TOTAL within-person SD as 'wp', with the trial main
% effect inside it, and the trial main effect again as 'i'.
wp = sqrt(sig_e.^2 + sig_trl.^2);

[ll, pt, ul] = psyrat_rel_sing( ...
    'gcoeff', 1, ...           % 1 dependability, 2 generalizability
    'metric', 'global', ...    % the coefficient at 'obs' trials
    'bp',     sig_u, ...
    'wp',     wp, ...
    'i',      sig_trl, ...
    'obs',    8, ...
    'CI',     .95);
fprintf('Dependability at 8 trials: %.2f, 95%% CI [%.2f, %.2f]\n', pt, ll, ul);
```

The three outputs are the lower limit, the posterior mean, and the upper
limit, in that order. Give `obs` a range and each output becomes a vector with
one element per trial count, which is how the trial-count cutoff is found:

```matlab
[ll, pt, ul] = psyrat_rel_sing('gcoeff', 1, 'metric', 'global', ...
    'bp', sig_u, 'wp', wp, 'i', sig_trl, 'obs', [1 50], 'CI', .95);
firstn = find(pt >= .70, 1);     % smallest trial count that reaches .70
```

Two things go wrong here more often than anything else. The inputs are
standard deviations, which the function squares; passing variances gives a
number that looks reasonable and is wrong. And `wp` has to be the total
within-person SD built as above, paired with the same `sig_trl` as `i`.
Passing `sig_e` alone as `wp` leaves the trial main effect out of the absolute
error, so dependability comes out too high, and it makes the function subtract
the trial main effect from an error term that never contained it, so
generalizability is wrong as well.

The other designs have their own functions: `psyrat_rel_trt` for test-retest
and `psyrat_diffrel` for difference scores. `psyrat_diffrel` takes the stored
variances, covariances, and log residual SDs as they are, not standard
deviations. The Formula Guide prints a ready-made call for each formula
(Section 14.6).

## D.12 Figures and viewers from the command line

Tables are the scripted output. The figures belong to the GUI, but some can be
opened from the command line. The two most useful routes are below. The PsyRAT
Function Reference (`documentation/reference/`) also describes
`psyrat_relfigures` and `psyrat_criterionfigures`, which open windows.

The viewer can be opened on a saved result directly, which is the quickest
way to look at a batch result:

```matlab
psyrat_startview('file', fullfile(outdir, 'batch_ern.psyrat'));
```

That opens the same setup screen as the View Results button, so it needs a
display. The script does not pause while the window is open. It does wait when the
result opens with a blocking notice, until you answer it
([Section 9.1](09_viewing-results.md)).

The dynamic reliability figure can be drawn and saved without the viewer,
because its plotting function returns a figure handle. It takes the output of
`psyrat_dynrel_summary`:

```matlab
S = load(fullfile(outdir, 'cookbook_dynrel.psyrat'), '-mat');
% Add 'obs', n to evaluate the surface at n trials instead of the median.
summary = psyrat_dynrel_summary(S.psyrat_data.rel, 'CI', .95);

fh = psyrat_dynrelplot(summary, ...
    'rel', S.psyrat_data.rel, ... % for the notes about the fitted design
    'gcoeff', 1, ...        % 1 dependability, 2 generalizability (default)
    'cutoff', .70);         % optional reference line
exportgraphics(fh, fullfile(outdir, 'cookbook_dynrel.png'), 'Resolution', 300);
close(fh);
```

For the one-facet and test-retest designs, the numbers behind the
reliability-by-trial-count figure are in `report.tables.curve`, one row per
group, event, and trial count, and a plot of your own is a few lines:

```matlab
S = load(fullfile(outdir, 'batch_ern.psyrat'), '-mat');
[pd, ~] = psyrat_relsummary('psyrat_data', S.psyrat_data, ...
    'analysis', 'sing', 'depcutoff', .70, 'meascutoff', 2, 'depcentmeas', 1);
report = psyrat_report(pd);          % no outdir: tables only, nothing written

C = report.tables.curve;
disp(C.Properties.VariableNames);    % the column names to plot from
```

`psyrat_run` and `psyrat_report` draw no trace plots. Criterion-score outputs have
a scripted route that opens windows, and functions that compute the coefficients
without them (Section 14.7).
