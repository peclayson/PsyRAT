# Scripted (command-line) use of PsyRAT

Use `psyrat_run` to specify the design and settings in a script. It shares
estimation code with the GUI. For [Tutorial 2](manual/11_tutorial-test-retest.md),
check the diagnostics from your actual run. The archived fit had divergences,
and agreement between the current GUI and script has not been established.

Two settings differ by default: `psyrat_run` runs headless
(`'interactive', false`), so on non-convergence it doubles the iterations and
refits automatically (up to four times) where the GUI asks first. Gamma analyses
15, 16 and 21 are the exceptions (Section 14.3 of the manual). Trace plots are
available in the GUI only: `psyrat_run` never renders them (Chapter 14 covers both).

**Chapter 14 of the user manual is the scripting reference.** This page is the
quickstart; [Chapter 14](manual/14_scripting.md) is the full treatment, and
where the two ever disagree, the manual is correct.

## Requirements

Identical to the GUI: a MATLAB release the toolbox runs on (tested on R2025b;
no minimum release is enforced in code, and R2022a is the effective floor), a
working CmdStan for the full Bayesian
path, and the patched MatlabStan bundled in `bundled_dependents/`. See
[Chapter 3](manual/03_installation.md) for installation.

Get the toolbox on the path by running `psyrat_start` once in the session. That
adds the toolbox root, `subroutines/`, and `bundled_dependents/`. Do not
`addpath(genpath(...))` the whole repository: stale copies in tooling or
artifact folders can shadow the real files.

## A first run

This runs the single-session ERN tutorial dataset, the same one
[Chapter 10](manual/10_tutorial-single-session.md) walks through the GUI.

```matlab
% Locate the toolbox root from a file inside it rather than hardcoding a path.
psyratroot = fileparts(which('psyrat_run'));
datafile   = fullfile(psyratroot,'test_data','manual_ern_singlesession.csv');

% The output directory must already exist, and CmdStan rejects whitespace
% anywhere in the output path or filename.
outdir = fullfile(tempdir,'psyrat_demo');
if ~exist(outdir,'dir'); mkdir(outdir); end

psyrat_data = psyrat_run( ...
    'file',     datafile, ...
    'idcol',    'id', ...        % the default; shown so the mechanism is visible
    'meascol',  'meas', ...      % also the default; most real files need both
    'eventcol', 'event', ...
    'groupcol', 'group', ...           % chapter 10 keeps the two groups separate
    'whichevents', {'inc_err','inc_cor'}, ... % and processes these two events
    'savepath', outdir, ...
    'savename', 'ern_demo.psyrat', ...
    'seed',     12345);          % fix the seed, and report it
```

Estimation stops at the variance components. Two further headless calls turn
those into the reliability tables the GUI viewer shows: `psyrat_relsummary`
runs the D-study, then `psyrat_report` assembles and optionally exports the
tables. Both steps, the `analysis` dispatch key each design requires, and the
families that skip `psyrat_relsummary` entirely are covered in
[Chapter 14](manual/14_scripting.md).

The result also keeps the text of each Stan program of the design, in `psyrat_data.rel.stan_in`. After
a CmdStan run this field is the record of the model that was fitted, because CmdStan's own files are
deleted after the save (unless `PSYRAT_KEEP_CMDSTAN_FILES` is set). A run with a native engine stores
the same text without fitting it.

## Where to read next

- [Chapter 14, Scripting with `psyrat_run`](manual/14_scripting.md) covers the
  two-step reporting chain, the `analysis` dispatch table, headless behavior and
  batch loops, replaying a run from its `*_runconfig.json` sidecar, engine
  choice, and a full option reference for both `psyrat_run` and `psyrat_report`.
- [Appendix D, Command-line cookbook](manual/appendix-d_command-line.md) has a
  short script for the other tutorial designs (test-retest, difference scores,
  data splits) and for subject-level and dynamic reliability, and a map of the
  structures the calls return.
- The [function reference](reference/index.md) has one entry for each function
  meant to be called from the command line, with its inputs and outputs.
- [Chapter 15, Advanced designs](manual/15_advanced-designs.md) covers the gamma
  family, dynamic reliability, and setting priors.
- [Priors and sensitivity](priors_and_sensitivity.md) documents the default
  priors, which are not all on one scale. The Gaussian-family defaults are
  weakly informative on the ERP microvolt scale and are not scale-free, so data
  on another scale needs values matched to it. The gamma-family defaults instead
  live on log scales and take the centers for the mean score and the residual SD
  from the scores of each event.
- `help psyrat_run` is the authoritative option list.
