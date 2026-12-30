# PsyRAT Function Reference

This reference lists the PsyRAT functions meant to be called from the MATLAB
command line or from a script. Each entry gives a short description, the call,
the arguments, and what comes back. It is the companion to the
[user manual](../manual/index.md), which explains the analyses and walks
through them; this document only says how each function is called.

## Contents

1. [Running an analysis](01_running-an-analysis.md)
2. [Formula functions](02_formula-functions.md)
3. [Summaries, data, and checks](03_summaries-data-checks.md)
4. [Viewers and figures](04_viewers-figures.md)
5. [Installation and version](05_installation-version.md)

## What is covered

The reference covers the functions that the manual or the README directs users
to, the summary, loading, and checking functions that a script can call
directly, and the viewers and figure functions that can be started from the
command line. Most analyses need only three entries of
[Running an analysis](01_running-an-analysis.md): `psyrat_run`,
`psyrat_relsummary`, and `psyrat_report`.

Internal helpers are left out. They are called by the functions listed here
and are not meant to be called directly, and their inputs can change between
versions without notice. The test-suite runners at the top of the toolbox
folder are described in the validation and testing note that ships with the
toolbox, and the functions behind the import and scoring screens are reached
through those screens ([Chapter 8](../manual/08_import-score.md) of the
manual).

## How to read an entry

Every entry has the same parts.

- Description: what the function does, in a sentence or two.
- Usage: the call. The first line shows the outputs and the inputs in the
  order the function takes them. Later lines, when present, show a common
  form of the call.
- Arguments: one row per input, with whether it is required or what it
  defaults to.
- Value: what the function returns.
- Details: present only when a call has a trap.
- See also: related entries.

Most PsyRAT functions take their inputs as name-value pairs: the name of the
option in quotes, followed by its value, in any order.

```matlab
[ll, pt, ul] = psyrat_rel_sing('gcoeff', 1, 'metric', 'global', ...
    'bp', 0.50, 'wp', 1.00, 'obs', 20, 'CI', 0.95);
```

A few functions take one or two positional inputs first, and those come before
any name-value pair. The Usage line shows which.

## Conventions shared by the functions

Dependability and generalizability are separate coefficients, and the
functions keep them separate. Wherever an argument named `gcoeff` appears, 1
selects dependability (absolute error, which includes the main effect of
trials and, in test-retest designs, of occasions) and 2 selects
generalizability (relative error, which excludes those main effects). In a
test-retest design the coefficient of equivalence leaves out the occasion effect
and the coefficient of stability leaves out the trial effect.
[Chapter 4](../manual/04_gtheory.md) of the manual defines both.

The one-facet and test-retest formula functions take standard deviations and
square them internally. Pass the standard deviation draws as they are stored
in a result, not variances. The two difference-score functions are the
exception: they take the variance and covariance draws and the log residual
SDs that the difference-score models store, as their entries describe.

Functions that summarize draws return a lower interval limit, a point estimate,
and an upper interval limit, named `ll`, `pt`, and `ul`, either as three
outputs or as fields of one structure. The point estimate is the mean of the
draws, with two exceptions. For gamma analysis 21 it is the median. For a
native fitlme result, `psyrat_relsummary` and `psyrat_splits_summary` take G,
D, and the ICC from the original fit when the result stores a valid one. The
limits are the quantiles that bound the central interval of the width given by
`CI`, except that the limits of the absolute SEM of a native fitlme result of
analysis 24 can come from a generalized pivotal interval. The draws are
posterior draws for the CmdStan and native HMC engines and bootstrap resamples
for the native fitlme engine. Where PsyRAT withholds only the average, the
point estimate is `NaN` and the limits are still given.

`help` followed by a function name prints that function's own notes at the
MATLAB prompt. Where this reference and the function's help text disagree
about how a function behaves, the function's behavior is what counts; please
report the disagreement.
