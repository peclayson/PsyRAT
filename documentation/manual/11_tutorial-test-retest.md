# 11. Tutorial 2: Test-retest reliability

Can a score be consistent within one session and still change across days?
In this simulated flanker task the same people complete the task twice.
You will tell PsyRAT which rows belong to each session, choose the score
you want to generalize, and read the diagnostics before interpreting a plot.

**Use this chapter to learn the workflow.** The archived fit in Section 11.10
had divergent transitions. Its numbers are historical. Do not use them as
targets, participant selection rules or minimum trial counts. Agreement between
the GUI and a script has not been established for this tutorial.

Use `test_data/manual_ern_testretest.csv`. For the common steps, see
[Chapter 10](10_tutorial-single-session.md). [Chapter 7](07_processing.md)
covers processing and [Chapter 9](09_viewing-results.md) explains the viewer.

## 11.1 The dataset

Thirty participants (IDs 201 to 230) completed the task at two occasions, `t1`
and `t2`. Two events, `err` and `cor`. There is no group column. Trial counts are
balanced by design: every participant contributed exactly 24 error and 40
correct trials at each occasion. The unequal-counts lesson belongs to Tutorial 1;
this file needs a common trial index so that the occasion, trial, and interaction
components are all identifiable.

The columns are `id`, `time`, `event`, `meas`. The file is simulated, and the
generator (`tests/helpers/psyrat_make_manual_testretest.m`) documents every
component.

## 11.2 Which observations should the score generalize to?

Imagine repeating the measurement. Which parts of the design could change?
A person can have a stable average and a particularly good day. Whether that
day belongs in the score or in the error term depends on the question.

| Question | Choose | What varies across repetitions |
|---|---|---|
| Would other trials on the same day give a similar score? | Equivalence (CE) | Trials |
| Would the same trials on another day give a similar score? | Stability (CS) | Occasions |
| Would the score generalize to new trials on another day? | Equivalence + Stability (CES) | Trials and occasions |

The simulation crosses persons, trials and occasions. Its seven components
are person, occasion, trial, the three pairwise interactions and a residual
that includes their three-way interaction. For CE, a person's deviation on
that day is part of the score. For CS it is a source of error. For CES only
the person component remains in the numerator. See Rocha et al. (2026, Table 3).

**Try a design check before fitting.** Imagine doubling the number of trials
on each of the same two days. Trial noise can average down. You still have
only two observations of the occasion facet. Increasing the trial count
alone cannot tell you how much scores will vary across new days.

## 11.3 What changes on the input screen

Load `manual_ern_testretest.csv` through Process New Data as before. Auto-detect
finds the occasion column this time, because the header is `time`.

Check the column assignments on Specify Inputs before you proceed.

| Control | Value |
|---|---|
| Participant ID: | `id` |
| Measurement: | `meas` |
| Group ID: | `(none)` |
| Event Type: | `event` |
| Occasion ID: | `time` |
| Items per split (n_i): | `(none)` |

Occasion ID is the control that turns a one-facet analysis into a two-facet one.
Selecting a column there is the entire difference at the input stage. Leave Group
ID on `(none)`, since this file has no group column, and leave Select Events
alone: both events are wanted.

## 11.4 Check the settings and read the diagnostics

The next time you open the Preferences screen with an Occasion ID column
assigned, PsyRAT checks the iteration settings and may raise a non-modal
dialog titled Recommended Iteration Increase:

> Test-retest workflows usually require at least 10,000 iterations.
> You currently selected fewer iterations, which may prevent convergence.
> How to fix: increase Warmup iterations and/or Sampling iterations on this screen.

The advisory concerns the sum of warmup and sampling iterations. A total
of 10,000 does not trigger the advisory. A run can still have serious
sampling problems even if the advisory never appears.

In Preferences, check Number of Chains, Random seed, Warmup iterations
and Sampling iterations. The example in [Appendix D](appendix-d_command-line.md)
uses 10,000 warmup and 10,000 sampling iterations per chain. Record your
actual settings. Click Save, then Analyze, and choose a new output path
without spaces.

Read the Command Window and preserve the diagnostic messages. Record the
engine, any retries and the divergence counts for each event when available.
Distinguish a count of zero from an unavailable diagnostic. Read the
early-workflow R-hat and ESS check separately from final-inference readiness.
A near-one R-hat cannot clear a divergence warning. If the sampler reports
divergences or another diagnostic fails, pause interpretation. Keep the
original results and follow [Chapter 18](18_troubleshooting.md). You can
still learn where the viewer puts the controls without relying on the fit.

Trace plots are not rendered for test-retest analyses. If you set View trace
plots prior to saving Stan output to Yes, the Command Window prints "Viewing
trace plots for trt analyses is not currently supported" and the run continues.
That message is informational, not an error.

## 11.5 The test-retest viewer

Read any Estimation diagnostics notice before acknowledging it. Closing
the notice leaves the diagnostic status unchanged.

Use the historical screenshot below to locate the controls. Read the
settings and warnings on your own screen.

![Historical Tutorial 2 viewer. Locate the coefficient and occasion controls here. Use the settings and warnings shown by your installed version.](images/viewer_trt.png)

1. In **Type of Reliability Coefficient**, choose **Equivalence** for
   the first question in Section 11.2.
2. In **G-Theory Coefficient**, choose **Dependability** for absolute
   agreement. Generalizability describes relative standing.
3. In **Test-Retest Occasion Score**, select **Single-occasion** to describe
   a score used on one day. Select **Multi-occasion composite** and specify
   the number of occasions only if you plan to average across that many
   occasions. The coefficient and standard error of measurement (SEM) refer
   to the chosen score. A projection adds no observations to the fit.
4. Use **Reliability Cutoff** of .70 for the CE example. Select the trials
   plot, trial cutoffs, overall summary and sources of variance. Click
   **Generate Figures/Tables**.

## 11.6 Read one event at a time

Find the panel labeled `err`. Follow the number of observations along the
horizontal axis and read dependability on the vertical axis. Compare the
trial-cutoff table with the overall summary. The first describes a threshold
crossing. The second describes the score at the trial count used for the
summary. They can answer different questions even on the same panel.

Repeat for `cor`. Check the trial counts actually available for each event.
A crossing beyond those counts is an extrapolation. A cutoff of `-1` means
the search did not find a crossing. Read the accompanying message and do
not use that entry as a trial count. Check the inclusion and exclusion
counts in your own results.

To examine relative standing, change **G-Theory Coefficient** to
**Generalizability** and generate the tables again. Save each selection
separately. Record the event, coefficient, occasion score and settings with
the output so that you can tell which question each table answers.

## 11.7 Change the question while keeping the fit

Return **G-Theory Coefficient** to **Dependability**. Keep the score at one
occasion. Choose **Stability**, enter .50 for the cutoff and generate the
tables. Repeat with **Equivalence + Stability**. Here .70 and .50 illustrate
how the control works. Decide what level of reliability your study needs
before looking at its results.

Compare CS with CES at the same trial count. Which additional source of
variation enters the error term when you allow the trials to change too?
Read the interval as well as the point estimate. A small shift in a curve
near a threshold can move its first crossing by several trials. Keep the
two-occasion prior-sensitivity warning with these results. See
[Appendix E](appendix-e_two-occasion-dependability.md).

## 11.8 Inspect the components

Open **Sources of Variance**. The between-person standard deviation
describes differences among participants. The within-person column shows
the residual. Use **View All Standard Deviations** to locate all seven
components by column name. Compare **Between Session** with **Person x
Session**. The first describes a shift common to participants and the
second describes how individual shifts differ. The component window shows
point estimates. It cannot establish how precisely each component is known.

## 11.9 Record your analysis

Start with the score you intend to use. State the event, the number of
observed occasions, the interval between them if known, the projected
occasion count and the trial count used for the summary. Name CE, CS or
CES and whether you chose D or G. Report the estimate and interval only
when the diagnostics support interpretation. Describe exclusions, warnings
and unresolved problems using the actual output. Keep the settings,
software versions and saved result together. See the test-retest template in
[Chapter 17](17_reporting.md).

For a scripted example see [Appendix D](appendix-d_command-line.md).
Continue to [Chapter 12](12_tutorial-difference-scores.md) for differences
between conditions or [Chapter 13](13_tutorial-splits.md) for split means.

## 11.10 Historical record of the September 2026 fit

**Archive only.** This record explains the old figure and tables. The
September 3 capture used MATLAB R2025b and CmdStan 2.38.0, four chains,
10,000 warmup and 10,000 sampling iterations per chain, and seed 12345.
The fit reported **909 divergent transitions** despite a maximum R-hat of
**1.00**. The diagnostic warning limits interpretation of the whole fit.
Do not compare your results against these numbers or plan a study from
the counts below.

![Historical Tutorial 2 plot from a fit with divergences. The dotted line marks the old display setting. The curves give no trial-count guidance.](images/fig_rel_vs_trials_trt.png)

**Historical summaries from the flagged fit.** The CE summary included
30 participants and excluded 0. The counts in the last column describe
where the old mean curves first reached their display thresholds.

| Historical D | Event | Mean trials | Overall D | Archived crossing |
|---|---|---|---|---|
| CE at .70 | err | 24 | .91 | 6 |
| CE at .70 | cor | 40 | .93 | 8 |
| CS at .50 | err | 24 | .56 | 9 |
| CS at .50 | cor | 40 | .51 | 29 |
| CES at .50 | err | 24 | .55 | 11 |
| CES at .50 | cor | 40 | .51 | 32 |

### Historical equivalence table from the flagged fit

D at the old crossing and its 95% interval describe a different trial count from
the overall G column. Standard deviations and SEM are in microvolts.

| Event | Archived D at crossing | Overall G | Between | Within | SEM (D) | ICC (D) |
|---|---|---|---|---|---|---|
| err | .72 [.62, .82] | .91 | 3.47 | 5.42 | 1.20 | .30 |
| cor | .73 [.63, .82] | .93 | 2.61 | 5.05 | 0.83 | .25 |

**Historical component estimates from the flagged fit** (standard
deviations in microvolts). These are fitted values from the archive.
They provide no evidence of recovery or convergence.

| Archived component | err | cor |
|---|---|---|
| Between Person | 3.47 | 2.61 |
| Between Session | 2.58 | 2.16 |
| Between Trial | 1.25 | 1.12 |
| Person x Session | 1.70 | 1.56 |
| Person x Trial | 1.73 | 0.75 |
| Session x Trial | 0.28 | 0.22 |
| Within Person (Error) | 5.42 | 5.05 |
