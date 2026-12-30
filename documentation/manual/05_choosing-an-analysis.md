# 5. Choosing an analysis

PsyRAT never asks you to name an analysis. You describe your data (which column
holds the participant, which holds the score, and which optional columns hold
groups, events, occasions, dimensions, or split sizes), you set a few
preferences, and you click Analyze. The toolbox reads that description and
routes the run to one of 29 numbered analyses. [Chapter 16](16_analysis-reference.md)
holds one reference card for each of them.

This chapter is about the description rather than the click sequence. Six
choices decide the routing, and every one of them is a question you would
answer in a methods section anyway. [Chapter 6](06_preparing-data.md) covers the
file format those choices assume, and [Chapter 7](07_processing.md) walks the
screens they live on.

![The Specify Inputs screen. Three of the six design axes (facets, moderation, and splits) are set by popups here, and so is the Residual correlation choice once residual coupling is switched on; score type, error level, and the residual-covariance switch live behind the Preferences button.](images/input_main.png)

## 5.1 The six design axes

### Facets: one occasion, or two

A facet is a source of measurement error you deliberately sampled. Every PsyRAT
analysis treats trials as a facet. The Occasion ID popup on Specify Inputs
decides whether there is a second one. Leave it on `(none)` and you get a one-facet
design (persons crossed with trials), which is the internal-consistency case:
all the data come from one session, and the question is how well a
participant's score generalizes over the trials that produced it. Select an
occasion column and you get a two-facet crossed design (persons by trials by
occasions), which adds the question of how well the score generalizes over
occasions. The second facet is expensive in a specific way. Occasion-level
variance components are estimated from as many levels as you have occasions,
which is usually two, so the intervals on those components stay wide no matter
how many trials or participants you collected.

### Score type: single, difference, or difference of differences

Set this with Estimate internal consistency of difference scores, in
Preferences. No treats the measurement column as the score, one row per trial.
Yes: 2-event difference fits both conditions in one model and reports the
reliability of their difference (error minus correct, incongruent minus
congruent, and so on), which requires exactly two event types in the data.
Yes: 4-event DoD reports the reliability of a difference of differences (DoD),
the contrast (ERP_1 - ERP_2) - (ERP_3 - ERP_4), which requires exactly four
event types. The four-event option also requires you to say which event plays
which role: click DoD Contrast... on Specify Inputs and assign the roles on
the Configure DoD Contrast screen before Analyze will run. Difference-score
reliability is not computed by combining two separately estimated
coefficients after the fact. The constituent
scores are modeled together so that their covariance enters the universe-score
variance, which is the whole reason a difference can be far less reliable than
either score it is built from.

### Error level: one error variance, or one per participant

Estimate subject-specific error variances, in Preferences, decides whether the
residual is a single population quantity or a separate quantity for each
participant. No gives the group-level estimand: one dependability coefficient
describing the sample, which is what most published generalizability-theory
work reports. Yes fits a location-scale model in which each participant carries their own
residual standard deviation, so the output is a coefficient per participant
alongside the group summary. Use it when the question is who is measured well
rather than how well the measure performs, and expect a longer fit: the model
adds one scale parameter per participant, and per-participant scale is harder to
identify than a pooled one.

### Moderation: static, or reliability as a function of a dimension

The Dimension 1 (dynamic) popup turns on dynamic reliability, the
conditional-reliability model of Rast and Clayson (in press). Selecting a
continuous, between-person column (one value per participant, such as a
questionnaire total) models both the mean and the residual scale as functions
of that standardized dimension, so the reported coefficient becomes a curve rather
than a number: reliability at low, average, and high values of the dimension.
Dimension 2 (dynamic) adds a second predictor and its interaction with the
first. This is the axis to reach for when you suspect the measure works better
in one part of the sample than another, which is a common worry when a
clinical range and a comparison range are pooled in one dataset. Leave both
popups on `(none)` for a static analysis, which is the default.

### Residual coupling: independent, shared, or per-participant

When the two events of a difference score are recorded on the same trial
(ipsilateral and contralateral windows, or two electrodes scored from one
epoch), their residuals are not independent, and pretending otherwise distorts
the difference-score error variance. Estimate residual covariance for
co-occurring events, in Preferences, turns that covariance on. No fixes it to
zero, which is right when the two conditions come from separate trials. Yes
estimates it. For dynamic subject-level designs a third choice opens up: the
Residual correlation popup on Specify Inputs keeps Population (shared), one
correlation for the sample, as its default and adds Per-subject, a separate
correlation for each participant. That popup is grayed out until Yes: 2-event
difference, subject-specific error variances, and residual covariance are all
switched on, and it takes effect only when a Dimension 1 (dynamic) column is
also selected (the static subject-level concurrent design, analysis 8,
estimates a per-participant correlation of its own under the Gaussian family,
whatever the popup says). The four-event contrast never takes a residual
covariance in any configuration; all six of its pairwise residual covariances
are fixed at zero by the estimand it reports.

### Splits: single trials, parallel splits, or nonparallel splits

The toolbox normally expects one row per single trial. If your rows are split
means instead (odd trials against even trials, or four random subsets of the
trials), select the column holding the number of items averaged into each split
in the Items per split (n_i) popup, and declare the splits with Split type.
Parallel (equal n_i) says every split holds the same number of items. That case
reuses the ordinary one-facet and test-retest machinery unchanged, with the
split mean as the score and the number of splits in place of the trial count,
so the output looks exactly like a single-trial run with the word trial
replaced by split. Nonparallel (unequal n_i) fits the weighted observed-design
model instead, and it is identified only by variation in n_i across splits.
Equal counts under that setting are rejected before the run starts. Nonparallel
splits report the design you actually observed by default, with no projection
over item counts and no trial-count cutoff, because split means have already
lost the item-level partition such a projection would need; the Splits n' box
on their viewer can still report the coefficients at another number of splits
([Chapter 13](13_tutorial-splits.md)).

## 5.2 Two more choices, crossed with all six

![The Specify Processing Preferences screen, reached from the Preferences button. Score type, error level, residual coupling, and the likelihood family are all set here.](images/prefs_processing.png)

The observation likelihood is set by Observation likelihood family in
Preferences. Gaussian is the default and suits ERP amplitudes, negative values
included. Gamma fits a scaled chi-square (Gamma with a log link) and
suits strictly positive, right-skewed scores such as single-trial
time-frequency power; non-positive values are rejected under it. The gamma
family covers most, not all, of the design grid, and it always runs on CmdStan.
Gamma scale parameterization decides what the dispersion submodel is built on,
and Automatic (recommended) picks correctly for the design you asked for, with
one exception: gamma analysis 21 runs only when Location-scale (absolute
residual SD) is chosen, and a run left on Automatic stops with a message that
names this control. The
other two options, log-nu and location-scale (Section 15.4 of
[Chapter 15](15_advanced-designs.md) names and explains them), select
different estimands rather than two views of one fit, so leave the popup on
Automatic (recommended) unless you have a reason to do otherwise and are
willing to say which one you used.

The Estimation engine popup on Specify Inputs picks how the model is fit.
Automatic (recommended) uses CmdStan whenever it is installed, which is the
configuration everything in this manual assumes. The popup is reachable only
once CmdStan is found, because `psyrat_start` stops at its dependency check
without it ([Chapter 18](18_troubleshooting.md)). A script behaves
differently. If `psyrat_run` finds no CmdStan 2.40.0, even when another version
is installed, and its `engine` option is at the automatic default, it falls back
to the first native MATLAB engine that implements your design. It prefers native
HMC (Hamiltonian Monte Carlo, a genuine Bayesian fit, though not bit-identical to
CmdStan) over native fitlme (restricted maximum likelihood, REML, with
approximate intervals that are not credible intervals). It stops instead if
`STAN_HOME` or a similar variable names a CmdStan that PsyRAT cannot use, if the
CmdStan 2.40.0 that it finds is incomplete, or if it finds several
([Section 14.5](14_scripting.md#145-choosing-an-engine-when-scripting)).
Which native engine is
legal depends on the design, not on your preference. Among the native engines,
the plain one-facet designs and the nonparallel splits run only on fitlme; the
other location-scale and multivariate designs run only on HMC; plain
test-retest is the one design both can fit; and the subject-level test-retest
and subject-level dynamic designs (analyses 25, 26, and 27) and the
person-specific dynamic difference of differences (28 and 29) have no native
implementation at all. Every card in [Chapter 16](16_analysis-reference.md)
names its engines, and [Chapter 3](03_installation.md) covers what each one
needs installed. One dependency is worth knowing before you plan a gamma run:
the concurrent gamma difference designs (two-event difference scores with
Estimate residual covariance for co-occurring events set to Yes) need the
Statistics and Machine Learning Toolbox even on the CmdStan path, and without
it the run is refused before anything is compiled.

## 5.3 Working through it

Answer the questions in this order and you land on a card. The first
question is the one people skip, so it is first.

- **Are your rows split means rather than single trials?**
  - Yes, and every split holds the same number of items. Declare Parallel; the
    run reuses the machinery of analyses 1 to 5 with trial relabeled as split
    and has no number of its own (see the parallel splits card in
    [Section 16.7](16_analysis-reference.md)).
  - Yes, and the counts differ. Declare Nonparallel: analysis 23 with one
    occasion, analysis 24 with an occasion column.
  - No. Continue.
- **Do you want reliability reported as a function of a continuous participant
  characteristic?**
  - No. Take the static branch below.
  - Yes. Select a column in Dimension 1 (dynamic) and take the dynamic branch.

### Static branch

- **A single score.**
  - One occasion, one error variance for the sample: analysis 1, or analyses
    2, 3, and 4 once a group column, an event column, or both are selected,
    respectively.
  - One occasion, an error variance per participant: analysis 6.
  - Two occasions, one error variance for the sample: analysis 5.
  - Two occasions, an error variance per participant: analysis 25.
- **A two-event difference score.**
  - One occasion, group level: analysis 7 (the same number with residual
    covariance switched on).
  - One occasion, per participant: analysis 8.
  - With an occasion column: analysis 10, group level only.
- **A four-event difference of differences.** Analysis 9. One occasion, group
  level, no residual covariance.

### Dynamic branch

- **A single score.** One facet: analysis 11 at the group level, 26 per
  participant. With an occasion column: analysis 14 at the group level, 27 per
  participant.
- **A two-event difference score, one facet.**
  - Group level: analysis 12, or 17 with residual covariance.
  - Per participant: analysis 13; with residual covariance, 19 for a shared
    correlation and 21 for a per-participant correlation.
- **A two-event difference score, with an occasion column.**
  - Group level: analysis 15, or 18 with residual covariance.
  - Per participant: analysis 16; with residual covariance, 20 for a shared
    correlation and 22 for a per-participant correlation.
- **A four-event difference of differences.** Analysis 28 with one occasion, 29
  with an occasion column. Both are person-specific and non-concurrent, so
  subject-specific error variances must be on and residual covariance must be
  off.

Combinations that are not in those lists are rejected before sampling starts.
Some are caught when you click Analyze, with a dialog that names the setting to
change. Others are caught by the data check, which runs after the save dialog:
the measurement then fails without a dialog that names the setting. The reason is in the
MATLAB Command Window and in the `.txt` error report, normally in the save folder. A missing
Statistics and Machine Learning Toolbox on a concurrent gamma difference design
is refused by the data check.

Every analysis in those lists can be launched with the Analyze button. Some
options have no screen control and are set only from a script: custom priors
([Chapter 15](15_advanced-designs.md)), the gamma residual-dispersion
option (`dispersion`, Section 15.5), the number of bootstrap refits of the
native fitlme engine (`bootstrap_reps`), the native HMC gradient method
(`hmc_gradient`), and the replay of a settings file (`config`), all passed as `psyrat_run` arguments. [Chapter 14](14_scripting.md) covers scripted runs in general.

You do not have to remember which analysis a set of settings produced. Every
run writes a `*_runconfig.json` sidecar next to its `.psyrat` output, recording
the seed, the sampler settings, the column mapping, and every design flag on
this page. The header of every exported table names the main ones (measure, seed, design,
engine, and priors), but only the sidecar holds the full record and allows a
replay. The sidecar is what makes a methods section reproducible, and it is what to
read first when you come back to a result six months later.

## 5.4 What is supported, and what carries a caveat

Most of the grid is supported in the plain sense: covered by the unit and
accuracy suites and, where a live recovery test exists, checked against known
variance components in a live run. The rest carries a label or, for gamma
analyses 15, 16, 21, and 29, a description of the evidence. The
Restricted arm says so in a notice you acknowledge when you press Analyze,
before the save dialog; in the results viewer and on the figures you save from
it; and in the header of every table it exports. The Experimental arm of
analyses 7, 8, and 10 says so in the header of every table it exports but
nowhere on screen. Gamma analyses 17 (Experimental) and 18 (Development-only)
say so in that header and in the results viewer. The Tractability checked arm
says in its export header that its checks
establish tractability, not robustness. For Gamma location-scale analyses 15 and 16, the evidence depends on the
coefficient. In 400 simulated data sets with two occasions, group G for the
average of both was .02 to .03 too low on average and off by more than .10 in
16% to 21% of them. Group D was not recovered: it was off by more than .10 in
60% or 32%, depending on the planted values. The mean of participant G in
analysis 16 was within .10 in two earlier data sets. [Chapter 15](15_advanced-designs.md)
gives the tested design and the balanced group-D cross-check. Gamma analysis 29
has no single label. Its evidence is one simulated data set, and the text below
the table gives the result for each coefficient. Gamma analysis 21
runs only in the configuration its feasibility study covered in shape (one visit,
two events, one dimension, no group column), and every result says whether it
also matched that study's size, sampler settings, and priors; Section 15.5 gives the
evidence and what is decided only for a matched result.
The model availability matrix
([model_availability_matrix.md](../model_availability_matrix.md)
in the documentation folder) gives the status of each design and configuration.

| Designs | Configuration | Status |
|---|---|---|
| One-facet and test-retest reliability, subject-level error variances, non-concurrent two-event difference scores, the four-event difference of differences, reliability from splits, the dynamic family, and the person-specific dynamic difference of differences | Gaussian wherever offered. Gamma wherever offered, except for the configurations listed separately below | Supported |
| Three two-facet designs with an occasion facet: dynamic test-retest reliability (analysis 14), subject-level test-retest reliability (analysis 25), and subject-level dynamic test-retest reliability (analysis 27) | Gamma, in both parameterizations (location-scale and log-nu); the Gaussian arms stay Supported | Restricted |
| Two-event difference scores with correlated residuals (analyses 7, 8, and 10) | Gamma, with a separate dispersion parameter for each participant (`dispersion` 1, the only gamma arm analysis 8 has) | Experimental |
| Two-event difference scores with correlated residuals (analyses 7 and 10) | Gamma, one dispersion parameter per event (`dispersion` 2, the default for these two) | Tractability checked, robustness not |
| Two-facet subject-level concurrent dynamic difference (analysis 20) | Gamma, location-scale | Development-only |
| Dynamic two-event differences with an occasion facet (analysis 15 at the group level, analysis 16 per participant) | Gamma, location-scale | See the G and D recovery results in Chapter 15. |
| Subject-level concurrent dynamic difference with a per-participant residual correlation (analysis 21) | Gamma, location-scale chosen explicitly; one visit, two events, one dimension, no group column | See the scope and the feasibility evidence in Section 15.5. |
| Person-specific dynamic difference of differences with an occasion facet (analysis 29) | Gamma, location-scale | One simulated data set. For the typical person, G came out at .83 for a true .88, and D at .62 for a true .81. The order of the participants by G missed its criterion. See below this table. |
| Group difference scores with a shared residual correlation at one visit (analysis 17) | Gamma with a shared shape for each event | Experimental. Use matched positive pairs. Raw component means are unavailable. |
| Group difference scores with a shared residual correlation across visits (analysis 18) | Gamma with a shared shape for each event | Development-only. See the recovery results in Section 15.4. |
| Analysis 22 under gamma; every splits design under gamma; residual covariance on the four-event difference of differences in any family | any | Not implemented: requesting them stops with a message |

Supported does not mean that every cell has a live CmdStan recovery test of its
own. Analyses 2 to 4 apply the model of analysis 1 to each group or event and
have none of their own in either family. Four Gaussian designs have a recovery
test only for the native HMC engine: analysis 5, analysis 7 without correlated
residuals, analysis 8 with them, and analysis 9. The test of analysis 9 used to
simulate a different design from the one the model describes; the corrected test
ran once, on one simulated data set, and passed. It does not check the trial
variances. Analysis 8 without them has none. The Gaussian subject-level dynamic designs (analyses 26 and 27) share the
fits of analyses 11 and 14 and have none of their own. For gamma
analysis 7 with events that were not measured together, no recovery test checks
the group-level G and D; the tests of analysis 8 check parts of the same model.
The gamma arm of analysis 19 is checked only by a replay of an external
reference fit, and the splits designs (analyses 23 and 24) have no independent
check of their formulas beyond the regression suite.

Gamma analysis 29 has no single label. Its evidence is thin and differs by
coefficient. The recovery test uses one simulated data set with 45 participants,
two occasions, and 10 to 15 trials per event and occasion. It first scored the
data at these trial counts. The true G of the typical person at the mean of the
dimension (one point of the plotted curve) was .803, and an estimate within .06
of it counted as a pass. On one computer the estimate was .743, which just
passed. On another, with other software versions, it was .740, which just
missed. The 95% intervals ran from about .22 to .89.

The test now scores the same data for 13 trials and four occasions per event,
where the true G is .876, and it runs only when asked. In its one run for this
version the estimate was .826 (95% interval .42 to .93), which is within .06.
The test also asks for a rank correlation of at least .5 between the true and
the estimated G of the participants, and there it missed (.45). The fit was 95%
certain of the order in only about 90 of the 990 pairs of participants. In a
data set like this one, do not rank participants by their G or D. The test does
not score D. In the same fit D came out at .62 for a true .81 (95% interval .10
to .87), and the order of the participants by D was not recovered. Two occasions
say little about D ([Appendix E](appendix-e_two-occasion-dependability.md)), and
PsyRAT shows a caution about that beside D. No window, figure, or export gives
the results of this test, so state them when you report gamma analysis 29.
Whether the test passes or misses, one simulated data set cannot show how well
an analysis recovers reliability in general.

Restricted means one specific thing, and it is not a convergence label. With
few occasion levels (three or four in each reviewed capture of these designs),
the population variance components and the pooled residual are not recovered at
level. The ratios below compare the average of the posterior draws with the
planted value on the variance scale.

In the five re-evaluated scope captures (a capture is a saved simulated fit
reviewed for these designs), the occasion component came out 2.4 to
12.1 times its planted value, the highest-order remainder 2.2 to 7.2 times, and
the pooled residual 1.1 to 1.9 times, and for some components the whole 95%
interval sat above the truth. The retained analysis-27 location-scale capture,
reviewed beside them as a control, read 1.42, 1.66, and 1.02 for the same three
components; that is not a new pass. Two further fits of analysis 27 on fresh
simulated data put the occasion component at 60.1 and 2.45 times, the
highest-order remainder at 31.6 and 3.35 times, and the pooled residual at 1.83
and 2.95 times. The five scope captures, the retained control, and the first of
those two fits converged; the second did not by the toolbox's own criterion (an
R-hat of 1.14 and an effective sample size of 12). That sampling problem is
recorded alongside the finding, but it is not the reason for the Restricted
label.

The pattern is consistent with a property of the summary under this design:
the raw-scale components are exponentials of squared log-scale standard
deviations, and with only a few occasion levels those posteriors are strongly
right-skewed, so a few extreme draws dominate the averages of the draws. The
coefficients are means of bounded per-draw ratios and are far less affected.

With the half-t priors of these standard deviations, the posterior means of the
variances, and of the standard deviations and SEMs formed from them, are infinite,
whatever the data and the number of occasions. PsyRAT therefore withholds them:
windows and files show `Withheld` in their place and keep the credible intervals
that they have. The average of a finite number of draws is always finite. With few
occasions it depends on a few extreme draws and differs from seed to seed. With many
occasions it can look stable, but it still does not estimate a finite mean. The
parameters on the log scale, the residual standard deviation at the average of the
dimensions (sigma(0), location-scale) and nu(0) (log-nu) have finite posterior means
and keep them. sigma(0) leaves out the highest-order remainder, so its square is not the
withheld residual variance. The tables of analysis 25 do not list its occasion, trial and
interaction components, and a participant's error variance there has no interval.

Among the three Restricted analyses, the generalizability (G) and
dependability (D) coefficients came out within about .03 and .06 of the truth,
respectively, in the four reviewed captures of analyses 14 and 25. That is no bound.
Each of the four is one simulated data set with four occasions, and D across occasions
depends on how much those few occasions happen to differ. A calculation with the same
planted values, in which every variance except that of the occasions is known, puts the
estimate of D more than .06 from the truth in 33% to 63% of data sets, and more than .10
from it in 12% to 42%. The simulated scores averaged near 5.5. The prior center follows
the scores, so scores in another unit give the same G and D
([Section 15.6](15_advanced-designs.md#156-priors-and-what-they-assume-about-your-scale)).
For analysis 27, both G and D were
biased downward in the converged fits. Each
offset below is the median, across participants, of the signed error of a
participant's posterior-mean coefficient (its posterior mean minus the planted
value). G was about .05 low under
location-scale at four occasions and .10 low under log-nu at three. D was .13
low in the converged fresh fit, where all 40 participants fell below the truth,
.10 low under log-nu, and .02 low in the retained capture; the second fresh fit
put D .08 high, but that fit did not converge. These offsets describe
particular datasets and are not bounds. The ordering of participants is kept
(r of at least .86). With two occasions, D across occasions came out about .14
too low in 100 simulated data sets for analysis 27, all of them with divergent
transitions. G was recovered in these data sets.

Wherever the toolbox's summaries were compared with an independent
enumeration, they agreed to 2e-12 or better, which shows that the
equations are implemented consistently, not that the components are
recovered, calibrated, identifiable, or adequately sampled. Report the
coefficients of the Restricted analyses with this caveat. Reading the intervals of the
components does not remedy the weak evidence. The notice you see at Analyze, the note in the
viewer and on the figures you save from it, and the export header all carry the
same finding, and
[Chapter 16](16_analysis-reference.md) marks the three analyses. The one-facet gamma dynamic designs (analyses 11 and 26) were
checked the same way and do not show the pattern, so they stay Supported. Their log-scale
standard deviations have the same kind of prior, so strictly the posterior means of their
variances are infinite too, as in the other gamma analyses with one session. In practice the
averages of the draws are stable there with at least 20 participants and 8 trials. With about
12 participants who differ strongly they can be far too high, so report the intervals
([details](../priors_and_sensitivity.md#quartic-tail)).

For analyses 7, 8, and 10, Experimental means one specific thing. Convergence
for those fits has not been established for data in general. An earlier program for these designs used a
wrong slope, and a subject-level fit with it reached an R-hat of about 2.5. With the
corrected program, all 240 fits of analysis 8 to simulated data with 60 participants
and 40 pairs of trials passed the convergence check. Other sample sizes have been
checked much less. Treat any estimate
from that configuration as unverified until you have read its own convergence
verdict, divergent-transition count, and per-parameter diagnostics. Analysis 8
has no alternative under gamma, because a per-participant coefficient needs a
per-participant dispersion parameter. Gamma analysis 17 is Experimental too. Its G
and D were checked only with one moderator, for 36 people with 16 or 32 pairs of
trials and for 72 people with 16 ([Chapter 16](16_analysis-reference.md)).

Tractability checked, robustness not, is the label on the alternative.
Analyses 7 and 10 default instead to one dispersion parameter per event, shared
by all participants (`dispersion` 2). For analysis 7 it converged cleanly on one
simulated
dataset at one choice of sampler settings. For analysis 10 the present program
had divergent transitions in none of 200 simulated data sets with 32 participants,
12 trials and three occasions (2,000 saved draws in each of four chains; the default
is 5,000). An earlier one had them in every fit that was checked. That is a statement
about tractability, not about robustness, and its own disclosure text says so.

Development-only is stronger. The two-facet configuration of analysis 20 under
gamma does not recover D with two occasions. In nine simulated data sets with 80
people and 40 pairs of trials per occasion, fitted with the default priors, every fit
had divergent transitions, and D for individual participants came out .24 to .45 too
low (median across participants, for a score from 30 pairs in each of the two
occasions). In one data set with four occasions, G and D were close to the truth. No
completed external reference fit exists. Do not report from it; the results window, the
figure, and every export say so. Analysis 18 under gamma has the same label because its automatic refit after
a failed convergence check has not been verified. [Section 15.4](15_advanced-designs.md)
shows how well its G and D were recovered.

Two more disclosures belong with these. Analyses 19 and 20 under the gamma
family are fitted by a modular cut workflow: the margins are fitted first
without the residual coupling, and the coupling is estimated afterward. The
result is a cut posterior rather than a full Bayesian one, and the exported
provenance says so. Analyses 28 and 29 are explicitly not cut posteriors, since
they have no dependence module to cut.

None of the Restricted, Experimental, Tractability checked, or
Development-only labels applies to a Gaussian arm. If you are analyzing ERP
amplitudes with the default family, those design labels do not apply to your run.
One Gaussian design has a limit of its own. In the four-event difference of
differences (analysis 9), dependability is withheld at unequal trial counts, and
the heatmaps and the residual variances are withheld at any counts
([Section 9.4](09_viewing-results.md#94-difference-of-differences-results)).
For both Gaussian and Gamma Bayesian fits, two observed occasions can leave D
sensitive to its occasion prior when occasions are random. See
[Appendix E](appendix-e_two-occasion-dependability.md).

## 5.5 Why the version carries -beta

The label is about the interface, not about the arithmetic. The public
argument names, the shape of the exported tables, and the layout of the saved
result are still moving between releases, so a script written against this
version may need edits against the next one. It is not a statement that the
estimates are provisional, and the design maturity table above is per-design
for exactly that reason.

There is a second, narrower reason. The concurrent gamma difference designs
with a per-participant dispersion parameter (analyses 7, 8, and 10 with
`dispersion` 1) ship with their convergence unvalidated in this repository. Shipping them at all is a judgment call I made in favor of
letting people run them with the caveat attached rather than withholding them
until the sampler problem is solved. The suffix is part of that bargain: it
says the toolbox is usable and honest about which corner of it is not yet
settled.
