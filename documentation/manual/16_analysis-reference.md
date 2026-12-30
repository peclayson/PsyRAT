# 16. Analysis reference

The chapter has one card per routed analysis, plus a card for parallel
splits, which reuse other analyses and so have no number of their own. Use
[Chapter 5](05_choosing-an-analysis.md) to find the number; use this chapter to
check what it needs, what fits it, and where the results open.

Every card follows the same shape. Status is the maturity label from
[Chapter 5](05_choosing-an-analysis.md). Use when states the question the
design answers. Data lists the columns the design
requires and the constraints it enforces. GUI names the exact on-screen
controls that reach it, on the Specify Inputs screen and the Specify Processing
Preferences screen behind the Preferences button. Scripted lists the
`psyrat_run` name-value pairs that differ from the defaults; every call also
needs a data source, `savepath`, `savename`, and the column-mapping arguments
(`idcol` and `meascol` when your headers differ from their defaults of `id`
and `meas`, and whichever of `eventcol`, `groupcol`, `timecol`, `dim1col`,
`dim2col`, `weightcol` the design uses). Engines names which fitters
implement the design. Opens in names the results window. Notes and See carry
the caveats and the source of the formulas.

Three conventions run through every card. `ssubjrel` is the current name for
subject-level reliability, and `sserrvar` is accepted as a legacy alias.
`diffrescor` and `diffwpcov` are one setting under two names, so pass either.
The gamma family runs only on CmdStan: the Automatic engine setting is pinned
to it, and a forced Native HMC or Native fitlme selection is rejected with an
error rather than redirected.

Subject-level analyses are not collected in a section of their own. Each one
sits with the design it modifies, and its Use when line says, directly or
through the card it points to, that it reports a coefficient per participant.

## 16.1 One-facet reliability, single occasion

These are the internal-consistency designs: persons crossed with trials, all
data from one session. They are the oldest and best-covered part of the
toolbox, and the only difference among the first four is which group and
event columns you set.

### Analysis 1: One-facet reliability

**Status:** Supported.

**Use when:** All the data come from one session, there are no group or
condition splits, and you want one dependability coefficient for the sample.

**Data:** `id` and `meas`, one row per single-trial score. No group, event, or
occasion column.

**GUI:** Specify Inputs, Participant ID and Measurement set; Group ID, Event
Type, Occasion ID, Dimension 1 (dynamic), and Items per split (n_i) all left on
`(none)`. Preferences: Estimate internal consistency of difference scores set to
No, Estimate subject-specific error variances set to No.

**Scripted:** No design flags at all. The defaults (`diffest` 1, `ssubjrel` 1,
`dynrel` 1, `splits` 1, `family` `'gaussian'`) select this analysis.

**Engines:** CmdStan, or native fitlme. There is no native HMC implementation.

**Opens in:** View Results Setup, the single-session viewer.

**Notes:** This is the design the D-study machinery was built for. You get the
dependability-against-trials curve, the trial-count cutoff, and the
participant-inclusion table. Gamma is available; the location-scale
parameterization is not, because it would change the coefficients of this
design little.

**See:** Rocha et al. (2026), Table 2.

### Analysis 2: One-facet reliability by group

**Status:** Supported.

**Use when:** You have the analysis 1 design plus a grouping variable, and you
want a separate coefficient for each group.

**Data:** `id`, `meas`, and `group`. No event or occasion column.

**GUI:** As analysis 1, with Group ID set to the grouping column. Select Groups
restricts which groups are processed.

**Scripted:** Pass `groupcol`. Add `whichgroups` to restrict the levels.

**Engines:** CmdStan, or native fitlme.

**Opens in:** View Results Setup, the single-session viewer.

**Notes:** Each group is fitted as a separate stratum rather than as a fixed
effect, so the groups do not borrow strength from one another and a small group
gets wide intervals of its own. Everything else matches analysis 1.

**See:** Rocha et al. (2026), Table 2.

### Analysis 3: One-facet reliability by event

**Status:** Supported.

**Use when:** You have two or more conditions and want each one's reliability
separately, not the reliability of their difference.

**Data:** `id`, `meas`, and `event`. No group or occasion column.

**GUI:** As analysis 1, with Event Type set to the condition column. Select
Events restricts which events are processed. Leave Estimate internal
consistency of difference scores on No.

**Scripted:** Pass `eventcol`. Add `whichevents` to restrict the levels.

**Engines:** CmdStan, or native fitlme.

**Opens in:** View Results Setup, the single-session viewer.

**Notes:** Any number of events is allowed here, unlike the difference designs,
which require exactly two or exactly four. If you want the difference rather
than the constituents, you want analysis 7.

**See:** Rocha et al. (2026), Table 2.

### Analysis 4: One-facet reliability by group and event

**Status:** Supported.

**Use when:** Both a grouping variable and a condition variable are present and
you want a coefficient for each combination.

**Data:** `id`, `meas`, `group`, and `event`. No occasion column.

**GUI:** As analysis 1, with both Group ID and Event Type set.

**Scripted:** Pass both `groupcol` and `eventcol`.

**Engines:** CmdStan, or native fitlme.

**Opens in:** View Results Setup, the single-session viewer.

**Notes:** The number of strata is the product of the two level counts, so a
design with three groups and four events has twelve strata. On CmdStan the
groups are estimated inside one model per event, so that design runs four fits,
and each added stratum adds parameters and data to estimate. Trim with Select
Groups and Select Events before committing to a long run.

**See:** Rocha et al. (2026), Table 2.

### Analysis 6: Subject-level one-facet reliability

**Status:** Supported.

**Use when:** You want a dependability coefficient for each participant rather
than one for the sample, from a single session.

**Data:** `id` and `meas`; optional `group` and `event`. No occasion column.

**GUI:** As analysis 1, with Preferences, Estimate subject-specific error
variances set to Yes.

**Scripted:** `'ssubjrel', 2`.

**Engines:** CmdStan, or native HMC. There is no fitlme implementation,
because the model gives each participant their own residual standard
deviation.

**Opens in:** View Results Setup, the single-session viewer.

**Notes:** The fit is slower than analysis 1 by more than the parameter count
suggests, since per-participant scale is harder to identify than a pooled one.
Participants with few trials get wide per-person intervals, and that is the
honest answer rather than a defect. Criterion Score Outputs is not offered for
this design ([Section 9.7](09_viewing-results.md)).

**See:** Rocha et al. (2026), Table 2, applied per participant (the toolbox's
convention for the per-person read-out).

## 16.2 Test-retest reliability

Adding an occasion column crosses persons with trials and occasions. Both cards
here are static and non-difference; the difference and dynamic two-facet
designs live in later sections.

### Analysis 5: Test-retest reliability

**Status:** Supported.

**Use when:** Participants were measured on two or more occasions and you want
coefficients that generalize over occasions as well as trials.

**Data:** `id`, `meas`, and `time`; optional `group` and `event`.

**GUI:** Specify Inputs, Occasion ID set to the occasion column. Select
Occasions restricts which occasions are processed. Preferences: Estimate
internal consistency of difference scores set to No, Estimate subject-specific
error variances set to No.

**Scripted:** Pass `timecol`. Add `whichtimes` to restrict the levels.

**Engines:** CmdStan, native HMC, or native fitlme. This is the only design
both native engines implement. When CmdStan is not available, the Automatic
engine setting falls back to native HMC before native fitlme.

**Opens in:** View Results Setup, the test-retest viewer.

**Notes:** The viewer reports coefficients of equivalence, of stability, and of
equivalence and stability, and you pick which one the tables use. Occasion-level
variance components are estimated from as many levels as you have occasions, so
at two occasions they stay wide and are prior-influenced. Group and event
columns are fitted as separate strata, as in analyses 2 to 4.

**See:** Rocha et al. (2026), Table 3.

### Analysis 25: Subject-level test-retest reliability

**Status:** Supported under Gaussian; Restricted under gamma, in both
parameterizations ([Section 5.4](05_choosing-an-analysis.md)).

> RESTRICTED under gamma, in both parameterizations: with few occasion levels,
> the variance components and pooled residual are not recovered at level,
> while generalizability and dependability stayed within about
> .03 and .06 of the truth in the reviewed captures, whose scores averaged near 5.5
> ([Section 15.6](15_advanced-designs.md#156-priors-and-what-they-assume-about-your-scale)).
> That is no bound: with few occasions, dependability across occasions can be further
> off ([Section 5.4](05_choosing-an-analysis.md#54-what-is-supported-and-what-carries-a-caveat)).
> Averages of variances, standard deviations and SEMs are withheld, because their posterior
> means are infinite with any number of occasions.
> You acknowledge a notice
> when you press Analyze, the viewer and saved figures carry a note, and every
> exported table carries a Design maturity: RESTRICTED line. Gaussian runs of
> this design are Supported and carry no such line.

**Use when:** You want a per-participant coefficient from a multi-occasion
design, without difference scores and without a dimension.

**Data:** `id`, `meas`, and `time`; optional `group` and `event`.

**GUI:** As analysis 5, with Preferences, Estimate subject-specific error
variances set to Yes.

**Scripted:** Pass `timecol` and `'ssubjrel', 2`.

**Engines:** CmdStan only. No native engine implements it yet, and the toolbox
refuses a native fallback rather than fitting a different model quietly.

**Opens in:** View Results Setup, the test-retest viewer.

**Notes:** This is the direct two-facet analog of analysis 6. It inherits the
subject-level participant-inclusion contract rather than the test-retest one,
which matters if you drive the summary layer from a script. Criterion Score
Outputs is not offered for this design ([Section 9.7](09_viewing-results.md)).
Under gamma, each participant's residual includes the pooled
person-by-occasion-by-trial remainder, so per-participant coefficients can be
lower than under the earlier observation-only scheme. A saved gamma result
without the current target marker keeps that earlier scheme, and its header
says LEGACY; to convert it, see [Appendix C](appendix-c_reprocessing.md).

**See:** Rocha et al. (2026), Table 3, applied per participant (the toolbox's
convention for the per-person read-out).

## 16.3 Difference scores

Two conditions are modeled together, and the reported coefficient belongs to
their difference. The covariance between the constituents enters the
universe-score variance, which is why a difference is often much less reliable
than either score behind it.

### Analysis 7: One-facet difference-score reliability

**Status:** Supported under the Gaussian family. The non-concurrent gamma
variant is Supported. Under the gamma family with correlated residuals, the
per-participant dispersion arm (`'dispersion', 1`) is Experimental, and the
default arm with one dispersion per event (`'dispersion', 2`) is Tractability
checked, robustness not.

> EXPERIMENTAL under gamma with per-participant dispersion (`dispersion` 1):
> convergence has been checked for few sample sizes only
> ([Section 5.4](05_choosing-an-analysis.md)), and exported tables from
> that arm carry an EXPERIMENTAL line in their headers. The default
> arm (`dispersion` 2) carries a header line saying its one
> check established tractability, not robustness. Gaussian runs of this design
> are Supported and carry no such line.

**Use when:** One session, exactly two conditions, and the score of interest is
the difference between them.

**Data:** `id`, `meas`, and `event` with exactly two unique event types;
optional `group`. No occasion column. With residual
covariance, both events need the same number of trials within each participant.

**GUI:** Specify Inputs, Event Type set to the condition column, with exactly
two events selected under Select Events. Preferences: Estimate internal
consistency of difference scores set to Yes: 2-event difference. Set Estimate
residual covariance for co-occurring events to Yes when both conditions come
from the same trials (the concurrent variant).

**Scripted:** `'diffest', 2` (and `'diffrescor', 2` for the concurrent
variant). Under gamma with residual covariance on, `'dispersion', 1` selects
the experimental per-participant parameterization; the default for that variant is
`2`. The `dispersion` setting does not apply to the non-concurrent variant.

**Engines:** CmdStan, or native HMC.

**Opens in:** View Results Setup, the single-session viewer.

**Notes:** The concurrent variant keeps the same analysis number and changes
the model behind it, so a run with residual covariance on is not comparable to
one with it off. Under gamma, the concurrent variant additionally requires the
Statistics and Machine Learning Toolbox even on the CmdStan path; without it,
preflight refuses the run before anything is compiled and names the toolbox.
Criterion Score Outputs is not offered for this design
([Section 9.7](09_viewing-results.md)).
Under gamma with residual covariance on, at most 1,000 posterior draws are converted, each
with one simulation of 150 participants and 40 trials. Its error is part of the reported
interval and usually widens it.

**See:** Rocha et al. (2026), Table 6.

### Analysis 8: Subject-level one-facet difference-score reliability

**Status:** Supported under the Gaussian family. Experimental under the gamma
family with correlated residuals; the non-concurrent gamma variant is
Supported.

> EXPERIMENTAL under gamma with correlated residuals: that variant's only gamma
> arm uses per-participant dispersion, whose convergence has been checked for few
> sample sizes only ([Section 5.4](05_choosing-an-analysis.md)), and its exported
> tables carry an EXPERIMENTAL line in their headers. The non-concurrent gamma variant and Gaussian runs of this design
> are Supported and carry no such line.

**Use when:** You want each participant's own difference-score reliability from
a single session.

**Data:** `id`, `meas`, and `event` with exactly two unique event types;
optional `group`. No occasion column. With residual covariance, both events need
the same number of trials within each participant.

**GUI:** As analysis 7, with Preferences, Estimate subject-specific error
variances set to Yes.

**Scripted:** `'diffest', 2, 'ssubjrel', 2` (and `'diffrescor', 2` for the
concurrent variant).

**Engines:** CmdStan, or native HMC.

**Opens in:** View Results Setup, the single-session viewer.

**Notes:** Under the Gaussian family the concurrent variant estimates a
residual correlation for each participant, unlike analysis 7's single
population correlation; under gamma it delegates to analysis 7's population
copula and folds the per-person cross-covariance in downstream. As in analysis 7, at most
1,000 posterior draws are converted by simulation, with 1,000 simulated pairs of scores per
draw for the residual covariance. The gamma
concurrent variant also requires the Statistics and Machine Learning Toolbox
even on the CmdStan path, and preflight refuses the run before anything is
compiled without it. The concurrent gamma variant has no non-experimental
parameterization: a per-participant coefficient needs a per-participant
dispersion parameter, and a single sample-wide dispersion is a group-level
estimand. Run the concurrent variant under the Gaussian family unless you have
a specific reason not to. Save Subject Coefficients writes the per-participant
difference rows in a labeled section per group after the event rows, and
`psyrat_report` returns them as `.sscoeffs_diff`. On this design the
difference row's flag, not the event rows' flags, decides which participants
are retained and what the Save IDs lists contain
([Chapter 15](15_advanced-designs.md), [Chapter 14](14_scripting.md)).
The coefficient and ICC of the group use the error variances averaged over participants.
Criterion Score Outputs is not offered for this design
([Section 9.7](09_viewing-results.md)).

**See:** Rocha et al. (2026), Table 6.

### Analysis 10: Test-retest difference-score reliability

**Status:** Supported under the Gaussian family. The non-concurrent gamma
variant is Supported. Under the gamma family with correlated residuals, the
per-participant dispersion arm (`'dispersion', 1`) is Experimental, and the
default arm with one dispersion per event (`'dispersion', 2`) is Tractability
checked, robustness not.

> EXPERIMENTAL under gamma with per-participant dispersion (`dispersion` 1):
> convergence has been checked for few sample sizes only
> ([Section 5.4](05_choosing-an-analysis.md)), and exported tables from
> that arm carry an EXPERIMENTAL line in their headers. The default
> arm (`dispersion` 2) carries a header line saying that its
> checks establish tractability, not robustness. Gaussian runs of this design
> are Supported and carry no such line.

**Use when:** Two conditions measured on two or more occasions, and the score
of interest is the difference.

**Data:** `id`, `meas`, `time`, and `event` with exactly two unique event
types; optional `group`. With residual
covariance, both events need the same number of trials within each participant and
occasion.

**GUI:** As analysis 7, with Occasion ID also set on Specify Inputs and
Estimate subject-specific error variances left on No.

**Scripted:** Pass `timecol` with `'diffest', 2` (and `'diffrescor', 2` for the
concurrent variant; under gamma the same `'dispersion'` arms and the same
Statistics and Machine Learning Toolbox requirement as analysis 7 apply).

**Engines:** CmdStan, or native HMC.

**Opens in:** View Results Setup, the test-retest viewer.

**Notes:** Six crossed variance components are estimated for the difference,
and the facet main effects (occasions especially) are the weakly identified
ones at realistic occasion counts. Read the person and person-by-facet
components first. Criterion Score Outputs is not offered for this design
([Section 9.7](09_viewing-results.md)).
Under gamma with residual covariance on, at most 600 posterior draws are converted, each
with one simulation of 150 participants, 40 trials and 8 occasions. Its error is part of the
reported interval and usually widens it.

**Gamma.** Read [Section 15.4](15_advanced-designs.md) before you report D or G
across occasions (stability, or equivalence and stability). In simulated data with
two occasions and separate trials, D for equivalence and stability was off by more
than .10 in 44% of the data sets for a score from one occasion and in 64% for the
average of both. With three occasions and the same trials it was 44% and 52%, with
four occasions and separate trials 16% and 33%. For stability alone the shares were
50% and 68%, 49% and 53%, and 20% and 36%. D and G within one occasion
(equivalence), which the viewer shows first, were within about .03 of the truth on
average in the designs with three and four occasions. They say how well other trials
of the same occasion would repeat the score, not how well another occasion would.
With separate trials and few occasions they come out too high: by about .03 on
average with four occasions, and by .06 to .07 with two occasions and 40
participants (in smaller data sets by .04 with 24 and .10 to .11 with 12).

Events from separate trials are sampled with Adapt delta 0.99, because lower values
left divergent transitions in small data sets. Check the count all the same. With
the default settings none of 48 small simulated data sets had any (12 or 24
participants, two occasions, 8 or 12 trials per event, none missing, all simulated
from one set of variances); with 0.95 it was five. In data sets with 24 participants
it was four of 48 with missing trials and none of 24 with other variances; data sets
with 12 participants were not tried with missing trials. If your fit has any, run it once more with
Adapt delta 0.999 and Max tree depth 12: among seven data sets that still had some,
this removed them in two (one transition each), left fewer in three and did not help
in two. If some remain, give their number when you report the values. G and D
differed by at most .005 between the two runs in six of the seven.

Do not run fewer warmup iterations than the default 5,000. If participants differ in
how they respond to particular trials by much more than the noise of a single score,
a chain first counts these differences as noise, and G and D are wrong until it has
found them. In simulated data with 24 participants, 50 trials and single scores with
an SD of only 3% to 7% of their mean, this took up to 1,900 iterations with separate
trials.

The covariances between the events pair the k-th trial of one with the k-th trial of
the other, in the order of the rows, also when the events come from separate trials.
When all scores of a participant are identical or nearly identical, a dispersion of
their own makes the chains stall or diverge: leave that participant out, or, for
events from the same trials, keep the default of one dispersion per event
(`dispersion` 2).

**See:** Rocha et al. (2026), Table 6, two-facet form.

## 16.4 Difference of differences

One four-event contrast, (ERP_1 - ERP_2) - (ERP_3 - ERP_4), reported as a
single score. The static form is here; the person-specific dynamic forms have
their own section.

### Analysis 9: Difference-of-differences reliability

**Status:** Supported.

**Use when:** The quantity of interest is a contrast between two difference
scores, such as a condition effect compared across two tasks or two electrode
sites.

**Data:** `id`, `meas`, and `event` with exactly four unique event types;
optional `group`. No occasion column. The four events must be assigned to
ERP_1 through ERP_4 before the run.

**GUI:** Preferences, Estimate internal consistency of difference scores set to
Yes: 4-event DoD, and Estimate residual covariance for co-occurring events set
to No. On Specify Inputs, Event Type set to the condition column with exactly
four events selected, then click DoD Contrast... and assign four unique events
on the Configure DoD Contrast screen. Select one Measurement column; with more
than one selected, the run analyzes only the first, after a notice you
acknowledge.

**Scripted:** `'diffest', 3` plus `'dodmap', {...}`, a 1-by-4 cell of event
labels in ERP_1 to ERP_4 order.

**Engines:** CmdStan, or native HMC.

**Opens in:** DoD Reliability Setup.

**Notes:** Residual covariance is unavailable in every family, and a concurrent
request is rejected rather than ignored: the contrast is defined with all four
constituents treated as not measured together. The contrast weights are
fixed at 1, -1, -1, 1. The intraclass correlations this design reports are
single-observation quantities, derived rather than taken from the published
difference-score table; the variance-component table and the results window
label them single-observation (n' = 1). For Gaussian data, dependability is
withheld at unequal trial counts. All of its Gaussian coefficients use the residual
variance of a typical participant at a typical trial, not an average over participants. The
residual variances and the heatmaps are
withheld at any counts, because their posterior means do not exist
([Section 9.4](09_viewing-results.md#94-difference-of-differences-results)).

**See:** Toolbox convention, built on the Rocha et al. (2026) Table 6
difference-score partitioning.

## 16.5 Dynamic reliability

Selecting a Dimension 1 column makes both the mean and the residual scale
depend on a standardized between-person covariate, so the result is a
reliability surface over that dimension rather than a single number. The dimension is
standardized once across the whole sample before any group or event stratum is
split off, so zero is the overall mean everywhere. All fourteen cards in this
section open in the same viewer.

### Analysis 11: Dynamic one-facet reliability

**Status:** Supported.

**Use when:** One session, one score, and you want reliability reported as a
function of a participant characteristic.

**Data:** `id`, `meas`, and a continuous between-person `dim1` (one value per
participant); optional `dim2`, `group`, and `event`. No occasion column.

**GUI:** Specify Inputs, Dimension 1 (dynamic) set to the covariate column, and
optionally Dimension 2 (dynamic). Preferences: Estimate internal consistency
of difference scores set to No, Estimate subject-specific error variances set
to No.

**Scripted:** Pass `dim1col` (and `dim2col`) with `'dynrel', 2`.

**Engines:** CmdStan, or native HMC.

**Opens in:** Dynamic Reliability: View Results.

**Notes:** Dimension 2 adds a second predictor and its interaction with the
first, which turns the reported surface two-dimensional and roughly doubles
what the viewer has to render. Group and event columns are fitted as separate
strata.

**See:** Rast and Clayson (in press).

### Analysis 26: Subject-level dynamic one-facet reliability

**Status:** Supported.

**Use when:** You want each participant's own conditional reliability from the
one-facet dynamic model rather than one population surface.

**Data:** As analysis 11.

**GUI:** As analysis 11, with Preferences, Estimate subject-specific error
variances set to Yes.

**Scripted:** `'dynrel', 2, 'ssubjrel', 2` plus `dim1col`.

**Engines:** CmdStan only.

**Opens in:** Dynamic Reliability: View Results.

**Notes:** The model and the posterior draws are identical to those of
analysis 11. What
changes is the read-out: each participant's own residual heterogeneity becomes
their own conditional coefficient instead of being pooled into one surface. If
you want both views, one fit gives you both.

**See:** Rast and Clayson (in press).

### Analysis 14: Dynamic test-retest reliability

**Status:** Supported under Gaussian; Restricted under gamma, in both
parameterizations ([Section 5.4](05_choosing-an-analysis.md)).

> RESTRICTED under gamma, in both parameterizations: with few occasion levels,
> the variance components and pooled residual are not recovered at level,
> while generalizability and dependability stayed within about
> .03 and .06 of the truth in the reviewed captures, whose scores averaged near 5.5
> ([Section 15.6](15_advanced-designs.md#156-priors-and-what-they-assume-about-your-scale)).
> That is no bound: with few occasions, dependability across occasions can be further
> off ([Section 5.4](05_choosing-an-analysis.md#54-what-is-supported-and-what-carries-a-caveat)).
> Averages of variances are withheld, because their posterior means are infinite with any
> number of occasions.
> You acknowledge a notice
> when you press Analyze, the viewer and saved figures carry a note, and every
> exported table carries a Design maturity: RESTRICTED line. Gaussian runs of
> this design are Supported and carry no such line.

**Use when:** Multi-occasion data, one score, and reliability reported as a
function of a participant characteristic.

**Data:** `id`, `meas`, `time`, and `dim1`; optional `dim2`, `group`, and
`event`.

**GUI:** As analysis 11, with Occasion ID also set.

**Scripted:** Pass `timecol` and `dim1col` with `'dynrel', 2`.

**Engines:** CmdStan, or native HMC.

**Opens in:** Dynamic Reliability: View Results.

**Notes:** Five crossed mean components sit on top of the one-facet dynamic
model. Occasion-level components stay weakly identified at two occasions. They
appear in the variance components table alongside the other components, with
intervals that reflect how little two occasions can say, so do not read them
as findings.

**See:** Rast and Clayson (in press).

### Analysis 27: Subject-level dynamic test-retest reliability

**Status:** Supported under Gaussian; Restricted under gamma, in both
parameterizations ([Section 5.4](05_choosing-an-analysis.md)).

> RESTRICTED under gamma, in both parameterizations: with few occasion levels,
> the variance components and pooled residual are not recovered at level, and
> generalizability and dependability are biased low, while participant ordering is kept.
> With two occasions, D across occasions came out about .14 too low in 100 simulated
> data sets, all with divergent transitions. G was recovered in these data sets.
> Averages of variances and SEMs are withheld, because their posterior means are infinite
> with any number of occasions. You acknowledge a notice when you press
> Analyze, the viewer and saved figures carry a note, and every exported table
> carries a Design maturity: RESTRICTED line. Gaussian runs of this design are
> Supported and carry no such line.

**Use when:** You want per-participant conditional reliability from the
two-facet dynamic model.

**Data:** As analysis 14.

**GUI:** As analysis 14, with Preferences, Estimate subject-specific error
variances set to Yes.

**Scripted:** Pass `timecol` and `dim1col` with `'dynrel', 2, 'ssubjrel', 2`.

**Engines:** CmdStan only.

**Opens in:** Dynamic Reliability: View Results.

**Notes:** Same relationship to analysis 14 that analysis 26 has to analysis
11: one model, one set of draws, a per-participant read-out instead of a pooled
surface. Under gamma, each participant's residual includes the pooled
person-by-occasion-by-trial remainder, so per-participant coefficients can be
lower than under the earlier observation-only scheme. A saved gamma result
without the current target marker keeps that earlier scheme, and its header
says LEGACY; to convert it, see [Appendix C](appendix-c_reprocessing.md).

**See:** Rast and Clayson (in press).

### Analysis 12: Dynamic difference-score reliability

**Status:** Supported.

**Use when:** One session, a two-event difference score, and reliability
reported as a function of a participant characteristic.

**Data:** `id`, `meas`, `dim1`, and `event` with exactly two unique event
types; optional `dim2` and `group`. No occasion column.

**GUI:** Specify Inputs, Dimension 1 (dynamic) set; Preferences, Estimate
internal consistency of difference scores set to Yes: 2-event difference, with
Estimate residual covariance for co-occurring events set to No.

**Scripted:** `'dynrel', 2, 'diffest', 2` plus `dim1col`.

**Engines:** CmdStan, or native HMC.

**Opens in:** Dynamic Reliability: View Results.

**Notes:** The dimension carries event-specific slopes on both the mean and the
per-event residual scale, so a dimension can move one condition's error more
than the other's. Both gamma parameterizations are available here, which is not
true of the subject-level sibling.

**See:** Rast and Clayson (in press), with the difference-score partitioning of
Rocha et al. (2026), Table 6.

### Analysis 13: Subject-level dynamic difference-score reliability

**Status:** Supported.

**Use when:** You want each participant's conditional reliability for a
two-event difference score, from one session.

**Data:** As analysis 12.

**GUI:** As analysis 12, with Preferences, Estimate subject-specific error
variances set to Yes.

**Scripted:** `'dynrel', 2, 'diffest', 2, 'ssubjrel', 2` plus `dim1col`.

**Engines:** CmdStan, or native HMC.

**Opens in:** Dynamic Reliability: View Results.

**Notes:** Under gamma this design accepts only the location-scale
parameterization, and an explicit request for the other one is rejected rather
than silently substituted. The Gaussian family has no such restriction.

**See:** Rast and Clayson (in press), with the difference-score partitioning of
Rocha et al. (2026), Table 6.

### Analysis 17: Dynamic difference-score reliability, correlated residuals

**Status:** Supported under Gaussian. Experimental under Gamma.

**Use when:** As analysis 12, and the two conditions are recorded on the same
trials so their residuals are coupled.

**Data:** As analysis 12, with the same number of trials for both events within each
participant.

**GUI:** As analysis 12, with Estimate residual covariance for co-occurring
events set to Yes.

**Scripted:** `'dynrel', 2, 'diffest', 2, 'diffrescor', 2` plus `dim1col`.

**Engines:** CmdStan for both families. Native HMC for Gaussian only.

**Opens in:** Dynamic Reliability: View Results.

**Gamma.** Use positive observations and complete pairs in the same trial
order for both events. The pairing uses position. Equal counts cannot detect
a swap. Use `'family','gamma'`, `'gammascale',1`, and `'dispersion',2` with
the options above. The shape for each event is shared across participants at
a given moderator value. One latent correlation applies to all pairs.
The likelihood clips extreme marginal probabilities. This approximation
can change gradients for extreme scores. Without the Statistics and Machine
Learning Toolbox, preflight refuses the run before anything is compiled, although
this design calls none of its functions.

The allocation study examined group G and D at 20 future pairs with one
moderator. It used 36 or 72 people with 16 fitted pairs, or 36 people with
32 pairs. Some intervals for D were conservative at a correlation of .60.
The fitted priors do not support finite posterior means for the raw
variances, pooled covariance and residual SD. The component tables show
variance and covariance intervals. The residual SD mean is unavailable.

**See:** Rast and Clayson (in press), with the difference-score partitioning of
Rocha et al. (2026), Table 6.

### Analysis 19: Subject-level dynamic difference-score reliability, correlated residuals

**Status:** Supported.

**Use when:** As analysis 13, with co-occurring conditions, and one residual
correlation shared across the sample.

**Data:** As analysis 12, with the same number of trials for both events within each
participant.

**GUI:** As analysis 13, with Estimate residual covariance for co-occurring
events set to Yes, and Specify Inputs, Residual correlation left on Population
(shared).

**Scripted:** `'dynrel', 2, 'diffest', 2, 'ssubjrel', 2, 'diffrescor', 2` plus
`dim1col`.

**Engines:** CmdStan for either family; native HMC for the Gaussian arm only.

**Opens in:** Dynamic Reliability: View Results.

**Notes:** Under gamma this design is fitted by a modular cut workflow: the
margins are fitted first without the coupling, and the coupling is estimated
afterward, so the result is a cut posterior rather than a full Bayesian one.
The exported provenance says so on every table. The coupling is estimated for at most
500 posterior draws of each fit, and all results of the fit use these draws only; the same
holds for analysis 20. Under gamma, preflight also
refuses the run when the Statistics and Machine Learning Toolbox is missing,
although this design calls none of its functions. The Gaussian arm is an ordinary
joint fit.

**See:** Rast and Clayson (in press), with the difference-score partitioning of
Rocha et al. (2026), Table 6.

### Analysis 21: Subject-level dynamic difference-score reliability, per-participant residual correlation

**Status:** Supported under the Gaussian family. Under the gamma family it runs
with location-scale only, in the narrower scope and with the feasibility
evidence described in [Chapter 15](15_advanced-designs.md), Section 15.5.

**Use when:** As analysis 19, but the residual coupling itself is expected to
differ across participants.

**Data:** As analysis 12, with the same number of trials for both events within each
participant.

**GUI:** As analysis 19, with Specify Inputs, Residual correlation set to
Per-subject. That popup stays grayed out until Estimate internal consistency
of difference scores is set to Yes: 2-event difference and Estimate
subject-specific error variances and Estimate residual covariance for
co-occurring events are both set to Yes. Under the gamma family, also set
Preferences, Gamma scale parameterization to Location-scale (absolute residual
SD); a run left on Automatic stops with a message that names this control.

**Scripted:** `'dynrel', 2, 'diffest', 2, 'ssubjrel', 2, 'diffrescor', 2,
'ssrescor', 2` plus `dim1col`; under the gamma family, add `'family', 'gamma',
'gammascale', 2`.

**Engines:** CmdStan for either family; native HMC for the Gaussian arm only.

**Opens in:** Dynamic Reliability: View Results.

**Notes:** A separate correlation per participant is the most demanding thing
this family asks of the sampler, so budget warmup accordingly and read the
diagnostics before the estimates. Under gamma, the design is fitted in three
stages: the margins of analysis 19 first, then the participant correlations
from draws of those margins, then each participant's G and D, so the result is
a cut posterior. The gamma arm runs for one visit, two events, one Dimension 1
column, and no group column, without within-chain threading, and it requires
the Statistics and Machine Learning Toolbox. Its method fixes the target
acceptance (0.90), maximum tree depth (10), and initialization radius (0.1) of
the marginal fit; the chains, warmup, and saved iterations are those of your
run, within the method's minimums (2 chains, and 1 warmup and 64 saved
iterations per chain; Section 15.5). It reports each participant's G and D and
the location and spread of the participant correlations, with no reliability
curve, intraclass correlation, or standard error of measurement. Its decision
about variation of the correlation
between participants is made only for a result that matches the evaluated
configuration (80 participants with 24 or 40 complete pairs each, four chains of
750 warmup and 500 saved iterations, default priors) and whose chain files
record CmdStan 2.36.0 or 2.38.0; otherwise the result reports the statistic
without a decision. The toolbox defaults of 5,000 warmup and 5,000 saved
iterations are outside that configuration.

**See:** Rast and Clayson (in press), with the difference-score partitioning of
Rocha et al. (2026), Table 6.

### Analysis 15: Dynamic test-retest difference-score reliability

**Status:** Supported under Gaussian. For Gamma location-scale: in 400 simulated data sets with two occasions, group G for the average of both was .02 to .03 too low on average and off by more than .10 in 16% to 21% of them. Group D was not recovered: it was off by more than .10 in 60% or 32%, depending on the planted values. See [Sections 15.4 and 15.6](15_advanced-designs.md).

**Use when:** As analysis 12, with an occasion facet.

**Data:** `id`, `meas`, `time`, `dim1`, and `event` with exactly two unique
event types; optional `dim2` and `group`.

**GUI:** As analysis 12, with Occasion ID also set.

**Scripted:** Pass `timecol` and `dim1col` with `'dynrel', 2, 'diffest', 2`.

**Engines:** CmdStan; native HMC is Gaussian-only.

**Opens in:** Dynamic Reliability: View Results.

**Notes:** Six crossed cross-condition mean-effect blocks are estimated with
moderator slopes. The Gamma version requires `gammascale = 2` and uses a
joint person mean/log-SD block, also used by analysis 16. Unless you set the
iteration counts yourself, the gamma versions of both analyses run 1,000 warmup
and 2,000 sampling iterations per chain, and a stricter fit check applies
([Section 15.6](15_advanced-designs.md#run-length-and-fit-check-of-analyses-15-and-16)).
Independent observation
errors retain nonlinear mean-induced covariance. Its default surface averages
observation variance over the person population; a typical-person option sets
person log-SD effects to zero while retaining population mean components.
Both events must share each participant's occasion set, and trial positions
must support the assumed ordinal alignment. Count projections and the new
quartic SD prior are described in
[gamma_dynamic_twofacet_derivation.md](../gamma_dynamic_twofacet_derivation.md)
in the documentation folder. The Gamma version is not fully validated: group D
across two occasions was not recovered (see Status), so report it with its
interval.

**See:** Rast and Clayson (in press), with the difference-score partitioning of
Rocha et al. (2026), Table 6.

### Analysis 16: Subject-level dynamic test-retest difference-score reliability

**Status:** Supported under Gaussian. For Gamma location-scale: in 400 simulated data sets with two occasions, group G for the average of both was .02 to .03 too low on average and off by more than .10 in 16% to 21% of them. Group D was not recovered: it was off by more than .10 in 60% or 32%, depending on the planted values. The mean of participant G was within .10 in two earlier data sets. See [Sections 15.4 and 15.6](15_advanced-designs.md).

**Use when:** As analysis 13, with an occasion facet.

**Data:** As analysis 15.

**GUI:** As analysis 15, with Preferences, Estimate subject-specific error
variances set to Yes.

**Scripted:** Pass `timecol` and `dim1col` with `'dynrel', 2, 'diffest', 2,
'ssubjrel', 2`.

**Engines:** CmdStan; native HMC is Gaussian-only.

**Opens in:** Dynamic Reliability: View Results.

**Notes:** The Gamma location-scale version fits the same likelihood as analysis 15.
Participant results combine population mean components at each participant's
moderator values with that participant's observation variance; they are not a
fully person-conditioned variance decomposition. The reference-surface choice
does not change those participant results. The same prior, shared-occasion and
ordinal-trial assumptions as in analysis 15 apply. The dynamic
branch is the only route by which a subject-level difference score reaches an
occasion facet; the static equivalent is rejected before fitting.

**See:** Rast and Clayson (in press), with the difference-score partitioning of
Rocha et al. (2026), Table 6.

### Analysis 18: Dynamic test-retest difference-score reliability, correlated residuals

**Status:** Supported under Gaussian. Development-only under Gamma.

**Use when:** As analysis 15, with co-occurring conditions.

**Data:** As analysis 15, with the same number of trials for both events within each
participant and occasion.

**GUI:** As analysis 15, with Estimate residual covariance for co-occurring
events set to Yes.

**Scripted:** Pass `timecol` and `dim1col` with `'dynrel', 2, 'diffest', 2,
'diffrescor', 2`.

**Engines:** CmdStan for both families. Native HMC for Gaussian only.

**Opens in:** Dynamic Reliability: View Results.

**Gamma.** Use positive observations and complete pairs in the same trial
order for both events. The pairing uses position. Equal counts cannot detect
a swap. Use `'family','gamma'`, `'gammascale',1`, and `'dispersion',2` with
the options above. The shape for each event is shared across participants at
a given moderator value. One latent correlation applies to all pairs.
The likelihood clips extreme marginal probabilities. This approximation
can change gradients for extreme scores. Without the Statistics and Machine
Learning Toolbox, preflight refuses the run before anything is compiled, although
this design calls none of its functions.

Align trial positions across participants and visits as well. The pilot
used 36 participants, two visits and 20 pairs per visit. None of six
initial fits passed diagnostics. All six passed after different refits.
That was an earlier form of the program. The present form samples cell totals
and had divergent transitions in none of 200 simulated data sets of the
same size, fitted with 2,000 saved draws in each of four chains (the default is
5,000). [Section 15.4](15_advanced-designs.md) shows how well G and D were recovered.
Do not run fewer warmup iterations than the default 5,000. If participants differ in
how they respond to particular trials by much more than the noise of a single score,
a chain first counts these differences as noise, and G and D are wrong until it has
found them. This was seen in simulated data whose single scores had an SD of only 3%
to 5% of their mean.
Every prior scale for a log-scale random-effect SD must be below .5. At .5
or more the averages of the raw variances need not be finite, and the run stops.

**See:** Rast and Clayson (in press), with the difference-score partitioning of
Rocha et al. (2026), Table 6.

### Analysis 20: Subject-level dynamic test-retest difference-score reliability, correlated residuals

**Status:** Supported under the Gaussian family. Development-only under the
gamma family.

**Use when:** As analysis 19, with an occasion facet.

**Data:** As analysis 15, with the same number of trials for both events within each
participant and occasion.

**GUI:** As analysis 16, with Estimate residual covariance for co-occurring
events set to Yes and Residual correlation left on Population (shared).

**Scripted:** Pass `timecol` and `dim1col` with `'dynrel', 2, 'diffest', 2,
'ssubjrel', 2, 'diffrescor', 2`.

**Engines:** CmdStan for either family; native HMC for the Gaussian arm only.

**Opens in:** Dynamic Reliability: View Results.

**Notes:** Under gamma, the results window, the figure, and every export say not to
report the results. With two occasions this design did not recover D
in simulated data ([Section 5.4](05_choosing-an-analysis.md)). Its two-facet
configuration has no empirical anchor, so nothing outside the toolbox has been
reproduced with it. Do not report results from it. Like analysis 19 under gamma, it is a cut
posterior and has the same toolbox requirement. The Gaussian arm is an
ordinary joint fit and is Supported.

**See:** Rast and Clayson (in press), with the difference-score partitioning of
Rocha et al. (2026), Table 6.

### Analysis 22: Subject-level dynamic test-retest difference-score reliability, per-participant residual correlation

**Status:** Supported.

**Use when:** As analysis 21, with an occasion facet.

**Data:** As analysis 15, with the same number of trials for both events within each
participant and occasion.

**GUI:** As analysis 20, with Residual correlation set to Per-subject.

**Scripted:** Pass `timecol` and `dim1col` with `'dynrel', 2, 'diffest', 2,
'ssubjrel', 2, 'diffrescor', 2, 'ssrescor', 2`.

**Engines:** CmdStan, or native HMC.

**Opens in:** Dynamic Reliability: View Results.

**Notes:** Gaussian only. This is the most demanding model in the two-event
dynamic family: a per-participant location and scale block, five crossed
cross-condition blocks, dimension slopes, and a per-participant residual
correlation. Treat a first run as a pilot and check the diagnostics before
planning around the numbers.

**See:** Rast and Clayson (in press), with the difference-score partitioning of
Rocha et al. (2026), Table 6.

## 16.6 Dynamic difference of differences

These two designs report each participant's own conditional reliability for a
four-event contrast. They are person-specific by definition, so Estimate
subject-specific error variances must be set to Yes, and they are
non-concurrent by definition, so Estimate residual covariance for co-occurring
events must stay on No.

### Analysis 28: Dynamic difference-of-differences reliability

**Status:** Supported.

**Use when:** One session, a four-event contrast, and you want each
participant's own conditional reliability for it.

**Data:** `id`, `meas`, `dim1`, and `event` with exactly four unique event
types, assigned to ERP_1 through ERP_4; optional `dim2` and `group`. No
occasion column. Every participant needs at least one trial in all four cells.

**GUI:** Preferences, Estimate internal consistency of difference scores set to
Yes: 4-event DoD, Estimate subject-specific error variances set to Yes, and
Estimate residual covariance for co-occurring events set to No. On Specify
Inputs, Dimension 1 (dynamic) set, Event Type set with exactly four events
selected, then click DoD Contrast... and assign four unique events on the
Configure DoD Contrast screen. Select one Measurement column; with more than
one selected, the run analyzes only the first, after a notice you acknowledge.

**Scripted:** `'dynrel', 2, 'diffest', 3, 'ssubjrel', 2` plus `dim1col` and
`dodmap`.

**Engines:** CmdStan only, in both likelihood families.

**Opens in:** Dynamic Reliability: View Results, not the static DoD viewer.

**Notes:** All six pairwise residual covariances are fixed at zero by the
estimand, so this is a full Bayesian posterior rather than a cut one. The
per-participant coverage check runs before the fit: a participant missing a
cell entirely would make their coefficient undefined, and finding that out
after a long run is worse than being stopped at the start. Expect a large
saved result, since the posterior carries four margins and a per-participant
block.

**See:** Toolbox convention, built on Rast and Clayson (in press) and the Rocha
et al. (2026) Table 6 difference-score partitioning.

### Analysis 29: Dynamic test-retest difference-of-differences reliability

**Status:** Supported under Gaussian. For Gamma location-scale the evidence is
one simulated data set. For the typical person, G came out at .83 for a true
.88. D, which the recovery test does not score, came out at .62 for a true .81.
The order of the participants by G missed its criterion (rank correlation .45,
at least .5 required), and their order by D was not recovered. See
[Section 5.4](05_choosing-an-analysis.md).

**Use when:** As analysis 28, with an occasion facet.

**Data:** As analysis 28, plus `time`.

**GUI:** As analysis 28, with Occasion ID also set.

**Scripted:** Pass `timecol` and `dim1col` with `'dynrel', 2, 'diffest', 3,
'ssubjrel', 2` and `dodmap`.

**Engines:** CmdStan only, in both likelihood families.

**Opens in:** Dynamic Reliability: View Results.

**Notes:** The largest and slowest routed design. Occasion standard deviations
are prior-dominated at two occasions; they appear in the variance components
table like every other component, so do not read them as findings. One
observed run of this design took about half an hour and wrote a result file of
roughly 300 MB. Loading a file that size back into the viewer takes a
noticeable wait, so give it time before assuming MATLAB has stopped
responding.

When the occasions differ in their number of trials, the trial count used is
that of the occasion with the most trials, and the coefficients come out
somewhat too high.

Under gamma, PsyRAT withholds the posterior means of G and D when the four
events differ in their number of trials or occasions, because a few extreme
draws can dominate them. The 95% intervals remain. The rule applies to the curve
and to each participant separately. For the means of the curve and of the
standardized participant scores, enter one number in Trials, which then holds
for all four events, and choose 1 occasion. The means of the SEMs, of the
contrast's universe-score and error variances, of the expected contrasts, and of
each participant's residual SDs are withheld at any counts, because they have no
finite value.

**See:** Toolbox convention, built on Rast and Clayson (in press) and the Rocha
et al. (2026) Table 6 difference-score partitioning.

## 16.7 Reliability from splits

Each row is the mean of several items rather than one trial, and a weight
column says how many items went into it. Declaring the splits parallel reuses
the ordinary machinery; declaring them nonparallel fits a weighted
observed-design model that reports the observed design by default and cannot
project over item counts.

### Parallel splits (no analysis number)

**Status:** Supported.

**Use when:** Your rows are split means and every split holds the same number
of items, as with an even split of the trials into halves or quarters.

**Data:** `id`, `meas` (the split mean), and a required items-per-split
`weight` column; optional `group`, `event`, and `time`.

**GUI:** Specify Inputs, Items per split (n_i) set to the weight column, and
Split type set to Parallel (equal n_i). Everything else as for the analysis it
reuses. Preferences must keep Estimate internal consistency of difference
scores and Estimate subject-specific error variances on No.

**Scripted:** Pass `weightcol` with `'splits', 2`.

**Engines:** Whatever the reused analysis offers, since the model is unchanged.

**Opens in:** View Results Setup, the single-session or test-retest viewer,
with trial relabeled as split throughout the controls and tables.

**Notes:** No analysis number of its own. A single-occasion run reuses analyses
1 to 4 and a multi-occasion run reuses analysis 5, with the split mean as the
score and the split count in place of the trial count. Unequal counts are
allowed but warned about, on the grounds that the nonparallel model probably
fits your data better. Gamma is permanently unavailable for any split design:
the family models single-trial dispersion, and a split mean is not a single
trial.

**See:** Rocha et al. (2026), Tables 4 and 5 for the split framing; the
coefficients computed are the Table 2 and Table 3 forms with the split count in
place of the trial count.

### Analysis 23: Nonparallel splits, one occasion

**Status:** Supported.

**Use when:** Your rows are split means from one session and the splits hold
different numbers of items.

**Data:** `id`, `meas`, and `weight`, with genuine variation in `weight` across
splits. No group, event, or occasion column.

**GUI:** Specify Inputs, Items per split (n_i) set and Split type set to
Nonparallel (unequal n_i), with Group ID, Event Type, Occasion ID, and
Dimension 1 (dynamic) all left on `(none)`.

**Scripted:** Pass `weightcol` with `'splits', 3`.

**Engines:** CmdStan, or native fitlme.

**Opens in:** Data-Splits Reliability: View Results.

**Notes:** Equal item counts are rejected outright, because the per-item
residual and the person-by-split interaction are identified only through the
variation in the counts. Low variation is allowed with a warning, and the
warning is worth heeding. Dependability is exact for this design, for the
person-averaged error. When participants contribute different numbers of
splits, each participant's own counts enter, the reported n splits is the
harmonic mean of the counts, the Preflight warnings dialog says so, and the
relative coefficient's exclusion of the split main effect is approximate,
which the viewer note and the export header also say. With common split weights, the population G is a lower bound and the relative
SEM an upper bound under the item variance model. With unequal observed split
counts, report conventional G and relative SEM. There is no projection over item counts and no trial-count
cutoff; the Splits n' box reports the coefficients at a different number of
splits, holding the items per split at what the data supplied (Section 13.7).
A group or event column is rejected rather than pooled.

**See:** Rocha et al. (2026), Table 4.

### Analysis 24: Nonparallel splits, test-retest

**Status:** Supported.

**Use when:** As analysis 23, with two or more occasions.

**Data:** `id`, `meas`, `weight`, and `time`; optional `group` and `event`.

**GUI:** As analysis 23, with Occasion ID also set. Group ID and Event Type are
allowed here.

**Scripted:** Pass `weightcol` and `timecol` with `'splits', 3`.

**Engines:** CmdStan, or native fitlme.

**Opens in:** Data-Splits Reliability: View Results.

**Notes:** Unlike analysis 23, this design is group- and event-aware and fits
each stratum separately. With Splits n' and Occasions n' left blank it reports
the three test-retest coefficients for a score that equally weights each
participant's available occasion means: a missing occasion carries no weight,
the universe-score and error variances are averaged over participants within
each stratum before the coefficients and SEMs are formed, and preflight warns
when participants differ in available occasions or split counts. For a new fit, the file loader requires equal numbers of distinct occasion cells per participant across the input table (event-by-occasion cells when events are present). Participants can have different visit identities at the same count. A number in
either box requests a balanced reference-design projection, labeled as one.
The exactness asymmetry of analysis 23 does not carry over: dependability is
exact conditional on that score and the fitted model, generalizability uses the
conventional relative partition with no lower-bound flag or bias guarantee, and
the viewer labels the column Generalizability (conventional). For a fit saved
by an earlier version, export the tables again from the saved result (no
refit is needed) to pick this up.

**See:** Rocha et al. (2026), Table 5.
