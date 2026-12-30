# 15. Advanced designs

Six settings change what PsyRAT estimates rather than how it estimates it. Five
of them live on the Specify Inputs and Specify Processing Preferences screens
described in [Chapter 7](07_processing.md), and one of them is not a screen
control at all. Each section below is a delta from the standard workflow: the
design in plain terms, the controls to set, the output it produces, and how to
read that output.

Read the section you need. None of these designs is a prerequisite for another,
and none is required for a conventional internal-consistency or test-retest
analysis. [Chapter 16](16_analysis-reference.md) records which combinations are
implemented, and the toolbox refuses an unimplemented one before it starts
sampling rather than after.

Two things apply throughout. Every design here estimates more parameters than its
standard counterpart, so it samples more slowly and needs more iterations to
converge; budget for that before you start a run you cannot interrupt. And
several carry a status caveat or a disclosure that is printed in the exported
table headers. Where a design carries one, this chapter says so on the page
rather than leaving you to find it in a file header.

## 15.1 Subject-level error variances

Group-level internal consistency yields a single coefficient for a sample: the
proportion of observed-score variance that is between-person variance rather
than measurement error. That coefficient is a property of the group, and it can
conceal wide differences among the individuals who compose it. A participant who
contributes few artifact-free trials, or unusually variable ones, may hold a
score far less precise than the sample estimate implies (Clayson, Brush, &
Hajcak, 2021).

Subject-level estimation models the residual variance separately for each
participant. Every participant receives their own residual standard deviation,
and their coefficient combines that residual variance, divided by their own
retained trial count, with the between-person variance shared across the sample.
The result is one estimate per participant rather than one estimate per group.
A researcher can then ask which participants were measured precisely enough for
a given purpose, instead of assuming that the sample-level answer describes each
of them.

The estimand follows the same absolute-versus-relative distinction as the
group-level analysis. Selecting Dependability gives each participant an absolute
coefficient, whose error term keeps the trial main effect. Selecting
Generalizability gives a relative coefficient, whose error term excludes it. The
choice is made in the viewer, not at processing time, so one saved run answers
both questions.

| Control (Chapter 7) | Value |
|---|---|
| Estimate subject-specific error variances | Yes |
| Estimate internal consistency of difference scores | No, or Yes: 2-event difference |
| Occasion ID | (none), or an occasion column for the test-retest design |
| Dimension 1 (dynamic) | (none) for the static subject-level design |
| Observation likelihood family | Gaussian, or Gamma for strictly positive scores (Section 15.4) |

An occasion column narrows what is available. With one selected, subject-specific
error variances are supported for the non-difference test-retest design and for
the dynamic designs of Section 15.2. They are not supported for non-dynamic
difference scores in a test-retest workflow, and PsyRAT refuses that combination
when you click Analyze, with a dialog naming difference scores and the
occasion/time facet. Set Estimate subject-specific error variances to No, or
drop the occasion column, if you see that message. Under the gamma family the
subject-level test-retest design (analysis 25) is Restricted: its variance
components and pooled residual are not recovered at level with few occasions. With any
number of occasions the posterior means of its standard deviations and SEMs are infinite,
so PsyRAT withholds them and shows their intervals.
Its generalizability and dependability came out within about .03 and .06 of the
truth in the reviewed captures, whose scores averaged near 5.5 (Section 15.6), but
that is no bound ([Section 5.4](05_choosing-an-analysis.md#54-what-is-supported-and-what-carries-a-caveat)).
A notice says so when you click Analyze.

![Subject-Level Dependability Estimates. One panel per stratum (here one per group, from a difference-score run); each marker is one participant's point estimate with its credible interval, ordered left to right by point estimate. The horizontal line is the group's difference-score dependability from the group-level model, at the selected mean or median of its retained participants' trial counts in each event (of the full roster when none is retained). In analysis 8 the line uses the error variances averaged over participants, and the caption of the figure says so. Participants whose interval excludes that line are drawn in red.](images/fig_caterpillar.png)

The x axis is participants ordered by their own coefficient, lowest first, with
the tick labels suppressed because the ordering rather than the identity is the
point. The y axis runs from 0 to 1 and carries whichever coefficient you
selected. The black horizontal line is the group-level estimate. On a
difference-score run it is the difference-score coefficient from the group-level
model, computed at the retained participants' trial counts in each event,
summarized by the mean or the median, whichever the Measure of central
tendency for overall reliability calculations preference selects. When nobody is retained,
the full roster's counts stand in. A caption under the panels states which
counts were used. The line uses the error variances averaged over participants, as do the
group's ICC and SDs in the variances table; the event rows of that table describe a typical
participant, and each row says which. On that run's intraclass correlation (ICC) plot, the line is
the group-level
difference-score ICC at one observation per event. Markers in red are the
participants whose credible interval lies entirely above or entirely below that
line, which is the plot's way
of saying that the group number does not describe them (the remaining markers
turn blue when at least one participant is flagged; a sample with no flagged
participant is drawn in a single default color). A well-behaved sample gives a gently rising band of
markers straddling the line; a long red tail on the left is the result the
analysis exists to find.

Setting Estimate subject-specific error variances to Yes also relabels the
viewer, which is worth knowing before you go looking for a control that is no
longer there. On the View Results Setup screen, Plot: Trials vs Reliability
becomes Plot: Subject-Level Reliability, Plot: ICC Estimates becomes Plot:
Subject-Level ICC Estimates, and Table: Trial Cutoffs at Reliability Threshold
becomes Table: Subject-Level Reliability. The Criterion Score Outputs button
is not offered, because the cut score coefficient is built from the
group-level universe-score mean and has no per-participant form. Table:
Overall Reliability Summary stays, but its coefficient cell then shows the mean
and standard deviation of the retained participants' own coefficients, with no
interval. Do not report that mean as the group coefficient. Table: Sources of Variance opens
nothing of its own on this run, because its content appears in the
subject-level table's window. On the difference-score variant the
trial-cutoff table still opens whenever the Table: Trial Cutoffs at
Reliability Threshold setting is on. It is on by default, and this screen
cannot change it, because the relabeled checkbox governs the subject-level
table instead; [Chapter 9](09_viewing-results.md) describes what its rows
report on that route.

The subject-level test-retest design (an Occasion ID column selected) opens
the test-retest View Results Setup screen instead, and nothing is relabeled
there. Use its Plot: Subject-Level Reliability, Plot: Subject-Level ICC, and
Table: Subject-Level Reliability rows; the five group-level outputs are
unchecked and disabled, because this design estimates no group-level
coefficient for them to show ([Chapter 9](09_viewing-results.md), Section
9.3).

The subject-level table is where participant inclusion is decided. The window
itself shows the group-level summary. Its Save Subject Coefficients button
writes the per-participant rows: the coefficient, the ICC, and the standard
error of measurement (SEM), each with a credible interval, followed by the
retained trial count, the error variance, and a flag marking whether the
participant meets the cutoff. The
flag compares the participant's coefficient against the Reliability Cutoff you
entered, using whichever bound the Estimate to use for trial cutoffs preference
names: the lower limit of the credible interval, the point estimate, or the upper
limit. Selecting the lower limit is the conservative choice and the one I use,
because it excludes a participant unless the data support inclusion; the point
estimate is the more common convention in published work. Whichever you pick,
report it, since the three bounds do not select the same people.

On the difference-score variant (analysis 8), the file continues after the event
sections with one section per group, labeled with the two event names, for
example Difference Score (inc_err minus inc_cor), and with the group name and
a hyphen in front on a grouped run (GroupA - Difference Score (inc_err minus
inc_cor)). The score is the first fitted event minus the second, in the order
the result lists its events, and its coefficient does not depend on that
direction. Each row is one participant at their own trial count in each
event, with four quantities. The first is the selected coefficient
(dependability or generalizability) as a posterior mean with its equal-tailed
credible interval (Interval Width is a proportion, .8 for an 80% interval).
The second is the ICC at one observation per event with the selected error, a
derived quantity rather than an entry of Rocha et al. (2026), Table 6. The
third is the SEM, from the selected coefficient's error (absolute for
dependability, relative for generalizability), and the fourth is the relative
error variance of the mean difference. That last column stays relative whichever coefficient is selected, and it is labeled
apart from the event rows' Error Variance, which is a single-trial residual
variance. Its covariance term is divided by the harmonic mean of the two
counts, the convention of the Table 6 note; when the counts differ, that
divisor is an adopted convention rather than an exact result.

The Difference Score Meets Reliability Cutoff column is the flag that decides
retention and the Save IDs lists on this design. Each event row keeps its own
flag, which compares that event's coefficient with the cutoff and decides
nothing here. Flags compare unrounded values, while the file prints three
decimals (the cutoff four), so a value printed at the cutoff can carry either
flag. Excluded participants and NaN values keep their rows, the values are
copied from the stored summary without recalculation, and the header above the
sections says what each difference column means. From a script,
`psyrat_report` returns the same rows unrounded as `.sscoeffs_diff`
([Chapter 14](14_scripting.md)). A saved result gets these rows when you export
it again. If its stored summary is missing or malformed, the export stops before
writing anything, names the group, and asks you to summarize the saved draws
again; no refit is needed.

Excluding on a reliability criterion changes who remains in the sample, and in a
clinical sample that change can be systematic: a cutoff of .80 applied to
error-related ERP scores excluded patients who made fewer task errors and
reported fewer symptoms, while cutoffs below .80 shrank both between-group and
within-group effect sizes (Heindorf et al., 2025). Those authors recommend
examining the characteristics of the participants a threshold excludes and
justifying the threshold rather than inheriting it. Decide the rule before you
see the coefficients. And remember that a participant's coefficient depends on
their retained trial count, so a low estimate describes that participant's data
in hand rather than the participant.

Sources: Clayson, Brush, and Hajcak (2021) for the subject-level
internal-consistency metric and its use; Rocha et al. (2026), Table 2, for the one-facet coefficient
whose per-participant form this is.

## 15.2 Dynamic (conditional) reliability

Standard generalizability coefficients assume that residual variance is
homoscedastic: one error variance describes every observation, so one coefficient
describes every person and condition. That assumption is testable and often
false. When residual variance depends on some measured quantity, reliability
depends on it too, and a single coefficient averages over a range within which
measurement precision genuinely differs.

Rast and Clayson (in press, p. 7, "we define a condition-specific
generalizability coefficient") address this by giving the residual variance its
own log-linear submodel, so that residual variance becomes a function of
covariates. The coefficient defined on that model is the usual ratio of
universe-score variance to the sum of universe-score variance and residual
variance, where the residual variance is divided by the number of replications,
evaluated at each value of the covariate rather
than once for the sample. Because the covariate enters the residual variance
smoothly, the coefficient becomes a continuous function rather than a set of
isolated numbers. That coefficient appears as an unnumbered display in the source;
the equation numbered (9) beside it is the scale submodel, not the coefficient.

PsyRAT implements this with between-person dimensions. A dimension is a
continuous covariate with one value per participant, such as an age, a
questionnaire total, or a symptom score. Selecting a Dimension 1 column turns on
the analysis, and the output is reliability as a function of that dimension:
where on the dimension scores are measured precisely, and where they are not.

| Control (Chapter 7) | Value |
|---|---|
| Dimension 1 (dynamic) | the covariate column (this selection enables the analysis) |
| Dimension 2 (dynamic) | (none), or a second covariate column |
| Occasion ID | (none) for the one-facet design; an occasion column for the trial-by-occasion design |
| Estimate subject-specific error variances | No for the population surface; Yes to add per-participant estimates |
| Estimate internal consistency of difference scores | No, or Yes: 2-event difference |
| Items per split (n_i) | (none); splits and dynamic reliability cannot be combined |

PsyRAT standardizes each dimension before fitting, and that step determines what
the axis on the resulting plot means. One value per participant is collapsed out
of the column, those values are z-scored across participants using the sample
standard deviation, and the standardized value is written back to every row
belonging to that participant. Standardization happens ONCE, across the whole
sample, before any splitting by group or event. So z = 0 is the overall sample
mean of the dimension, not the mean of whichever group a panel shows, and the
panels of a multi-group figure share one predictor scale and are directly
comparable.

The dimension also enters the model for the mean score. The between-person
variance in this design is therefore what remains after the dimension's effect
on the mean, so compare its coefficient with a one-facet result with that in mind.

Section 6.4 lists the three conditions that stop the run: a dimension that is not
constant within a participant, a missing or infinite value, and a column
with no between-participant variance. A fourth only warns. In a multi-group run, a
group with no between-participant variation in the dimension, or with fewer than
two participants, has no identified scale slope; PsyRAT says so before the run
starts rather than after the sampler finishes, and draws that group's surface
across a nominal range. Treat such a panel as undefined rather than flat.

The figure below comes from `test_data/manual_ern_dynrel.csv`, which ships with
the toolbox: two groups, the two incongruent-trial events, and one
questionnaire-style score per participant. Like the other tutorial files it is
simulated, and it was generated so that trial-to-trial noise grows with the
score, which is the pattern the figure is there to show.

![Dynamic Generalizability as a function of the dimension(s). One panel per group-by-event stratum. In the one-dimension case each panel is a curve of the coefficient against the standardized dimension with a shaded credible band; the panel title reports the trial count at which the curve was evaluated.](images/fig_dynrel_surface.png)

The x axis is the standardized dimension, so 0 is the sample mean of the
covariate and 1 is one standard deviation above it. The y axis is the selected
coefficient on a fixed 0 to 1 scale, the solid line is the posterior point
estimate across the grid, and the shaded band is the credible interval at the
width you set. A curve that falls as the dimension rises says that participants
higher on the dimension were measured less precisely, which is a measurement
finding in its own right and a confound for any correlation between that
dimension and the ERP score. If you entered a Reference cutoff, it is drawn as a
horizontal dotted line, and the point where the curve crosses it is the value of
the dimension beyond which scores stop meeting your threshold. The axis, the
viewer's Dimensions line, and the variance-component tables label the dimension
`dim1` (and `dim2`): those are the toolbox's names for the Dimension 1 and 2
columns you selected, not your column headers.

With two dimensions the panel becomes a filled contour instead of a curve. The x
axis is the standardized Dimension 1, the y axis is the standardized Dimension 2,
and color is the coefficient, with a reference cutoff drawn as a dashed white
contour. A second dimension adds its own slope AND the interaction of the two, so
the model gains three scale terms rather than two, and the surface can bend rather
than tilt. Add a second dimension when you have a reason to expect the two to
interact. Otherwise two separate one-dimension runs are easier to read and easier
to sample.

Four controls on the Dynamic Reliability: View Results screen set what the
figure draws, and an Estimand popup sets what it estimates.
Coefficient switches between Generalizability G(z) and Dependability D(z).
Credible interval (0-1) sets the band width, and Reference cutoff (blank = none)
draws the threshold line. Trials n' (blank = per-group median) sets the
replication count the coefficient is evaluated at; blank uses each stratum's own
median retained trial count, which describes the data in hand, and a number
projects the surface to a design you are contemplating. The grid itself is fixed
at 25 points per axis, spanning the observed range of the dimension within each
stratum. With two dimensions these are 625 points, and a corner of the surface can
lie where no participant is, so the values there are extrapolations; for gamma
analyses 17 and 18 at the
default run length they take about a minute per group, and the window does not show
that it is working. A gamma analysis 21 result has no surface; there the field reads Trials
n' (blank = 24, or observed) and sets the number of trial pairs at which each
participant is scored (Section 15.5).

The Estimand popup chooses between Typical person (delta_p = 0), a participant
with no residual deviation of their own, and Population average (lognormal),
which averages over the person-level residual scale. The two differ whenever
participants vary in residual variance, so say which surface you report.
In Gaussian analyses 26 and 27, each participant's coefficient uses that
person's fitted residual scale, standardized moderator values and observed
trial count under either surface setting. In analysis 27, also report the
coefficient definition and the number of occasions used for the projection. The popup
is disabled for the difference-score variants, except gamma analyses 15 and 16,
where it offers Population-marginal observation variance (the default) and
Typical-person observation variance (Section 15.6). In the others the surface is
fixed: in Gaussian analyses 12, 15, 17 and 18 the model has one residual SD per
event for all participants, given the moderators, and the surface uses it; it is the
typical-person surface in the other Gaussian designs and for the difference of
differences, and the surface averaged over the person dispersion (log-nu) or
residual-SD (location-scale) distribution for the gamma two-event difference
designs. In gamma analyses 17 and 18 all participants share one shape per event,
so there is no such spread to average over. The concurrent gamma location-scale
difference designs follow the same rule with one more term. Their residual variance is averaged over the
person residual-SD distribution, and the copula part of the cross-event
residual covariance is averaged over the person location effects, the person
scale effects, and the other location effects. In the per-participant table
that covariance is instead evaluated at each participant's own expected means
and residual SD. The export header names what each term averages over.
Earlier versions evaluated the copula part of the group surface at the typical
person. In the cases examined that gave a lower coefficient when the copula
correlation was positive and participants differed appreciably in residual SD,
by more at a larger copula correlation; the direction is not guaranteed when
participants differ little in residual SD.

That averaging is numerical, and at very wide spread among participants it can
end short of the accuracy the toolbox asks of it for some posterior draws.
Those draws keep the most accurate value computed, and the toolbox warns once,
naming how many draws were affected and how far apart its last two attempts
were. In the wide-spread cells examined, carrying the averaging much further
moved the covariance by at most 0.6% and the reported coefficients by at most
.00015, which is well below the precision at which reliability is reported, so
a warning on a few draws is a note about the fit's spread rather than a reason
to discard the surface. Two cautions. The distance the warning prints is the
gap between the last two attempts, and in one cell the value kept moving about
twenty times that far when the averaging was carried further, so read it as a
rough indication and not as a bound. Nothing caps it either, so a figure far
larger than the ones above is worth taking seriously, and a large share of
affected draws says something about the fit rather than about the arithmetic.

Under the gamma family (Section 15.4) the same popup carries two different
choices, because a gamma surface has no delta_p to set to zero.
Population-marginal surface (primary), the default, averages each posterior
draw's observation variance before the coefficient is formed: over the joint
person location and log-nu distribution under log-nu, and over the person log
residual-SD distribution under location-scale. Typical-person surface (zero
person effects), the companion, evaluates the observation variance at zero
person effects (the log-mean and log-nu effects under log-nu; the log
residual-SD effect under location-scale). Both surfaces retain the population
mean components at each dimension value (the person and trial main effects for
a one-facet run; the six main and two-way components for a trial-by-occasion
run) plus the pooled person-by-trial term or highest-order remainder. The
choice changes the curve, its caption, the residual row of the variance table,
and every export header; it never changes the per-participant table, whose
coefficients are a mixed target: the same population mean components at each
person's own dimension value, with that person's own effects entering only the
observation variance. The figure caption names the selected surface, and each
export header records it as `surface_target`. The selection in the viewer is
not written back to the `.psyrat` file: a new fit opens on the
population-marginal surface, and to store a different choice in a result, run
`psyrat_reprocess_gamma_result` with `'surface_target'`
([Appendix C](appendix-c_reprocessing.md)). A result stored that way reopens
on its stored choice.

A trial-by-occasion run adds two further controls. Reliability coefficient
offers Equivalence (occasion fixed), Stability (trial fixed), or Equivalence +
stability (both random) and defaults to the third. Occasions n' offers 1
occasion or Observed occasions and defaults to one, which is the coefficient
for a score measured on a single occasion rather than a composite.

Turning on Estimate subject-specific error variances adds a per-participant layer.
Each participant's own conditional coefficient is computed at their own position
on the dimension, scattered over the population surface, and tabulated alongside
it. The surface then serves as a reference against which individuals are read.

Availability, as implemented: dynamic reliability runs on the one-facet design
and, with an Occasion ID column, on the trial-by-occasion two-facet design. It
covers single scores and two-event difference scores, at the group level and
the subject level. It also covers the four-event contrast of Section 15.3, in
its person-specific form only. It cannot be combined with data splits. The gamma
family of Section 15.4 covers a subset of these, and [Chapter 16](16_analysis-reference.md)
gives the cell-by-cell picture. Under gamma the two non-difference
trial-by-occasion designs (analyses 14 and 27) are Restricted, in both
parameterizations: the variance components and pooled residual are not
recovered at level with few occasions. With any number of occasions the posterior means of
the variances are infinite, so PsyRAT withholds them and shows the intervals. The
coefficients held up better for
analysis 14: in the reviewed captures, whose scores averaged near 5.5 (Section 15.6),
they came out within about .03 (generalizability) and .06 (dependability) of the
truth, which is no bound. Both are biased low
for analysis 27, though participant ordering is kept. A notice says so when
you click Analyze ([Section 5.4](05_choosing-an-analysis.md#54-what-is-supported-and-what-carries-a-caveat)).

Sources: Rast and Clayson (in press), pp. 7 to 8, for the condition-specific
generalizability and dependability coefficients and the log-linear scale submodel
they are evaluated on.

## 15.3 Difference-of-differences (DoD)

An interaction contrast is a difference between two difference scores. A
researcher comparing the congruency effect between two blocks, or an
error-minus-correct difference between two tasks, is asking about the quantity
(ERP_1 - ERP_2) - (ERP_3 - ERP_4), and the psychometric properties of that quantity are
not those of any of its four constituents. Difference scores inherit the error of
both terms while canceling the shared variance that made each term reliable, and
a difference of differences applies that arithmetic twice.

PsyRAT estimates the four constituent scores jointly and forms the contrast from
their posterior draws, so the reliability of the contrast is computed from a model
of the four events rather than from four separate models.

For Gaussian data, the default family, part of the output of the group-level form
(analysis 9) is withheld, because the posterior means it needs do not exist. This
rule is not applied to the person-specific dynamic form (analyses 28 and 29). In
analysis 9, dependability is withheld at unequal
trial counts, and the table says so; entering four equal counts gives it. The
heatmaps and the residual variances are withheld at any counts. Generalizability
and both intraclass correlations stay. In recovery checks with equal counts,
dependability still came out too low, and its intervals covered the true value
less often than stated
([Section 9.4](09_viewing-results.md#94-difference-of-differences-results)).

Dependability of the
contrast keeps the between-trial variance of the contrast in the error term;
generalizability excludes that whole block. Because the contrast weights sum to
zero, a trial effect common to all four events cancels out of it, so what
dependability retains is trial variance that differs across the four events.
The two intraclass correlations reported alongside them are single-observation
quantities, computed at one trial rather than at the trial counts you entered.

| Control (Chapter 7) | Value |
|---|---|
| Estimate internal consistency of difference scores | Yes: 4-event DoD |
| Event Type | the column holding the four condition labels |
| Select Events | exactly four events |
| DoD Contrast... | assign ERP_1 through ERP_4 (required) |
| Occasion ID | (none), unless Dimension 1 and subject-specific error variances are both set |
| Estimate residual covariance for co-occurring events | No (a concurrent request is rejected, not ignored) |
| Estimate subject-specific error variances | No, unless Dimension 1 is also set |

The contrast mapping is not optional and has no default that PsyRAT will guess
for you. Set the events FIRST, then click DoD Contrast... on the Specify Inputs
screen and assign each of the four selected events to a slot: ERP_1 (first
minuend), ERP_2 (first subtrahend), ERP_3 (second minuend), and ERP_4 (second
subtrahend). Each event must appear once. Changing the event selection
afterward clears the mapping, so that a stale assignment cannot survive into a
run, and clicking Analyze without a valid mapping stops with a dialog telling
you to configure the contrast first.

Coverage requirements differ between the two forms of this design, and the
difference matters when you are deciding whom to drop. The group-level contrast
requires exactly four event types in the data but does not require any individual
participant to have all four, because its decision-study (D-study;
[Section 4.6](04_gtheory.md)) divisors are group-level trial counts. The person-specific dynamic form of Section 15.2 does require every
participant to have trials in all four events, because each participant's own
per-cell counts are that design's divisors and a missing cell leaves their
coefficient undefined. PsyRAT checks that before fitting and names the
participants who fail, which spares you a completed multi-hour run whose results
cannot be viewed.

Viewing a saved group-level DoD run opens the DoD Reliability Setup screen
rather than the usual View Results Setup. A saved run of the person-specific
dynamic form opens the Dynamic Reliability: View Results screen of Section
15.2 instead. For the group-level run, choose the group, confirm the four event
assignments, enter a trial count for each of ERP_1 through ERP_4, and click
Generate DoD Outputs. For a gamma result, also set Heatmap metric to Dependability
or Generalizability and choose Heatmap trial grid max.

The contrast is printed at the top, then the coefficient table for the trial
counts you entered, then, for gamma results only, two heatmaps. In the left
heatmap the x axis is the
trial count for ERP_1 and the y axis the trial count for ERP_2, with ERP_3 and
ERP_4 held at their entered values; the right heatmap does the same for ERP_3 and
ERP_4 with the first pair held fixed. Color is the selected coefficient
computed at the posterior mean of the variance components (a plug-in
estimate), on a fixed 0 to 1 scale. Cells with invalid components, invalid
denominators, or coefficients outside that range are gray; the raw values are
not clipped. Any warning printed with the summary table concerns that table's
posterior draws, not the heatmaps. Read the captions
beneath each panel, which name the counts
held fixed, because the same contrast produces different surfaces at different
fixed counts. What the pair of panels answers is where additional trials would buy
the most reliability: a steep gradient along one axis is an argument for
collecting more of that condition.

Two expectations about output size. The heatmaps evaluate the coefficient at
every point of a square grid running from 0 to Heatmap trial grid max, which
defaults to the largest observed trial count in the selected group plus 25. They
are computed at the posterior MEAN of the variance components rather than over
the draws, which is why they render quickly while the summary table above them,
which does use the draws, does not. Raising the grid maximum raises the cost
quadratically, so a maximum of 200 is four times the work of one at 100; the
viewer permits a maximum of 300. The variance-component table is small by
comparison: nine rows per group covering the contrast variances and the four
coefficients. For Gaussian data the two error-variance rows have no values, because
the posterior mean of the residual variance does not exist, and the dependability
row has none when the mean trial counts of the four events differ. Such cells are
empty in an .xlsx file and read NaN in a .csv file. Export DoD Var
Components writes the table for the selected group at
that group's observed mean trial counts, not at the counts you entered, so a
multi-group dataset means one export per group
([Chapter 9](09_viewing-results.md)).

Three estimand choices in this design are the toolbox's conventions rather than
entries in any published table, and they should be reported as such. First, the
four constituents are treated as not measured together, so all six error
covariances between them are zero; the contrast's residual variance
is the weighted sum of the four event residual variances. A concurrent variant
does not exist, and a request for one is refused rather than silently ignored.
Second, the off-diagonal entries of the between-trial covariance block are scaled
by the harmonic mean of the two trial counts involved, since the four events
rarely share a trial count. With equal counts this agrees with averaging the
shared trial positions in each event. With unequal counts the convention can
give a different D from the reliability of those physical event means. For
two events using the first n and m positions of a shared trial sequence, their
mean covariance is the single-position covariance divided by max(n,m).
PsyRAT instead divides by the harmonic mean. Give all four counts and identify
the convention when reporting D. Third, the intraclass correlations are
single-observation quantities and are labeled as such in the table and in the
window; they are not the coefficients at your entered trial counts. Where the
person-specific dynamic form is used, the viewer says beneath its
variance-component table that the events are treated as not measured together,
and the exported header repeats it, so the choice travels with the numbers.

Sources: Rocha et al. (2026), Table 6, for the two-event difference-score
coefficients this contrast generalizes; the four-event contrast and its scaling
conventions are the toolbox's, and are derived rather than tabulated there.

## 15.4 The gamma (scaled chi-square) likelihood family

The Gaussian likelihood is the right default for ERP amplitudes, which are
signed, roughly symmetric, and routinely negative. It is the wrong model for
quantities that are strictly positive and right-skewed, where the variance grows
with the mean. Single-trial time-frequency power is the clearest case: a normal
model placed on it puts probability mass below zero and misstates the variance at
both ends of the distribution.

The gamma family, in its scaled chi-square form, models such scores on their own
support with a log link. How the conditional variance relates to the mean depends
on the gamma scale parameterization, which is described below. With log-nu, the
conditional variance scales with the square of the mean. With location-scale, the
default on every design that supports it, it does not: each participant has one
conditional SD per event, and that SD does not change with the participant's mean
from trial to trial or from occasion to occasion. The parameters are estimated on
the log scale and converted back to the observed scale for reporting, so the
reliability coefficients remain comparable in meaning to their Gaussian
counterparts even though the model underneath is different.

| Control (Chapter 7) | Value |
|---|---|
| Observation likelihood family | Gamma |
| Gamma scale parameterization | Automatic (recommended) |
| Estimation engine | Automatic (recommended) or CmdStan only; a forced native engine is refused under gamma |

Every score in the measurement column must be strictly positive. PsyRAT checks
this before estimation and stops on any value at or below zero, naming the
column. Shift or transform the scores, or switch back to Gaussian, if your data
include zeros or negatives. Do not shift a distribution to clear the check
without a reason to defend, since the amount you add changes the mean-variance
relationship the family is there to represent.

Gamma scale parameterization decides which quantity the dispersion submodel is
built on, and its two named options are different estimands rather than two
views of one fit. Log-nu models RELATIVE dispersion, a constant coefficient of variation, so a
contrast on it blends amplitude with error. Location-scale models the absolute
residual standard deviation directly, which is what you want when the output will
be read as precision, as individual error variance, or against a Gaussian analysis
of the same data. Leave the control on Automatic unless you have a specific reason
not to; the paragraph after this one names a case that needs a second fit. Automatic
selects location-scale on every design that supports it and
log-nu on the rest, and it is the only setting that does not require you to know
which designs are which. Under the Gaussian family Automatic and Log-nu are
ignored, but Location-scale is rejected and stops the run, so leave it on
Automatic there too. One gamma design is the exception: analysis 21 (Section
15.5) runs only when Location-scale (absolute residual SD) is chosen explicitly,
and a run left on Automatic stops with a message that names this control.

If an event is noisier where its mean is higher, the location-scale default can
give a G and a D that are too high for that event. We simulated eight data sets for
analysis 10 with events from separate trials, 70 participants, and 15 trials on each
of four occasions. The conditional SD was proportional to the mean, at about one
third of it for one event and two thirds for the other. For the noisier event,
G across trials and occasions averaged .77 (true value .68) and D averaged .74
(true value .63); both were too high in all eight data sets. This result is limited
to the noisier event: D of the difference score was not too high on average (.57,
true value .59). In such a case, fit log-nu as well and report both results. The
designs that accept only location-scale, named in the caution below, do not allow
this comparison.

> CAUTION. The default changed on August 7, 2026. Before that date, gamma runs
> used the log-nu parameterization everywhere. They now default to location-scale
> on every design that supports it. A script or a saved configuration that did not
> name a gamma scale parameterization therefore fits a DIFFERENT estimand today
> than it did before that date, and the two results are not comparable. Runs from
> August 3, 2026 onward stamp the resolved setting into the saved result and into the
> `*_runconfig.json` sidecar, so replaying one of those uses the same parameterization.
> A sidecar written before August 3, 2026 carries no gamma scale
> parameterization at all, and replaying it takes the CURRENT default, silently. To reproduce an older
> gamma run, pass `'gammascale', 1` explicitly to `psyrat_run` (see
> [Chapter 14](14_scripting.md)) or select Log-nu (relative dispersion / CV) in the
> GUI. The exceptions are the location-scale-only designs, which reject an
> explicit log-nu request. These include the subject-level dynamic difference score, the
> group-level and participant-level two-facet dynamic differences (analyses 15 and 16), the
> subject-level dynamic concurrent difference scores of Section 15.5, and the
> person-specific dynamic difference of differences. Two groups still default
> to log-nu and are unaffected: the static concurrent difference designs, and
> the group-level one-facet and test-retest designs (analyses 1 to 5), which have
> no location-scale form. In analyses 1 to 4 the choice would make little difference.
> In the test-retest design (analysis 5) it would change G and D. Analyses 17 and 18
> gained their gamma arm later, and it is log-nu only.

The provenance block below is the one written into the variance-table export
of a gamma run of the dynamic one-facet design (Section 15.2) on
`test_data/manual_power_concurrent.csv`, a simulated single-trial power dataset
that ships with the toolbox. The lines are as the export wrote them on
2026-09-25 from that archived fit; the CSV form wraps a line that contains a
comma in quotation marks, and those are omitted here. Above these lines the
export also carries the interval width, the Estimand line, and a line that
starts `Active summary contract`, which records the `surface_target` of
Section 15.2.

```text
Seed: 12345
Analysis: ic_dynrel
Estimation engine: cmdstan
Likelihood family: Gamma / scaled chi-square (observed-score-scale variance components)
Gamma scale parameterization: LOCATION-SCALE (log residual SD). The residual is modeled directly as sigma(z) rather than through the dispersion nu, so the dimension slope b_sigma is a pure residual-SD effect. This is a DIFFERENT ESTIMAND from the log-nu parameterization (gammascale=1); results from the two are not comparable.
Gamma dispersion (person log residual-SD SD, s_sd): median 0.216
Gamma mean-scale correlation (rho_p,sigma): median 0.376 - estimated and reported, but it does NOT enter the observed-scale conversion, because the residual is independent of the mean under this parameterization
Marginal residual correction factor F = exp(2*s_sd^2): median 1.098 (F = 1 is the homogeneous-residual plug-in)
Gamma dynamic reliability (location-scale): every signal component carries exp(2*alpha(z)), but the residual also carries an amplitude-FREE term exp(2*log sigma(z) + 2*s_sd^2) that the signal side has no counterpart for, so BOTH the mean slope (b) and the residual-SD slope (b_sigma) move the conditional coefficient. The mean-slope cancellation that holds under the log-nu parameterization does not hold here; report both slope posteriors.
Priors: PsyRAT defaults
Early-workflow Rhat/ESS check: passed
Final-inference readiness: unassessed (quantity-specific MCSE and uncertainty calibration required)
Diagnostic source/precision: unrecorded; re-diagnose saved chains
Divergent transitions: 0
```

The third of those diagnostic lines is what an archived result fitted before
the diagnostics record existed prints; a fit made under this release prints
instead one line per fit naming the source of its diagnostics and the
precision they were read at. The prior line has changed since that export. For
an archived result of gamma analyses 1 to 14 or 25 to 27 that used the default
priors of its time, it now adds "(prior center of the mean score fixed at 5.5)".
A fit of these analyses, or of 17 or 18, made under this release prints "Priors:
PsyRAT defaults" and names its prior centers in a line of its own. An export made under this
release also has a line with the largest R-hat and the smallest effective sample size, above
the divergent transitions.

Read the header of any exported table to confirm what actually ran. The seed,
engine, prior line, and the check verdict with its readiness and
diagnostic-source lines appear on every export; the family
line appears for non-Gaussian runs, and a scale line appears when
location-scale was resolved (a run resolved to log-nu carries no scale line,
so consult the sidecar's design block for that case). The header is the record
to quote in a methods section, and what it prints is what the model used, not
what you requested, which is the distinction that matters when Automatic did
the choosing.

One convention of the gamma subject-level designs belongs here, because it
decides what a participant's own coefficient means. A person-specific
coefficient needs a person-specific residual, and under the log link that
residual has two parts: the participant's own conditional variance, which the
model evaluates at their own mean and dispersion effects, and the person-by-trial
term of the mean surface, which the model carries once for the population. PsyRAT
pools the population form of that second term into every participant's residual
rather than rescaling it by the participant's own mean effect, a toolbox
convention. The choice keeps the per-participant residual on
the same footing as the group residual, which carries the same term, at a known
price: the pooled term understates the residual, and so overstates the
dependability coefficient, for a participant whose mean effect lies above the
population value, and does the reverse below it. For generalizability the distance
from the population value matters more than the side: compared with the participant's
own share of the person-by-trial term, the pooled term is too large near that value,
which understates the coefficient, and it can be too small far from it. The export header of a run that pools
records the convention in a line marked POOLED, so it travels with the numbers.

The two-facet subject-level designs (test-retest analysis 25 and its dynamic
form 27) carry the person-by-trial and person-by-occasion terms as their own
components and pool the highest-order person-by-occasion-by-trial remainder of
the mean surface instead (a toolbox convention; it is the same term the group
residual carries by subtraction). In every gamma subject-level design the
per-participant residual is a mixed target. The population mean components are
retained at the participant's own dimension value in the dynamic designs, and
at the population intercept in the static ones. The participant's own effects
enter only the observation variance.

Which scheme a saved result was produced under is decided by its stored
`gamma_target` marker (`gamma_target_version` 2 names the pooled scheme), not
by when it was saved. A two-facet result (analysis 25 or 27) without the marker is summarized and labeled
under the earlier observation-only scheme rather than silently pooled; its
header says so in a line marked LEGACY, followed by a line that lists the
target identifiers the design implies (surface target, reference target,
subject target, remainder scheme, parameterization, count source, surface
count source), labeled as unstamped. Under that scheme the remainder is
omitted, so per-participant coefficients can be larger than under the pooled
scheme; a zero remainder makes the two coincide and serves as an equality
check. To relabel such a file under the pooled scheme, reprocess it as
described in [Appendix C](appendix-c_reprocessing.md). Report the scheme named
in the header when you report per-participant gamma coefficients.

Status: gamma is shipped, on CmdStan only, for a subset of the designs in
this chapter, and most of that subset is Supported. The exceptions carry the
labels of Section 5.4. Three two-facet designs with an occasion facet
(analyses 14, 25, and 27) are Restricted under gamma in both parameterizations,
because with few occasion levels their variance components and pooled residual
are not recovered at level. The posterior means of their variances, and of the standard
deviations and SEMs formed from them, are infinite with any number of occasions, and PsyRAT
withholds them. The residual standard deviation sigma(0) has a finite mean and keeps it. In the
reviewed captures of analyses
14 and 25, whose scores averaged near 5.5 (Section 15.6), generalizability and
dependability came out within about .03 and .06 of the truth, which is no bound; both
are biased low for analysis 27. The Analyze notice, the viewer,
the saved figures, and every export header repeat these recovery results. That averages are
withheld is said in the notice, in the export headers and in the windows with the values.
The concurrent difference designs of
Section 15.5 with a per-participant dispersion (analyses 7, 8, and 10 with
`dispersion` 1) are Experimental, the same designs with one dispersion parameter
per event for all participants (7 and 10) are Tractability checked. Gamma
location-scale analysis 20 is
Development-only. Gamma location-scale analyses 15 and 16 have coefficient-specific recovery
results in Section 15.6. Gamma location-scale analysis 21 runs in a narrower scope
with the evidence described at the end of Section 15.5. Gamma location-scale
analysis 29 has no single label: Section 5.4 gives its result for each
coefficient, from one simulated data set. The native MATLAB engines are family-blind, so the
toolbox pins every gamma run to CmdStan rather than risk fitting a gamma request
as a Gaussian model; a gamma run fails on a machine without CmdStan instead of
falling back. Gamma is permanently unavailable for the split designs, because a
split score is the mean of several items and the scaled chi-square mean-variance
relationship does not hold on a mean. Gamma analyses 17 and 18 use one shared shape per
event at the selected moderator. Analysis 17 is Experimental. Analysis 18
is Development-only. Analysis 22 remains unavailable under Gamma.
[Chapter 16](16_analysis-reference.md) lists the combinations, and a request for
one that is not implemented is refused before sampling starts, with a message
naming the design.

### How well G and D are recovered with few occasions (gamma analyses 10, 15, 16 and 18)

**In short.** With two to four occasions, D across occasions depends heavily on the
priors of these models. In the simulated data below, 16% to 64% of its estimates were
off by more than .10, depending on the design. For G across occasions it was 10% to 35%.
Report both with their 95% intervals, the number of occasions and the priors. G and D
within one occasion came out close to the truth on average, except in analysis 10 with
separate trials and few occasions, where they were .03 to .11 too high. Give them as
well, but not instead: they say how well other trials of the same occasion would repeat
the score, and nothing about another day. PsyRAT prints a caution beside D across
occasions when fewer than five occasions were fitted. G across occasions is uncertain
then as well, even where no caution stands beside it.

**The simulated data**

- They come from the models themselves, so their G and D are known. Each data set has
  one group and no missing trials. The event means lie between 4 and 9 on average and
  between about 3 and 12 in single data sets. The data sets for analyses 10 and 18
  were fitted with the prior center of 5.5 that earlier versions used; with the
  center taken from the scores their averages differ by less than .01.
  Those for analyses 15 and 16 already took the center from the scores. The results
  hold for scores in any unit.
- Analysis 10 ran in its default forms: location-scale for events from separate trials,
  and one dispersion per event for events from the same trials. In the data for separate
  trials the trial effects of the two events were uncorrelated.
- The rows for analyses 15, 16 and 18 are for the group at a moderator value of zero.
  The coefficients that analysis 16 gives for single participants were not tested. The
  data for analysis 18 come from three sets of planted values with different residual
  correlations (−.5, 0, and .6); the table gives averages.
- A data set was left out when its fit missed a convergence limit. None of the 700 fits
  of analysis 10 with separate trials had a divergent transition. The rows for analyses 15
  and 16 were fitted with the sampler that these analyses had before, which has the same
  posterior as the present one.

**How to read the tables.** Each cell gives the planted value, the average estimate
(posterior mean), and the share of data sets in which the estimate was off by more than
.10. *Trials in the score* is the number of trials per event for which G and D were
computed. It equals the number simulated per occasion.

| Analysis | People × trials × occasions | Trials in the score | Data sets used | D within one occasion | D across occasions, score from one occasion | D across occasions, average of n occasions |
|---|---|---:|---:|---|---|---|
| 10, separate trials | 40 × 15 × 2 | 15 | 199 of 200 | .61 → .67, 31% | .29 → .21, 44% | .43 → .32, 64% (n = 2) |
| 10, separate trials | 70 × 15 × 4 | 15 | 500 of 500 | .61 → .64, 8% | .29 → .25, 16% | .58 → .51, 33% (n = 4) |
| 10, same trials | 32 × 12 × 3 | 12 | 200 of 200 | .82 → .81, 2% | .43 → .35, 44% | .65 → .55, 52% (n = 3) |
| 18 | 36 × 20 × 2 | 20 | 200 of 200 | .85 → .85, 1% | .39 → .37, 32% | .56 → .50, 37% (n = 2) |
| 15 and 16, low D | 40 × 50 × 2 | 50 | 200 of 200 | .95 → .95, 0% | .28 → .41, 58% | .43 → .55, 60% (n = 2) |
| 15 and 16, high D | 40 × 50 × 2 | 50 | 198 of 200 | .95 → .95, 0% | .50 → .46, 35% | .66 → .61, 32% (n = 2) |

| Analysis | People × trials × occasions | Trials in the score | Data sets used | G within one occasion | G across occasions, score from one occasion | G across occasions, average of n occasions |
|---|---|---:|---:|---|---|---|
| 10, separate trials | 40 × 15 × 2 | 15 | 199 of 200 | .63 → .70, 35% | .33 → .32, 25% | .49 → .46, 35% (n = 2) |
| 10, separate trials | 70 × 15 × 4 | 15 | 500 of 500 | .63 → .66, 10% | .33 → .34, 11% | .64 → .64, 10% (n = 4) |
| 10, same trials | 32 × 12 × 3 | 12 | 200 of 200 | .86 → .86, 0% | .55 → .50, 27% | .76 → .71, 17% (n = 3) |
| 18 | 36 × 20 × 2 | 20 | 200 of 200 | .88 → .88, 0% | .63 → .58, 28% | .76 → .71, 23% (n = 2) |
| 15 and 16, low D | 40 × 50 × 2 | 50 | 200 of 200 | .96 → .96, 0% | .60 → .59, 27% | .74 → .72, 18% (n = 2) |
| 15 and 16, high D | 40 × 50 × 2 | 50 | 198 of 200 | .96 → .96, 0% | .62 → .61, 27% | .75 → .74, 20% (n = 2) |

**Within one occasion** (equivalence) the average estimate was within about .03 of the
planted value, except with separate trials and two occasions. The 95% intervals held it
in only 88% to 92% of the data sets with separate trials and two occasions and of
analyses 15 and 16 with two occasions. In nearly all of these misses the whole interval
lay above the planted value. For analyses 15 and 16 a separate calculation gives 93% to
95%, and part of the difference is chance. For separate trials and two occasions it
gives 92% to 93%. In the other rows the intervals held it in 94% to 99%.

With separate trials and few occasions both coefficients come out too high: by about .03
on average with four occasions and by .06 to .07 with two (40 participants and 15
trials), where 31% to 35% of the estimates were off by more than .10. In smaller data
sets with two occasions the error was .04 (24 with 24 participants and 12 trials) and
.10 to .11 (24 with 12 participants and 8 trials) for a score from 15 trials. A separate
calculation for 40 participants, two or three occasions and 8 to 30 trials gives .03 to
.09 for a score from as many trials as were recorded.

These coefficients are not test-retest reliability. The viewer for analysis 10 opens
with them (*Equivalence*). The viewer for analyses 15, 16 and 18 opens with
*Equivalence + stability*, which is G or D across occasions. Both viewers report a score
from one occasion until you choose an average: *Multi-occasion composite* for analysis
10 and *Observed occasions* for analyses 15, 16 and 18.

**D across occasions** was not recovered well with two to four occasions. For a score
from one occasion its average error was .03 to .13 (before rounding), and 16% to
58% of the estimates were
off by more than .10. For the average over the fitted occasions the error was .05 to
.12, and 32% to 64% were off by more than .10. A few occasions say little about how much
occasions differ, and almost nothing about whether the shifts of the two events go
together. The priors then decide much of the estimate. The 95% intervals show this
uncertainty: on average they were .32 to .62 wide, and they held the planted value in at
least 95% of these data sets.

The size and the direction of the error depend on the true occasion effects, which you
do not know. With two to four occasions the estimates in analyses 10 and 18 were too low
on average. In analyses 15 and 16 they were too high for one set of planted values and
too low for the other, although the two sets differ only in how the occasion shifts of
the two events correlate. For analysis 18 with two occasions, a separate calculation
gives estimates that are .14 to .15 too low on average when the true occasion SDs are
half as large as the planted ones, .11 to .13 too low when the shifts of the two events
go together (correlation .5 instead of −.3), and .12 to .13 too high when the SDs are
twice as large. Do not use the tables to rank the analyses.

More participants or more trials do not remove the error. They narrow the interval
around a value that is off: in a calculation for separate trials with 20 trials and four
occasions, the 95% interval of D for a score from one occasion held the true value in
97% of the data sets with 40 participants and in 91% with 400.

**G across occasions** leaves out the shift that all participants share. With two or
three occasions it was .05 to .06 too low on average in analysis 10 with the same trials
and in analysis 18, and 17% to 28% of those estimates were off by more than .10. In the
other rows its average error was about .03 or less.

The tables give G and D across occasions as equivalence and stability together. The
coefficients of stability alone behaved in the same way.

**Values that PsyRAT prints for the same trials.** For events from the same trials,
analysis 10 obtains G and D from a small simulation for each posterior draw. The tables
give exact values for the same draws. In the 200 data sets with three occasions, the
printed D across occasions was .014 to .016 higher on average and the other coefficients
in the tables differed by less than .01. The printed intervals were 2% to 13% wider.

**SEMs.** The SEMs that analysis 10 prints for each event and analysis 16 for each
participant were not compared with known values. An absolute SEM across occasions
contains the same occasion variance as D and shares its problem. For events from the
same trials, the intervals of these SEMs come from the small simulation described above.
In a separate calculation the upper limit of the SEM across occasions (score from one
occasion) was too low on average: by 7% to 8% with 32 participants and three occasions,
and by 12% to 16% with 12 participants, two occasions and a dispersion for each
participant. Treat it as approximate.

**Limits.** The tables cover the planted values and sample sizes that they list, for one
group and complete data. The Gaussian versions of these designs were not part of this
check. Few occasions limit their D too ([Appendix
E](appendix-e_two-occasion-dependability.md)).

Sources: Rast and Clayson (in press) for the location-scale formulation the gamma
scale submodel follows; the observed-scale conversions and the parameterization
defaults are the toolbox's conventions.

## 15.5 Residual coupling for co-occurring events

Two events recorded on the same trials are not independent at the residual level.
Ipsilateral and contralateral measurements from one epoch, or two components
scored from one waveform, share whatever trial-level noise the epoch carried, so
the residual for one is informative about the residual for the other. A difference
score built from such a pair has less error variance than the sum of its parts
implies, because part of the noise cancels in the subtraction.

Fixing that covariance at zero when the events genuinely co-occur therefore biases
the difference-score coefficient downward, while estimating it lets the model use
the cancellation the design provides. The opposite error is available too:
estimating a residual covariance for events measured on separate trials fits a
parameter that should be zero and spends sampling effort on it.

| Control (Chapter 7) | Value |
|---|---|
| Estimate internal consistency of difference scores | Yes: 2-event difference |
| Estimate residual covariance for co-occurring events | Yes |
| Residual correlation | Population (shared), or Per-subject |
| Estimate subject-specific error variances | No, or Yes |
| Dimension 1 (dynamic) | (none), or a covariate column |

Set Estimate residual covariance for co-occurring events to Yes only when the two
events were scored from the same trials. No, the default, fixes the
within-person residual covariance at zero, which is the correct model for
events measured on separate trials. A four-event contrast (Section 15.3)
rejects a request for residual covariance outright rather than ignoring it.

Under the gamma family, a residual-covariance run also needs the Statistics and
Machine Learning Toolbox, even though CmdStan does the sampling: the results of
analyses 7, 8, and 10 are read through a Gaussian copula that calls `normcdf`
and `gaminv`, and analysis 21 calls `tiedrank` in its marginal diagnostics.
Without it, preflight refuses the run before anything is compiled
([Chapter 16](16_analysis-reference.md)).

The Residual correlation popup on the Specify Inputs screen chooses between
one residual correlation shared across participants and a separate residual
correlation per participant. It has an effect on two designs, the one-facet and two-facet
subject-level concurrent dynamic differences, which require four things at
once: difference scores on, subject-specific error variances on, residual
covariance on, and a Dimension 1 column selected (the two-facet form also
requires an Occasion ID column). The popup stays disabled until the first three
of those are set in Specify Processing Preferences, and a Per-subject selection left over from an
earlier configuration is reset to Population for any run that does not qualify,
so the setting cannot leak into a design with no per-participant correlation to
estimate. Population (shared) is the default and the one to use unless each
participant contributes enough paired trials to identify a correlation on their
own.

The window below is from a run of the one-facet subject-level concurrent
dynamic difference under the gamma family, which is fitted in two stages
(described below), on
`test_data/manual_power_concurrent.csv`, a simulated dataset that ships with
the toolbox: theta-band and alpha-band power scored from the same trials, with
one questionnaire-style score per participant as the dimension.

![The Dynamic reliability: variance components window for a two-stage (modular cut posterior) run, with the on-screen disclosure beneath the table.](images/viewer_dynrel_varcomp_note.png)

The variance-component window lists one row per component with its name, its
symbol, a point estimate, and a credible interval. The coupling appears as
Residual correlation (events), symbol rho_e,12, alongside the residual covariance
it implies at the mean of the dimension. Under the Gaussian family, the
per-subject variant reports the population-average correlation in that row and
adds a Between-person SD of residual correlation row, symbol SD(rho_e,s), for
the spread across participants; gamma analysis 21 has its own two rows,
described below. A run fitted by the two-stage procedure described below renames
the row Copula residual correlation (events), symbol rho_e,12(copula), and
omits the implied-covariance row. A note beneath the table says what that
means, and the exported header carries the full provenance the note points at.
Gamma analyses 17 and 18 use the same symbol for the correlation of their joint
model, in the rows Joint latent Gaussian copula correlation (17) and Shared
Gaussian copula correlation (18).
Read the correlation against the residual standard deviations in the same
table rather than on its own, since a large correlation between two small
residuals moves the coefficient very little.

Two disclosures belong on this page.

> EXPERIMENTAL. Convergence of the concurrent difference designs under the
> gamma family with per-participant residual dispersion has been checked for few
> sample sizes only; exported tables carry an EXPERIMENTAL flag in their headers.

An earlier program
for these designs used a wrong slope, and the one check run with it did not reach
acceptable convergence diagnostics, also when the simulated sample and trial counts
were raised. With the corrected program, all 240 fits of analysis 8 to simulated data
with 60 participants and 40 pairs of trials passed the convergence check. Other sample
sizes have been checked much less, so judge your own
run on its own convergence verdict, its divergent-transition count, and the
per-parameter diagnostics before interpreting anything. The
subject-level form has no non-experimental alternative, because a per-participant
coefficient requires a per-participant dispersion term. The group-level forms
default instead to one dispersion parameter per event, shared by all participants,
which samples well enough to be usable. For analysis 7 that rests on one
simulated dataset at one choice of
sampler settings. For analysis 10, which now samples cell totals, it rests on
200 simulated data sets with 32 participants, 12 trials and three occasions, of which
none had divergent transitions with 2,000 saved draws in each of four chains (the
default is 5,000). With a
dispersion for each participant, analysis 10 had none in 24 small
simulated data sets at the default run length. In 55 others with three occasions, fitted with
an earlier version of the sampler, G and D across occasions were .02 and .06 too low on average. Neither status carries an on-screen label, which is a
reason to export the tables rather than read numbers off the screen.

The second disclosure concerns how the coupling is estimated for the subject-level
dynamic concurrent designs with a shared correlation (analyses 19 and 20) under
the gamma family. Those runs are fitted in two
stages: the first fits the per-event models with no coupling term at all, and the
second estimates the residual correlation conditionally on the draws the first
retained. Nothing from the second stage feeds back into the first. The
correlation therefore inherits the first stage's uncertainty, but the copula
stage cannot inform the margins in return: the margins' posteriors are those
of an uncoupled fit, and no interval in the table is a full joint-posterior
credible interval. Read its point estimate as conservative; the export header
does not carry this point. The viewer prints a short note beneath the
variance-component table and points at the exported header for the full
statement. The two-facet member of the pair (analysis 20) is Development-only
under gamma (Section 5.4): with two occasions its D came out far too low in
simulated data, no completed external reference fit stands behind it, unlike
its one-facet sibling. Do not report from it; the results window, the figure, and
every export say so. Use it only to compare against a one-facet run on
the same data.

### Per-participant residual correlation under gamma (analysis 21)

Under the gamma family, the one-facet design with a per-participant residual
correlation is fitted by a three-stage estimator whose numerical method was
fixed before its feasibility study was scored (the frozen specification
gamma21-freeze-v1). The first stage fits the Gamma margins of analysis 19 in
CmdStan, with no coupling term. The second keeps 32 equally spaced saved draws
from each chain and, conditionally on each of them, draws every participant's
residual (Gaussian-copula) correlation together with the location and spread of
those correlations in the population, on the Fisher-z scale. The third gives
each participant's generalizability (G) and dependability (D) of the event
difference over n trial pairs. The signal is the population variance of the
person contrast at the participant's moderator value. The error adds the
population person-by-trial variance of the contrast and the participant's own
residual variance of one difference, computed from that participant's location,
residual SDs, and correlation, with the within-trial residual covariance
averaged over future trial effects; D also counts the trial variance of the
contrast. As with analyses 19 and 20, nothing from the later stages feeds back into the margins,
so the result is a cut posterior and its intervals are not full joint-posterior
credible intervals.

To run it from the GUI, set everything analysis 19 needs, set Residual
correlation to Per-subject, set Observation likelihood family to Gamma, and set
Gamma scale parameterization to Location-scale (absolute residual SD). This
design does not take Automatic: a run left on Automatic stops with a message
that names that control. In a script, pass `'family', 'gamma', 'gammascale', 2`
with the analysis 21 arguments of [Chapter 16](16_analysis-reference.md).

The design runs only in the shape its feasibility study had: one visit, two
events scored from the same trials, one Dimension 1 column, and no group
column. A group column, a Dimension 2 column, an explicit `adapt_delta` or
`max_treedepth`, and within-chain threading are each refused before sampling,
with a message that names the setting, because the margins use the method's own
sampler settings (target acceptance 0.90, maximum tree depth 10,
initialization radius 0.1). Choosing a single group with Select Groups
(`'whichgroups'` in a script) keeps the group column assigned, so that run is
refused too; to analyze one group, use data that hold only its rows, and the
dimension is then standardized within that group. The number of participants, trial pairs, chains,
warmup and saved iterations, and most priors are yours to set, within the
method's minimums: two chains (the GUI and `psyrat_run` require three), one warmup iteration,
64 saved iterations per chain, and two trial pairs for every participant. The
toolbox defaults of 5,000 warmup and 5,000 saved iterations are outside the
evaluated configuration described below. The two priors of the stage that combines the participants' residual
correlations are fixed, both on the Fisher z scale: a standard normal prior for the center, and a
half Student t prior (3 df, scale 1) for the spread. That stage also has a limited range. When the residual
correlation of a typical participant is very high, from about .9 by a rough estimate, the run can end without a
result.
Trials are paired
by their order within each participant and event, so each participant needs the
same number of trials for both events; unequal counts are refused. An Occasion
ID column makes the design analysis 22, which stays unavailable under gamma.

The method has one numerical retry, shared by its stages. If the margins fail
their checks (any divergent transition, any iteration at the tree-depth limit, a
chain E-BFMI below 0.30, a monitored quantity that is not finite or does not
move in every chain, a rank-normalized, folded, split R-hat above 1.05, or a
bulk effective sample size below 100), or a chain process ends with an error
code of its own (1 to 128), or the chain files are not usable output of the
requested fit, they are fitted once more with twice the
warmup and saved iterations, a target acceptance of 0.95, and a new seed. If the second
stage fails its numerical checks instead, it is run again on the same margins
with twice as many retained draws and finer grids. Otherwise, coefficients that
are not usable at the base integration orders are recomputed at higher orders.
Nothing is fitted a third time, and the automatic refitting of other designs
does not apply. Any other error (for example, CmdStan cannot be found, the model
does not compile, a chain is stopped from outside, or a chain file cannot be
opened) stops the run with its own error identifier and does not use the retry.
On Linux and macOS a chain stopped from outside ends with a code above 128 and
is recognized as stopped. On Windows the program that stops
it sets the code, and PsyRAT has not tested that case there, so such a chain may
be counted as a failed attempt instead. A run that still fails reports no
participant G or D. A GUI run of one measurement column, or a scripted run with
`'interactive', true`, saves a record that says which stage failed and why. A
scripted run with the default `'interactive', false` stops with
`psyrat:modelDidNotConverge` and saves nothing, and a GUI run over several
columns writes an error report for that column and moves on to the next.

The participant table gives each participant's G and D as a posterior median
with a central interval (95% by default), at 24 future trial pairs, the score
length the feasibility study evaluated in both of its arms. To score another
length, use Trials n' (blank = 24, or observed) in the viewer or the `'obs'`
option of `psyrat_dynrel_summary` in a script: observed (`'observed'` in a
script) uses each participant's own number of observed pairs, and a positive
number, rounded to a whole number of pairs (at least 1), applies to every participant. In a script,
an empty value (`[]`, `''` or `""`) scores the default. The viewer clears any
other entry and scores the default. At any length other than 24, G and D come from
the same formulas without that evidence. The participant note, the figure
caption, and the export header give both the scored length and the number of
complete pairs each participant contributed to the fit. A median or interval end
point that does not resolve numerically is left empty, and the note counts the
participants affected. The variance-component window has two rows, the location and the spread
(SD) of the participant correlations in the population on the Fisher-z scale;
the variance components of the Gamma margins are not tabulated. A note beneath
the table says that both rows come from the fitted pairs, whatever the score
length, and gives the spread statistic with the decision described below or the
reason none is made. The figure plots
each participant's G or D at their moderator value. There is no reliability
curve over the moderator, no intraclass correlation, and no standard error of
measurement, because the method defines participant G and D only.

The posterior median of the population spread is the statistic the feasibility
study evaluated for detecting variation of the residual correlation between
participants, and every completed run reports it. The calibrated decision is
made only for a result that matches the evaluated configuration in design size,
sampler settings, and priors (80 participants, 24 or 40 complete pairs each, four
unthreaded chains, 750 warmup and 500 saved iterations, default priors) and
whose chain files record CmdStan 2.36.0, the build the cutoffs were calibrated
on, or 2.38.0. All 998 calibration fits were rerun
with 2.38.0 on the cluster the calibration ran on, and every draw, every
statistic and both cutoffs were identical; the rerun is not a new estimate of
the false-positive rates reported below. Variation is then detected when the
statistic is strictly above the cutoff for the fitted pair count (0.1277 at 24
pairs, 0.1044 at 40). Under any other build, including the CmdStan 2.40.0
that PsyRAT requires and patch releases of the calibrated versions, the result reports
the statistic and states that no decision is made, because that build has not
been shown to reproduce the calibration. A run
outside the
evaluated configuration reports participant G and D without the study's
evidence, and the statistic without a decision. The configuration label
compares design size, sampler settings, and priors only. It cannot check
whether your data resemble the study's.

The feasibility study simulated 1,350 datasets of 80 participants from one
Gamma location-scale generator with a median participant residual correlation
of 0.40, fitted each dataset at 24 and at 40 complete pairs (2,700 fits; CmdStan
2.36.0, four chains of 750 warmup and 500 saved iterations, default priors), and
scored a new 24-pair difference. In the 550 datasets whose participant
correlations varied (SD 0.30 on the Fisher-z scale), variation was detected in
all 550 at both pair counts (one-sided 95% lower bound 99.46%). In the 800
datasets without variation, it was detected in 17 at 24 pairs (2.12%; one-sided
95% upper bound 3.17%) and in 18 at 40 pairs (2.25%; upper bound 3.32%). Across
pair counts, spread settings, and the two coefficients, the dataset average of
the median signed error of participant G and D ranged from -0.0039 to +0.0028,
the average 90th percentile of absolute error from 0.062 to 0.077, and the
average coverage of nominal 95% intervals from 93.4% to 94.7%. In one fit at
each pair count, one participant G and one participant D, each a point estimate
and its interval, were left empty. The toolbox code reproduces the frozen method
on the study's archived pilot fits. These results describe one generator in one
configuration. They do not establish recovery or calibration for other designs,
sample sizes, or data.

Sources: Rocha et al. (2026), Table 6, for the two-event difference-score
coefficients; the residual-coupling parameterizations, the two-stage and
three-stage procedures, and the status flags are the toolbox's conventions.

## 15.6 Priors, and what they assume about your scale

Bayesian variance-component estimation needs priors, and PsyRAT supplies a set of
weakly informative ones so that a first run needs no decisions about them. Those
defaults for the Gaussian family are weakly informative ON THE MICROVOLT
SCALE. They are not scale-free. The single-occasion model's between-person
prior, for example, is a half-Cauchy with scale 40 (the test-retest model's is
10), generous for standard deviations of a few microvolts but informative for a quantity measured in thousands of units, and
informative in the wrong direction for one measured in thousandths.

The gamma family's priors live on log scales, and two of their centers move with
your data. The prior for the typical score of an event (the expected score of an
average person on an average trial and occasion) is centered at the mean of that
event's scores in the fitted group, with 95% of it between about 0.4 and 2.7
times that mean in analyses 1 to 18 and 25 to 27, and between about 0.2 and 4.3
times that mean in analyses 19 to 21, 28, and 29. The prior for the residual SD
follows from that center. The prior therefore depends neither on the unit of the
scores nor on the other events and groups in the file, and G and D do not depend
on the unit. The slope priors of the dynamic-reliability analyses sit on the
standardized-predictor scale.

The size of the numbers still matters in two ways. Tables print SDs and SEMs
with two decimals. And most chains start near a score of 1, so with mean scores
in the millions, or as small as power in volts squared, a chain can need more
warmup or fail the first convergence check. One constant that brings the scores
to an ordinary size solves both, for example microvolts squared instead of volts
squared.

Versions up to 0.1.1-beta centered that prior at 5.5 in analyses 1 to 14 and 25
to 27, whatever the scores were. The size of the error was measured with the
present models and the old center. In simulated data for analyses 10 and 18 with
two to four occasions, scores ten times as large or as small gave values of G
and D across those occasions that were .11 to .45 lower (.23 to .54 in one data
set analyzed with analyses 5, 10, 14 and 25). With separate trials, scores ten
times as small also gave values within one occasion that were .27 to .30 higher,
and with two occasions scores ten times as large gave values about .11 lower.
With one session and scores a hundred times as large or as small, D of
difference scores from separate trials came out .89 to 1.00 instead of .75 to
.84. With one session a factor of ten changed little (at most .03 in one data
set).

If you ran one of gamma analyses 1 to 14 or 25 to 27 in such a version and the
mean score of an event was below about 3 or above about 11, run it again;
designs with several occasions need it most. Start a new run. A replay of the
saved run configuration keeps the old center, unless you add
`'priors', psyrat_default_priors()` to that call, which also resets any other
prior that you had changed. In these analyses and in 17 and 18 every exported
table now names the centers ("Prior center of the mean score").

For the Gaussian family, check two things before you trust a posterior: the
averages and the spread of your scores.

**Averages.** Each event's average has a normal or a Student t prior:

| Analyses | Prior for the average | Subtract a number first if |
| --- | --- | --- |
| 1 to 4 and 23 (single scores, one occasion); 7 to 10, 12, 13, 15 to 22, 28, and 29 (difference scores) | normal around 0, SD 100 | an event averages more than about 200 units from zero |
| 5 and 24 (single scores, several occasions) | normal around the average of the scores, SD 100 | not needed |
| 14, 25, and 27 (subject-level or dynamic, several occasions) | fixed: Student t with 3 df around 15.7, scale 12.4 | an event averages more than about 50 units from zero |
| 6, 11, and 26 (subject-level or dynamic, one occasion) | fixed: Student t with 3 df around 15.7, scale 12.4 | not needed |

The averages of ERP amplitudes in microvolts nearly always lie within these
limits. Those of latencies, reaction times, and heart periods often do not. Then
subtract one number, such as the average of all scores, from every score in the
data file before the analysis. PsyRAT has no menu for this step. Coefficients,
SDs, SEMs, and differences between events or groups need no conversion
afterwards; averages come out lower by that number. If you enter a criterion
cutoff, subtract the number from it as well. In analyses 14, 25, and 27, use one
number per event and group if a single number cannot bring every average within
about 50 units of zero, and add the numbers back before you compare averages.

Without the subtraction, part of an average's distance from its prior is
estimated as differences between occasions, trials, or participants. D can then
come out too low or, with few participants, D and G too high, and the fit can
pass the convergence check all the same.

Versions up to 0.1.1-beta used an SD of 5 for each event's average in difference
scores (10 in analysis 9) and a flat prior in analyses 5 and 24. A new fit of a
difference score can therefore give other values, above all when averages are
far from zero. In simulated data with two occasions and averages of 15 and 10
microvolts, D of the difference score was .26 on average with the old prior and
is .38 with the new one (true value .57). G was the same. Fit a saved difference
score again if an event's average is farther from zero than about 7 units with
two to four occasions or with fewer than 5 trials per event, or than about 15
units otherwise. Start a new run for this. A replay of the saved run
configuration keeps the SD of 5 or 10, unless you add
`'priors', psyrat_default_priors()` to that call, which also resets any other
prior that you had changed. The configuration has no entry for the average in
analyses 5 and 24, so a replay uses the new prior there. In simulated data this
changed D and G by less than .01 on average and by .03 at most. For single
scores, the limits in the table hold for saved results as well.

**Spread.** If your scores are ERP amplitudes in microvolts from one occasion,
the priors on the SDs are appropriate and you can leave them alone. Two values
need care when there are few trials or participants. D of a single event in
analysis 9 comes out somewhat too low (.42 where .53 was true, in simulated data
with 6 trials). G and D of a difference score come out too high: in simulated
data with 8 trials per event, D was .44 on average with 32 participants and .53
with 12, where .38 was true. With 80 participants, 8 trials of one event and 80
of the other, and true scores of the two events that correlated .75, G in
analysis 13 was still .01 to .03 too high on average, and D was between .01 too
low and .02 too high. With a correlation of .30, G was at most .01 too high, but
D was up to .02 too low. Part of the excess comes from the prior on the
correlation between the two events, which pulls it toward zero. Only analysis 9
has a setting for that prior (`priors.dod.lkj`).

With two or three occasions, D across occasions also depends on the prior for
the occasion SD (scale 5 units), because so few occasions say little about that
SD. With amplitudes in microvolts, D then tends to come out too low. When
occasions differ by much more than 5 units, as latencies can, it tends to come
out too high. Report such a D with its interval and with this caution.

If your scores are anything else (standardized values, time-frequency power,
pupil diameter, latencies, raw EMG, or an ERP measure expressed in other units),
compare the spread of your data with the scale the defaults assume. This holds
for the moderators' slopes on the mean in the dynamic analyses as well (normal
with SD 10, in score units); the slopes on the residual SD are on the log scale.
The check is quick: if the between-person standard
deviation you expect is more than roughly an order of magnitude away from a few
units, the defaults are doing work you did not intend.

No screen control sets priors, so the settings for this section are arguments
rather than menu selections.

| Setting | Value |
|---|---|
| GUI control | none; priors are set programmatically |
| `psyrat_default_priors` | returns the documented defaults as a struct |
| `'priors'` name-value | the edited struct, passed to `psyrat_run` or `psyrat_computevarcomp` |

The recipe is three steps. Call `psyrat_default_priors` to get the defaults as a
struct, edit the fields you want to change, and pass the result as the `'priors'`
name-value to `psyrat_run` (or to a direct `psyrat_computevarcomp` call).
Supplied values are merged OVER the defaults, so a partial override is
safe and any family you leave out keeps its default:

```matlab
pr = psyrat_default_priors;      % the documented defaults, as a struct
pr.single.sig_u = 200;           % wider person SD prior (analyses 1 to 4 and 23)
psyrat_run('file', 'mydata.csv', 'priors', pr, ...
    'savepath', pwd, 'savename', 'wide_priors.psyrat');
```

Each family of analyses reads its own fields. `help psyrat_default_priors` lists
them, and [`priors_and_sensitivity.md`](../priors_and_sensitivity.md) has a table
of the fields that each analysis reads. A misspelled name stops `psyrat_run`. A
correct name that your analysis does not read changes nothing. A run started this way records the
merged prior set in its run-config sidecar, so replaying the sidecar in the same
PsyRAT version reproduces the same model.

With the defaults untouched, most priors are the ones that earlier releases
hard-coded. The exceptions are the priors for averages in Gaussian difference
scores and in analyses 5 and 24, described above, and, in the gamma family, the
center of the prior for the mean score, which now follows your data.
What is exposed are the population-level scales: the
intercepts and means and the variance-component standard deviations. The
Gaussian non-difference subject-level and dynamic models (Sections 15.1 and
15.2), in their one-facet and test-retest forms, are the exception: their
population intercept, between-person, and log-residual priors are fixed, and
only the trial main-effect SD (`priors.sserr.sig_trl`, `priors.dynrel.sig_trl`),
the dimension slopes (`priors.dynrel.b`, `priors.dynrel.b_sigma`), and, on the
test-retest forms, the `priors.trt` facet SDs can be changed. The structural
priors of the non-centered reparameterization are not exposed. The
Gaussian-family LKJ correlation shapes are fixed, except that the four-event
difference of differences exposes its correlation-prior shape as
`priors.dod.lkj` alongside its cell-mean, cell-residual, person, and trial
scales, which were fixed inside the model in earlier releases; separately, the
Gaussian difference model exposes its residual-correlation location and scale.
The gamma family exposes its two correlation-prior shapes. Its other fields, such as
the priors on the log mean and on log nu, are explained in the comments beside them in
`psyrat_default_priors.m` (`edit psyrat_default_priors` opens it).

![The MATLAB Command Window during a run with Verbose Stan output enabled, showing the LKJ warmup rejection lines and the RDump deprecation notice. In newer versions the path has one more folder, whose name starts with psyrat_stan_.](images/console_lkj_messages.png)

Two families of console message appear during estimation, and both are expected.
They print with Verbose Stan output set to Yes or to No, because CmdStan sends
them to its error stream. The first is a run of Informational Message lines
mentioning `lkj_corr_cholesky_lpdf` and a random variable that is zero but must
be positive.
Designs that estimate a correlation matrix do so through its Cholesky factor, and
an occasional early-warmup draw pushes a diagonal element of that factor to
underflow; the sampler discards that proposal and continues. Sporadic rejections
confined to early warmup are normal. Rejections that persist throughout sampling
are not, and would point at an ill-conditioned model. The same holds for a few
other lines that gamma difference scores can print: `cholesky_decompose: Matrix m
is not positive definite` or `A is not symmetric`, `gamma_lpdf: Shape parameter`
followed by 0 or `inf`, and `Gamma 18 CDF did not converge`. The last one can
appear for gamma analyses 7, 8, 10 and 18 with residual covariance; the 18 is part
of the name of a function, not your analysis number. In analysis 17 it reads
`Gamma 17 CDF did not converge`. The second family is a warning that
a `temp.data.R` file is being read as an RDump file and that the format is
deprecated. The bundled interface writes data in that format. This warning
appeared in earlier captures and in the CmdStan 2.40.0 development check for
analysis 21.
Neither message affects the reported estimates or the convergence diagnostics,
which are computed from the retained post-warmup draws.

An earlier prior change is worth knowing about as well, because it moved
published-looking numbers. The test-retest occasion priors were widened after their earlier
values were found to force the occasion main effect toward zero. Since that
effect enters the ABSOLUTE error term, pinning it near zero removed a real
source of measurement error and inflated the dependability coefficients that
include it, while the generalizability coefficients, which use relative error,
changed very little. The sensitivity analysis, the component-by-component
comparison, and the full list of configurable prior fields are in
[priors_and_sensitivity.md](../priors_and_sensitivity.md).

Report your priors. The exported table header records whether a run used the
PsyRAT defaults, those of an earlier version, or a custom set, and the
run-config sidecar carries the full specification, so the information needed for
a methods section is already written next to your results.

Sources: Rast and Clayson (in press), p. 10, "The priors adopted here are weakly
informative", for weakly informative prior specification in the location-scale
model; the microvolt-scale defaults, the sensitivity analysis, and the merge
behavior are the toolbox's own.


### Gamma dynamic test-retest differences (analyses 15 and 16)

The Gamma location-scale versions of dynamic two-facet differences (analyses
15/16) use shared ordinal trial effects across events and shared occasion
levels. They fit long-format data with unequal event trial counts. Both events
must occur at the same occasions for each participant. Independent observation
errors do not imply zero covariance of the nonlinear mean-surface remainder.

These new designs use a fixed quartic tail on each log-scale random-effect SD
prior, in addition to its core; `priors.gamma.dynamic_trt_tail_scale`
controls its strength (default 1). The core is half-t, except for the two
occasion SDs, whose core is half-normal with scale
`priors.gamma.dynamic_trt_occ_sd_scale` (default 0.15). This is part of the
probability model and is recorded in provenance. The tail ensures finite
observed-scale posterior moments; it does not establish adequate identification
with few occasions. With two occasions the occasion SD stays close to its
prior, and the coefficients that involve the occasion variance move with it.
When a fitted group has fewer than five occasion levels, the exported table
headers and the report files carry a few-occasion notice, the viewer shows a
short form of it, and the fit prints a note in the Command Window. When the
analysis has several groups, the notice names each group below five and only
those. The count is the number of occasion levels in the fitted data, not the
viewer's "Occasions n'" setting, which sets the D-study projection. The
threshold of five is a precautionary disclosure threshold, not an established
boundary. When a saved result holds no fitted occasion count that can be read
and matched to its groups, the headers and the viewer say that the check is
unavailable.

The centers of the intercept priors are derived from the data of each fitted
group: for each event, the log of its sample mean for the log-mean intercept,
and that value plus half the log of 2/18 for the log residual-SD intercept (at
the default `priors.gamma.nu_center`).
`priors.gamma.mu_center` and `priors.gamma.sigma_center` are not used by these
two designs. The centers a fit used are listed in its provenance.

The default surface averages observation variance over person heterogeneity.
The optional typical-person surface fixes person log-SD effects to zero, while
retaining population mean components. Participant coefficients retain population
signal and remainder at their own dimension values and use their own observation
variance. The viewer and report name the selected target.

Trial covariance scaling uses exact overlap of nested ordinal trial sets and
equal shared occasion sets. Counts summarized from irregular observed cells
specify a balanced D-study projection; fractional counts are effective-count
interpolations rather than literal trial sets. They do not make the projected coefficient
the exact reliability of an irregular observed average. For the derivation and
its limits, see
[gamma_dynamic_twofacet_derivation.md](../gamma_dynamic_twofacet_derivation.md)
in the documentation folder.

**Generalizability (G).** Two independent simulations tested the same planted
parameter values. Each panel had 40 participants, two occasions, 50 trials per
event per occasion, and one standardized participant moderator. Both fits
passed the convergence checks. With random trial and occasion facets (CES),
the population-marginal group G estimates were within 0.10 of the planted G
at each prespecified moderator value ($z=-1.5, 0, +1.5$) in both panels.
The planted group values ranged from 0.749 to 0.770, and the largest absolute
error was 0.0903. In the 400 data sets described below, group G for the average of both
occasions was 0.02 to 0.03 too low on average and within 0.10 in 79% to 84% of them (71% to 78%
for a score from one occasion). In analysis 16, the mean of the 40 participant G estimates
was within 0.10 of its target in both panels (largest error 0.0517).
Each participant was evaluated at their own moderator value. The study scored
the mean across participants. It did not establish accuracy for each person,
other projections, or the typical-person surface.

**Dependability (D) with random occasions.** D includes variation in the
occasion mean of the event difference. With only two fitted occasions, the
data provide little information about that variation, and the posterior
estimate can be sensitive to the occasion prior. Report the interval and
the number of fitted occasions alongside D. Increasing
the projected number of occasions adds no information about occasion variance.
In the G study, group D missed the 0.10 criterion at one of six comparisons.
A second study tested group D of 0.434 and 0.661 at $z=0$. The low-panel
fit passed convergence but estimated D at 0.548. The high-panel fit was refused
at a required convergence check and yielded no reportable coefficient. That
refusal was a software error and has been corrected. Neither panel met the
combined convergence and recovery rule for Gamma D.

The two parameter sets were then simulated 200 times each. With two occasions,
D over occasions (CES) averaged 0.553 for a planted 0.434 and 0.605 for a
planted 0.661. The estimate missed by more than 0.10 in 60% and 32% of the data
sets. The two sets differ only in how the occasion effects of the two events
correlate, and two occasions say almost nothing about that correlation. Another
prior on the occasion SDs moves both averages in the same direction, so it
cannot repair both. Read D over two occasions by its interval, not by its point
estimate. D within one occasion (CE) hardly depends on the correlation: it
averaged 0.951 for a planted 0.948 and 0.950 for a planted 0.947. The validation
record ([gamma_dynamic_twofacet_validation.md](../gamma_dynamic_twofacet_validation.md)
in the documentation folder) has the full table. The fits of this section were made
with the sampler that these analyses had before 2026-12-25; the model and its posterior
are the same. [Appendix E](appendix-e_two-occasion-dependability.md)
shows how estimates changed under different priors on the same data.

#### Run length and fit check of analyses 15 and 16

Unless you choose the iteration counts, PsyRAT fits these two designs with 1,000
warmup and 2,000 sampling iterations per chain, and the Command Window says so. In
the GUI, a count that you change in Preferences counts as chosen. The target
acceptance rate is 0.95 and the maximum tree depth 12.

Every fit has to pass a stricter check than the one in
[Section 18.3](18_troubleshooting.md#183-convergence-clinic). The sampler may have
no divergent transition, no iteration at the maximum tree depth, no chain with an
E-BFMI below 0.3, and no chain whose log density stays at one value for 10 or more
iterations.
Each reported quantity needs an R-hat below 1.01 and bulk and tail effective
sample sizes of at least 400. The Monte Carlo standard error of an average may be
at most .005 for G, D, and the printed ICCs. For variances, SDs, and SEMs it may be
at most 5% of the average and 5% of the posterior SD. For covariances,
correlations, intercepts, and slopes only the limit of 5% of the posterior SD
applies. For all quantities but G, D, and the ICCs, each end of the interval needs
at least 1,000 effective draws.

Of the curve, the check covers the reference point (the moderator at zero) and the ends of
the moderator range (with two moderators, the four corners), not every point.

If only the R-hat, the effective sample sizes, or the Monte Carlo error fall short,
the model is fitted again with both counts doubled and the same seed, at most
twice. A script does this without asking; the GUI asks first. After a divergent
transition or another sampler problem there is no rerun. A fit that passes the
general check but not this one is saved, and the line described next lists the
reasons.

The viewer shows the outcome in a line that starts with `Fit qualification`, and
its Qualification details button opens the full record. Every table saved from the viewer
or by `psyrat_report` says when the fit did not pass its check. The outcome holds for the default choices: 95% intervals, the default
trial counts, one occasion, and the population-marginal surface. At other choices
the line adds that the check was not evaluated there.

An average whose draws have a heavy upper tail is marked `mean not certified` in the
variance-component table or in the exported participant table; on screen, the note
under the participant table names it. In a fit that did not pass the check, the mark
reads `mean crossed the tail-k rule`. The marks appear only at the default choices. A
mark does not fail the fit. Report the interval of such a quantity instead of its
average.

#### Arithmetic cross-check for balanced group D

For a population-marginal group D at one moderator value, use participants
observed at that value. Each must have both events at the same occasions and
the same number of trials at every event and occasion. Trial ordinals must
represent a meaningful common trial facet across the design. Within each
participant, occasion, and trial ordinal, subtract the event 2 score from the
event 1 score. This gives one observed difference per cell in a complete
participant ($P$) by occasion ($O$) by trial ($T$) array.

Use the balanced, crossed random-effects ANOVA mean squares of the differences.
Write $M_A$ for the mean square of term $A$, and $N_a$ for the number of
observed levels of facet $a$. With one difference per cell, the three-way
remainder $r=M_{POT}$ includes cell error. For distinct facets $a,b,c$
chosen from $P,O,T$, estimate the components by method of moments.

$$V_a = \frac{M_a-M_{ab}-M_{ac}+r}{N_b N_c}, \qquad V_{ab}=\frac{M_{ab}-r}{N_c}, \qquad V_{POT,e}=r.$$

For a future average over $n_o$ random occasions and $n_t$ random trials
per event per occasion, calculate the absolute error variance and group D.

$$V_{\mathrm{abs}}=\frac{V_O+V_{PO}}{n_o}+\frac{V_T+V_{PT}}{n_t}+\frac{V_{OT}+V_{POT,e}}{n_o n_t}, \qquad D=\frac{V_P}{V_P+V_{\mathrm{abs}}}.$$

Retain signed component estimates and report any negatives. If the projected
total variance is nonpositive or nonfinite, or D falls outside $[0,1]$ or is
nonfinite, report the cross-check as unavailable.

In each D panel, 24 of the 40 participants had the target moderator value
($z=0$). Their observed differences gave arithmetic D estimates of 0.341
for the 0.434 target and 0.613 for the 0.661 target, using two occasions
and 50 trials per event per occasion. The Gamma model used all 40 participants.
Both arithmetic estimates fell within the prespecified 0.10 tolerance. Each
target was tested once. This calculation provides a separate group-level
reference for balanced designs. It gives no individual D estimates and does
not qualify a Gamma fit that fails its convergence checks.
