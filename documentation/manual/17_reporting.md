# 17. Interpreting and reporting results

A dependability estimate earns its place in a manuscript at the point where it
changes something: how many trials a task presents, which participants enter an
analysis, or whether a score is treated as adequate for the question being
asked. Psychometric reporting is part of the analysis rather than an appendix to
it, and the case for treating it that way has been made at length for
psychophysiology (Clayson, 2024). The material below covers the decision rules
that a reliability estimate can legitimately support, paragraph templates for a
methods section, and the record a reviewer needs in order to check the work.

## 17.1 Decision rules

### What counts as adequate dependability

For internal consistency, a coefficient of .80 is the working standard once a
measure has proven promising, with group-difference research held to it, and
.70 is the floor for early-stage or exploratory work (Clayson & Miller, 2017b,
p. 62). The reason is not convention. Reliability bounds the correlation an
observed score can show with an external variable, and it lowers statistical
power as it falls. Against a criterion whose own reliability is .90, a score
with a reliability of .70 cannot correlate above about .79, whereas a score
with a reliability of .80 can reach about .85 (Clayson & Miller, 2017b, p. 61,
Table 1). The attenuation bound is defined on relative-error reliability, so
substituting a dependability estimate gives a conservative bound. A study
whose scores sit near the floor is therefore spending sample size on
measurement error, and a null result from such a study is difficult to
interpret.

The exception runs upward, not downward. When a decision is made about an
individual score rather than about a group mean, the standard summarized by
Clayson and Miller (2017b, p. 62) sets .90 as a bare minimum and prefers .95.
Screening and treatment selection both fall under that heading, and the gap
between a coefficient adequate for a group contrast and one adequate for an
individual decision is the reason psychometric readiness is a precondition for
biomarker claims rather than a consequence of them (Clayson, 2025).

The illegitimate reason to move a threshold is that too few participants survive
it. Clayson and Miller (2017b, p. 62) note that the .70 standard is frequently
cited to justify a single cutoff for every stage of research, which the source
of that standard does not support. The threshold belongs to the question, and it
should be fixed and recorded before any effect of interest is inspected. A
threshold chosen after inspecting how much data it costs is a researcher degree
of freedom, and reporting it as though it had been set in advance misdescribes
the analysis.

### Planning trial counts from the decision-study projection

The dependability-versus-trials plot and the trial-cutoff table (the decision
study, or D-study) project the
coefficient forward under the variance components estimated from the data in
hand, and they answer a design question: how many trials per participant would
be needed to reach the stated threshold. The projection holds the estimated
components fixed, so it describes what dependability would be if scores at the
larger trial count behaved like the scores observed. It does not certify that a
future sample will reach the projected value, because reliability is a property
of scores in a context rather than of the measure (Clayson & Miller, 2017b), and
a dependability estimate obtained in one sample can fail to transfer to another
(Baldwin et al., 2015).

A trial cutoff reported as -1 means that no trial count within the projected
range reached the specified threshold. That result is informative rather than
broken. The projection runs to 1,000 trials beyond the largest observed count, so
more trials of the same kind are not a practical way to reach the threshold. In
a single session, the between-person variance in these scores is then small
relative to the within-person variance, and the remedy lies in the task or the
scoring pipeline. For stability, and for equivalence and stability together,
variation between occasions sets a ceiling that no number of trials raises;
averaging over more occasions does. The
projection also lets the researcher meet the third reporting guideline of
Clayson and Miller (2017b, p. 62), which asks how the trial cutoff for data
exclusion was justified, from the data in hand rather than from a number
inherited from a prior study. Applied test-retest work has followed the same
practice (Carbine et al., 2021).

### Participant inclusion and the reporting of exclusions

Subject-level estimates give a dependability coefficient for each participant
rather than one coefficient for the group, so they support an inclusion rule
that a group-level estimate cannot: a participant whose own scores are too
imprecise for the intended use can be identified as such, even when the group
coefficient is adequate (Clayson, Brush, & Hajcak, 2021). The toolbox reports the
retained and excluded identifiers together with the coefficient and threshold
that separated them. The coefficient, the threshold and the number of excluded
participants belong in the manuscript.

Three things should be reported, and reported in this order relative to the
analysis. The threshold and the rule come first, fixed before the effects of
interest are examined. The counts come second: how many participants met the
rule, how many did not, and what the trial distribution looked like on each side
of the line. The estimates come third. Reporting the exclusions without the
threshold, or the threshold without the count, leaves a reader unable to tell
whether the inclusion rule was a measurement decision or an outcome-dependent
one. When an analysis is preregistered, the threshold is the element most
worth registering, because it is the one whose post hoc adjustment is hardest to
detect from the published record.

For Bayesian CS or CES dependability with two fitted occasions (fewer than five
in gamma analyses 10, 15, 16 and 18), report the
number of distinct occasions fitted in the stratum and the projected number
separately. Give the point estimate, its credible interval, and the prior on
occasion-related variance. If you examined alternative priors, identify the
method and report only estimates that passed the relevant diagnostics. In CE
the occasion facet is fixed. [Appendix E](appendix-e_two-occasion-dependability.md) gives worked examples
using a Gamma fit and two Gaussian fits.

For gamma analyses 1 to 14, 17, 18, and 25 to 27, report the prior centers that the
export names in the line "Prior center of the mean score"
([Section 15.6](15_advanced-designs.md#156-priors-and-what-they-assume-about-your-scale)).
The other gamma analyses always take them from the scores, and their export has no such line.

If you subtracted a number from Gaussian scores before the analysis
([Section 15.6](15_advanced-designs.md#156-priors-and-what-they-assume-about-your-scale)),
report it. Printed averages and a criterion cutoff refer to the scores after
that step.

## 17.2 Methods paragraphs

Each block below is a complete paragraph with bracketed slots for the reader's
own numbers. Replace every bracketed span, delete the alternatives that do not
apply, and check the resulting coefficient name against the label printed in the
exported table header, which states the estimand the numbers belong to. Every
version number, chain count, and seed value should be copied from the run rather
than from this page: the toolbox version appears in the startup banner, and
the header of every exported table names both the version that fit the model
and the version that computed the summary, and the CmdStan version and the sampler
settings appear in the run-configuration sidecar described in Section 17.3.
In the version slot of each paragraph, cite the version that fit the model, and
add the version that computed the summary only when the two differ.

The sentences on sampling take their two numbers from the header line that starts
`Largest R-hat`, and the number of divergent transitions from the line below it. Use them
only when the header says that the check passed. The header has no such line when a parameter
could not be assessed. For gamma analyses 15 and 16, add the
result of the stricter fit check
([Section 15.6](15_advanced-designs.md#run-length-and-fit-check-of-analyses-15-and-16)). For
gamma analysis 21, report the checks of [Section 15.5](15_advanced-designs.md) instead. In
gamma analyses 19 and 20 the check covers the first stage only, not the correlation of the
errors, so say so.

A run with native HMC does not count divergent transitions. For it, write "with the native
HMC engine of PsyRAT" in place of the CmdStan version, and "divergent transitions were not
assessed" in place of their number.

A run with the native fitlme engine has no chains and no such numbers. For it, replace the
text from "Variance components were estimated" to "was not assessed" with this block, and
write "bootstrap interval" in place of "credible interval (CrI)":

```
Variance components were estimated by restricted maximum likelihood with the
native fitlme engine of PsyRAT (version [X.Y.Z];
https://github.com/peclayson/PsyRAT). Intervals are approximate frequentist
intervals from a parametric bootstrap; [N] of [1,000] replicates succeeded, and
the random seed was [12345].
```

With several fits, the header has one line on the replicates for each; give the smallest
number. For nonparallel splits over occasions, take the kind of interval from the header,
which also names the intervals that do not come from the bootstrap.

**Single-session (internal consistency, one facet).**

```
Internal consistency of [COMPONENT] scores was evaluated within a
generalizability-theory framework treating trials as the sole facet of
measurement (Rocha et al., 2026). Variance components were estimated in a
Bayesian framework with PsyRAT (version [X.Y.Z];
https://github.com/peclayson/PsyRAT), which fit the models in CmdStan
[CMDSTAN VERSION] using [4] chains with [5,000] warmup and [5,000] sampling
iterations per chain and a random seed of [12345][, with within-chain
parallelization at [N] threads per chain]. Sampling passed PsyRAT's
early-workflow check (every monitored parameter with an R-hat below 1.1 and an
effective sample size of at least 10 times the number of chains). The largest
R-hat was [X.XX], the smallest effective sample size was [N], and [N]
divergent transitions occurred. The Monte Carlo error of the reported
coefficients and interval limits was not assessed. Dependability (the
absolute-error coefficient) of [COMPONENT] scores averaged over [X] trials[ of
CONDITION A and [X] trials of CONDITION B] was [.XX], 95% credible interval
(CrI) [[.XX], [.XX]].
A decision study indicated that [X] trials[ of CONDITION A and [X] trials of
CONDITION B] were required to reach the dependability threshold of [.XX], which
was specified before the data were examined. Applying that trial minimum[ in
every condition] retained [N] of [N] participants; [N] participants were
excluded for contributing too few usable trials.
```

**Test-retest (two facets: trials and occasions).**

Fill the template from your own analysis. Preserve the engine and version,
the actual diagnostics and any unresolved warnings. If the fit cannot
support interpretation, explain why and withhold the inference. The
[historical Tutorial 2 fit](11_tutorial-test-retest.md) supplies neither
values for this template nor a participant inclusion rule.

```
Test-retest reliability of [COMPONENT] scores across [N] sessions separated by
[INTERVAL] was evaluated within a generalizability-theory framework treating
trials and occasions as facets (Clayson, Carbine, et al., 2021; Rocha et al.,
2026). Variance components were estimated in a Bayesian framework with PsyRAT
(version [X.Y.Z]; https://github.com/peclayson/PsyRAT), which fit the models in
CmdStan [CMDSTAN VERSION] using [4] chains with [5,000] warmup and [5,000]
sampling iterations per chain and a random seed of [12345][, with within-chain
parallelization at [N] threads per chain]. Sampling passed PsyRAT's
early-workflow check (every monitored parameter with an R-hat below 1.1 and an
effective sample size of at least 10 times the number of chains). The largest
R-hat was [X.XX], the smallest effective sample size was [N], and [N] divergent
transitions occurred. The Monte Carlo error of the reported coefficients and
interval limits was not assessed. The coefficient reported is the coefficient
of [equivalence and stability (CES) / equivalence (CE) / stability (CS)] under
the [absolute-error (dependability) / relative-error (generalizability)]
definition, evaluated for [a single occasion (n'_o = 1) / the average of [N]
occasions (n'_o = [N])]. For scores averaged over [X] trials per occasion, the
coefficient was [.XX], 95% credible interval (CrI) [[.XX], [.XX]].
```

**Difference scores.**

```
Internal consistency of the [CONDITION A] minus [CONDITION B] difference score
was estimated with the generalizability-theory difference-score expressions of
Rocha et al. (2026), which model the two constituent scores jointly and carry
their covariance rather than treating them as independent (Clayson, Baldwin, &
Larson, 2021). Variance components were estimated in a Bayesian framework with
PsyRAT (version [X.Y.Z]; https://github.com/peclayson/PsyRAT), which fit the
models in CmdStan [CMDSTAN VERSION] using [4] chains with [5,000] warmup and
[5,000] sampling iterations per chain and a random seed of [12345][, with
within-chain parallelization at [N] threads per chain]. Sampling passed
PsyRAT's early-workflow check (every monitored parameter with an R-hat below
1.1 and an effective sample size of at least 10 times the number of chains).
The largest R-hat was [X.XX], the smallest effective sample size was [N], and
[N] divergent transitions occurred. The Monte Carlo error of the reported
coefficients and interval limits was not assessed. Dependability of the
difference score at [X] trials per condition was [.XX], 95% credible interval
(CrI) [[.XX], [.XX]]; dependability of the constituent [CONDITION A] and
[CONDITION B] scores was [.XX], 95% CrI [[.XX], [.XX]], and [.XX], 95% CrI
[[.XX], [.XX]], respectively. The intraclass correlation reported alongside the
difference score is a single-observation (n' = 1) quantity derived from the
same variance components rather than a published difference-score expression.
```

**Reliability from nonparallel data splits.**

```
Reliability was estimated from [N] nonparallel splits per participant, each
containing between [MIN] and [MAX] items, rather than from single trials. The
number of items per split was supplied as a weight, and the observed-design
generalizability-theory expressions of Rocha et al. (2026) were used (see
Vispoel, Xu, and Schneider, 2022, for splits rather than items as the unit of
analysis in generalizability theory, and Vispoel et al., 2018, for the broader
framework). Variance components were estimated in a Bayesian framework with
PsyRAT (version [X.Y.Z]; https://github.com/peclayson/PsyRAT), which fit the
models in CmdStan [CMDSTAN VERSION] using [4] chains with [5,000] warmup and
[5,000] sampling iterations per chain and a random seed of [12345][, with
within-chain parallelization at [N] threads per chain]. Sampling passed
PsyRAT's early-workflow check (every monitored parameter with an R-hat below
1.1 and an effective sample size of at least 10 times the number of chains).
The largest R-hat was [X.XX], the smallest effective sample size was [N], and
[N] divergent transitions occurred. The Monte Carlo error of the reported
coefficients and interval limits was not assessed. Dependability (absolute
error) was [.XX], 95% credible interval (CrI) [[.XX], [.XX]]. [For
single-occasion splits with common split weights: the population G is a lower
bound and the relative SEM an upper bound because split means combine item main
effects with person-specific item error.] [For single-occasion splits with
unequal observed split counts: the reported G and relative SEM use the
conventional relative error. Shared split effects can enter rank differences.]
[For splits observed on more than one occasion: each participant's score was
the equal-weight mean of that participant's available occasion means,
universe-score and error variances were averaged over participants,
dependability is exact conditional on this score and the fitted model, and the
generalizability coefficient uses the conventional relative partition, with no
lower-bound guarantee asserted.]
```

Parallel splits with equal items per split reuse the single-session or
test-retest template above, with the split count in place of the trial count.

**Dynamic (conditional) reliability.**

```
Reliability was modeled as a function of [DIMENSION] using the mixed-effects
location-scale extension of generalizability theory described by Rast and
Clayson (in press), in which the residual standard deviation varies
systematically across measurement conditions and persons rather than being held
constant. [DIMENSION] was standardized across the full sample, so a value of
zero corresponds to the sample mean. Variance components were estimated in a
Bayesian framework with PsyRAT (version [X.Y.Z];
https://github.com/peclayson/PsyRAT), which fit the models in CmdStan
[CMDSTAN VERSION] using [4] chains with [5,000] warmup and [5,000] sampling
iterations per chain and a random seed of [12345][, with within-chain
parallelization at [N] threads per chain]. Sampling passed PsyRAT's
early-workflow check (every monitored parameter with an R-hat below 1.1 and an
effective sample size of at least 10 times the number of chains). The largest
R-hat was [X.XX], the smallest effective sample size was [N], and [N]
divergent transitions occurred. The Monte Carlo error of the reported
coefficients and interval limits was not assessed. At [X] trials [and [K]
occasions, as a coefficient of [equivalence / stability / equivalence and
stability]], for the [typical person / population average], [dependability /
generalizability] was [.XX], 95% credible interval (CrI) [[.XX], [.XX]], at
the grid value nearest one standard deviation below the mean of [DIMENSION]
([Z]); [.XX], 95% CrI [[.XX], [.XX]], at the grid value nearest the mean
([Z]); and [.XX], 95% CrI [[.XX], [.XX]], at the grid value nearest one
standard deviation above ([Z]). The posterior mean of the residual-scale slope
on [DIMENSION] was [X.XX], 95% CrI [[X.XX], [X.XX]].
```

Two habits make these paragraphs harder to misread. Name the coefficient rather
than calling it reliability, because dependability counts the trial main
effect as error and generalizability does not, and a reader cannot recover
which was reported from the number alone. Report the interval with the
point estimate in every case, since a dependability estimate from a small sample
can sit above a threshold with an interval that spans it.

## 17.3 Reproducibility for reviewers

Four items constitute the archive for a reliability analysis. The first is the
set of exported tables with their headers intact. Each exported table carries
the version that fit the model and the version that computed the summary on one
line (`PsyRAT fit version not recorded` when the result carries no stamp), the
generation date, the estimation seed, the analysis
label, the estimation engine, whether the priors were the toolbox defaults, those
of an earlier version, or customized, the result of the early-workflow R-hat and effective-sample-size
check with the source and precision of the diagnostics it read, a line stating
that final-inference readiness was not assessed, the largest R-hat and the
smallest effective sample size, the divergent-transition
count, the measure that was analyzed, any parameters excluded from the check, and any design-specific
disclosure that applies to the estimand. Tables built from a summary also
record the interval width the summary was built at, and the nonparallel-splits
and dynamic-reliability exports print their own width line (0.95 when saved from
the viewer, 95% from `psyrat_report`), labeled Credible interval, or on a native
fitlme run Bootstrap interval (Confidence interval for nonparallel splits over
occasions).
Difference-of-differences tables saved from the viewer carry no width
line; `psyrat_report` adds one. The Save IDs lists carry the same header. Stripping
the header rows before archiving removes the only record that travels with the
numbers. The
second is the `*_runconfig.json` sidecar written next to the saved result, which
records the seed, chains, warmup and sampling counts, the within-chain
parallelization setting, any sampler overrides, the column mapping, the design flags, the coefficient selectors in effect when the model was
fitted (a later choice in the viewer appears only in the table headers), the full
prior specification, the detected CmdStan version, the MATLAB version, and
content hashes of the input data. The third is the saved `.psyrat` result file,
which allows the posterior summaries to be regenerated without refitting. The
`.psyrat` file contains the input data: it holds the input table (as read from
the file, or the table passed as `data`), the analysis table built from it, and
the input-file and save-folder paths as they were given to the run, which are
full local paths on the GUI route. Treat it as a copy of the dataset when you
decide what to share. The
fourth is the analysis dataset itself, in the long format the toolbox reads,
where participant-level data can be shared. Where it cannot, withhold the
`.psyrat` file along with the dataset. The sidecar's data hashes and row count
then still document what entered estimation. The sidecar records full local
paths as well, so read it before sharing it.

Record the seed together with the data, settings, engine, build and
thread count. A seed alone cannot establish that the GUI and a script
produced the same draws. A threaded run is not bit-reproducible
even on the same machine, because the partition of the likelihood sum is
chosen at run time, and its table header says so. Even without threading, on a
different CmdStan build or a different machine,
the draws are not guaranteed to be bit-identical, and the toolbox warns rather
than stops when a replay detects a CmdStan version different from the one
recorded. Two runs under different CmdStan builds should agree closely, but a
version mismatch is a reason to re-estimate rather than a license to compare
numbers across the two runs. A run produced by the native HMC engine instead of
CmdStan is Bayesian but is not bit-identical to a CmdStan run. A run produced
by the native fitlme engine is not Bayesian at all: it fits by restricted
maximum likelihood, its intervals are frequentist and nearly all a parametric
bootstrap, labeled Bootstrap interval in the output (Confidence interval for
nonparallel splits over occasions), and its header records that no priors were
applied. The engine that produced a result is recorded in both the table
header and the sidecar. Reporting the seed without the CmdStan version, the engine, the
sampler settings, and the within-chain parallelization setting therefore claims
a reproducibility the seed alone does not deliver.

Three toolbox conventions account for most of the questions a careful reader
raises, and each is a choice the software makes rather than a result it found.
Test-retest coefficients default to a single occasion, n'_o = 1, so the reported
coefficient describes a score from one occasion rather than a composite
averaged over occasions; the multi-occasion composite is available and is labeled as such
in the output, and [Chapter 9](09_viewing-results.md) covers the selector.
Intraclass correlations reported alongside a difference score are derived from
the fitted variance components at n' = 1 rather than taken from a published
difference-score expression. The group-level table labels the column
ICC (n'=1), with the derivation in [Section 4.7](04_gtheory.md) and
[Chapter 12](12_tutorial-difference-scores.md); the subject-level Save Subject
Coefficients file labels it ICC (n'=1; derived) and states the derivation in
its header ([Chapter 15](15_advanced-designs.md)). Single-occasion nonparallel
splits report D for the person-averaged absolute error. With common ordinal
split weights, the population G is a lower bound and the relative SEM an upper
bound. With unequal observed counts, report the conventional partition. Multi-occasion
nonparallel splits (analysis 24) report generalizability under the conventional
relative partition with no bound asserted, and parallel splits carry no such
convention. [Chapter 13](13_tutorial-splits.md) works through the design. Disclosing these
three in a supplement costs a paragraph and prevents a reviewer from reading a
convention as an error.

## 17.4 Reporting the toolbox itself

Cite two things: Rocha et al. (2026), which is the source of the estimators the
toolbox implements, and the tagged GitHub release of the version that produced
the estimates. The paper describes the method, and the version identifies the
code. The version string is returned by `psyrat_defineversion`, printed in the
startup banner, written into the header of every exported table, and recorded in
the run-configuration sidecar, so the correct value is available from any saved
output rather than from memory. Machine-readable metadata for the software entry
is in `CITATION.cff` in the repository, and the release page supplies the year a
reference style may require. Analyses that use the dynamic or conditional
designs should additionally cite Rast and Clayson (in press), which is the basis
for the location-scale estimation those designs rest on.

Clayson and Miller (2017a) describe the ERP Reliability Analysis (ERA) Toolbox,
PsyRAT's predecessor. It
is the right citation for ERA and the wrong one for PsyRAT, and the distinction
matters because the two toolboxes do not implement the same set of designs.

Bug reports and questions go to the issue tracker at
`https://github.com/peclayson/PsyRAT/issues`. A report that includes the version
string and, where the analysis can be shared, the `*_runconfig.json` sidecar
together with the data file can be replayed on another machine; a report without them usually cannot,
because the sidecar carries the seed, the priors, and the design flags that
determine the fit, and the data hashes that identify its input. [Chapter 18](18_troubleshooting.md) covers the errors
that have a known cause and a documented fix, and is worth checking first.
