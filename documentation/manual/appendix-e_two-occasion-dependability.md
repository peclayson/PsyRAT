# Appendix E. Dependability with two fitted occasions

Absolute dependability (D) asks how much of the variance in an average score
reflects differences between people. If the score is meant to generalize to
new occasions, a common shift from one visit to the next contributes absolute
error. Two fitted occasions provide only one contrast between occasion means.
A precise estimate of that contrast, based on many people or trials, can
still leave considerable uncertainty about variation across future occasions.
In a Bayesian fit, the prior on occasion-related variance can therefore move D.

## E.1 Which estimate is affected?

For the coefficient of stability (CS), occasions are random and trials are
fixed. For equivalence and stability (CES), both facets are random. In both
cases the occasion main effect enters absolute error. For equivalence (CE),
the observed occasions are fixed. Its estimate can still change when a joint
model is refitted because its other components can move.

**Is my analysis included?** The warning applies to CS and CES dependability
when a Bayesian model fitted exactly two distinct occasions in the relevant
stratum, or fewer than five in gamma analyses 10 and 18. Look up your analysis number under the family you fitted.

- **Gaussian:** 5, 10, 14, 15, 16, 18, 20, 22, 24, 25, 27 and 29. This
  includes parallel splits with an occasion facet (5) and nonparallel splits
  with an occasion facet (24). The warning applies to CmdStan and to native
  Bayesian HMC wherever the design supports it.
- **Gamma:** 5, 10, 14, 15, 16, 18, 20, 25, 27 and 29, using CmdStan and a
  parameterization available for that design. See the model availability matrix
  ([model_availability_matrix.md](../model_availability_matrix.md) in the
  documentation folder) for design-specific restrictions.

PsyRAT prints this warning for exactly two fitted occasions, and in gamma analyses
10 and 18 for three or four as well. With fewer than five, a second note appears for gamma analyses 15 and 16 and, in the Command Window
only, for Gaussian analyses 5, 24 and 25. Three or four occasions are still few: in
simulated data for gamma analysis 10, D across occasions was off by more than .10 in
44% to 64% of the data sets with two and in 16% to 52% with three or four
([Section 15.4](15_advanced-designs.md)).

Report this fitted count separately
from the number of occasions in the projected average. Projecting from two
fitted occasions to five uses the very same estimates of occasion variation.
An older result may lack a trustworthy fitted count. In that case check the
original data for the stratum. Participant medians and the projection setting
cannot establish the number of distinct occasions fitted. REML estimates have
no occasion prior. G leaves out the occasion main effect;
[Section 15.4](15_advanced-designs.md) shows how well it was recovered with few
occasions in gamma analyses 10, 15, 16 and 18.

## E.2 Gamma dynamic difference scores (analyses 15 and 16)

The example uses one **simulated** balanced panel of 40 participants, two
occasions, two events, 50 trials per event per occasion, and one standardized
moderator. The outcome is the observed event 1 minus event 2 difference. The
table gives population-marginal group D at the center moderator ($z=0$) for a
future average over two random occasions and 50 random trials per event.
Analyses 15 and 16 share this group model.

The fit uses a half-normal prior core with scale 0.15 for each event's
occasion SD on the model's log scale. The SD prior also has a quartic tail.
The two alternative rows change the half-normal scale for both events,
retaining the quartic tail and the other priors. PsyRAT uses the saved fit
to compute importance weights and redraw the two occasion SDs and their
correlation from their conditional distribution under each alternative. This gives a same-data sensitivity comparison without refitting.

| Occasion-SD scale | Group D | 95% credible interval | MCSE of mean |
|---|---:|---:|---:|
| 0.15, fitted | 0.560 | 0.294–0.770 | 0.0011 |
| 0.10, reweighted | 0.616 | 0.386–0.787 | 0.0012 |
| 0.25, reweighted | 0.473 | 0.177–0.737 | 0.0019 |

Both alternatives passed the saved table's overlap and numerical precision
checks for this D. At scales 0.10 and 0.25, respectively, the Kish
effective-sample-size fractions were 0.903 and 0.798, the raw-weight Pareto
$k$ values were −0.083 and 0.294, and the influence $k$ values for D were
0.079 and 0.372. The effective sample size at each interval endpoint exceeded
4,400 for both alternatives. MCSE describes simulation error in the reported
mean. The much wider credible intervals describe posterior uncertainty about
D. A sensitivity cell that fails its display checks cannot supply an estimate
for this comparison.

When an older Gamma 15/16 result is reopened, its draws and fit outcome
still describe the original run. If the installed reporting code differs
from the certificate in the saved sensitivity record, the new report
withholds the entire sensitivity table, including the fitted-prior and
alternative-prior rows. The main result tables remain readable. The original
saved export preserves the comparison and the checks performed at the time.

## E.3 Gaussian test–retest scores (analysis 5)

Here the two occasions were **constructed pseudo-occasions** in a development
dataset. Within each participant, group and event, the first half of the
observations formed one occasion and the rest formed the second. Two saved
CmdStan fits used exactly the same observations. Each used
four chains, 1,000 warmup and 1,000 retained iterations per chain, and the same
seed. The projection was 30 trials and two occasions. The two fits changed
half-Cauchy priors on two score-scale SDs together. The occasion SD scale increased from 0.05 to 5, and the trial-by-occasion SD
scale increased from 0.05 to 1.

| Group D | Narrow priors, estimate [95% interval] | Wider priors, estimate [95% interval] |
|---|---:|---:|
| CE, occasion fixed | 0.827 [0.278, 0.992] | 0.824 [0.270, 0.993] |
| CS, occasion random | 0.582 [0.019, 0.984] | 0.415 [0.004, 0.971] |
| CES, both facets random | 0.550 [0.005, 0.979] | 0.399 [0.001, 0.966] |

With the wider priors the posterior mean occasion SD increased from 0.16
to 3.24, and the trial-by-occasion SD increased from 0.20 to 1.37. The
absolute-error coefficients that include the occasion main effect dropped
by 0.167 (CS) and 0.151 (CES). CE changed by 0.003. The comparison changed
both priors together, so the difference cannot be attributed entirely to
either one. The full comparison is in
[priors_and_sensitivity.md](../priors_and_sensitivity.md) in the documentation folder.

## E.4 Reporting a two-occasion estimate

Report the fitted occasion count, coefficient (CE, CS or CES), projected
counts, participant or group target, priors, estimate and credible interval.
Include the fit's diagnostic outcome. If a sensitivity value is available,
identify the altered priors and whether it used a refit or reweighting.
These two examples use different scores, models, priors and units. They
illustrate how D responds within each design and do not rank the families
or select an optimal prior. In 400 simulated data sets with two occasions,
group D of gamma analyses 15 and 16 was off by more than .10 in 60% or 32%,
depending on the planted values. Two occasions say almost nothing about whether the
occasion shifts of the two events go together, so the priors decide much of D
([Section 15.4](15_advanced-designs.md)). The full evidence is in
[`gamma_dynamic_twofacet_validation.md`](../gamma_dynamic_twofacet_validation.md).

The examples currently available use simulated or constructed occasions.
The author plans to replace them with worked examples from actual retest
observations when suitable data and permission to use them are available.
