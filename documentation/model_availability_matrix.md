# PsyRAT model availability matrix

What PsyRAT can fit, across the three things a user chooses independently: the **design**
(facets, score type, error level, moderation, residual coupling), the **observation
likelihood family** (Gaussian, or scaled chi-square in one of two parameterizations), and
the **estimation engine** (CmdStan, native HMC, native fitlme).

This file records **capability**, not status. The status and sequence authority, the
findings ledger, and the derivation roadmap for the unbuilt gamma designs are all
maintained in the development repository and are not distributed with the release. The same
holds for every test named here. Nothing here restates what those own.

> **Line numbers in this file drift.** The estimator grows with every design increment.
> **Grep for the quoted construct, not the line.** The four constructs that decide
> everything below are greppable in
> `subroutines/estimation/psyrat_computevarcomp.m`:
>
> - `if strcmp(family,'gamma') && ~any(analysis ==` sets the family whitelist
> - `if gammascale == 2 && ~any(analysis ==` sets the location-scale accept list
> - `switch analysis` dispatches the design
> - `if strcmp(family,'gamma')` immediately followed by `engine == 2 || engine == 3` is
>   the CmdStan pin
>
> **Read the guards, not this document, for current scope.** Where this file and a guard
> disagree, the guard is right and this file is stale.

---

## 1. The design axes

A run's design is fully determined by six inputs, resolved into an integer `analysis`
code by the selector chain in `psyrat_computevarcomp.m` (grep `analysis = 2` to find it;
it runs from the `splits == 3` test to the `sserrvar == 1 && (ntime > 0)` catch-all).

| Axis | Input | Values |
|---|---|---|
| Facets | `ntime` (derived from a time/occasion column) | one-facet (trials) / two-facet (trials x occasions) |
| Score type | `diffest` | 1 single score / 2 two-event difference / 3 four-event difference-of-differences |
| Error level | `sserrvar` | 1 group-level / 2 subject-level (per-participant residual) |
| Moderation | `dynrel` | 1 static / 2 dynamic, i.e. dimension-conditional (Rast & Clayson) |
| Residual coupling | `diffrescor` (+ `ssrescor`) | non-concurrent / concurrent with a population rho / concurrent with a per-subject rho |
| Splits | `splits` | 1 single-trial / 2 parallel / 3 nonparallel |

`ngroup` and `nevent` sub-divide the one-facet static group-level cell into analyses 1-4
and change nothing about family or engine availability. Parallel splits (`splits == 2`)
get **no analysis number of their own**; they reuse analyses 1-5 and relabel "trial" as
"split".

**29 analyses are routed.** Two share a `case` arm with their group-level twin
(`case {11, 26}` and `case {14, 27}`). The switch has no `otherwise` arm; the selector
chain is exhaustive, so an unrouted value is unreachable.

---

## 2. Legend

| Mark | Meaning |
|---|---|
| **@** | Shipped and supported |
| **~** | Shipped with a design caveat or coefficient-specific evidence. See the footnote for that entry and section 5 |
| **o** | Not built. Open work, or simply unwired; no decision bars it |
| **X** | Barred by a closed decision (scientific, estimand, or structural); see section 4 |
| **-** | Not applicable: the axis is meaningless for this cell |

Column headings: **Gau** = Gaussian; **g-nu** = gamma, log-nu parameterization
(`gammascale=1`); **g-LS** = gamma, location-scale (`gammascale=2`); **Stan** = CmdStan;
**HMC** = native MATLAB HMC; **flme** = native `fitlme`.

**An engine column says which engine IMPLEMENTS a design, not what the host machine needs to
run it.** On the default CmdStan path the Statistics and Machine Learning Toolbox is required
by four designs: the gamma (scaled chi-square) **concurrent** difference scores
(`family='gamma'` with `diffrescor=2`) for analyses **7**, **8**, and **10**, whose
Gaussian-copula extractors call `normcdf` and `gaminv`, and gamma analysis **21**, whose
marginal diagnostics call `tiedrank` (through `psyrat_rank_diagnostics`). Without the toolbox,
preflight also refuses every other gamma run that sets `diffrescor=2` or `diffwpcov=2`,
which includes gamma analyses 17 through 20. Every other design runs on base MATLAB
via CmdStan. (**B39**, which found the toolbox was needed for every design, was RESOLVED
2026-08-21: the two `nansum` call sites in the bundled MatlabStan `StanFit.m` were replaced with
`sum(...,'omitnan')`, and `prctile` was removed from `psis/psislw.m` under **B40**.) Read a `@`
in the Stan column as "this design has a CmdStan implementation"; see
`dependencies_support_matrix.md` for the full per-machine requirement table.

---

## 3. The matrix

### 3A. Single score: 8 cells, all shipped

The residual-coupling axis does not apply: there is only one event.

| Facets | Level | Moderation | # | Gau | g-nu | g-LS | Stan | HMC | flme |
|---|---|---|---|---|---|---|---|---|---|
| one | group | static | 1-4 | @ | @ | X [a] | @ | o | @ |
| one | subject | static | 6 | @ | @ | @ | @ | @ | X [b] |
| one | group | dynamic | 11 | @ | @ | @ | @ | @ | X [b] |
| one | subject | dynamic | 26 | @ | @ | @ | @ | o [c] | X [b] |
| two | group | static | 5 | @ | @ | X [a] | @ | @ | @ |
| two | subject | static | 25 | @ | ~ [t] | ~ [t] | @ | o [c] | X [b] |
| two | group | dynamic | 14 | @ | ~ [t] | ~ [t] | @ | @ | X [b] |
| two | subject | dynamic | 27 | @ | ~ [t] | ~ [t] | @ | o [c] | X [b] |

### 3B. Two-event difference score: 24 cells, 16 shipped

| Facets | Level | Moderation | Coupling | # | Gau | g-nu | g-LS | Stan | HMC | flme |
|---|---|---|---|---|---|---|---|---|---|---|
| one | group | static | none | 7 | @ | @ | @ | @ | @ | X [b] |
| one | group | static | population rho | 7* | @ | ~ [d] | X [e] | @ | @ | X [b] |
| one | group | static | per-subject rho | - | - | - | - | - | - | - |
| one | subject | static | none | 8 | @ | @ | @ | @ | @ | X [b] |
| one | subject | static | population rho | - | o [f] | - | - | - | - | - |
| one | subject | static | per-subject rho | 8* | @ | ~ [g] | X [e] | @ | @ | X [b] |
| one | group | dynamic | none | 12 | @ | @ | @ | @ | @ | X [b] |
| one | group | dynamic | population rho | 17 | @ | ~ [x] | o | @ | @ | X [b] |
| one | group | dynamic | per-subject rho | - | - | - | - | - | - | - |
| one | subject | dynamic | none | 13 | @ | X [h] | @ | @ | @ | X [b] |
| one | subject | dynamic | population rho | 19 | @ | X [h] | @ [i] | @ | @ [j] | X [b] |
| one | subject | dynamic | per-subject rho | 21 | @ | o | ~ [w] | @ | @ [j] | X [b] |
| two | group | static | none | 10 | @ | @ | @ | @ | @ | X [b] |
| two | group | static | population rho | 10* | @ | ~ [d] | X [e] | @ | @ | X [b] |
| two | group | static | per-subject rho | - | - | - | - | - | - | - |
| two | subject | static | none | - | X [k] | X [k] | X [k] | - | - | - |
| two | subject | static | population rho | - | X [k] | X [k] | X [k] | - | - | - |
| two | subject | static | per-subject rho | - | X [k] | X [k] | X [k] | - | - | - |
| two | group | dynamic | none | 15 | @ | X [h] | ~ [u] | @ | @ | X [b] |
| two | group | dynamic | population rho | 18 | @ | ~ [x] | o | @ | @ | X [b] |
| two | group | dynamic | per-subject rho | - | - | - | - | - | - | - |
| two | subject | dynamic | none | 16 | @ | X [h] | ~ [u] | @ | @ | X [b] |
| two | subject | dynamic | population rho | 20 | @ | X [h] | ~ [l] | @ | @ [j] | X [b] |
| two | subject | dynamic | per-subject rho | 22 | @ | o | o | @ | @ | X [b] |

`7*`, `8*`, `10*` are the same analysis number with `diffrescor=2`; concurrency selects
a different builder inside the case rather than a new analysis number. In the dynamic
branch concurrency *does* change the number (12 -> 17, 13 -> 19, 15 -> 18, 16 -> 20, and
`ssrescor=2` gives 19 -> 21, 20 -> 22).

### 3C. Four-event difference-of-differences: 16 cells, 3 shipped

| Facets | Level | Moderation | Coupling | # | Gau | g-nu | g-LS | Stan | HMC | flme |
|---|---|---|---|---|---|---|---|---|---|---|
| one | group | static | none | 9 | @ | @ | @ | @ | @ | X [b] |
| one | group | static | concurrent | - | X [m] | X [m] | X [m] | - | - | - |
| one | subject | static | either | - | X [n] | X [n] | X [n] | - | - | - |
| two | group | static | either | - | X [k] | X [k] | X [k] | - | - | - |
| two | subject | static | either | - | X [k,n] | X [k,n] | X [k,n] | - | - | - |
| one | group | dynamic | either | - | X [o] | X [o] | X [o] | - | - | - |
| one | subject | dynamic | none | 28 | @ | X [h] | @ | @ | o [c] | X [b] |
| one | subject | dynamic | concurrent | - | X [r] | X [r] | X [r] | - | - | - |
| two | group | dynamic | either | - | X [o] | X [o] | X [o] | - | - | - |
| two | subject | dynamic | none | 29 | @ | X [h] | ~ [y] | @ | o [c] | X [b] |
| two | subject | dynamic | concurrent | - | X [r] | X [r] | X [r] | - | - | - |

For Gaussian data, analysis 9 withholds dependability at unequal trial counts, and
the heatmaps and the residual variances at any counts, because their posterior
means do not exist
([Section 9.4 of the manual](manual/09_viewing-results.md#94-difference-of-differences-results)).

### 3D. Split scores: 4 cells, all shipped, Gaussian only

Splits are a Stage-1 design: non-difference, group-level, non-dynamic only (the guard
rejects any other combination before an analysis number is assigned).

| Splits | Facets | # | Gau | g-nu | g-LS | Stan | HMC | flme |
|---|---|---|---|---|---|---|---|---|
| parallel | one | 1-4 relabeled | @ | X [s] | X [s] | @ | o | @ |
| parallel | two | 5 relabeled | @ | X [s] | X [s] | @ | @ | @ |
| nonparallel | one | 23 | @ | X [s] | X [s] | @ | o | @ |
| nonparallel | two | 24 | @ | X [s] | X [s] | @ | o | @ |

Analysis 23 additionally rejects group/event facets; analysis 24 is group/event aware.
Both report the observed design. The viewer can also project to another number of
splits and, for analysis 24, of occasions, with the items per split held fixed.
Neither projects over item counts.

### Footnotes

- **[u]** Gamma location-scale analyses 15/16 have group G recovery
  evidence in two balanced two-occasion panels. The mean participant G in
  analysis 16 also recovered. In a separate D study, the low fit missed the
  point-error tolerance and the high fit was refused because of a software
  error, since corrected. In 400 simulated two-occasion data sets, group G for
  the average of both was within .10 of its planted value in 79% to 84%, and D
  over occasions was not recovered.
  [Chapter 15 of the manual](manual/15_advanced-designs.md) gives the tested
  design, results, and arithmetic group-D cross-check. These analyses fit
  long-format observations with shared ordinal trial and occasion effects,
  independent observation errors, and full nonlinear mean-surface covariance.
  Their D-study projection uses exact nested trial overlap and equal shared
  occasion sets. Every log-scale random-effect SD has a core density with a fixed
  quartic tail, which gives finite transformed posterior moments under the
  stated proper-prior model; the unmodified half-t tails do not. The core is
  half-t, except for the two occasion SDs, whose core is half-normal(0, 0.15)
  since the owner ruling of 2026-11-16. Since the same ruling date the intercept
  prior centers are derived from the data of each fitted stratum.
  Population-marginal and typical-person observation-variance targets are
  explicit. Derivation and validation limits:
  [`gamma_dynamic_twofacet_derivation.md`](gamma_dynamic_twofacet_derivation.md).
  CmdStan is the only engine for the Gamma arms; HMC remains Gaussian-only.

- **[x]** Gamma 17 is Experimental. Gamma 18 is Development-only. Both use
  CmdStan, matched trial positions, a shared shape per event and one residual
  correlation. Extreme marginal probabilities are clipped. Use intervals for
  the raw components of 17. The six-panel pilot for 18 required refits; the
  present form of its program had divergent transitions in none of 200 simulated
  data sets of the same size (four chains of 2,000 saved draws; recovery of G and D: Chapter 15,
  Section 15.4).
- **[w]** Gamma location-scale analysis 21 is fitted by the three-stage cut estimator of
  the frozen specification gamma21-freeze-v1: CmdStan fits the analysis 19 Gamma margins
  without a copula, a conditional hierarchy then estimates each participant's residual
  (Gaussian-copula) correlation from thinned marginal draws, and the last stage computes
  each participant's G and D. It runs for one visit, two events, one Dimension 1 column and
  no group column, with `gammascale=2` chosen explicitly and without within-chain
  threading; other configurations are refused before sampling. The method fixes the
  target acceptance (0.90), maximum tree depth (10) and initialization radius (0.1) of
  the marginal fit, and the chains, warmup and saved iterations come from the run. It
  reports participant G and D and the location and spread of the participant
  correlations, with no reliability curve over the moderator, intraclass correlation or
  SEM. Its evidence is a feasibility study of 80 participants with 24 or 40 fitted pairs,
  and the calibrated decision about variation between participants is made only in that
  configuration (four chains of 750 warmup and 500 saved iterations, default priors) for
  CmdStan 2.36.0 or 2.38.0 draws; the toolbox defaults (5,000 warmup and 5,000 saved
  iterations) are outside it. See section 5 and [Chapter 15](manual/15_advanced-designs.md),
  Section 15.5.
  CmdStan is the only engine for the Gamma arm, and the Statistics and Machine Learning
  Toolbox is required.

- **[y]** No single label for the gamma arm: its recovery evidence is one simulated data set. See
  sections 5 and 7.
- **[a]** Analyses 1-5 have no location-scale variant **by decision**. In analyses 1-4 it
  would change the coefficients little. In analysis 5 it would change G and D, because a
  participant's mean differs between occasions there and the two parameterizations make
  different assumptions about the noise that goes with it (manual, Section 15.4). Stated in
  the accept-list guard's own error text.
- **[b]** Not `fitlme`-doable. `fitlme` fits single-residual plain-Gaussian mixed models;
  every cell marked here needs a per-subject heteroscedastic residual, correlated random
  effects, or a multivariate residual. Recorded per design key in
  `subroutines/estimation/psyrat_native_supported.m`.
- **[c]** CmdStan-only "for now": the case passes `native_key = ''`, which refuses a
  native fallback rather than silently fitting a different model. Analyses 25, 26, 27,
  and the Gaussian arms of 28/29 (owner ruling 2026-08-20: the native HMC port of the
  four-margin model is a separately scoped follow-up).
- **[d]** Group-level concurrent gamma has two copula parameterizations, selected by
  `dispersion`: `2` = one fixed nu per event, shared by all participants (the default for this
  design; status Tractability checked, robustness not, see section 5) and `1` = per-person
  log-nu (**EXPERIMENTAL**, S11).
- **[e]** Location-scale is barred for the concurrent static designs: the observed-scale
  residual covariance of the Gaussian-copula scaled-chi-square model has not been defined
  for the direct residual-SD parameterization. Analyses 19/20 escape this via the modular
  cut-copula carve-out.
- **[f]** The static subject-level one-facet difference offers **no population-rho**
  concurrent variant, because its concurrent arm is per-subject rho by construction. The dynamic
  sibling offers both (19 population, 21 per-subject). Asymmetry, not a defect; see
  section 6.
- **[g]** Subject-level reliability requires per-person nu, because a dispersion shared by all
  participants is a group-level estimand. This design therefore has **no non-experimental
  gamma parameterization**.
- **[h]** Location-scale only. The log-nu dispersion model is an **absent derivation**,
  not an unbuilt branch: the per-participant conversion these designs need is defined on
  a direct residual SD.
- **[i]** Modular cut-copula: stage-1 Stan fits Gamma margins with no copula, the residual
  coupling is estimated post hoc and converted by quadrature. The result is a **CUT
  posterior**, disclosed through the provenance carriers.
- **[j]** Native HMC covers the **Gaussian** arm only. The gamma arm sets
  `native_key = ''`, and gamma is pinned to CmdStan upstream regardless.
- **[k]** Rejected by preflight in every family: a two-facet subject-level static
  difference, and any two-facet static difference-of-differences.
- **[l]** **DEVELOPMENT-ONLY**: the two-facet cut-copula configuration has no empirical
  anchor. See section 5.
- **[m]** The four-event difference-of-differences supports only non-concurrent events
  (residual covariance defined as exactly 0), **in every family**.
- **[n]** Rejected by preflight: difference-of-differences with subject-level error
  variance is supported only together with `dynrel=2` (analyses 28/29).
- **[o]** The dynamic difference-of-differences is **person-specific only**, so the routing
  gate rejects a group-level request.
- **[p]** Retired 2026-08-20. This letter recorded "no Gaussian model of the estimand has
  been derived"; the owner ruling of that date reopened the decision and the Gaussian
  arms shipped (recorded in the development repository's formula audit, section 26). Kept
  as a tombstone so older references to [p] resolve; no cell carries it.
- **[q]** Retired 2026-08-20 with [p]: its "a gamma-only design can never reach a native
  engine" consequence dissolved when the Gaussian arms shipped. The native columns for
  28/29 now read from [c] (Gaussian: CmdStan-only for now) and [b] (not fitlme-doable).
- **[r]** The dynamic difference-of-differences is **nonconcurrent by estimand**: all six
  pairwise residual covariances are fixed to exactly zero, so concurrency cannot be
  enabled.
- **[s]** The gamma family models **single-trial** dispersion (Var = 2*mu^2/nu). A split
  score is the MEAN of n_i items, so the scaled-chi-square mean-variance relationship does
  not hold on split means. **Closed decision, not a deferral. Do not reopen.**
- **[t]** **RESTRICTED** (2026-09-21): in the six gamma arms of analyses 14, 25 and 27 the
  variance components and pooled residual are not recovered at level with few occasions;
  coefficients usable with a caveat. Averages of variances, and of the SDs and SEMs formed from
  them, are withheld, because their posterior means are infinite (2026-12-23); sigma(0) keeps its
  average. See section 5.

---

## 4. Gap register

### 4.1 Gamma gaps that are buildable

**Analysis 22** remains unavailable under Gamma. Analyses **15/16**
and **21** have location-scale implementations. Their log-nu variants
remain unavailable. The Gaussian design templates exist, but do not establish
the correctness of a Gamma likelihood or its nonlinear observed-scale conversion.

Scope, blockers, difficulty ratings, and the derivation roadmap are maintained
in the development repository. Summary of what blocks each:

| # | Design | Blocker |
|---|---|---|
| 15 | two-facet group-level dynamic difference | LS available. Group G recovered in the tested balanced two-occasion panels. Of two dedicated D panels one missed the accuracy target and one was refused because of a software error, since corrected. In 400 simulated two-occasion data sets group G for the average of both was within .10 of its planted value in 79% to 84%, and D over occasions was not recovered. Broader calibration and empirical anchor outstanding |
| 16 | two-facet subject-level dynamic difference | LS available. Group G and mean participant G recovered in the tested balanced two-occasion panels. Of two dedicated D panels one missed the accuracy target and one was refused because of a software error, since corrected. In 400 simulated two-occasion data sets group G for the average of both was within .10 of its planted value in 79% to 84%, and D over occasions was not recovered. Broader calibration outstanding |
| 17 | one-facet group-level concurrent dynamic difference | Experimental shared shape. Component means unavailable. Verify end-to-end scoring |
| 18 | two-facet group-level concurrent dynamic difference | Development-only shared shape. Automatic refitting remains unverified |
| 21 | one-facet subject-level per-subject-rho difference | LS available for one visit, two events, one dimension and no groups (footnote [w]). Feasibility evaluated at 80 participants with 24 and 40 fitted pairs. No live recovery test in this repository; broader calibration outstanding |
| 22 | two-facet subject-level per-subject-rho difference | Not implemented under Gamma. The analysis 21 method was evaluated at one visit only |

Also open, and listed there rather than here: the concurrent four-event
difference-of-differences ("9 + rescor"), which has **no template in either family** and
needs an estimand decision first.

### 4.2 Closed decisions

These are **not** backlog items. Each was decided on the merits and should not be reopened
without a new owner ruling.

| Cell | Decision |
|---|---|
| Splits under gamma (23, 24, and parallel splits) | Permanently excluded. A split mean is not a single trial; the scaled-chi-square mean-variance relationship does not hold on it |
| Location-scale for analyses 1-5 | No LS variant. It would change little in analyses 1-4; analysis 5 would get another G and D (note [a]) |
| Log-nu for analyses 13, 15, 16, 19, 20, 28, 29 | Absent derivation. These conversions are defined on a direct residual SD |
| Location-scale for concurrent 7, 8, 10 | The copula model's observed-scale residual covariance is undefined for the direct residual-SD parameterization |
| Gamma under any native engine | The native engines are family-blind; the pin exists so a gamma request cannot silently be fitted as Gaussian |

One former row is gone from this table: "Gaussian for analyses 28, 29 - no Gaussian model
of the estimand has been derived" was reopened by owner ruling 2026-08-20 and both Gaussian
arms shipped (recorded in the development repository's formula audit, section 26;
CmdStan-only per footnote [c]). Its old footnotes [p]/[q] are kept as tombstones.

### 4.3 Barred in every family

Design cells with no implementation in Gaussian **or** gamma, rejected upstream:

- Two-facet subject-level **static** two-event difference (preflight)
- Two-facet **static** difference-of-differences (preflight)
- Subject-level **static** difference-of-differences (preflight)
- **Concurrent** difference-of-differences (the case-9 guard, in every family)
- **Group-level dynamic** difference-of-differences (the routing gate; person-specific only)
- Per-subject rho outside the subject-level concurrent difference designs (static
  analysis 8 and dynamic analyses 21 and 22)

---

## 5. Status flags

These shipped cells carry a caveat that a bare availability mark would hide: the gamma
concurrent arms of analyses 7, 8 and 10, analysis 20, the gamma location-scale arms of
analyses 15, 16, 21 and 29, the six gamma two-facet arms of analyses 14, 25 and 27, and the gamma arms of
analyses 17 (Experimental) and 18 (Development-only), which footnote [x] describes.

**EXPERIMENTAL: per-person log-nu copula (`dispersion=1`), analyses 7, 8, 10 concurrent.**
Convergence has **not** been established for data in general. The in-repo subject-level fit that
reached R-hat of about 2.5 with ESS of about 2 used an earlier program with a wrong slope. With the
corrected program, all 240 fits of analysis 8 to simulated data (60 participants, 40 pairs of
trials) passed the convergence check; other sample sizes have been checked much less. The recovery test
of analysis 10 (one simulated data set, three occasions) converges. Over three occasions G came out at
.660 for a planted .75, which its 95% interval includes; in 55 other simulated data sets of this design
G was within .08 in 49. G within one occasion came out at .829 for a planted .845 and was within .08 in
all 55. Since 2026-12-23 the point check of the test (allowed error .08) uses G within one occasion;
G and D over occasions are checked by their 95% intervals. Analysis 8 has no non-experimental alternative, because subject-level
reliability requires per-person nu. Disclosed in `psyrat_provenance_lines` and in the export headers;
**there is no on-screen label**.

The `dispersion=2` default for analyses 7 and 10 (one fixed nu per event) is the tractable
alternative but is itself hedged in its own disclosure text as establishing
"tractability, not robustness". For analysis 7 it rests on one dataset at one choice of sampler
settings. For analysis 10, whose present program samples cell totals, none of 200
simulated data sets had divergent transitions (four chains of 2,000 saved draws).

**DEVELOPMENT-ONLY: analysis 20 (two-facet subject-level concurrent dynamic difference,
gamma location-scale).** The two-facet configuration has no empirical anchor: the
reference bundle's own two-facet runs were prepared against a simulated second occasion
and were never sampled, so unlike the one-facet design there is no completed external fit
to replay against. In nine simulated data sets with two occasions (80 participants, 40 pairs of
trials per occasion, default priors) every fit had divergent transitions, and participant D was .24
to .45 too low. The results window, the figure, and every
export say not to report the results (`psyrat_gamma20_notice`).

**Gamma location-scale dynamic differences (analyses 15 and 16).**
These analyses have a documented full likelihood and
observed-scale derivation, with an explicit population-signal/own-observation
participant target. Their separate `gamma_difftrt_target` carrier discloses
the fitted model, selected surface, covariance policy and count projection through the
viewer, report and saved figures. Their quartic SD priors ensure finite
transformed moments under the stated assumptions. See the [validation record](gamma_dynamic_twofacet_validation.md)
for the scoped G recovery results, the two-occasion limitation for Gamma D,
and the results of the earlier sampler checks.

**Gamma location-scale analysis 21 (per-participant residual correlation).** A three-stage
estimator with a frozen numerical method (gamma21-freeze-v1): CmdStan fits the analysis 19
margins without a copula, a conditional hierarchy estimates each participant's residual
correlation from thinned marginal draws, and participant G and D follow from a Hermite
expansion of the trial-averaged residual covariance.
Like 19 and 20 the result is a cut posterior. The method has one shared numerical retry
and is never refitted by the wrapper. Its evidence is a feasibility study of 1,350
simulated datasets (2,700 matched fits) of 80 participants with 24 and 40 fitted pairs,
scored at a 24-pair difference, in which participant G and D recovery and the detection of
variation between participants met their prespecified criteria in both arms. Each result
states whether it matched that study's design size, sampler settings and priors, at which score
length it was scored, and how many pairs were fitted. The decision about variation
between participants is made only for a matched result whose chain files record CmdStan
2.36.0, the build the cutoffs were calibrated on, or 2.38.0, under which a rerun of all 998
calibration fits on the cluster the calibration ran on reproduced every draw and both cutoffs.
Under any other build the statistic is reported without a decision, because that build has not been
shown to reproduce the calibration. This includes 2.40.0, which this version requires, so a new fit
reports the statistic without a decision.
One text source
(`psyrat_gamma_ssrho_lines`) writes these statements: the configuration label, the
CmdStan version and the decision or its limits go into the provenance lines of the report
and of every export header, and the score and fitted lengths into the viewer notes, the
figure caption and the participant export header. The variance-component export states
the fitted length in its header and gives the score length in its `n_trials` column.

**Gamma location-scale analysis 29 (person-specific dynamic difference-of-differences with
occasions).** No single label (owner, 2026-12-23; called Supported in 0.1.0-beta and 0.1.1-beta).
The evidence is one simulated data set. For the typical person, G met its criterion (.826 for a
planted .876), and D, which the test does not score, came out at .62 for a planted .81. The order of
the participants by G missed its criterion (rank correlation .45, at least .5 required), and their
order by D was not recovered. Section 7 has the details. PsyRAT shows its caution about two
occasions beside D; the evidence itself **has no carrier on screen or in an export**.

**RESTRICTED: three gamma two-facet designs, analyses 14, 25 and 27, g-nu and g-LS alike
(owner rulings 2-4, 2026-09-21; queue rows 3a and 29).** Not a convergence status: the five
scope captures, the retained control and the first prospective fit converged (the second prospective fit did not, R-hat
1.1351, ESS 12, recorded beside the finding). With three or four occasion levels in each
reviewed capture of these designs, the population variance components and the pooled residual
are not recovered at level. Since 2026-12-23 the averages of variances, and of the SDs and SEMs
formed from them, are withheld with any number of occasions, because their posterior means are
infinite under the half-t priors; the intervals stay, and sigma(0) keeps its average. As
variance-scale ratios of the average of the posterior
draws to the planted value, the five re-evaluated scope captures put the occasion component at 2.4
to 12.1 times, the highest-order remainder at 2.2 to 7.2 times and the pooled residual at 1.1 to
1.9 times, with several 95% intervals excluding the truth; the retained analysis-27 LS capture,
reviewed as a control, read 1.42, 1.66 and 1.02, which is not a new pass. Two prospective
analysis-27 fits: occasion component 60.1 and 2.45 times, highest-order remainder 31.6 and 3.35
times, pooled residual 1.83 and 2.95 times. The pattern is consistent with raw-scale components
that are exponentials of squared log-scale SDs whose posteriors are right-skewed with few
occasions. In the four reviewed captures of 14 and 25, whose scores averaged near 5.5 (manual,
Section 15.6), G and D came out within about .03 and .06 of the truth, which is no bound (manual,
Section 5.4); for 27 both G and D are biased
downward in the converged fits (medians across participants of the posterior-mean coefficient
minus its planted value: G about -.05 LS at four occasions and -.10 log-nu at three, D -.13 in
the converged prospective fit, -.10 log-nu and -.02 in the retained capture; the non-converged
second prospective fit gave D +.08) with ordering kept (r >= .86).
Wherever production was compared with an independent enumeration it agreed to 2e-12 or better,
which shows implementation consistency, not recovery, calibration, identifiability or sampling
validation. The one-facet gamma dynamic designs
(11, 26) do not show it. Disclosed on four surfaces from one text source
(`psyrat_gamma_twofacet_restriction`): a modal notice at Analyze before the save dialog, an
on-screen note in `psyrat_startview_dynrel` (14, 27) and `psyrat_startview_trt` (25), a note
above the panels of the saved surface figure (14, 27) and subject plots (25) with a
`design_maturity` record in the FIG (`psyrat_restricted_figure_note`), and a
`Design maturity: RESTRICTED` line in every export header. The predeclared LS27 recovery
assertion (in the test `TestGammaTwoFacetDynrelSserrLsRecovery`) keeps its
recorded FAIL as the adjudicated outcome. **The first of the maturity labels with an on-screen
carrier** (the cut-posterior disclosure below already had one, under the dynrel viewer's
variance-components table).

**CUT POSTERIOR: analyses 19 and 20 under gamma.** The modular cut-copula workflow fits
the margins without the copula and estimates the residual coupling post hoc, so the result
is a cut posterior, not a full Bayesian one. Analyses 28/29 are explicitly **not** cut
posteriors, because they have no dependence module at all: their residual covariances are
zero by estimand.

The toolbox version carries `-beta` because the interface and the shape of the outputs are
still moving. It is not a statement that the estimates are provisional. Analyses 7, 8 and 10
carry their own labels, as set out above.

---

## 6. Known asymmetries

**Analysis 8's concurrent arm fits a different coupling structure in each family.** Under
Gaussian it estimates a **per-subject** correlation, `rho[s] = tanh(rescor_mu +
sd_rescor * z_rescor[s])`. Under gamma it delegates to analysis 7's **population**
Gaussian-copula model and folds the per-person copula residual cross-covariance into the
subject-level residual downstream. Same user-facing design, two coupling models. This is
deliberate and disclosed in the case comment; it is recorded here so nobody "fixes" one
side toward the other (Golden Rule 1).

**Only one design has two native engines.** Analysis 5 (`trt`) is the sole design both
native engines implement, so the HMC-before-fitlme preference branch of the auto cascade is
exercised by exactly one design in production.

**`native_key = ''` is overloaded.** It marks both "CmdStan-only by design" and "typo or
unregistered key", and both resolve through the same empty-engine-set path, so the overload
itself still stands.

**The testing gap it created is CLOSED (2026-08-20).**
`TestStanModelSnapshots.testNativeKeyMatchesCaseSite` now captures the key each analysis
actually passes to `psyrat_run_stan` and pins it three ways: against a golden map covering
every scenario, against an allowlist of the analyses permitted to pass an empty key, and
against the `psyrat_native_supported` registry. A mistyped key now fails the unit lane
instead of silently degrading that analysis to CmdStan-only. This closes the case-site leg
of the three-way contract `TestNativeEngine.testRegistryDispatchConsistency` documents.

---

## 7. Validation evidence

Most shipped cells have live CmdStan known-truth recovery coverage.
The exceptions, recorded rather than closed for the beta (owner ruling 2026-09-05; list completed on
2026-12-23), are:

- **Analyses 2 to 4, both families.** They apply the model of analysis 1 to each group or event and
  have no recovery test of their own.
- **Gaussian.** The four-event difference-of-differences (analysis 9) has a live test only for the
  native HMC engine (`TestDodNativeHmcRecovery`; the integration factory carries no four-event
  scenario). Until 2026-12-24 that test simulated new trial effects for each participant, while the
  model has one set for all, so its earlier runs are no recovery of the fitted design. The corrected
  test ran once, on 2026-12-24 (one simulated data set; the fit converged), and passed: it checks the
  person variances, the residual variances and the person variance of the contrast. It prints the
  trial variances but does not check them. Analysis 5, analysis 7 without a residual covariance, and analysis 8 with one also have a
  live recovery test only for that engine. Analysis 8 without a residual covariance has none, and
  analyses 26 and 27 have none of their own (the qualification below).
- **Gamma analysis 7, events not measured together.** No recovery test fits it. Analysis 8 fits the
  same model, and its tests cover both parameterizations. They check the participants' G and parts of
  the model, but not the group residual, G or D that analysis 7 reports.
- **Gamma analyses 17 and 18.** They have no recovery test here. Chapters 15 and 16 of the manual give
  their evidence.
- **Gamma analysis 19.** It is checked only by `TestModularCutCopulaExternalReplay`, a replay of an
  external reference fit that runs no sampler and skips without the bundle.
- **Gamma analysis 21.** It has no recovery test in this repository. Its unit tests run the second
  and third stages on chain files from a stand-in for the CmdStan fit and, draw for draw, on the
  retained draws of one 24-pair pilot fit of its feasibility study, which are kept as test fixtures. Its
  evidence is the feasibility study of its frozen method and a replay of that study's pilot fits
  through the toolbox code; neither the study, the tests nor the full replay is distributed with the release.
- **Gamma analysis 29.** Its recovery test, `TestGammaDodDynrelTrtLsRecovery`, runs only when asked
  (`PSYRAT_G29_MATCHED_RECOVERY_RUN` set to 1). It fits one simulated data set: 45 participants, two
  occasions, and 12, 15, 10 and 13 trials per occasion for the four events. Its earlier form scored
  these counts, with a planted G of .803 and an allowed error of .06. It passed on a Mac (CmdStan
  2.38.0; G .743, 95% interval .22 to .89) and missed on a Linux cluster (CmdStan 2.36.0; G .740,
  .23 to .89). PsyRAT now withholds the posterior means of G and D at such unequal counts, so the
  present form scores 13 trials and four occasions for every event, with a planted G of .876. Its
  one run for 0.1.2-beta (2026-12-23, Linux cluster, CmdStan 2.40.0) met one of its two criteria and
  missed the other. G came out at .826 (95% interval .42 to .93), an error of .0498. The rank
  correlation between the planted and the estimated G of the participants was .45, and the test asks
  for .5. The fit was 95% certain of the order in only about 90 of the 990 pairs of participants, so
  this data set can hardly put them in order. The participants' own deviations in log residual SD
  correlate .75 to .82 with the planted ones, depending on the event. The test does not score D. In
  this fit D came out at .62 for a planted .81 (95% interval .10 to .87), and the participants'
  order in D was not recovered at all (rank correlation .00). The run is not independent of the
  earlier two, because the data are the same, and at these counts the same .06 allows a larger
  relative error. The criterion for the order is not demanding: the moderator alone, with its
  planted slopes, would give .56, which is more than this fit reached. One simulated data set cannot
  show how well an analysis recovers reliability in general, whether the test passes or misses. The
  owner had kept the label Supported on 2026-12-23, before this run. After it, on the same day, the
  owner decided that the gamma arm has no single label.

The other gamma analyses (1, 5 to 16, 20 and 25 to 28) each have at least one recovery test, with both
parameterizations covered separately wherever both are legal (the `*LsRecovery` twins), except in
analysis 7 (above). Footnote [u] gives the results for 15 and 16. This list says where a test exists,
not that it passed. Section 5 and the maturity table in `CHANGELOG.md` give the known caveats.

The GAUSSIAN arms of 28/29 (shipped 2026-08-20) have their own live recovery tests,
`TestDodDynrelRecovery` and `TestDodDynrelTrtRecovery`, both load-bearing and both observed
PASS on 2026-08-20 (28: max R-hat 1.0000, G(0) recovered 0.857 vs true 0.829, per-person
rank correlation 0.881 at 2x750/750; 29: max R-hat 1.0000 over 161 parameters, CES G(0)
0.861 vs true 0.835, rank correlation 0.916 at the gamma-29 4x1500/1000 budget; occasion
SDs are prior-dominated at nocc=2 and stay printed diagnostics, the known weak
identification of occasion-level components). The gamma-28 recovery was re-run in the same
session and passed, pinning live non-regression of the gamma arm across the increment.

One recovery test gives no evidence for this version (added 2026-12-23):
`TestModularCutCopulaTrtRecovery` for gamma analysis 20, with 2 chains of 750 + 750 iterations. On
the Linux cluster this short fit does not converge, so the test stops before its checks and counts
as skipped. The largest R-hat is 1.22 with CmdStan 2.36.0 and 1.21 with 2.40.0. On a Mac with
CmdStan 2.38.0 the test converged (1.01) and passed, last in October 2026. PsyRAT's default is 4
chains with 5,000 + 5,000 iterations, so the skip does not show that the analysis fails.

**Recovery tests that needed longer runs (added 2026-12-25).** Of 48 recovery classes run on a Linux
cluster with CmdStan 2.40.0 or the native HMC engine, nine had a fit that did not converge at the
test's own run length. All nine converged and passed with longer runs on the same data and seeds.
Three are CmdStan tests, which keep the longer length (2,000 + 2,000): analysis 6, analysis 25, and
analysis 12 with unequal trial counts. Six are native tests (1,000 + 1,000): analysis 10 with a residual
covariance, 12, 13, 15, 20 and 22. The native tests keep their short length and can therefore be skipped
in a normal run. Each fit is one simulated data set.

**Gaussian analysis 13 with very different trial counts (added 2026-12-24).**
`TestUnbalancedDiffDynrelRecovery` simulates 80 participants with 8 trials of one event and 80 of
the other. Its fit of analysis 13 now has PsyRAT's default run length, because 2 chains of 700 + 700
iterations did not converge on the Linux cluster with CmdStan 2.40.0 (largest R-hat 1.16). The
longer fit converges (largest R-hat 1.005), and the test passes: G is .84, .76 and .63 for planted
.79, .71 and .61 (moderator at -1, 0 and 1). The independent sampler named below gives the same
values for these data, so the pass mainly shows that the test now reaches its checks. `psyrat_run`
also fitted 80 more simulated data sets at its defaults. In half of them the counts differ between
participants (4 to 25 and 55 to 116). All 80 fits passed PsyRAT's convergence check (R-hat below
1.1, effective sample size at least 40) at the first attempt. The largest R-hat was 1.04 and the
smallest effective sample size 198. The slowest parameter is nearly always the covariance between
the two events' trial effects.

On the same data an independent sampler of the same model gives the same G and D for the typical
person: on average they differ by less than .001, and in no data set by more than .004. It uses the
same priors and the same formulas for G and D, so this checks the sampling and not the formulas.
Averaged over the 40 data sets of each kind, G comes out .00 to .03 too high, and D is between .009
too low and .013 too high. In 4,000 simulated data sets the independent sampler puts G .01 to .03
too high, mostly because of the prior on the correlations between the person effects, and its 95%
intervals contain the planted G in 92% to 93% of them. D is between .01 too low and .02 too high
there.

All these data sets have one group, one moderator, 80 participants, medians of 8 and 80 trials and
one set of planted values, in which the true scores of the two events correlate .75. With a lower
correlation the average error of G is smaller (.00 to .01 at .30), but D then comes out up to .02
too low. Trial effects were simulated without a correlation, so D was not tested where its
convention for unequal counts matters. The recovery tests of analysis 13 at 30 trials per event and
of analysis 12 at 8 and 80 passed with CmdStan 2.40.0 and the present default priors
(December 24 and 25, 2026; largest R-hat 1.02 for analysis 12, with 2,000 warmup and 2,000 sampling
iterations per chain).

**Do not audit this coverage by filename.** Several two-facet analyses are tested inside
the file named for their one-facet sibling, because the two designs share a test class:
analysis 18 lives in `TestDiffDynrelRescorRecovery`, 20 in `TestSubjDiffDynrelRescorRecovery`,
and 22 in `TestSubjDiffDynrelSsRescorRecovery`. A filename sweep reports those three as
uncovered when they are not.

**The qualification: analyses 26 and 27 have no Gaussian recovery test of their own.** They
reuse the case-11 and case-14 Stan models verbatim, so the FIT is covered by those analyses'
recovery tests and the draws are identical; what 26/27 add is a downstream per-participant
read-out, which is covered offline rather than by a live run. That is a reasonable division,
but it means a change to the read-out alone would not be caught by any live CmdStan test.

Three cells carry **external** grounding, meaning a replay against the owner's completed reference
fits rather than against simulated truth. That is stronger evidence than self-consistent
recovery, and it covers: analysis 13, analysis 19, and analysis 28 — in every case the GAMMA
arm. **No external anchor exists for the Gaussian DoD arms, and none can be minted**: the
reference bundle is gamma end to end, so where the gamma family was anchored at 28 and
unanchored at 29, the Gaussian family is unanchored at both. Their in-repo evidence ladder
(owner ruling 2026-08-20) is live planted-truth recovery for BOTH analyses as the
load-bearing gate, plus constant-draw longhand closed forms, the identity-link theorem
pins, and a full-space tie to the vetted static Gaussian DoD kernel.

Two caveats on reading a green suite, both standing:

- The accuracy suite's **regression class is regression-only**: `TestCalculationAccuracyOracle`'s
  oracle duplicates the production formulas, so its green means "unchanged", not
  "scientifically correct". The suite's other two classes (the independent oracle restating
  Rocha et al. (2026) Tables 2, 3 and 6, and the external benchmark) are the corroboration; the
  splits and dynamic designs have no independent-oracle row.
- Native-engine agreement with CmdStan is validated only for the designs recorded in
  `native_engine_validation.md`, namely analyses 5, 6, 7 and 10. The remaining native HMC designs
  have recovery tests but no CmdStan-vs-native posterior comparison.

---

## 8. Where to look next

| Question | File |
|---|---|
| Which engine will actually run, and what does it need? | `dependencies_support_matrix.md` |
| How close is native HMC to CmdStan? | `native_engine_validation.md` |
| What do the split designs estimate? | the in-app Formula Guide (Rocha Table 4/5 entries) |
| How do I run one of these designs? | [the user manual](manual/index.md) |
| What changed, and what is known to be incomplete? | `../CHANGELOG.md` |

The development trackers that record current status, open findings, and the derivation
behind each formula are internal working documents and are not distributed with the
release.
