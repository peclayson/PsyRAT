# Occasion-prior marginal: reference fixtures

Reference values and random inputs for
`subroutines/calculation/psyrat_gamma_difftrt_occ_marginal.m` (the numerical
core of the prior-sensitivity rows of Gamma analyses 15/16). The tests are in
`tests/TestGammaDifftrtOccMarginal.m`.

The quantity is, for a 2-by-2 statistic `S = O'O` of `nocc` bivariate occasion
effects and a prior `p` on `theta = (s1, s2, rho)`,

    m(S) = integral p(theta) |Sigma(theta)|^(-nocc/2) exp(-trace(Sigma(theta)^-1 S)/2) d theta

with `p` normalized and the factor `(2 pi)^(-nocc)` left out. The prior is, per
event, a half-normal or half-Student-t(3) core times `exp(-(s/c)^4)`, and an
LKJ density `(1 - rho^2)^(lkj - 1)` on the correlation.

## What the tests read

| File | Content |
|---|---|
| `reference.json` | Log marginals for 24 values of `S` and seven priors each (168 values); the conditional distribution of `theta` for six of them (`details`); exact quantiles of the redraw at fixed uniforms for six of them (`quantile_map`); and moments of the priors. The only file of expected values the tests read. |
| `uniforms.bin` | 20000 x 3 uniform numbers strictly inside (0,1). |
| `synthetic_nocc2.bin`, `synthetic_nocc3.bin` | 8000 draws each of `(theta, O)` from `p(theta) N(O | 0, Sigma(theta))` with no likelihood, for the importance-weighting tests and the calibration test. |
| `calibration_nocc*_*.bin` | Four more sets of 8000 such draws under other priors, for the calibration test of the redraw. |
| `draw_fixtures.json` | Dimensions, column names, seeds, and SHA-256 of the seven binary files. |

The binary files are IEEE 754 float32, little endian, column major. MATLAB:
`fread(fid, [rows cols], 'single=>double')` on a file opened with `'ieee-le'`.

## Where the reference values come from

Two computations that share no code with the MATLAB file or with each other.

**Method A** (`generate_reference.py`, Python with numpy). A composite
Gauss-Legendre product rule in `(log s1, log s2, atanh rho)`, written from the
definition above with no analytic reduction. It is not adaptive; its accuracy
rests on recomputation. It also gives the conditional distribution functions,
`E[s1*s2*rho]`, and two joint probabilities for the cases marked `detail`. It
cannot resolve a nearly singular `S` and skips cases with `1 - |r|` below
5e-3.

**Method B** (`crosscheck_reference.R`, R with `stats::integrate` and
`base::besselK`). Nested adaptive quadrature in two dimensions, with the
correlation integrated in closed form through modified Bessel functions of the
second kind. It applies when `nocc - 2*lkj` is a nonnegative integer (every
case with `lkj = 1`) and it handles the nearly singular cases. The closed form
is the one identity it shares with the MATLAB derivation; the script checks it
against direct numerical integration, and method A does not use it.

**Conditional distribution** (`conditional_reference.R`, R). The same nested
adaptive quadrature as method B, extended to the conditional distribution of
`theta` given `S`: (1) the exact quantiles `(log s1, log s2, atanh rho)` that
the sequential inverse-CDF transform assigns to fixed uniforms, by root
finding, for the test that has no Monte Carlo term; (2) the `detail` record of
one nearly singular case, which method A cannot resolve. Integrals over part of
the correlation range, and the correlation integral for `lkj = 2`, use a
composite Gauss-Legendre rule checked against the Bessel closed form.

`assemble_reference.py` merges all of this into `reference.json`: log marginals
from method A where it exists and from method B for the three nearly singular
cases; `details` from method A for five cases and from
`conditional_reference.R` for one (`detail_source` says which); `quantile_map`
from `conditional_reference.R`. It stops if methods A and B disagree by more
than 1e-10 in any log marginal, or if `conditional_reference.R` disagrees with
method A by more than 1e-9 on the case both compute.

### Accuracy evidence for the references

All of this is recorded in `reference.json` under `accuracy` and in the two
method files.

| Check | Result |
|---|---|
| Methods A and B, 18 cases x 7 priors with both | largest difference in log m: 5.3e-14 |
| Method A, panels of twice the width | largest change in log m: 2.6e-10 (the stored values use the narrower panels, so their own error is smaller than this difference) |
| Method A, wider correlation range | largest change: 8.9e-16 |
| Bessel closed form against direct adaptive integration, 96 combinations | largest relative difference: 8.9e-16 |
| `lkj = 2` (no closed form): three nested adaptive integrations from the definition, 2 values | differences from method A: 8.9e-16 and 3.6e-15 |
| Prior moments, R against Gauss-Legendre in Python | largest relative difference: 2.7e-15 |
| `conditional_reference.R` against method A: conditional distribution functions, mean and joint probabilities of `n2_typical`, three priors | largest difference: 5.1e-14 |
| Its numerical correlation integral against the Bessel closed form, 56 combinations down to `c = 1e-8` | largest relative difference: 2.0e-15 |
| Its quantiles: residual of the distribution-function equation of the first coordinate | at most 3.9e-14 |

Limits of that evidence. The three nearly singular cases have method B alone
as reference in this folder; nothing here that is independent of the Bessel
reduction confirms them. (The Python port described below agrees with them to
3e-9 using a different quadrature, but it shares the same reduction. The unit
8a review reproduced the log marginals with its own code, to 3e-12 on twelve
cases and to 8e-10 on the most nearly singular one, and checked the closed form
by an integration without Bessel functions; that record is outside this
folder.) The `lkj = 2` cases other than the two checked by three nested
integrations rest on method A and its own convergence record. The `detail`
values come from one method each, except for `n2_typical` where the two were
compared. The quantile map has one source; its coordinates and the direction
in which each uniform acts are part of the function's documented contract, and
the Monte Carlo redraw test, which does not depend on them, covers the same
distribution at lower resolution.

### Inputs are exact

`reference_cases.json` states each `S` by its diagonal and its correlation.
`generate_reference.py` forms `S12` in double precision, stores the three
doubles in `reference_inputs.json`, and computes `1 - r^2` from those three
doubles in exact rational arithmetic. Method B reads that file, and the tests
pass the same three doubles (and, in a second call, the exact `1 - r^2`) to
MATLAB. For the most nearly singular case the stored doubles imply
`1 - r^2 = 1.00013e-12`, not the nominal 1e-12; the stored value is the one
that counts.

## Regenerating

```
cd tests/fixtures/gamma_difftrt_occ_marginal
python3 generate_reference.py --inputs-only   # reference_inputs.json
python3 generate_reference.py                 # reference_method_a.json  (about 3 minutes)
Rscript crosscheck_reference.R                # reference_method_b.json  (about 1 minute)
python3 generate_draw_fixtures.py             # the seven .bin files and draw_fixtures.json
Rscript conditional_reference.R               # conditional_parts/*.json (about 4 minutes in
                                              # sequence; tasks can run in parallel, see --list;
                                              # needs uniforms.bin)
python3 assemble_reference.py                 # reference.json
```

Software used: Python 3.13 with numpy 2.5.0; R 4.4.2 with jsonlite. The
versions are written into the output files. The reference scripts use no
random numbers. `generate_draw_fixtures.py` uses fixed seeds; the SHA-256
values in `draw_fixtures.json` identify the files the tests were written
against, and a rerun under another numpy version is not guaranteed to
reproduce them.

## The Python port (design evidence, not a reference)

`prototype_quadrature.py` is a step-by-step Python port of the algorithm in the
MATLAB file. It exists because the MATLAB file and its tests were written
without running MATLAB: the port let the grid, the cuts, and every tolerance be
measured against the references first. `design_evidence.py` runs it on the test
inputs and on random inputs and writes `design_evidence.json`.

- No test reads `design_evidence.json` or the port.
- Agreement between the port and MATLAB shows that the port is faithful. It
  does not show that the method is right; the references do that.
- The error figures in the header of the MATLAB file and next to the tolerances
  in the test file are measurements with the port on the stated inputs. They
  are not bounds, and they are not MATLAB results.

Regenerate with `python3 design_evidence.py` (about 30 minutes on one core), or
name sections to recompute only those.

## What agreement with these fixtures does and does not show

It shows that the MATLAB function evaluates the stated integral and samples the
stated conditional distribution for the stated priors. It does not show that
the integral is the right one for a fitted model: that rests on the reading of
the emitted Stan program in the header of the MATLAB file, and ultimately on
the comparison with direct refits that the release plan requires.
