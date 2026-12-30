# Gamma design 21 kernel fixtures

Reference values for `tests/TestGammaSsrhoKernels.m` and
`tests/TestGammaSsrhoDiagnostics.m`. Every expected number in this folder was
produced outside the toolbox, by the Python programs of the Gamma 21
feasibility study, on simulated data. No participant-level research data are
stored here.

Three programs of the study's frozen source set produced the values, and they
are not interchangeable:

- The pilot scripts (`pilot_stage2.py`, `pilot_score.py`) produced the
  participant correlations, the drawn population cells, the per-draw G and D
  and the participant quantiles. They use the pilot's uniform stream (below).
- The frozen fitter (`conditional.py`, run by `preflight.py`) produced the
  spread statistic and the values of the numerical checks (grid refinement,
  odd/even difference, boundary mass of the population cells, clip count).
  None of those depends on the uniforms. The fitter draws its own uniforms
  from a NumPy generator; a draw-for-draw comparison with that stream is part
  of the recorded replay, not of these fixtures.
- The reference integrator (`reference.py`) produced the fixed-parameter
  values.

The marginal diagnostics come from the study's diagnostics program
(`marginal.py`).

| File | Content |
| --- | --- |
| `pilot24_replay.mat` | The 128 retained marginal draws (32 per chain, four chains) of a simulated data set with 80 participants and 24 trial pairs, restricted to the columns the toolbox reads; the Stan data; and the reference results from those same draws: participant correlations, drawn population cells, per-draw G and D for a 24-pair score, participant medians and 2.5th and 97.5th percentiles, the spread statistic, and the frozen fitter's numerical-check values. |
| `pilot24_chain1_excerpt.csv` | The header, the first two saved draws and the footer of chain 1, byte for byte. The reference row hash of the first draw is stored in the `.mat` file. |
| `pilot24_diagnostics.mat` | All 500 saved draws of the four chains for 23 columns (the sampler columns, parameters of each kind, and matrix entries that are and are not structural constants), with the reference R-hat and bulk effective sample size of the monitored ones and the per-chain sampler summaries. Read by `tests/TestGammaSsrhoDiagnostics.m`. |
| `fixed_parameter_fixtures.csv` | Seven fixed-parameter cases. |
| `fixed_parameter_reference.csv` | Seven quantities per case (49 comparisons) from an independent numerical integration, with the tolerance of each comparison. |
| `thinning_reference.csv` | What `numpy.linspace(1, saved, count, dtype=int)` returns for the four cases the method reaches (500 or 1,000 saved iterations, 32 or 64 kept), and the SHA-256 of the selections for every chain length from 64 to 2,000. Written by `make_thinning_reference.py`; the first row records the NumPy version. |
| `provenance.csv` | SHA-256 of every file the generator read and of every fixture in this folder. |
| `generate_gamma_ssrho_fixtures.m` | The generator. It copies reference values out of the archived evidence and computes nothing that a test checks. |

The archived evidence the generator reads (the pilot archive, the frozen
method's preflight record and the fixed-parameter verification record) is
kept in the maintainer's local development records, which are not public.
Regenerating the fixtures needs those records; the tests do not.

The uniform random numbers of the reference run are not stored. They are
rebuilt from the key text `g21-pilot-01/<pairs>/<chain>/<draw>/<person>` by
`psyrat_gamma_ssrho_uniform`, and one test checks that function against
values computed independently from the same keys.
