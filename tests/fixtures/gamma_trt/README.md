# Received programs of the cell-coordinate stage (Gamma analyses 10, 15, 16 and 18)

These twelve files are the Stan programs that the Gamma builders of these analyses write, plain and
threaded. Those of analyses 10 and 18 hold the prior centers `mu_center = log(5.5)` and
`sigma_center = log(5.5) + 0.5*log(2/18)`. (By default the centers come from the scores; the tests pass
these two numbers as `priors`.) Analyses 15 and 16 share one program, which gets its centers as data.
`psyrat_computevarcomp` passes the programs to `psyrat_gamma_trt_cellcoord`, which rewrites them in cell
coordinates before anything is stored or compiled, so they are not fitted. Until 2026-12-22 the files of
analyses 10 and 18 were the goldens of the same names in `tests/golden/stan`. The program that analyses 15
and 16 compiled before is `tests/fixtures/gamma_difftrt/cell_program.stan`.

| File | Design | Name in the check below |
|---|---|---|
| `ic_gamma_ls_diff_trt` | analysis 10, unpaired, log residual SD per participant (`gammascale = 2`) | `g10u` |
| `ic_gamma_diff_trt` | analysis 10, unpaired, log shape per participant (`gammascale = 1`) | `g10n` |
| `ic_gamma_diff_trt_copula` | analysis 10, paired, log shape per participant (`dispersion = 1`) | `g10p` |
| `ic_gamma_diff_trt_copula_fixnu` | analysis 10, paired, one log shape per event (`dispersion = 2`) | `g10f` |
| `gamma18_shared_shape` | analysis 18, paired, one log shape per event, with moderators | `g18` |
| `dynrel_gamma_ls_diff_trt_onefacet` | analyses 15 and 16, unpaired, log residual SD per participant, with moderators | `g1516` |

`TestGammaTrtCellCoordStage` maps each file to the current golden and does not call the builders.
`TestGammaTrtCellCoordCall` does: it runs each design on a small made-up table up to the point where the
program would be compiled, and compares that program with the golden. It needs neither CmdStan nor a data
file. It fails when a builder changes a part that the stage copies, when a changed part stops the stage,
and when a call skips the stage. Then update the file here to the new received program and review the
stage before refreshing the golden. `psyrat_gamma18_mean_scope` accepts saved fits of both forms of
the analysis 18 program.

## Does a changed golden still describe the model?

The tests above compare texts, so they cannot answer this. Three scripts here compare the compiled
programs. They need Python 3 with numpy and a CmdStan folder, and no data. For each design to check, run in
this folder:

```
python3 make_variants.py CMDSTAN BUILD g10u
python3 check_equivalence.py g10u BUILD WORK equivalence.json
python3 check_redraws.py g10u BUILD WORK redraws.json
```

For the threaded program name both, `make_variants.py CMDSTAN BUILD g10u g10ut`, and run the two checks with
`g10ut`.

`check_equivalence.py` compares the golden with the received program and with a dense covariance written
from the model definition: the prior of the linear predictor, the prior of the hyperparameters, and the
likelihood. It also gives each program data that it must refuse. `check_redraws.py` tests the reported
intercepts, slopes, mean log dispersions and correlations and, for `g1516`, the occasion and person effects.
Neither tests the gradients; `BUILD/g10u_cc diagnose data file=WORK/full.data.json` does. Both use small
made-up designs, down to one trial, one occasion and one participant, for `g18` and `g1516` with one and with
two moderators, and print PASS or FAIL. Both read the SDs of the normal priors from the received program. To
check supplied priors, copy `tests/fixtures/gamma_trt` and `tests/golden/stan`, replace the received program and
the golden in the copy by those written with these priors, and run the scripts there.

Under CmdStan 2.40.0 the ten programs of analyses 10 and 18 passed both scripts on 2026-12-23 and the two of
analyses 15 and 16 on 2026-12-24. Each of 45 deliberate errors in the program of analyses 15 and 16 was rejected
by at least one script. The scripts do not test where a chain starts. `TestGammaTrtCellCoordStage` holds
the digests of the programs that passed. It fails for a changed golden until its new digest is written there; do
that only after the scripts have passed.

## The known answer for the live test

`reference_medians.py` computes the values that `TestGammaDiffTrtLsRecovery` compares its two fits with:
the posterior medians of the variance components, and G and D of the difference score. It samples the model
of analysis 10 (separate trials, both noise forms) without PsyRAT and without Stan, and needs Python 3 with
numpy. It holds its own copy of the priors and of the design. When a prior of analysis 10 or the simulation
in that test changes on purpose, make the same change in the script, run it as its header says, and replace
the numbers in the test.
