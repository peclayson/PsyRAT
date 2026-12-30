# PsyRAT dependencies and support matrix

Developer and installation reference for PsyRAT's external dependencies: the
versions it bundles or targets, the version constraints that actually matter,
where it looks for CmdStan, and the PsyRAT-specific patches carried in the
bundled MatlabStan fork. Companion to the user manual.

Every claim below cites the file it was verified against. Items that are not
yet pinned are marked "Open."

## Bundled dependency versions

Single source of truth: `subroutines/installation/psyrat_dependentsversions.m`.

| Dependency | Bundled / targeted version | Role |
|---|---|---|
| CmdStan | 2.40.0 | Compiles and samples the generated Stan models |
| MatlabStan (PsyRAT fork) | 2.15.1.0 | MATLAB interface to CmdStan, bundled at `bundled_dependents/MatlabStan-2.15.1.0` |
| MatlabProcessManager | 0.5.1 | Spawns and monitors the CmdStan subprocess, bundled at `bundled_dependents/MatlabProcessManager-0.5.1` |

MatlabStan and MatlabProcessManager are vendored in the repository. CmdStan is
installed separately (see "CmdStan discovery" below).

## CmdStan version support

- The approved runtime is exactly 2.40.0. Compiler identity and recorded
  build readiness are checked before the GUI starts. The minimum accepted
  by older generated Stan syntax does not establish runtime eligibility.
- Existing research results retain the versions used to produce them.
- One result depends on the CmdStan build. Gamma analysis 21 makes its
  calibrated decision about variation of the residual correlation between
  participants only for a result in its evaluated configuration (manual
  Section 15.5) whose chain files record CmdStan 2.36.0, the build its cutoffs
  were calibrated on, or 2.38.0. All 998 calibration fits were rerun with
  2.38.0, built with the calibration's compiler and flags on the Linux x86_64
  cluster the calibration ran on, and every draw, every spread statistic and
  both cutoffs were identical. The versions must match exactly: for a result
  under any other build, a patch release of either included, it reports the
  statistic and states that no decision is made, because that build has not
  been shown to reproduce the calibration; when the chain
  files do not record one build, it says so instead. A result outside the
  evaluated configuration states that reason first and, when its build is also
  a limit, names the build after it (`psyrat_gamma_ssrho_decision`).
- `psyrat_locate_ready_cmdstan` verifies the selected root. A working
  version command alone cannot establish readiness. See the
  [installation procedure](manual/03_installation.md).

## Estimation engines (CmdStan and native fallbacks)

PsyRAT can estimate variance components with three engines. CmdStan is the
default and the only one required for full functionality; the native engines are
optional fallbacks for when CmdStan cannot be installed.

| Engine | Code | Requires | Notes |
|---|---|---|---|
| CmdStan | 1 | Verified CmdStan 2.40.0 (+ bundled MatlabStan). Statistics and Machine Learning Toolbox additionally required for the gamma concurrent-difference designs (analyses 7, 8, 10 with `diffrescor=2`, and analysis 21). The preflight check also applies to Gamma 17 through 20 | Default. Full Bayesian model; the only engine that covers all designs. See the toolbox exception in the notes below this table. |
| Native HMC | 3 | Statistics and Machine Learning Toolbox (`hmcSampler`); Deep Learning Toolbox (`dlarray`) for automatic-differentiation gradients | Faithful Bayesian fallback for the location-scale / multivariate designs. Wired for 18 design cases (5-22: test-retest, subject-level/location-scale, dynamic/conditional reliability, difference scores, and the difference-of-differences family). |
| Native fitlme | 2 | Statistics and Machine Learning Toolbox (`fitlme`) | Frequentist (REML) fallback for the simple plain-Gaussian designs. Intervals are APPROXIMATE (nearly all from a parametric bootstrap), NOT Bayesian credible intervals. Wired for 7 design cases (1-4: one-facet and group/event internal consistency; 5: test-retest; 23-24: nonparallel splits). |

- Engine preference: `psyrat_prefs.proc.engine` (`0` auto, `1` cmdstan,
  `2` fitlme, `3` hmc; default `0`). Exposed on the CLI as `psyrat_run(...,
  'engine', ...)` accepting the codes or the names `auto`/`cmdstan`/`fitlme`/`hmc`.
- Auto cascade (engine `0`): tries CmdStan, then native HMC, then native fitlme,
  taking the first engine that is both installed and implements the requested
  design. When CmdStan is present the run is unchanged; whenever the cascade
  falls back off CmdStan it emits a clear, non-suppressible warning (fitlme
  fallbacks additionally warn that the intervals are approximate).
- Capability detection (single source of truth):
  `subroutines/installation/psyrat_estimation_engines_available.m` reports which
  engines are runnable (CmdStan present; Statistics and Machine Learning Toolbox;
  Deep Learning Toolbox). The GUI dropdown, the cascade, and forced-engine
  validation all consult it. The Estimation engine popup lists all four choices
  and marks the native HMC and fitlme entries "(toolbox not installed)" when
  their toolbox is missing. A forced engine without its toolbox stops with an
  error.
- Optional dependency, with one documented exception: the native-engine toolboxes
  are otherwise needed only to use the corresponding native engine.
- **Exception (Statistics and Machine Learning Toolbox, gamma concurrent
  differences).** Four designs require that toolbox even on the default CmdStan
  path. The first three are the gamma (scaled chi-square) **concurrent** difference
  scores, i.e. `family='gamma'` together with `diffrescor=2`, for analyses **7**
  (two-event difference), **8** (its subject-level variant) and **10** (two-facet
  test-retest difference). Their Gaussian-copula extractors call `normcdf` and
  `gaminv`, which are toolbox functions with no base-MATLAB equivalent. Both
  dispersion parameterizations are affected (per-person log-nu and global fixed nu).
  Where: the five `psyrat_gamma_extract_diff_*copula*` local functions in
  `subroutines/estimation/psyrat_computevarcomp.m`. Non-concurrent gamma
  differences (`diffrescor=1`) do not reach them, and no other family does. The
  fourth is gamma analysis **21** (per-participant residual correlation): its
  marginal diagnostics (`psyrat_gamma_ssrho_diagnostics`) compute rank-normalized
  R-hat through `psyrat_rank_diagnostics`, which calls `tiedrank`.
- Without the toolbox, preflight refuses these runs before CmdStan compiles
  anything (`preflight:statisticsToolboxRequired`, since 0.1.0-beta). The check
  refuses every gamma run that sets `diffrescor=2` or `diffwpcov=2`, which
  includes gamma analyses 17 through 20, and its message names `normcdf` and `gaminv`
  only, including for analysis 21. Before that
  check, extraction ran **after** sampling had completed, so a user without the
  toolbox lost the finished fit to `MATLAB:UndefinedFunction`. **There is no
  CI to catch a regression: the GitHub Actions validation lane was retired
  2026-08-20 (`2fbd5d7`), and Actions is disabled at the repo level.** While it
  ran it did not catch this either, because the copula test classes skip via
  `assumeTrue` when the toolbox is absent. A developer machine typically has
  the toolbox installed, so a green local run is not evidence either.
- Provenance: every run records the engine preference and the engine actually
  used in the `*_runconfig.json` sidecar (`psyrat_write_runconfig`), and the
  estimated `REL.engine` field.

## MATLAB support

- Tested: MATLAB R2025b (Update 5) for the unit, accuracy, and CmdStan
  integration runs, all on the maintainer's local machine. **There is no CI:
  the GitHub Actions lane was retired 2026-08-20 (`2fbd5d7`), so every release
  claim in this document rests on a local run.**
- No minimum MATLAB release is enforced in code. R2022a is the effective floor.
  The dynamic-reliability surface plot and the difference-of-differences heatmaps
  call `clim` (introduced in R2022a), and the export code calls `exportgraphics`
  and `writetable` with `WriteMode` (introduced in R2020a), all without fallback.
  R2025b is the tested release. Releases between R2022a and R2025b have not been
  checked.

## Operating systems

- Developed and tested on macOS (Darwin). The retired CI lane ran on `ubuntu-latest`.
- CmdStan additionally requires a C++ toolchain (make plus a C++ compiler) to
  build models on any platform. The Windows installer checks for both `make`
  (GNU Make) and `g++` before attempting a CmdStan build.
- Linux installation remains experimental. The shared installer checks for
  `make` and `g++`. Use the guided procedure in [Chapter 3](manual/03_installation.md)
  to create a verified installation with the required receipt.
- Open: Windows is not part of the current test matrix; it follows the general
  MatlabStan and CmdStan support but is unverified here.

## CmdStan discovery

The bundled resolver uses the first nonempty selector in this order.

1. `PSYRAT_TEST_CMDSTAN_PATH`
2. `STAN_HOME`
3. `CMDSTAN_HOME`
4. `CMDSTAN`

A failed explicit selection stops discovery with an error. When the named
CmdStan is not exactly 2.40.0 (older or newer), is invalid, or is incomplete,
PsyRAT does not fall back to another installation. Without those variables the
resolver checks exact managed roots and CmdStan entries on the MATLAB path.
Two or more distinct matches also stop with an error and require explicit
selection. The startup readiness check is
separate from passive discovery. See [Chapter 3](manual/03_installation.md)
for the supported way to create a separate verified copy.

## Bundled MatlabStan fork patches

This version uses **patch level 10**. The
[bundle stamp](../bundled_dependents/MatlabStan-2.15.1.0/PSYRAT_PATCHLEVEL.txt)
records the changes relative to upstream 2.15.1.0. Level 6 adds the 2.40.0
pin, checks installation identity and requires fresh build targets. Level 7
isolates Linux child processes from MATLAB's loader settings. Level 8 adds
passive inspection during migration and detects dangling pending markers.
Level 9 stores the absolute path of an initialization file.
Level 10 ends the wait for the chains when one of them fails: `StanFit.block()`
stops the other chains and raises `StanFit:chainFailed` when a chain ends with
an exit code other than 0 (143, a chain ended from outside, included) or is not
loaded within 300 seconds after it ended. Before, it waited without end, or
pooled the partial draws of a chain ended from outside.
The separate level 3 data writer, draw reader and exit-handling changes
remain outside this bundle.

The following list records the history through level 4.

1. Within-chain threading (`threads_per_chain`). Adds a `threads_per_chain`
   option (scalar `>= 1`, or `'auto'`, default `1` meaning off) that drives
   CmdStan's `reduce_sum` within-chain parallelism via the `STAN_NUM_THREADS`
   environment variable. `'auto'` resolves to `floor(available_cores/chains)`
   with a minimum of 1 and warns on oversubscription. Touched files: `stan.m`,
   `StanModel.m` (see `resolve_threads_per_chain`), `README.md`, and
   `Tests/TestStanModel.m`. Upstream 2.15.1.0 has no threading support.
2. Earlier discovery added the test selector and home-directory globs.
   Current discovery follows the precedence and exact-root rules above.
3. Permuted-extract indexing repair (S19, 2026-08-10). `mcmc.m:180` replaces an
   upstream out-of-bounds draw index (`1:max(sz)`) with
   `self.permute_index(1:sz(1))`, so the permuted-extract path returns instead
   of erroring. Bit-identical on every previously working extraction; the
   change turns an erroring path into a returning one.
4. `nansum` removal (B39, 2026-08-21). `StanFit.m` (in two places) replaces
   `nansum` with `sum(...,'omitnan')`, so the default CmdStan path no longer
   requires the Statistics and Machine Learning Toolbox.
5. `prctile` removal in PSIS (B40, 2026-08-21). `psis/psislw.m:38` replaces
   `prctile` with a toolbox-free equivalent, inside the separately GPL-licensed
   `psis/` subpackage.
6. Level 2 sorted home-directory matches by version. The current selector
   rejects ambiguous installations.
7. Optional output precision (2026-12-06; patch level 4). `StanModel.m` accepts
   `sig_figs` (an integer from 1 to 18) and passes it to CmdStan as an output
   argument. It is not passed unless requested, so a command line that does
   not ask for it is unchanged. The Gamma analysis with participant-specific
   residual correlations reads the saved draw files again after the fit and
   requests 15 significant digits.

If the bundled resolver is damaged, restore the correct bundle before
retrying. PsyRAT leaves resolver source files unchanged during estimation.
