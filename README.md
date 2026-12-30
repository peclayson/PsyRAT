# PsyRAT

The Psychophysiologist's Reliability Analysis Toolbox (PsyRAT) uses generalizability theory to evaluate the psychometric reliability of psychophysiological measurements, such as event-related potential (ERP) component scores, oscillatory EEG, skin conductance, and cardiac data. Variance components are estimated in a Bayesian framework via [CmdStan](https://mc-stan.org/users/interfaces/cmdstan), and the toolbox reports dependability (absolute-error) and generalizability (relative-error) coefficients for designs with any number of events, groups, or occasions. It also estimates how dependability changes with the number of trials and reports trial counts at a selected threshold for a given group and event. Beyond single-session internal consistency, PsyRAT estimates test-retest reliability, the reliability of difference scores, subject-level (per-participant) reliability, reliability that varies along a participant-level dimension (dynamic or conditional reliability), and reliability from data splits. PsyRAT succeeds the [ERP Reliability Analysis (ERA) Toolbox](https://github.com/peclayson/ERA_Toolbox); the estimators it implements are described in [Rocha et al. (2026)](https://doi.org/10.1016/j.ijpsycho.2026.113321).

See the [user manual](documentation/manual/index.md) for full documentation of the toolbox. It can be read as chapters on GitHub, starting from the contents page, or as [one PDF](documentation/manual/psyrat_manual.pdf).

The current version is `0.1.2-beta`. The beta label means that the interface and the shape of the outputs are still moving; it is not a statement that the estimates are provisional. [`CHANGELOG.md`](CHANGELOG.md) records, design by design, what has been verified in this repository and what has not.

## Getting started

1. **Get the toolbox.** Download `PsyRAT.zip` from the [Releases page](https://github.com/peclayson/PsyRAT/releases) and unzip it, or clone this repository, into a folder whose full path contains no spaces (CmdStan does not accept whitespace in paths). In MATLAB, change into the PsyRAT folder and run `psyrat_start`. The launcher adds the toolbox to your MATLAB path and saves the path, so later sessions find it from anywhere. Do not `addpath(genpath(...))` the whole repository; the launcher adds exactly the folders it needs. Every launch checks CmdStan readiness. The launcher may reuse other dependency and release checks in the same session. To repeat those checks, run `psyrat_startgate_cache('clear')` followed by `psyrat_start`.
2. **Install CmdStan.** If the Stan dependencies are missing, `psyrat_start` stops before the home screen and offers the guided installer, which you can also run directly:

   ```matlab
   psyrat_installdependents
   ```

   Setup preserves existing installations. For an eligible external 2.40.0 installation, choose **Build Verified Copy** to use a separate directory. Set `STAN_HOME` to the verified root for future sessions. See [installation and selection](documentation/manual/03_installation.md) for invalid or conflicting paths.
3. **Run your first analysis.** [Chapter 2 of the manual](documentation/manual/02_quick-start.md) runs one analysis end to end on a simulated dataset that ships in `test_data/`.

### Requirements

- **MATLAB.** Tested on R2025b. No minimum release is enforced in code, but the plotting and export code calls functions introduced in R2022a (`clim`) and R2020a (`exportgraphics`, `writetable` with `WriteMode`) with no fallback, so R2022a is the effective floor.
- **CmdStan** 2.40.0 with a verified PsyRAT build, installed separately, plus the C++ toolchain CmdStan needs to compile each model (the Xcode Command Line Tools on macOS; GNU make and g++ on Windows and Linux). The GUI does not start without CmdStan. Without it, the native MATLAB engines (REML via `fitlme`, and a lightweight HMC sampler), which cover most Gaussian designs (see the [availability matrix](documentation/model_availability_matrix.md)), are reachable through `psyrat_run` only; with CmdStan installed they also appear in the GUI's Estimation engine popup.
- **Bundled dependencies**, shipped in `bundled_dependents/` with nothing to install: MatlabStan 2.15.1.0 and MatlabProcessManager 0.5.1. The bundled MatlabStan is a patched fork of a package its developer no longer maintains, and the patches are load-bearing; use it rather than the upstream release.
- **MATLAB toolboxes.** The Statistics and Machine Learning Toolbox is required by the native engines (`fitlme`, `hmcSampler`) and, on the default CmdStan path, by the gamma-family difference scores with residual covariance (analyses 7, 8, 10, and 17 through 21); without it, preflight refuses those runs before CmdStan compiles anything. The Deep Learning Toolbox is optional: native HMC uses it for automatic-differentiation gradients, and a numeric fallback runs without it.
- **Platforms.** The toolbox is developed and verified on macOS. Windows is not in the test matrix (no Windows run has been verified), and Linux installation is experimental.

[Chapter 3 of the manual](documentation/manual/03_installation.md) covers installation, and [documentation/dependencies_support_matrix.md](documentation/dependencies_support_matrix.md) gives the full, version-pinned dependency matrix and platform notes.

## Documentation

- The [user manual](documentation/manual/index.md) covers the interface, simulated examples, reporting and troubleshooting. It is also available as [one PDF](documentation/manual/psyrat_manual.pdf).
- [Tutorial 2](documentation/manual/11_tutorial-test-retest.md) teaches the test-retest design and workflow. Its historical fit had divergent transitions. Use your own diagnostics. The archived values and trial counts provide no current benchmarks or minimum-trial recommendations.
- The [manual archive guide](documentation/manual/README.md) explains which earlier examples the original transcription describes.
- [documentation/scripted_use.md](documentation/scripted_use.md): the quickstart for running analyses from scripts.
- The [function reference](documentation/reference/index.md): one entry for each function meant to be called from the command line, with its inputs and outputs. Also available as [a single PDF](documentation/reference/psyrat_reference.pdf).
- [documentation/model_availability_matrix.md](documentation/model_availability_matrix.md): which designs can be fitted under which likelihood family and estimation engine.
- [documentation/priors_and_sensitivity.md](documentation/priors_and_sensitivity.md): the variance-component priors, with a sensitivity analysis of the test-retest occasion priors.
- [documentation/native_engine_validation.md](documentation/native_engine_validation.md): the validation record for the native MATLAB engines against CmdStan.
- [documentation/validation_and_testing.md](documentation/validation_and_testing.md): the four test suites that gate a release, and what a green run of each accuracy-suite class does and does not prove. The suites themselves are not part of the release.

For a Bayesian dependability estimate based on two occasions, the choice of occasion prior can matter when projecting to new occasions. [Worked Gaussian and Gamma examples](documentation/manual/appendix-e_two-occasion-dependability.md) · [Recovery results for Gamma analyses 15 and 16](documentation/gamma_dynamic_twofacet_validation.md)

## Scripted use

Use `psyrat_run` to specify an analysis in a script. See [Chapter 14](documentation/manual/14_scripting.md) for the options and differences between interactive and unattended runs. Use `help psyrat_run` for the full option list. Matching a seed does not establish that the GUI and script produce identical Tutorial 2 draws, diagnostics or saved results.

## Bug reports and questions

Please report bugs and ask questions on the [issue tracker](https://github.com/peclayson/PsyRAT/issues). Including the PsyRAT version string (printed in the startup banner and written into every exported table header) and, when possible, the `*_runconfig.json` sidecar saved with the analysis makes problems much faster to reproduce. Be clear about what problem occurred and what you expected to happen. [`SUPPORT.md`](SUPPORT.md) lists what to include in a report and what to leave out of a public issue.

PsyRAT does not accept pull requests or other code contributions; it is developed in a separate repository and published here at each release.

## How to cite

For now, cite Rocha et al. (2026), the source of the estimators the toolbox implements (its Tables 2, 3 and 6 give the one-facet, test-retest, and difference-score expressions), together with the GitHub release of the toolbox version you ran. Report the version returned by `psyrat_defineversion`, which is printed in the startup banner and written into every exported table header and `*_runconfig.json` sidecar. If you run PsyRAT from a Git clone, add the source revision recorded in the sidecar, because the version alone does not identify the code between releases. The current version is `0.1.2-beta`. Machine-readable metadata is in [`CITATION.cff`](CITATION.cff).

&nbsp;

Rocha, H. A., Holbrook, A., Hajcak, G., Keil, A., Rast, P., Thayer, J. F., Verona, E., Vispoel, W. P., & Clayson, P. E. (2026). [Beyond classical metrics: Generalizability theory across psychophysiological modalities](https://doi.org/10.1016/j.ijpsycho.2026.113321). _International Journal of Psychophysiology_, _222_, Article 113321. doi: 10.1016/j.ijpsycho.2026.113321

&nbsp;

The Bayesian location-scale estimation the toolbox is built on is described in

Rast, P., & Clayson, P. E. (in press). [Enhancing generalizability theory with mixed-effects models for heteroscedasticity in psychological measurement: A theoretical introduction with an application from EEG data](https://doi.org/10.1111/bmsp.70026). _British Journal of Mathematical and Statistical Psychology_. doi: 10.1111/bmsp.70026

&nbsp;

The papers below describe the ERA Toolbox, PsyRAT's predecessor, and the framework PsyRAT carries forward: generalizability theory for ERP scores, test-retest reliability, subject-level reliability, and the reliability of difference scores. Clayson and Miller (2017) is the citation for ERA, not for PsyRAT.

&nbsp;

Clayson, P. E., & Miller, G. A. (2017). [ERP Reliability Analysis (ERA) Toolbox: An open-source toolbox for analyzing the reliability of event-related brain potentials](https://doi.org/10.1016/j.ijpsycho.2016.10.012). _International Journal of Psychophysiology_, _111_, 68-79. doi: 10.1016/j.ijpsycho.2016.10.012

&nbsp;

Clayson, P. E., Carbine, K. A., Baldwin, S. A., Olsen, J. A., & Larson, M. J. (2021). [Using generalizability theory and the ERP Reliability Analysis (ERA) Toolbox for assessing test-retest reliability of ERP scores part 1: Algorithms, framework, and implementation](https://doi.org/10.1016/j.ijpsycho.2021.01.006). _International Journal of Psychophysiology_, _166_, 174-187. doi: 10.1016/j.ijpsycho.2021.01.006 ([preprint](https://psyarxiv.com/kcven/))

&nbsp;

Clayson, P. E., Brush, C. J., & Hajcak, G. (2021). [Data quality and reliability metrics for event-related potentials (ERPs): The utility of subject-level reliability](https://doi.org/10.1016/j.ijpsycho.2021.04.004). _International Journal of Psychophysiology_, _165_, 121-136. doi: 10.1016/j.ijpsycho.2021.04.004 ([preprint](https://psyarxiv.com/ja6bw/))

&nbsp;

Clayson, P. E., Baldwin, S. A., & Larson, M. J. (2021). [Evaluating the internal consistency of subtraction-based and residualized difference scores: Considerations for psychometric reliability analyses of event-related potentials](https://doi.org/10.1111/psyp.13762). _Psychophysiology_, _58_(4), Article e13762. doi: 10.1111/psyp.13762 ([preprint](https://psyarxiv.com/nqwz6))

&nbsp;

## Acknowledgments

Development of PsyRAT was supported by the National Institute of Mental Health of the National Institutes of Health under award number R01MH128208. I am grateful to NIMH for its generous support of this work. The content is solely the responsibility of the author and does not necessarily represent the official views of the National Institutes of Health.

&nbsp;

***

Copyright (C) 2016-2026 Peter E. Clayson
 
  This program is free software: you can redistribute it and/or modify
  it under the terms of the GNU General Public License as published by
  the Free Software Foundation, either version 3 of the License, or
  any later version.
 
  This program is distributed in the hope that it will be useful,
  but WITHOUT ANY WARRANTY; without even the implied warranty of
  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
  GNU General Public License for more details.
 
  You should have received a copy of the GNU General Public License
  along with this program ([gpl.txt](gpl.txt)). If not, see 
  <http://www.gnu.org/licenses/>.
