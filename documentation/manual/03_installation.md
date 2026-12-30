# 3. Installation and dependencies

PsyRAT itself is plain MATLAB code, and MATLAB code needs no installing. What
needs installing is CmdStan, which does the Bayesian estimation, and the C++
toolchain CmdStan needs to compile each model. That is the whole problem. This
chapter is deliberately short on click-by-click steps, because the ones I wrote
for the predecessor toolbox ran to pages and then rotted with the operating
systems they described. Requirements keep. Dialogs do not.

If the toolbox is already working on your machine, skip to
[Section 3.4](#34-verify-the-installation) and confirm it.

## 3.1 What you need

| Component | Version | Where it comes from |
|---|---|---|
| MATLAB | Tested on R2025b (Update 5) | You install it |
| CmdStan | 2.40.0 with verified build records | The guided installer (it can also make a verified copy of your own build) |
| MatlabStan (PsyRAT fork) | 2.15.1.0 | Ships with the toolbox |
| MatlabProcessManager | 0.5.1 | Ships with the toolbox |
| C++ toolchain | make and a C++ compiler | Your platform (see below) |
| Statistics and Machine Learning Toolbox | Conditional, see below | MathWorks |
| Deep Learning Toolbox | Optional | MathWorks |

**MATLAB.** The tested release is R2025b (Update 5), and every release claim for
the toolbox rests on runs I made on my own machine. No minimum release is
enforced anywhere in the code, and the precise minimum has not been pinned.
The effective floor is R2022a: the dynamic-reliability surface plot and the
difference-of-differences heatmaps call `clim`, introduced in that release, and the export code calls `exportgraphics`
and `writetable` with `WriteMode`, introduced in R2020a, all without fallback.
Beyond those the toolbox relies on `table`, `string`, and `categorical` (the
test suite also uses the `matlab.unittest` framework), all of which are old
features by now. Between
R2022a and R2025b, the honest answer is that nobody has checked.

**CmdStan.** This version requires CmdStan 2.40.0 with verified build
records. Keep previous builds and their output when reproducing earlier
results. A build that runs on its own can still lack PsyRAT's build records.
The installer can make a separate, verified copy of an eligible external
installation. It leaves the original in place. Previous model calibrations
retain their stated version limits.

**The two bundled dependencies.** MatlabStan and MatlabProcessManager ship inside
the toolbox in `bundled_dependents/`, and there is nothing to install for either.
The bundled MatlabStan is a patched fork, not the upstream release, and the
patches are load-bearing. They add CmdStan auto-discovery and within-chain
threading, and they repair an indexing bug in the draw extraction. They also
remove three Statistics and Machine Learning Toolbox calls: two in the fit
reader, which would otherwise have made that toolbox mandatory on the default
path, and one in a separately licensed subpackage. Use the
bundled copy. If a different MatlabStan is on your MATLAB path ahead of it,
`psyrat_start` puts the bundled copy first. If that is not enough, for example
because the other copy is in the current folder, startup stops and names the
bundled file that it expected.

**C++ toolchain.** CmdStan compiles every model with make and a C++ compiler, so
one has to be present before CmdStan can be built or used. On macOS that is the
Xcode Command Line Tools. If they are missing, run `xcode-select --install`
in Terminal and finish the installation before trying again. On Windows it is GNU make plus g++, both on the PATH; Rtools provides
them, and the installer cannot install them for you. On Linux it is make plus
g++, from `build-essential` on Debian and Ubuntu or the Development Tools group
on Fedora and RHEL.

**Statistics and Machine Learning Toolbox.** For most analyses you do not need
it. On the default CmdStan path it is required for the gamma (scaled chi-square)
family with residual covariance between two events: analyses 7, 8, 10, and 17
through 21. Analysis 7 (two-event difference), analysis 8 (its subject-level
variant), and analysis 10 (two-facet test-retest difference) read their results
through a Gaussian copula that calls `normcdf` and `gaminv`, and neither
function has a base-MATLAB equivalent. Analysis 21 calls `tiedrank`. Analyses 17
to 20 call none of these, but the check before the run refuses them as well when
the toolbox is missing. Without
the toolbox the run is refused before anything is compiled, with a message
saying that the gamma family with residual covariance needs the Statistics and
Machine Learning Toolbox; the fixes it offers are to install the toolbox, set
residual covariance to No, or use the Gaussian family. If you plan to use those
designs (see [Chapter 15](15_advanced-designs.md)), confirm the toolbox is
installed first. Whether other designs have a similar dependency has not been settled.
The toolbox is also required by both native estimation engines, which are the
CmdStan-free fallbacks described in [Chapter 5](05_choosing-an-analysis.md).
A native fitlme result for nonparallel splits over occasions (analysis 24) can
need it again later, because some of its 95% SEM limits are computed when the
coefficients are shown, saved or reported
([Section 9.6](09_viewing-results.md#96-data-splits-results)).

**Deep Learning Toolbox.** Optional. It supplies automatic-differentiation
gradients for the native HMC engine, which runs without it on numeric gradients
instead.

## 3.2 Install

FIRST, get the toolbox. Download `PsyRAT.zip` from
[the Releases page](https://github.com/peclayson/PsyRAT/releases) and unzip
it, or clone the repository.

Put it somewhere whose full path contains no spaces. CmdStan does not accept
whitespace in paths or filenames, and the toolbox enforces that on the files it
writes: choose an output folder or an output filename containing a space and you
get a Whitespace detected dialog rather than a failed run. Nothing enforces it on
the folder you unpack the toolbox into, or on the folder CmdStan is built in, so
that one is on you. `~/Documents/MATLAB/PsyRAT` is a safe choice.
`~/My Lab Stuff/PsyRAT` is not.

Then run this in MATLAB, once, from inside the toolbox folder:

```matlab
psyrat_start
```

The launcher adds the toolbox directories to MATLAB's search path. Avoid
adding the entire repository recursively. Old functions or development
helpers elsewhere on the path can shadow the bundled files. Check the
current folder too. If MATLAB cannot save your path, add the toolbox folder
when you start a new session.

If CmdStan is missing, choose **Install Dependents** or run
`psyrat_installdependents`. Select a writable folder without spaces. Install
the C++ toolchain first. The installer checks the official archive, builds
CmdStan and verifies the result. A new installation is added to the MATLAB
path. If you see an error, keep its text and check the selected folder, the
toolchain and the available disk space before trying again.

During a build the installer opens the **Installation Summary** window.
After setup, use [Section 3.4](#34-verify-the-installation) to verify the
CmdStan version and root in the Command Window.

![Historical illustration of the Installation Summary window (headed Installation Status) with staged completion values for all five rows. During a real installation, the two CmdStan rows read Not Installed and Not Built until the window closes.](images/install_summary.png)

The installer builds CmdStan itself. Each analysis that uses CmdStan also
compiles its generated Stan models. In the earlier
[manual capture](tutorial_expected_values.md#observed-timings-chapter-3),
that second step took about 8 s per generated model (7.5 s wall time for
Stan translation, C++ compilation and linking) on Apple silicon with
macOS 26.3.1, MATLAB R2025b Update 5 and CmdStan 2.38.0. The measurement
describes that setup. Compilation time varies with the model and toolchain.

## 3.3 Installing or pointing at CmdStan yourself

Use the absolute path to the root of a verified CmdStan 2.40.0 installation,
one level above `bin`. For instance, in MATLAB replace the example path with
the actual folder and run

```matlab
setenv('STAN_HOME', '/path/to/cmdstan-2.40.0')
psyrat_start
```

PsyRAT uses the first nonempty variable in the following order.

1. `PSYRAT_TEST_CMDSTAN_PATH` is for controlled test sessions. It disables
   guided migration. Clear it after testing.
2. `STAN_HOME`
3. `CMDSTAN_HOME`
4. `CMDSTAN`

An invalid first choice stops selection. Clear it with, for example,
`setenv('STAN_HOME','')`, or correct the path. With no explicit choice,
PsyRAT checks the exact managed directories under your home directory and
CmdStan roots on the MATLAB path. If multiple installations match, select
one explicitly.

For an eligible external installation without a verified build record,
choose **Build Verified Copy**, then choose an existing parent folder
outside the original. Cancel to leave that installation in place. After a
successful build, the new copy is selected for this session. Use its
printed root in future sessions. Older versions must stay separate. If a
folder is incomplete or the wrong version, clear the selection and install
in a fresh location.

## 3.4 Verify the installation

Run `psyrat_start`. Look for the verified CmdStan version and root in
the Command Window. Check that the path is the intended one. You can also
inspect `psyrat_estimation_engines_available` and its `cmdstan_status`
field. Each launch verifies CmdStan readiness. To clear stored release and
MATLAB dependency checks, run `psyrat_startgate_cache('clear')` and start
PsyRAT again.

If startup stops and the Command Window shows "PsyRAT requires its bundled MATLAB
dependency" with the name of a file, either another copy of that file is in the
way or the bundled one is missing. The window that then offers to install the
dependents cannot solve this, so choose Exit. Remove every folder with another
copy from the MATLAB path, look for copies in the current folder, and restart
MATLAB. If the bundled files are missing, unpack a fresh release.
