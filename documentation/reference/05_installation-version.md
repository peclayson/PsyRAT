# Installation and version

These functions install and check the software PsyRAT depends on and report
versions. [Chapter 3](../manual/03_installation.md) of the manual covers
installation in full.

## psyrat_defineversion

### Description

Returns the version of the installed toolbox.

### Usage

```matlab
psyratver = psyrat_defineversion
```

### Arguments

None.

### Value

`psyratver`: the version, as text. Report it in a methods section along with
the citation given in the README.

### See also

`psyrat_printversions`

## psyrat_estimation_engines_available

### Description

Reports which estimation engines can run on this machine: CmdStan, the native
HMC engine, and the native fitlme engine. It only looks for the installations
and toolboxes; it does not start a run.

### Usage

```matlab
avail = psyrat_estimation_engines_available(minver)
avail = psyrat_estimation_engines_available();
```

### Arguments

| Argument | Required or default | Description |
|---|---|---|
| `minver` |  `'2.40.0'` | Additional minimum version. A lower value does not change the exact 2.40.0 requirement. |

### Value

`avail`, a structure of true or false flags with explanations.

| Field | Meaning |
|---|---|
| `cmdstan` | The selected CmdStan installation meets the exact pin, readiness checks and requested minimum. |
| `cmdstan_status` | The reason behind `cmdstan`: `'ok'`, `'absent'`, `'invalidpin'`, `'incomplete'`, `'ambiguous'`, or `'tooold'`. |
| `hmc` | The native HMC engine can run (Statistics and Machine Learning Toolbox). |
| `fitlme` | The native fitlme engine can run (Statistics and Machine Learning Toolbox). |
| `ad` | Automatic differentiation is available for the HMC engine (Deep Learning Toolbox). |
| `native` | Either native engine is available. |
| `details` | One line of text for each of `cmdstan`, `hmc`, `fitlme`, and `ad`. |

### Details

An invalid explicit selection stops discovery. A ready installation must pass
the checks for the approved release, including compiler and summary startup.

### See also

`psyrat_run`, `psyrat_installdependents`, `psyrat_printversions`

## psyrat_installdependents

### Description

Checks the selected CmdStan installation and offers guided setup if needed.
PsyRAT includes its own copies of MatlabStan and MatlabProcessManager.

### Usage

```matlab
psyrat_installdependents(...)
psyrat_installdependents
```

### Arguments

| Argument | Required or default | Description |
|---|---|---|
| `depvercheck` | omitted | Legacy option accepted for compatibility. The installer checks current readiness regardless of the value. Flags do not select folders to delete or replace. |

### Value

Nothing is returned. The installer attempts to save the path after a new
installation. A verified copy made alongside an existing installation is
selected for the current MATLAB session.

### Details

Call the function without inputs. It preserves existing installations.
For a damaged or outdated MATLAB dependency, restore the files bundled with
PsyRAT and remove older copies from the MATLAB search path.

### See also

`psyrat_start`, `psyrat_estimation_engines_available`, `psyrat_startgate_cache`

## psyrat_printversions

### Description

Prints the versions of MATLAB, PsyRAT, and the installed dependencies in the
command window.

### Usage

```matlab
psyrat_printversions
```

### Arguments

None.

### Value

Nothing is returned. The versions are printed.

### See also

`psyrat_defineversion`, `psyrat_estimation_engines_available`

## psyrat_startgate_cache

### Description

Holds the results of the dependency and release checks that `psyrat_start`
runs. Reopening the home screen can reuse the release and MATLAB dependency
checks. Each launch checks CmdStan readiness again. The two actions of use at the command line are clearing the
stored results and inspecting them.

### Usage

```matlab
psyrat_startgate_cache(action)
psyrat_startgate_cache('clear')
rec = psyrat_startgate_cache('get')
```

### Arguments

| Argument | Required or default | Description |
|---|---|---|
| `action` | required | `'clear'` forgets the stored results, so the next `psyrat_start` repeats the checks. `'get'` returns the stored record. `'lookup'` and `'store'` are used by `psyrat_start` itself. |

### Value

With `'get'`, the stored record, or an empty value when nothing is stored. The
record holds the dependency verdicts (`depvercheck`), whether the minimum
CmdStan version was met (`mincmdstan_ok`), the release check
(`psyratvercheck`, `release_status`), the time of the check (`checked_at`),
and the `key` that identifies the installation the checks were run against.
`'clear'` returns nothing.

### Details

The stored results also expire without being cleared: restarting MATLAB,
`clear all`, a new toolbox version, or a change in the toolbox, CmdStan, or
MatlabStan installation in use all cause the next `psyrat_start` to check
again.

### See also

`psyrat_start`, `psyrat_installdependents`
