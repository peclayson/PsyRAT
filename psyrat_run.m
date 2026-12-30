function psyrat_data = psyrat_run(varargin)
%Run a complete PsyRAT reliability analysis from the command line (no GUI).
%
%psyrat_run is the scripted entry point that mirrors the GUI "Process New
%Data" workflow. It builds the same psyrat_prefs/psyrat_data scaffold the GUI
%builds, then calls the same shared estimation path
%(psyrat_loadfile -> psyrat_computevarcompwarp -> psyrat_computevarcomp).
%Check each run's outputs, diagnostics and warnings. Matching inputs and
%seed do not establish GUI and script agreement for Tutorial 2.
%
%Example (one-facet dependability from a long-format CSV):
%  psyrat_data = psyrat_run( ...
%      'file','/data/study/ern_scores.csv', ...
%      'idcol','id','meascol','meas','eventcol','event', ...
%      'savepath','/data/study','savename','ern_study.psyrat', ...
%      'chains',4,'warmup',5000,'sampling',5000,'seed',12345);
%
%Example (in-memory table, test-retest with an occasion facet):
%  tbl = readtable('scores.csv');
%  psyrat_data = psyrat_run('data',tbl,'meascol','meas', ...
%      'timecol','session','savepath',pwd,'savename','rt.psyrat');
%
%==================== Required inputs (one data source) ====================
% file - full path to a long-format data file (one row per single-trial
%  score) that readtable can parse (.csv, .txt, .xlsx, ...).
%      OR
% data - a long-format MATLAB table already in memory (use instead of 'file').
%
% savepath - existing directory where the .psyrat output is written. Must
%  contain no whitespace (CmdStan restriction).
% savename - output filename (e.g. 'study.psyrat'). '.psyrat' is added unless
%  the name ends in .psyrat, .mat, .json or .lock, so 'n1.5' becomes
%  'n1.5.psyrat'. Must contain no whitespace. An existing file of that name
%  is replaced, except on a 'config' replay that took savepath or savename from
%  the sidecar (see config).
%
%==================== Column-mapping inputs (optional) =====================
% idcol    - participant id column name (default 'id').
% meascol  - numeric score column to analyze (default 'meas'). The selected
%  column is renamed to 'meas' internally.
% eventcol - event/condition column name (default '' = single event).
% groupcol - group column name (default '' = single group).
% timecol  - occasion column name for test-retest designs (default '' = one
%  occasion).
% weightcol- items-per-split (n_i) column name; required for splits analyses
%  (default ''). It must be paired with 'splits',2 or 'splits',3: a weight
%  column with 'splits' at 1 is an error (see splits).
% dim1col, dim2col - continuous between-person covariate column(s) for
%  dynamic/conditional reliability (default '').
% whichevents/whichgroups/whichtimes - cell arrays restricting which labels in
%  the corresponding column are analyzed (default {} = use all). A list
%  without its column is an error (psyrat_run:whichWithoutColumn), also when a
%  'config' replay restores a list without a column. A restored list is dropped
%  with a warning when the call itself takes the column away.
% Each input column may fill only one role, as in the GUI: naming the same
%  column in two of idcol, meascol, eventcol, groupcol, timecol, weightcol,
%  dim1col and dim2col is an error (psyrat_run:duplicateRole). Names are
%  compared without regard to case, as the loader matches them. This applies
%  to names restored by a 'config' replay too.
%
%==================== Estimation settings (optional) ======================
% chains   - number of CmdStan chains (default 4). Must be an integer of 3 or
%  higher, the same floor the GUI enforces: R-hat is a ratio of between-chain
%  to within-chain variance, so it is undefined for one chain and unstable for
%  two, and a run with fewer than three chains would report a convergence
%  verdict that carries no information.
% warmup   - warmup iterations per chain (default 5000). Integer, 0 or higher.
% sampling - post-warmup sampling iterations per chain (default 5000). Integer,
%  1 or higher. Gamma analyses 15 and 16 use 1000 warmup and 2000 sampling
%  iterations when neither count is passed (manual Section 15.6). Gamma
%  analysis 21 needs at least 1 warmup and 64 sampling
%  iterations per chain, and refuses adapt_delta, max_treedepth and
%  withinchain=2, because its method fixes those sampler settings (manual
%  Section 15.5).
% seed     - CmdStan RNG seed for reproducibility (default 12345). Integer, 0
%  or higher.
% adapt_delta - NUTS target acceptance rate handed to CmdStan (delta=). Empty
%  [] (the default) keeps each model's own tuned value: 0.98 for analyses 5,
%  14, 24, 25 and 27, 0.99 for gamma analysis 10 with separate trials, 0.95
%  for gamma analyses 7, 8 and 10 with residual covariance and for 15 and 16,
%  0.92 for gamma analysis 18 (manual Chapter 7 lists all). A supplied value
%  must lie strictly between 0 and 1; a value above the model's own usually
%  removes divergent transitions at the cost of speed.
%  REPRODUCIBILITY: this alters step-size adaptation during warmup, so it
%  changes the draws even at a fixed seed. It is therefore recorded in the
%  run-config sidecar and restored by psyrat_run('config',...).
% max_treedepth - NUTS maximum tree depth handed to CmdStan (max_depth=). Empty
%  [] (the default) keeps the model's default (usually 10; 12 for the gamma
%  concurrent difference designs without a dimension column, analyses 7, 8
%  and 10, for new Gamma LS analyses 15/16 and for Gamma 18). A supplied value must be a
%  positive integer (e.g. 12).
%  Same reproducibility note as adapt_delta.
% verbose  - 1 = quiet, 2 = print CmdStan iterations (default 2, matching the
%  GUI default in psyrat_defaults).
% withinchain - 1 = off, 2 = within-chain parallelization (default 1).
% priors   - prior structure (default psyrat_default_priors via
%  psyrat_defaults). A name that PsyRAT does not know is an error
%  (psyrat_run:unknownPrior); one that a 'config' replay restores is dropped
%  with a warning. See documentation/priors_and_sensitivity.md.
% engine   - estimation engine. Accepts 'auto'/'cmdstan'/'fitlme'/'hmc' or the
%  numeric codes 0/1/2/3 (default: from psyrat_defaults = 0, auto). 'auto'
%  tries CmdStan, then the native HMC engine, then the native fitlme engine,
%  using only engines installed on this machine, and warns whenever it falls
%  back off CmdStan. A forced value is an explicit opt-in and errors if that
%  engine is unavailable or cannot handle the requested design. The native
%  fitlme engine supports only the simple one-facet/test-retest/splits designs
%  and reports approximate (non-Bayesian) intervals.
%  On new native fits, G/D uses the coefficient at the original REML variance
%  components, or the bootstrap mean when that fit failed the validity check.
%  The endpoints use the aligned bootstrap coefficients. Native sidecar replay
%  preserves the saved point method.
% bootstrap_reps - parametric-bootstrap resamples REQUESTED from the native
%  fitlme engine (default 1000). Ignored by the CmdStan and HMC engines. A
%  replicate whose refit fails is dropped and disclosed (a warning, the
%  'Bootstrap replicates' line of every export header, and bootstrap_ok in the
%  runconfig sidecar); the run is refused when fewer than 90% of the requested
%  replicates succeed, or fewer than 200 when 200 or more were requested.
% hmc_gradient - gradient method for the native HMC engine: 'auto' (default),
%  'ad' (automatic differentiation; needs the Deep Learning Toolbox), or
%  'numer' (numerical). Ignored by the CmdStan and fitlme engines.
% family   - observation-likelihood family: 'gaussian' (default, normal model)
%  or 'gamma' (scaled chi-square / Gamma log-link, for strictly positive,
%  mean-linked scores such as time-frequency power). The engine validates the
%  value and rejects an unsupported design.
%
%==================== Design / analysis flags (optional) ==================
% ssubjrel - subject-level reliability: 1 = off (default), 2 = on. ('sserrvar'
%  is accepted as a legacy alias. It is the same setting: an explicit
%  'sserrvar' also overrides a value restored by 'config', with a warning when
%  the two differ, and passing both names with different values is an error.)
% diffest  - difference scores: 1 = off (default), 2 = 2-event difference,
%  3 = 4-event difference-of-differences. Any other value is an error.
% dodmap   - 1x4 cell of event labels in ERP_1..ERP_4 order; required when
%  diffest = 3, and an error with any other diffest (one that 'config' restored
%  is then not used).
% diffrescor / diffwpcov - the SAME setting under two names: whether the
%  within-person residual covariance between co-occurring difference-score
%  events is estimated. 1 = off, covariance fixed to 0 (default); 2 = on
%  ("correlated residuals"). Only relevant when diffest = 2; a diffest = 3
%  (difference-of-differences) run rejects a concurrent request outright
%  rather than silently ignoring it. The GUI exposes a
%  single control ("Estimate residual covariance for co-occurring events") and
%  writes both names from it, and psyrat_computevarcomp treats them as
%  synonyms, so pass EITHER one and the other follows. Passing both with
%  contradictory values is an error: the two values select structurally
%  different models, so there is no safe way to guess which was meant.
% dynrel   - dynamic/conditional reliability: 1 = off (default), 2 = on.
%  Naming 'dim1col' switches it on by itself, and 'dynrel',2 without
%  'dim1col' is an error. An explicit 'dynrel',1 is a static request: on a
%  'config' replay it drops every dimension column restored from the sidecar,
%  with a warning naming them, and passing it together with a non-empty
%  'dim1col' or 'dim2col' is an error on any call.
% splits   - reliability from splits: 1 = single-trial (default), 2 = parallel,
%  3 = nonparallel. Requires weightcol. The coupling runs both ways: naming
%  'weightcol' while 'splits' is 1 (the default, an explicit 1, or a 1 restored
%  by 'config') is an error, because the weight column does not say which
%  splits model applies. On a 'config' replay, an explicit 'splits',1 drops a
%  weight column restored from the sidecar, with a warning naming it.
% ssrescor - residual-correlation parameterization for the subject-level
%  concurrent dynamic difference design: 1 = population (default), 2 =
%  per-subject. 2 needs dim1col, diffest = 2, ssubjrel = 2 and diffrescor = 2;
%  without one of them the call stops (psyrat_run:ssrescorIncomplete), or, for
%  a value that 'config' restored, warns and uses 1.
% dispersion - copula residual-dispersion parameterization for the GROUP-LEVEL
%  concurrent gamma difference designs (family='gamma', diffest=2, diffrescor=2
%  -- equivalently diffwpcov=2, see above -- sserrvar=1): 1 = per-person log-nu
%  (experimental), 2 = one fixed dispersion per event
%  (owner reference; group-level only, not for subject-level reliability). Omit for
%  the design default, which is 2 for that design and per-person (1)
%  elsewhere. Gamma analyses 17 and 18 (with dynrel=2) accept only 2.
% gammascale - scale parameterization for the Gamma dispersion submodel
%  (family='gamma'). Supported for the DYNAMIC designs -- one-facet
%  non-difference (analysis 11, or 26 with sserrvar=2), two-facet non-difference
%  (14, or 27 with sserrvar=2; both need a time/occasion column), and the
%  one-facet dynamic DIFFERENCE at the group (12) or subject (13, sserrvar=2)
%  level, and the two-facet dynamic differences (15/16,
%  location-scale only; same occasion sets and shared ordinal trial levels)
%  -- and for the STATIC subject-level designs (6, or 25 with a
%  time/occasion column; both need sserrvar=2) and the non-concurrent static
%  DIFFERENCE designs (7, or 8 with sserrvar=2; two-facet 10 with a
%  time/occasion column; four-event difference-of-differences 9) -- and for the
%  subject-level dynamic CONCURRENT difference designs, one-facet (19) and
%  trial + occasion two-facet (20), which use the modular cut-copula workflow
%  and are location-scale ONLY, and the person-specific dynamic NONCONCURRENT
%  difference-of-differences (28, or 29 with a time/occasion column), also
%  location-scale only. Not supported for analyses 1-5 (it would change little
%  in 1-4; analysis 5 has the log-nu form only),
%  nor for the STATIC concurrent difference designs (7/8/10 with diffrescor=2,
%  equivalently diffwpcov=2), whose copula model has no observed-scale residual
%  covariance defined for the direct residual-SD parameterization, nor for the
%  group-level dynamic CONCURRENT difference designs (17/18), which model one
%  gamma shape per event and accept gammascale=1 only. NOTE this
%  clause used to read "nor for any CONCURRENT variant", which stopped being
%  true when 19/20 landed: they are concurrent AND location-scale only. The
%  authoritative list is the accept-list guard in psyrat_computevarcomp -- grep
%  `if gammascale == 2 && ~any(analysis ==` -- and the capability overview is
%  documentation/model_availability_matrix.md.
%  1 = log-nu dispersion, 2 = log residual SD (location-scale).
%  DEFAULT, since 2026-08-07 (rulings 33-36): omitting gammascale selects 2 on
%  every SUPPORTED design listed above, and 1 everywhere else -- analyses 1-5,
%  which have no location-scale variant, the STATIC concurrent variants, and
%  the group-level dynamic concurrent designs 17/18, which reject 2. The default is therefore per-design, not global. This CHANGED: it
%  was 1 everywhere until 2026-08-07, so a script that relied on the old default
%  and did not name gammascale explicitly now fits a different estimand. Pass
%  gammascale=1 to restore the previous behavior -- EXCEPT on the
%  location-scale-only designs, which reject an explicit 1: analyses 13, 15,
%  16, 19, 20, 21, 28 and 29 (the guards in psyrat_computevarcomp; 13 has no
%  derived log-nu estimand). Analysis 21 has no default: pass 2. Runs made from
%  2026-08-03 onward record the RESOLVED value in the saved result and the
%  run-config sidecar, so replaying one of those uses the same setting. A sidecar
%  written BEFORE that date carries no gammascale at all and replays under the
%  current default -- pass gammascale=1 explicitly when replaying an older config.
%  Under 1 the conditional variance is 2*mu^2/nu, which makes
%  the model a constant coefficient-of-variation one: CV = sqrt(2/nu) (= 1/3 at
%  the default nu = 18), so every log-nu term is a statement about RELATIVE
%  dispersion. WHICH term carries it depends on the design, and the parameter
%  NAMES are reused across roles -- check the design before reading a posterior:
%  non-difference DYNAMIC (11/26, 14/27) declares b_nu / b_sigma as the dimension
%  SLOPES; the DIFFERENCE designs (7, 8, 9, 10, 12, 13) declare them as per-event
%  (per-cell, length 4, for 9) log-scale INTERCEPTS, with 12/13's dimension slopes
%  carried by the separate b_nu_dim / b_sigma_dim; and the static subject-level
%  designs (6, 25) declare neither, carrying dispersion in Intercept_nu (or
%  Intercept_sigma) plus the person effects ind_nu (or ind_sd). What blends is
%  correspondingly the dimension slope, the event contrast, or the person
%  contrast -- one parameterization issue, three predictors. Because
%  log sigma = log mu + 0.5*log(2) - 0.5*log(nu), a log-nu term blends amplitude
%  with absolute residual SD and so cannot be read as a statement about precision
%  alone. The identity is b_nu = 2*b - 2*b_sigma for a slope, and in CONTRAST
%  form for the intercept designs (the 0.5*log(2) cancels only under
%  differencing). Under 1 a POSITIVE b_nu slope means DECREASING relative error
%  (the implied log-CV slope is -b_nu/2). Under 2 the conditional variance is
%  exactly sigma^2 and the corresponding log-sigma term is a PURE absolute
%  residual-SD quantity. Option 1 is a valid
%  model, not an error -- it simply does not support an absolute-precision
%  reading; 2 is preferred whenever the output is described as absolute
%  precision, individual error variance, or Gaussian-comparable dependability,
%  which is why it is now the default where it is available. The two are
%  DIFFERENT ESTIMANDS and their results are not comparable.
%
%==================== Execution control (optional) ========================
% config   - path to a *_runconfig.json sidecar written by a previous run
%  (see psyrat_write_runconfig). Any option the caller does not explicitly pass
%  is filled in from the recorded configuration; explicit arguments always win,
%  so a replay can be redirected to new data or a new output file. A replay
%  that leaves savepath or savename to the sidecar refuses to write over an
%  existing output file or run-config sidecar at that location
%  (psyrat_run:replayWouldOverwrite); pass a new 'savename', or pass both
%  'savepath' and 'savename' to replace the file deliberately. A replay
%  warns (it does not stop) when this machine cannot reproduce the recorded run
%  bit for bit: when the detected CmdStan version differs from the recorded
%  one (CmdStan runs only), and when the recorded run was produced by an engine the restored
%  preference will not necessarily select again (the sidecar records both the
%  requested 'engine' and the 'engine_used'; only the request is restored).
%  The recorded PsyRAT version is not compared. If an update has changed the
%  Stan program of a design, a replay gives other draws at the same seed.
%  Version 0.1.2-beta does so for Gaussian analyses 5 and 24 (priors.trt.mu),
%  Gamma analysis 10, and Gamma analyses 7 and 8 with residual covariance. For
%  Gamma 10 with separate trials, G and D differ too (S14, see CHANGELOG.md).
%  Gamma analyses 15/16 only: when the user of the recorded run declined a
%  refit, the sidecar records the fit after which the run was stopped, and a
%  replay stops after the same fit without asking (also with
%  'interactive',true), so that it ends where the recorded run ended. That
%  stop is applied only when the replay IS the recorded run: the call passes
%  no option other than file, data, config, savepath, savename, verbose and
%  interactive, and the loaded data have both content hashes the sidecar
%  records (data.table_sha256 and, since run-config schema 1.4.0, the exact
%  data.table_columns_digest; a sidecar without the second applies no
%  stop). A configuration redirected to other data, or used with any other
%  option changed, is another run: the stop is not applied, one console line
%  says why, and the refit policy alone decides. A replay stopped this way
%  is saved, also headless and also when its early convergence check failed,
%  because the recorded run was saved at that fit.
% interactive - false (default) runs fully headless: on non-convergence the
%  model auto-reruns with more iterations up to a cap and then errors, with no
%  GUI prompts (Gamma analyses 15/16 and 21 follow their own rules, described
%  in psyrat_computevarcompwarp; analysis 21 is never rerun). Set true to
%  allow the interactive rerun dialog. It does NOT
%  enable trace-plot review: this function pins psyrat_prefs.proc.traceplots
%  to 1 (see below) and exposes no option to change it, and every trace-plot
%  branch in psyrat_computevarcompwarp requires 2, so trace plots are
%  unreachable from psyrat_run on either setting.
%
%==================== Output =============================================
% psyrat_data - the toolbox data structure with estimated variance components
%  and convergence diagnostics in psyrat_data.rel. The same structure is saved
%  to fullfile(savepath, savename). Open it later with the GUI "View Results"
%  button or pass psyrat_data.rel to the calculation/table functions.

% Copyright (C) 2016-2026 Peter E. Clayson
%
%     This program is free software: you can redistribute it and/or modify
%     it under the terms of the GNU General Public License as published by
%     the Free Software Foundation, either version 3 of the License, or
%     any later version.
%
%     This program is distributed in the hope that it will be useful,
%     but WITHOUT ANY WARRANTY; without even the implied warranty of
%     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
%     GNU General Public License for more details.
%
%     You should have received a copy of the GNU General Public License
%     along with this program (gpl.txt). If not, see
%     <http://www.gnu.org/licenses/>.
%

%-------------------------------------------------------------------------
% 1. Parse inputs. inputParser gives named options, defaults, and clear
%    errors for a user-facing command-line entry point. Heavy data-level
%    validation is intentionally deferred to the shared validator
%    (psyrat_preflight_validate, invoked inside psyrat_computevarcompwarp) so
%    the CLI and GUI enforce exactly the same rules.
%-------------------------------------------------------------------------
p = inputParser;
p.FunctionName = 'psyrat_run';

% data source (exactly one of file/data must be supplied; checked below)
addParameter(p,'file','',@(x) ischar(x) || (isstring(x) && isscalar(x)));
addParameter(p,'data',[],@(x) istable(x));

% replay a previously written run-config sidecar (provides the recorded settings
% and output location; the data source is always supplied). See
% psyrat_write_runconfig.
addParameter(p,'config','',@local_ischarlike);

% output location
addParameter(p,'savepath','',@(x) ischar(x) || (isstring(x) && isscalar(x)));
addParameter(p,'savename','',@(x) ischar(x) || (isstring(x) && isscalar(x)));

% column mapping
addParameter(p,'idcol','id',@local_ischarlike);
addParameter(p,'meascol','meas',@local_ischarlike);
addParameter(p,'eventcol','',@local_ischarlike);
addParameter(p,'groupcol','',@local_ischarlike);
addParameter(p,'timecol','',@local_ischarlike);
addParameter(p,'weightcol','',@local_ischarlike);
addParameter(p,'dim1col','',@local_ischarlike);
addParameter(p,'dim2col','',@local_ischarlike);
addParameter(p,'whichevents',{},@(x) iscell(x) || isempty(x));
addParameter(p,'whichgroups',{},@(x) iscell(x) || isempty(x));
addParameter(p,'whichtimes',{},@(x) iscell(x) || isempty(x));

% estimation settings
addParameter(p,'chains',4,@(x) isnumeric(x) && isscalar(x));
addParameter(p,'warmup',5000,@(x) isnumeric(x) && isscalar(x));
addParameter(p,'sampling',5000,@(x) isnumeric(x) && isscalar(x));
addParameter(p,'seed',12345,@(x) isnumeric(x) && isscalar(x));
% optional CmdStan sampler overrides. [] means "use the default" (each model's
% tuned adapt_delta and maximum depth). Bounds are enforced after the
% run-config merge below, with the same limits the GUI applies.
addParameter(p,'adapt_delta',[],@(x) isempty(x) || (isnumeric(x) && isscalar(x)));
addParameter(p,'max_treedepth',[],@(x) isempty(x) || (isnumeric(x) && isscalar(x)));
addParameter(p,'verbose',2,@(x) isnumeric(x) && isscalar(x));
addParameter(p,'withinchain',1,@(x) isnumeric(x) && isscalar(x));
addParameter(p,'priors',[]);
% estimation engine ([] = use the psyrat_defaults value; accepts a numeric code
% 0/1/2/3 or a name 'auto'/'cmdstan'/'fitlme'/'hmc', normalized below)
addParameter(p,'engine',[],@(x) (isnumeric(x) && isscalar(x)) || local_ischarlike(x));
addParameter(p,'bootstrap_reps',[],@(x) isnumeric(x) && isscalar(x));
addParameter(p,'hmc_gradient','',@local_ischarlike);

% design / analysis flags
addParameter(p,'ssubjrel',[],@(x) isnumeric(x) && isscalar(x));
addParameter(p,'sserrvar',[],@(x) isnumeric(x) && isscalar(x)); % legacy alias
addParameter(p,'diffest',1,@(x) isnumeric(x) && isscalar(x));
addParameter(p,'dodmap',{},@(x) iscell(x));
addParameter(p,'diffrescor',1,@(x) isnumeric(x) && isscalar(x));
addParameter(p,'diffwpcov',1,@(x) isnumeric(x) && isscalar(x));
addParameter(p,'dynrel',1,@(x) isnumeric(x) && isscalar(x));
addParameter(p,'splits',1,@(x) isnumeric(x) && isscalar(x));
addParameter(p,'ssrescor',1,@(x) isnumeric(x) && isscalar(x));
% copula residual-dispersion parameterization for the GROUP-LEVEL concurrent gamma
% difference designs (family='gamma', diffest=2, diffrescor=2, sserrvar=1): 1 =
% per-person log-nu (experimental); 2 = global fixed dispersion (owner reference,
% group-level only). Default [] = unset, so the engine applies its context-aware
% default (GLOBAL for that design; per-person elsewhere). The engine validates that 2
% is used only in that context, and that gamma analyses 17 and 18 use nothing else.
addParameter(p,'dispersion',[],@(x) isempty(x) || (isnumeric(x) && isscalar(x)));
% scale parameterization for the Gamma family: 1 = log-nu dispersion; 2 = log
% residual SD (location-scale). Default [] = unset, so the engine resolves it by
% design (location-scale where the design supports it, log-nu otherwise; see the
% accept lists in psyrat_computevarcomp - this comment twice went stale tracking
% the analysis numbers in prose, so it no longer names them).
addParameter(p,'gammascale',[],@(x) isempty(x) || (isnumeric(x) && isscalar(x)));
% observation-likelihood family ('gaussian' default / 'gamma'); the engine
% validates the value and rejects an unsupported design, so accept any charlike
addParameter(p,'family','gaussian',@local_ischarlike);

% execution control
addParameter(p,'interactive',false,@(x) islogical(x) || (isnumeric(x) && isscalar(x)));

parse(p,varargin{:});
opt = p.Results;

% Which options the caller passed EXPLICITLY. Captured before the run-config
% merge below, because the merge rewrites opt but not this list: several checks
% further down have to distinguish "the caller asked for 1" from "1 is just the
% default", and a value's identity alone cannot tell them apart.
usingDefaults = p.UsingDefaults;

% If a run-config sidecar was supplied, fill in any option the caller did NOT
% explicitly set from the recorded configuration. Explicit arguments always
% win, so a replay can be redirected to new data or a new output file.
% cfgfilled lists the options the sidecar actually supplied (as opposed to the
% ones left at their defaults), which the replay-overwrite guard and the two
% alias resolvers below need for the same reason usingDefaults is needed.
cfgfilled = {};
if ~isempty(char(opt.config))
    [opt,cfgfilled] = local_apply_config(opt,char(opt.config),usingDefaults);
end

%-------------------------------------------------------------------------
% 1b. Validate the estimation settings. This runs AFTER the run-config merge
%     so a replayed sidecar is held to exactly the same rules as an explicit
%     argument. The bounds mirror the GUI's preference-window validation
%     (psyrat_startproc, psyrat_prefs_save), so a setting the GUI refuses
%     cannot be smuggled in through the command line instead.
%-------------------------------------------------------------------------
local_check_integer(opt.chains,'chains',3, ...
    'pass ''chains'' as an integer of 3 or higher (default 4)');
local_check_integer(opt.warmup,'warmup',0, ...
    'pass ''warmup'' as an integer of 0 or higher (default 5000)');
local_check_integer(opt.sampling,'sampling',1, ...
    'pass ''sampling'' as an integer of 1 or higher (default 5000)');
local_check_integer(opt.seed,'seed',0, ...
    'pass ''seed'' as an integer of 0 or higher (default 12345)');

% Optional sampler overrides: empty is the documented default and is left
% alone; a supplied value is checked against the GUI's limits.
%
% COMPLEX-LITERAL GUARD. isreal() sits inside the shape clause so it
% short-circuits everything after it. Without it, isfinite() is TRUE for a
% complex and the ordering comparisons read only the REAL part, so 0.5+0.5i
% cleared the adapt_delta check here AND the engine's own guard in
% psyrat_computevarcomp -- an unpatched engine run was measured completing a
% CmdStan fit instead of erroring (2026-08-12); what CmdStan then made of the
% token delta=0.5+0.5i was NOT established. max_treedepth did fail, but inside
% mod() with MATLAB:math:mustBeReal rather than the message below.
% local_check_integer (further down this file) already guards chains / warmup /
% sampling / seed this way, so these two were the odd pair out. Note the
% addParameter validators near the top of this file are weaker still
% (isnumeric && isscalar only) for those four; local_check_integer, not the
% parser, is what enforces realness there.
if ~isempty(opt.adapt_delta)
    ad = opt.adapt_delta;
    if ~(isnumeric(ad) && isscalar(ad) && isreal(ad)) || ~isfinite(ad) || ...
            ad <= 0 || ad >= 1
        error('psyrat_run:adapt_delta', ...
            ['Invalid ''adapt_delta'' value. It must lie strictly between 0 ' ...
            'and 1. How to fix: omit ''adapt_delta'' to keep each model''s ' ...
            'tuned default, or pass a value such as 0.99.']);
    end
end
if ~isempty(opt.max_treedepth)
    mt = opt.max_treedepth;
    if ~(isnumeric(mt) && isscalar(mt) && isreal(mt)) || ~isfinite(mt) || ...
            mt <= 0 || mod(mt,1) ~= 0
        error('psyrat_run:max_treedepth', ...
            ['Invalid ''max_treedepth'' value. It must be a positive integer. ' ...
            'How to fix: omit ''max_treedepth'' to keep the model default, ' ...
            'or pass a value such as 12.']);
    end
end
% Any other number fitted a model without a difference score (G227).
if ~(isnumeric(opt.diffest) && isscalar(opt.diffest) && any(opt.diffest == [1 2 3]))
    error('psyrat_run:diffest', ...
        ['Invalid ''diffest'' value. It must be 1 (no difference score), 2 (a ' ...
        'difference between two events) or 3 (a difference of two differences).']);
end

%-------------------------------------------------------------------------
% 2. Resolve and validate the data source.
%-------------------------------------------------------------------------
norows = ['The data table has no rows. How to fix: check the step of your ' ...
    'script that selects the rows, or the content of the data file.'];
hasFile = ~isempty(char(opt.file));
hasData = ~isempty(opt.data);
if ~hasFile && ~hasData && istable(opt.data)
    error('psyrat_run:norows','%s',norows);
end
if hasFile == hasData
    error('psyrat_run:datasource', ...
        ['Provide exactly one data source. ' ...
        'How to fix: pass either ''file'',''/path/to/scores.csv'' or ' ...
        '''data'',aMatlabTable (not both, not neither).']);
end

if hasData
    rawtable = opt.data;
    rawfilename = 'psyrat_run_input';
    rawsourcepath = '';
else
    rawfile = char(opt.file);
    if exist(rawfile,'file') ~= 2
        error('psyrat_run:filenotfound', ...
            ['Input file not found: ''%s''. ' ...
            'How to fix: pass ''file'' with the full path to an existing ' ...
            'long-format data file.'],rawfile);
    end
    %read through the toolbox reader, as the GUI does (psyrat_startproc), so
    %the scripted route gets the same supported-extension check and delimiter
    %cycling chapter 6 documents; a bare readtable here had neither (audit
    %2026-09-05). For a plain comma-separated file the two are identical.
    rawtable = psyrat_readtable('file',rawfile);
    [~,fn,fe] = fileparts(rawfile);
    rawfilename = [fn fe];
    rawsourcepath = rawfile;
    if isempty(rawtable)
        error('psyrat_run:norows','%s',norows);
    end
end

%-------------------------------------------------------------------------
% 3. Resolve and normalize the output location. Whitespace/existence are also
%    checked by the shared validator and the wrapper; a friendly up-front
%    error here saves the caller a deep stack trace.
%-------------------------------------------------------------------------
savepath = char(opt.savepath);
savename = char(opt.savename);
if isempty(savepath)
    error('psyrat_run:savepath', ...
        ['No ''savepath'' was provided. ' ...
        'How to fix: pass ''savepath'' with an existing directory (no spaces).']);
end
if isempty(savename)
    error('psyrat_run:savename', ...
        ['No ''savename'' was provided. ' ...
        'How to fix: pass ''savename'' such as ''study.psyrat'' (no spaces).']);
end
% Add .psyrat unless the name ends in an extension that is used for results or
% that the Gamma 21 route refuses by name. A dot inside the name is no extension:
% the runs 'run_0.5' and 'run_0.7' shared one run-config sidecar (G232).
[~,~,se] = fileparts(savename);
if ~any(strcmpi(se,{'.psyrat','.mat','.json','.lock'}))
    savename = [savename '.psyrat'];
end
% A 'config' replay fills savepath and savename from the sidecar like every
% other option, so a replay that does not name its output would write over the
% recorded result and the run-config sidecar beside it, which is usually the
% file being replayed (G113; the silent-overwrite class the GUI batch route
% closed with collision-safe names, G93). Refuse when either part of the output
% location came from the sidecar and the target, or its run-config sidecar,
% already exists. This runs before psyrat_loadfile and the estimation wrapper,
% so a refused replay writes nothing. Gamma 21 also repeats the check under
% its output reservation before fitting. Passing BOTH
% savepath and savename explicitly is a deliberate choice and keeps the
% documented plain-call behavior: save over an existing file.
replay_no_overwrite = any(ismember({'savepath','savename'},cfgfilled));
if replay_no_overwrite
    %the two files the wrapper leaves named after savename: the result, then
    %<stem>_runconfig.json beside it (psyrat_write_runconfig)
    [~,stem] = fileparts(savename);
    existing = {fullfile(savepath,savename), ...
        fullfile(savepath,[stem '_runconfig.json'])};
    existing = existing(cellfun(@isfile,existing));
    if ~isempty(existing)
        error('psyrat_run:replayWouldOverwrite', ...
            ['This replay would overwrite ''%s'': its savepath or savename was ' ...
            'filled in from the run-config sidecar, and that file already ' ...
            'exists. How to fix: pass a new ''savename'' (for example ' ...
            '''%s_replay.psyrat''), or pass both ''savepath'' and ''savename'' ' ...
            'explicitly to replace it deliberately.'],existing{1},stem);
    end
end

%-------------------------------------------------------------------------
% 4. Build psyrat_prefs from the toolbox defaults, then override the
%    processing fields the caller set. Starting from psyrat_defaults keeps the
%    CLI defaults identical to the GUI defaults (priors, traceplots, etc.).
%-------------------------------------------------------------------------
psyrat_prefs = psyrat_defaults();

psyrat_prefs.proc.nchains   = opt.chains;
psyrat_prefs.proc.nwarmup   = opt.warmup;
psyrat_prefs.proc.nsampling = opt.sampling;
psyrat_prefs.proc.niter     = opt.warmup + opt.sampling;
psyrat_prefs.proc.verbose   = opt.verbose;
psyrat_prefs.proc.traceplots = 1;            % trace-plot review is GUI-only
psyrat_prefs.proc.seed      = opt.seed;
% optional CmdStan sampler overrides; [] uses the selected model's defaults.
psyrat_prefs.proc.adapt_delta   = opt.adapt_delta;
psyrat_prefs.proc.max_treedepth = opt.max_treedepth;
psyrat_prefs.proc.withinchain = opt.withinchain;
psyrat_prefs.proc.diffest   = opt.diffest;
% Residual covariance for co-occurring difference-score events. 'diffrescor'
% and 'diffwpcov' are one setting under two names, and BOTH must be written
% consistently here: psyrat_computevarcompwarp re-derives diffrescor from
% diffwpcov, so setting only diffrescor would be discarded downstream and the
% run would silently fit the uncorrelated-residual model. See the resolver.
[diffrescor,diffwpcov] = local_reconcile_rescor(opt,usingDefaults,cfgfilled);
psyrat_prefs.proc.diffrescor = diffrescor;
psyrat_prefs.proc.diffwpcov = diffwpcov;
% An explicit 'dynrel',1 is a static request: it drops the dimension columns a
% replay restored and refuses explicit ones (G131). It edits opt.dim1col and
% opt.dim2col, so the coupling below and the dimension headers set in section 5
% both see the result. See the resolver.
opt = local_reconcile_dynrel(opt,usingDefaults,cfgfilled);
% Reconcile the dynamic-reliability flag with the dimension column(s), matching
% the GUI coupling (psyrat_exec in psyrat_startproc): supplying a Dimension-1
% column turns dynamic reliability on, a Dimension-2 column requires Dimension-1,
% and dynrel=2 is meaningless without a dimension column. Without this a
% 'dim1col' passed without 'dynrel',2 would be silently ignored and a standard
% one-facet analysis would run instead.
if ~isempty(char(opt.dim1col))
    psyrat_prefs.proc.dynrel = 2;    % a Dimension-1 column forces dynamic reliability
elseif ~isempty(char(opt.dim2col))
    error('psyrat_run:dim2WithoutDim1', ...
        ['Dimension 2 (''%s'') was supplied without Dimension 1. ' ...
        'How to fix: pass ''dim1col'' with a Dimension-1 column, or drop ' ...
        '''dim2col''.'],char(opt.dim2col));
elseif opt.dynrel == 2
    error('psyrat_run:dynrelNeedsDim1', ...
        ['Dynamic reliability (''dynrel'',2) requires a between-person ' ...
        'dimension column, but none was supplied. ' ...
        'How to fix: pass ''dim1col'' with a continuous covariate column, or ' ...
        'set ''dynrel'',1.']);
else
    psyrat_prefs.proc.dynrel = opt.dynrel;
end
% A weight column ('weightcol') with 'splits' at 1 is refused, and on a
% 'config' replay an explicit 'splits',1 drops a weight column restored from
% the sidecar (G137). It edits opt.weightcol, so the weight header set in
% section 5 sees the result. The weight column never implies a splits
% declaration: Parallel versus Nonparallel is the caller's choice. See the
% resolver.
opt = local_reconcile_splits(opt,usingDefaults,cfgfilled);
psyrat_prefs.proc.splits    = opt.splits;
% A list of groups, events or occasions without the column it refers to is
% refused; a replay that empties the column drops the list (G206).
opt = local_reconcile_which(opt,usingDefaults,cfgfilled);
psyrat_prefs.proc.dispersion = opt.dispersion;
psyrat_prefs.proc.gammascale = opt.gammascale;
% observation-likelihood family, normalized to a lowercase char (the warp reads
% proc.family and forwards it to the engine + preflight)
psyrat_prefs.proc.family    = lower(char(opt.family));
% Gamma analyses 15/16 shipped-setting rule: record whether the caller (or a replayed
% run-config sidecar) chose the iteration counts, so that psyrat_gamma_difftrt_prefit
% substitutes the shipped 1,000 + 2,000 only when they did not. The field exists in memory
% for the duration of the run only: it is set for every Gamma-family run (the analysis is not
% resolved yet at this point), is read only by psyrat_gamma_difftrt_prefit, and is never
% saved (the run-configuration sidecar copies a fixed list of fields).
if strcmp(psyrat_prefs.proc.family,'gamma')
    psyrat_prefs.proc.iter_explicit = ~all(ismember({'warmup','sampling'},usingDefaults)) || ...
        any(ismember({'warmup','sampling'},cfgfilled));
end
if ~isempty(opt.priors)
    psyrat_prefs.proc.priors = local_check_priors(opt.priors,ismember('priors',cfgfilled));
end

% estimation engine and its native-engine sub-settings. Leave the
% psyrat_defaults values in place unless the caller set them (so the default
% stays 0 = auto, with CmdStan preferred whenever present).
if ~isempty(opt.engine)
    psyrat_prefs.proc.engine = local_normalize_engine(opt.engine);
end
if isfield(opt,'recorded_fitlme_point')
    psyrat_prefs.proc.recorded_fitlme_point = opt.recorded_fitlme_point;
end
if isfield(opt,'recorded_case24_sem_interval')
    psyrat_prefs.proc.recorded_case24_sem_interval = opt.recorded_case24_sem_interval;
end
if ~isempty(opt.bootstrap_reps)
    psyrat_prefs.proc.bootstrap_reps = opt.bootstrap_reps;
end
if ~isempty(char(opt.hmc_gradient))
    psyrat_prefs.proc.hmc_gradient = char(opt.hmc_gradient);
end

% subject-level reliability: 'ssubjrel' and its legacy alias 'sserrvar' are
% one setting under two names, resolved by provenance (see the resolver). Keep
% both fields synchronized so the wrapper's legacy-reconciliation branch is a
% no-op.
ssubjrel = local_reconcile_ssubjrel(opt,usingDefaults,cfgfilled);
psyrat_prefs.proc.ssubjrel = ssubjrel;
psyrat_prefs.proc.sserrvar = ssubjrel;
% A residual correlation for each participant depends on the settings above.
psyrat_prefs.proc.ssrescor = local_check_ssrescor(opt.ssrescor, ...
    psyrat_prefs.proc,ismember('ssrescor',cfgfilled));

% difference-of-differences event mapping (only when diffest == 3)
if opt.diffest == 3 && ~isempty(opt.dodmap)
    psyrat_prefs.proc.dodmap = opt.dodmap;
    psyrat_prefs.proc.dodset = 1;
    psyrat_prefs.proc.dodmapcol = [];
elseif ~isempty(opt.dodmap) && ~ismember('dodmap',cfgfilled)
    error('psyrat_run:dodmapWithoutDod', ...
        ['''dodmap'' names the four events of a difference of two differences, ' ...
        'which is estimated only with ''diffest'',3. How to fix: pass ' ...
        '''diffest'',3, or leave out ''dodmap''.']);
end

% One input column may fill only one role (G147). The GUI refuses a column
% assigned to two roles (the duplicate and overlap checks in psyrat_startproc),
% but this function copied the names into proc unchecked, so for example the
% same column as group and event reached the loader, which filled both roles
% from it. Checked here because every name is final at this point: the
% run-config merge (section 1) and the resolvers above that may clear
% dim1col, dim2col or weightcol have all run. It is also before the loader and
% the estimation wrapper, so a refused call fits nothing and writes nothing (a
% 'file' input has already been read into memory by this point).
local_check_duplicate_roles(opt);

%-------------------------------------------------------------------------
% 5. Build psyrat_data with the same fields the GUI populates, so the shared
%    GUI-mode psyrat_loadfile path applies the same column selection and
%    which* row-filtering. Optional facets are set to '' (= use all), matching
%    the GUI convention.
%-------------------------------------------------------------------------
psyrat_data = struct();
psyrat_data.raw.filename = rawfilename;
psyrat_data.raw.filepath = savepath;
psyrat_data.raw.data     = rawtable;
%full path of the input file, for the sidecar's file hash. raw.filename is the
%bare name the viewers display; hashing from it only worked when the file
%happened to sit in the current folder or on the MATLAB path, and could hash a
%same-named file elsewhere (audit 2026-09-05). Empty for an in-memory table.
psyrat_data.raw.sourcepath = rawsourcepath;

% Version stamp. The GUI path sets this from psyrat_prefs.ver in
% psyrat_startproc; the table export callbacks read psyrat_data.ver
% unguarded, so the scripted path must set it too or every Save Table /
% Save IDs press on a CLI-produced result errors.
psyrat_data.ver = psyrat_defineversion;

psyrat_data.proc.idheader    = char(opt.idcol);
psyrat_data.proc.measheader  = char(opt.meascol);
psyrat_data.proc.measheaders = {char(opt.meascol)};
psyrat_data.proc.eventheader = char(opt.eventcol);
psyrat_data.proc.groupheader = char(opt.groupcol);
psyrat_data.proc.timeheader  = char(opt.timecol);

% which* selections are read unconditionally by GUI-mode psyrat_loadfile, so
% they must exist; '' means "use every label found in the column".
psyrat_data.proc.whichevents = local_which(opt.whichevents);
psyrat_data.proc.whichgroups = local_which(opt.whichgroups);
psyrat_data.proc.whichtimes  = local_which(opt.whichtimes);

% dimension and split-weight headers are optional (isfield-guarded in
% psyrat_loadfile); only set them when the caller named a column.
if ~isempty(char(opt.dim1col))
    psyrat_data.proc.dim1header = char(opt.dim1col);
end
if ~isempty(char(opt.dim2col))
    psyrat_data.proc.dim2header = char(opt.dim2col);
end
if ~isempty(char(opt.weightcol))
    psyrat_data.proc.weightheader = char(opt.weightcol);
end

psyrat_data.proc.savepath = savepath;
psyrat_data.proc.savename = savename;
if replay_no_overwrite
    psyrat_prefs.proc.replay_no_overwrite = true;
end

% interactive == false marks this as a headless/batch run: the wrapper skips
% all GUI prompts, auto-reruns to a cap on non-convergence, and errors (rather
% than silently saving a non-converged result) if it still does not converge.
psyrat_data.proc.batchmode   = ~logical(opt.interactive);
psyrat_data.proc.interactive = logical(opt.interactive);

%-------------------------------------------------------------------------
% 6. Prepare the analysis-ready table via the same loader the GUI uses, then
%    hand off to the shared estimation wrapper. The wrapper runs the shared
%    preflight validator, executes CmdStan, checks convergence, and saves the
%    .psyrat output to fullfile(savepath, savename).
%-------------------------------------------------------------------------
psyrat_data.proc.data = psyrat_loadfile('psyrat_prefs',psyrat_prefs, ...
    'psyrat_data',psyrat_data);

% Print one design line: which input column fills each role, and which input
% columns are present but not used. A group, event or occasion column the
% caller does not name is pooled (the documented empty default), so without
% this line a call that left a facet unnamed fit one pooled coefficient with
% no notice (G138). Printed after the loader, so the columns it names are the
% ones the loader accepted.
local_print_design(opt,rawtable);

% Gamma analyses 15/16, a 'config' replay of a run its user stopped: hand the recorded
% stop to the wrapper only when this run IS the recorded run (local_recorded_stop). The
% field is read only by psyrat_gamma_difftrt_prefit; psyrat_gamma_difftrt_postfit then
% stops the replay after that fit. Like iter_explicit, it lives in memory for this run
% only; the sidecar writer derives its own entry from the saved result's refit history.
% Decided here, not where the configuration is merged, because one of the two conditions
% is about the data, and the table is loaded after the merge.
% "Passed by the caller" is read from the parser: every option it knows that was not left
% at its default.
[stopfit,stopwhy] = local_recorded_stop(opt,setdiff(p.Parameters,usingDefaults), ...
    cfgfilled,rawtable);
if ~isempty(stopfit)
    psyrat_prefs.proc.gamma_stop_after_fit = stopfit;
elseif ~isempty(stopwhy)
    fprintf(['\nThe run-config records that its run was stopped by its user after a fit, ' ...
        'who declined a refit. That stop is not applied to this run, because %s. The ' ...
        'refit policy alone decides the refits of this run.\n'],stopwhy);
end

psyrat_data = psyrat_computevarcompwarp('psyrat_prefs',psyrat_prefs, ...
    'psyrat_data',psyrat_data);

if ~isfield(psyrat_data,'rel')
    error('psyrat_run:missingReliabilityOutput', ...
        ['No reliability output was generated for measurement ''%s''. ' ...
        'How to fix: review the CmdStan output above for convergence or ' ...
        'model errors.'],char(opt.meascol));
end

end

%-------------------------------------------------------------------------
% Local helpers
%-------------------------------------------------------------------------
function tf = local_ischarlike(x)
%Accept char row vectors and scalar strings (including '') for column names.
tf = ischar(x) || (isstring(x) && isscalar(x));
end

function local_check_duplicate_roles(opt)
%Refuse one input column named in two roles (G147), for parity with the GUI.
%The GUI requires the facet roles (id, group, event, occasion, dimension 1,
%dimension 2, items per split) to name distinct columns, and the measurement
%column to differ from all of them; together that means no two roles may share
%a column, which is the rule applied here. An empty name means the role is not
%used and is skipped. Names are compared with strcmpi because psyrat_loadfile
%matches headers that way, so 'Event' and 'event' select the same column.
%meascol holds one name: its parser validator accepts a single char row or
%string scalar only.
roles = {
    'idcol',     char(opt.idcol);
    'meascol',   char(opt.meascol);
    'groupcol',  char(opt.groupcol);
    'eventcol',  char(opt.eventcol);
    'timecol',   char(opt.timecol);
    'weightcol', char(opt.weightcol);
    'dim1col',   char(opt.dim1col);
    'dim2col',   char(opt.dim2col)};
%compare every pair of named roles once; the first clash found is reported
for a = 1:size(roles,1)-1
    if isempty(roles{a,2})
        continue;
    end
    for b = a+1:size(roles,1)
        if ~isempty(roles{b,2}) && strcmpi(roles{a,2},roles{b,2})
            error('psyrat_run:duplicateRole', ...
                ['The same input column is assigned to two roles: ''%s'' is ' ...
                '''%s'' and ''%s'' is ''%s'' (column names are matched without ' ...
                'regard to case). Each column can fill only one role, as in ' ...
                'the GUI. How to fix: name a different column for one of the ' ...
                'two roles, or leave the optional role empty (on a ''config'' replay, ' ...
                'pass '''' for a role the sidecar restored).'], ...
                roles{a,1},roles{a,2},roles{b,1},roles{b,2});
        end
    end
end
end

function local_print_design(opt,rawtable)
%Print ONE console line describing the design this run fits, for example
%  PsyRAT design: id = 'id', measurement = 'meas', group = (none), event =
%  (none), occasion = (none). Input columns present and not used: group, event.
%(printed as a single line). The five main roles are always listed, with
%"(none)" for a role the caller did not name. The optional roles (items per
%split, dimension 1, dimension 2) are listed only when named. opt is read after
%the resolvers above, so a column they dropped is not reported as used.

%each role: the label printed, then the column name the caller gave ('' = none)
roles = {
    'id',          char(opt.idcol);
    'measurement', char(opt.meascol);
    'group',       char(opt.groupcol);
    'event',       char(opt.eventcol);
    'occasion',    char(opt.timecol)};
optional = {
    'items per split', char(opt.weightcol);
    'dimension 1',     char(opt.dim1col);
    'dimension 2',     char(opt.dim2col)};

%the five main roles always; an optional role only when it names a column
parts = cell(1,0);
for k = 1:size(roles,1)
    if isempty(roles{k,2})
        parts{end+1} = sprintf('%s = (none)',roles{k,1}); %#ok<AGROW>
    else
        parts{end+1} = sprintf('%s = ''%s''',roles{k,1},roles{k,2}); %#ok<AGROW>
    end
end
for k = 1:size(optional,1)
    if ~isempty(optional{k,2})
        parts{end+1} = sprintf('%s = ''%s''',optional{k,1},optional{k,2}); %#ok<AGROW>
    end
end

%input columns that no role names. The loader matches column names without
%regard to case (strcmpi), so the same rule is used here.
named = [roles(:,2); optional(:,2)];
named = named(~cellfun(@isempty,named));
vars = rawtable.Properties.VariableNames;
unused = vars(~ismember(lower(vars),lower(named)));
if isempty(unused)
    unusedtxt = '(none)';
else
    unusedtxt = strjoin(unused,', ');
end

fprintf('PsyRAT design: %s. Input columns present and not used: %s.\n', ...
    strjoin(parts,', '),unusedtxt);
end

function w = local_which(x)
%Normalize a which* selection: empty -> '' (use all labels), else a cell array
%passed straight through to psyrat_loadfile.
if isempty(x)
    w = '';
else
    w = x;
end
end

function e = local_normalize_engine(x)
%Map an engine option to its numeric code (0=auto,1=cmdstan,2=fitlme,3=hmc).
%Accepts either the numeric code or a friendly name so the CLI can be called as
%'engine','cmdstan' or 'engine',1.
if isnumeric(x)
    e = x;
    if ~ismember(e,[0 1 2 3])
        error('psyrat_run:engine', ...
            ['Invalid engine code %g. Valid values: 0 (auto), 1 (cmdstan), ' ...
            '2 (fitlme), 3 (hmc).'],e);
    end
    return;
end
s = lower(strtrim(char(x)));
switch s
    case {'auto','0'}
        e = 0;
    case {'cmdstan','stan','1'}
        e = 1;
    case {'fitlme','lme','2'}
        e = 2;
    case {'hmc','hmcsampler','3'}
        e = 3;
    otherwise
        error('psyrat_run:engine', ...
            ['Invalid engine ''%s''. Valid values: auto, cmdstan, fitlme, hmc ' ...
            '(or the numeric codes 0/1/2/3).'],s);
end
end

function [opt,filled] = local_apply_config(opt,configfile,usingDefaults)
%Merge a run-config sidecar into the parsed options. Only options the caller
%left at their default (i.e. listed in usingDefaults) are filled from the
%config, so explicitly passed arguments always take precedence.
%
%Second output: the names of the options this function actually took from the
%config. Callers that must distinguish "the sidecar recorded this value" from
%"nobody set it, so it is the parser default" need that list, because the value
%alone cannot tell the two apart.
filled = {};
if exist(configfile,'file') ~= 2
    error('psyrat_run:confignotfound', ...
        ['Run-config file not found: ''%s''. ' ...
        'How to fix: pass ''config'' with the path to a *_runconfig.json ' ...
        'written by a previous run.'],configfile);
end
txt = fileread(configfile);
cfg = jsondecode(txt);

% Replaying an existing native run should reproduce the point calculation
% its report used, including sidecars written before the policy was recorded.
if isfield(cfg,'estimation') && isfield(cfg.estimation,'engine_used') && ...
        strcmpi(cfg.estimation.engine_used,'fitlme')
    if isfield(cfg.estimation,'coefficient_point_estimator')
        opt.recorded_fitlme_point = validatestring(cfg.estimation.coefficient_point_estimator,...
            {'original_reml','bootstrap_mean'});
    else
        opt.recorded_fitlme_point = 'bootstrap_mean';
    end
    if isfield(cfg.estimation,'case24_observed_sem_interval')
        opt.recorded_case24_sem_interval = validatestring(cfg.estimation.case24_observed_sem_interval,...
            {'generalized_pivotal_01_96','bootstrap_percentile'});
    else
        opt.recorded_case24_sem_interval = 'bootstrap_percentile';
    end
end

% Map each psyrat_run option name to its location in the sidecar
% (section, field). Options absent from the config are left untouched.
map = {
    'idcol','columns','idheader';
    'meascol','columns','measheader';
    'eventcol','columns','eventheader';
    'groupcol','columns','groupheader';
    'timecol','columns','timeheader';
    'weightcol','columns','weightheader';
    'dim1col','columns','dim1header';
    'dim2col','columns','dim2header';
    'whichevents','columns','whichevents';
    'whichgroups','columns','whichgroups';
    'whichtimes','columns','whichtimes';
    'chains','estimation','nchains';
    'warmup','estimation','nwarmup';
    'sampling','estimation','nsampling';
    'seed','estimation','seed';
    'adapt_delta','estimation','adapt_delta';
    'max_treedepth','estimation','max_treedepth';
    'verbose','estimation','verbose';
    'withinchain','estimation','withinchain';
    'engine','estimation','engine';
    'bootstrap_reps','estimation','bootstrap_reps';
    'hmc_gradient','estimation','hmc_gradient';
    'ssubjrel','design','ssubjrel';
    'diffest','design','diffest';
    'diffrescor','design','diffrescor';
    'diffwpcov','design','diffwpcov';
    'dynrel','design','dynrel';
    'splits','design','splits';
    'ssrescor','design','ssrescor';
    'dispersion','design','dispersion';
    'gammascale','design','gammascale';
    'family','design','family';
    'dodmap','design','dodmap';
    'priors','','priors';
    'savepath','output','savepath';
    'savename','output','savename';
    };

for k = 1:size(map,1)
    optname  = map{k,1};
    section  = map{k,2};
    cfgfield = map{k,3};

    % skip anything the caller set explicitly
    if ~ismember(optname,usingDefaults)
        continue;
    end

    % locate the value in the (optionally nested) config structure
    if isempty(section)
        if ~isfield(cfg,cfgfield)
            continue;
        end
        val = cfg.(cfgfield);
    else
        if ~isfield(cfg,section) || ~isfield(cfg.(section),cfgfield)
            continue;
        end
        val = cfg.(section).(cfgfield);
    end

    % normalize empty DoD mapping back to a cell array (jsondecode yields [])
    if strcmp(optname,'dodmap') && isempty(val)
        val = {};
    end

    opt.(optname) = val;
    filled{end+1} = optname; %#ok<AGROW>
end

% Gamma analyses 15/16 only, and INTERNAL TO THE REPLAY: this is not an option of
% psyrat_run and has no entry in the map above, so it cannot be passed by a caller.
% An interactive run asks before each bounded refit, and its user may decline. The
% sidecar of such a run records the fit after which it was stopped
% (estimation.gamma_difftrt_stop_after_fit, psyrat_write_runconfig), and the content
% hashes of the table it loaded (data.table_sha256 and data.table_columns_digest).
% All three are carried along as they are. Whether the stop applies to THIS run is
% decided later, when the data are loaded (local_recorded_stop): only a run that is
% the recorded run may be stopped where that run's user stopped.
if isfield(cfg,'estimation') && isstruct(cfg.estimation) && ...
        isfield(cfg.estimation,'gamma_difftrt_stop_after_fit')
    recorded = struct('fit',[],'table_sha256','','table_columns_digest','');
    recorded.fit = cfg.estimation.gamma_difftrt_stop_after_fit;
    if isfield(cfg,'data') && isstruct(cfg.data) && isfield(cfg.data,'table_sha256') && ...
            ischar(cfg.data.table_sha256)
        recorded.table_sha256 = cfg.data.table_sha256;
    end
    %the exact hash (run-config schema 1.4.0; local_recorded_stop, condition 2)
    if isfield(cfg,'data') && isstruct(cfg.data) && isfield(cfg.data,'table_columns_digest') && ...
            ischar(cfg.data.table_columns_digest)
        recorded.table_columns_digest = cfg.data.table_columns_digest;
    end
    opt.gamma_difftrt_recorded_stop = recorded;
end

% Warn about environment differences that break bit-reproducibility of the
% replay. Done here, after the merge, so the checks see the engine preference
% the replay will actually use.
local_check_replay_environment(cfg,opt);
end

function [stopfit,why] = local_recorded_stop(opt,passed,cfgfilled,rawtable)
%Gamma analyses 15/16: decide whether the stop recorded in a replayed sidecar
%applies to this run. STOPFIT is the fit after which the wrapper must stop
%the bounded refits, or [] when no stop applies. WHY is '' when there is no
%recorded stop at all or when it applies, and otherwise the reason it does
%not, as a clause for one console line.
%
%The recorded stop says: the user of THAT run declined the refit offered
%after fit n. Applied to any other run it would withhold a refit the policy
%allows, leave a result unqualified that could have qualified, and record a
%reason ('stopped_as_recorded') that is false, because nobody stopped this
%run. So it is applied only when BOTH hold:
%  (1) THE SETTINGS ARE THE RECORDED ONES. The caller passed no option that
%      can change what is fitted. PASSED lists the options the caller
%      passed, that is, did not leave at their default (the parser's
%      options minus its UsingDefaults), whatever value was given: a caller
%      who passes the recorded
%      seed again has still taken the seed out of the sidecar's hands, and
%      the rule stays one that can be read off the call. The options that
%      do not change a fit and may be passed are listed below. Every other
%      option of this function counts, whether the sidecar maps it or not
%      (the legacy alias 'sserrvar' has no entry in the map and still
%      changes the design). The three options that fix the draws (warmup,
%      sampling, seed) must also have been filled from the sidecar.
%  (2) THE DATA ARE THE RECORDED DATA. The content hash of the table this run
%      loaded equals the sidecar's data.table_sha256. Both are
%      psyrat_hash_struct of the raw table (here RAWTABLE; in
%      psyrat_write_runconfig, psyrat_data.raw.data, which is the same
%      table). A sidecar without that hash, or a table that cannot be
%      hashed, does not satisfy the condition: an unknown is not a match.
%      psyrat_hash_struct hashes the JSON text of the table cast to uint8.
%      That text does not tell every pair of different tables apart: the
%      cast maps every character above 255 to 255 (second review of 999267d,
%      finding 2), and JSON writes NaN and Inf alike and numbers as rounded
%      decimal text. The EXACT hash data.table_columns_digest (run-config
%      schema 1.4.0) must therefore be present and equal too. It is
%      psyrat_canonical_digest of the variable names and of each column's
%      value (local_table_columns_digest): bit patterns for numbers, code
%      units for text, the class and size of every column. Table properties
%      other than the variable names (descriptions, units, row names) are
%      left out on purpose, because they carry no data and can differ between
%      two loaders of one file. A column of a class that
%      psyrat_canonical_digest refuses (a datetime, for example) gives no
%      digest, and then no stop is applied. A sidecar written before 1.4.0
%      has only the first hash and applies no stop.
stopfit = [];
why = '';
if ~isfield(opt,'gamma_difftrt_recorded_stop') || ~isstruct(opt.gamma_difftrt_recorded_stop)
    return   %not a replay, or the sidecar records no stop by a user
end
recorded = opt.gamma_difftrt_recorded_stop;
n = recorded.fit;
if ~(isnumeric(n) && isscalar(n) && isreal(n) && isfinite(n) && n >= 1 && n == round(n))
    why = 'the recorded fit number is not a positive whole number';
    return
end
%(1) the settings
harmless = {'file','data','config','savepath','savename','verbose','interactive'};
passed = setdiff(reshape(passed,1,[]),harmless);
if ~isempty(passed)
    why = sprintf(['this call passes %s, so it is not the recorded run (a recorded stop ' ...
        'is applied only when no option that can change the fit is passed)'], ...
        strjoin(passed,', '));
    return
end
missing = setdiff({'warmup','sampling','seed'},cfgfilled);
if ~isempty(missing)
    why = sprintf('the run-config does not hold %s',strjoin(missing,', '));
    return
end
%(2) the data
if isempty(recorded.table_sha256)
    why = 'the run-config records no content hash of its data';
    return
end
try
    loaded = psyrat_hash_struct(rawtable);
catch
    loaded = '';
end
if ~ischar(loaded) || ~strcmp(loaded,recorded.table_sha256)
    why = ['the data of this run are not the recorded data (the content hash of the ' ...
        'loaded table differs from the recorded one)'];
    return
end
%(2b) the exact hash (header, condition 2). Computed exactly as
%psyrat_write_runconfig computes it (its local_gamma_difftrt_table_digest);
%the two must stay identical.
if ~isfield(recorded,'table_columns_digest') || isempty(recorded.table_columns_digest)
    why = ['the run-config records no exact content hash of its data (it was ' ...
        'written before run-config schema 1.4.0, or its table could not be hashed)'];
    return
end
loaded = local_table_columns_digest(rawtable);
if isempty(loaded) || ~strcmp(loaded,recorded.table_columns_digest)
    why = ['the data of this run are not the recorded data (the exact content ' ...
        'hash of the loaded table differs from the recorded one, or the loaded ' ...
        'table could not be hashed)'];
    return
end
stopfit = double(n);
end

function hex = local_table_columns_digest(T)
%The exact content hash of a data table for local_recorded_stop, condition 2:
%psyrat_canonical_digest of a struct that holds the variable names, in their
%order, and each column's value. Numbers enter by their bit patterns and text
%by its code units, so two tables hash alike only when they have the same
%variables in the same order and every column is equal in class, size and
%value (NaN equal to NaN). Table properties other than the variable names
%are not hashed. '' when T is not a table or a column has a class that
%psyrat_canonical_digest refuses; '' never matches a recorded digest. Never
%throws. psyrat_write_runconfig holds the same computation for the sidecar.
hex = '';
try
    if ~istable(T)
        return
    end
    names = T.Properties.VariableNames;
    cols = cell(1,numel(names));
    for k = 1:numel(names)
        cols{k} = T.(names{k});
    end
    hex = psyrat_canonical_digest(struct('variables',{names},'columns',{cols}));
catch
    hex = '';
end
end

function local_check_replay_environment(cfg,opt)
%Compare the machine replaying a run-config against the machine that wrote it.
%
%Both checks warn rather than error. Replaying a recorded configuration on a
%different machine is a legitimate thing to do (often the caller only wants the
%settings), so report the differences and proceed. The replay warnings
%cover two changes that can affect a result at the same seed. Matching
%the recorded configuration alone cannot establish that the estimates
%agree.
%
% 1. CmdStan version. The sidecar records the version DETECTED when the run was
%    written. NUTS draws are not guaranteed identical across CmdStan versions
%    at a fixed seed, so a version change can move every estimate slightly.
% 2. Engine actually used. The replay restores the engine PREFERENCE
%    (cfg.estimation.engine), never the engine that produced the recorded run
%    (cfg.estimation.engine_used). Under the default 'auto' preference the two
%    differ whenever the original run fell back off CmdStan, and the cascade is
%    re-derived from THIS machine's installed engines -- so an auto replay can
%    quietly switch between the Bayesian CmdStan fit and an approximate native
%    one.

%--- 1. CmdStan version --------------------------------------------------
recorded = '';
if isfield(cfg,'cmdstan_version') && ~isempty(cfg.cmdstan_version) && ...
        (ischar(cfg.cmdstan_version) || isstring(cfg.cmdstan_version))
    recorded = char(cfg.cmdstan_version);
end
%The sidecar holds the version found on the machine also when one of the two
%native engines ran, and then CmdStan had no part in the result (G240).
native = isfield(cfg,'estimation') && isstruct(cfg.estimation) && ...
    isfield(cfg.estimation,'engine_used') && ...
    any(strcmpi(char(cfg.estimation.engine_used),{'fitlme','hmc'}));
if ~isempty(recorded) && ~native
    %detection fails open ('' = no readable CmdStan here); never let a probe of
    %the local install stop a replay from starting.
    try
        detected = char(psyrat_detect_cmdstan_version());
    catch
        detected = '';
    end
    if isempty(detected)
        warning('psyrat_run:cmdstanVersionMismatch', ...
            ['The recorded run used CmdStan %s, but no CmdStan version could ' ...
            'be detected on this machine. Estimates from this replay are not ' ...
            'guaranteed to match the recorded ones, even at the same seed. ' ...
            'How to fix: install CmdStan %s to reproduce the recorded draws, ' ...
            'or treat this run as a new analysis rather than a replication.'], ...
            recorded,recorded);
    elseif ~strcmp(detected,recorded)
        warning('psyrat_run:cmdstanVersionMismatch', ...
            ['The recorded run used CmdStan %s; this machine has CmdStan %s. ' ...
            'CmdStan draws are not guaranteed to be identical across versions ' ...
            'at the same seed, so this replay may not reproduce the recorded ' ...
            'estimates exactly. How to fix: install CmdStan %s to reproduce ' ...
            'the recorded draws, or report the version actually used.'], ...
            recorded,detected,recorded);
    end
end

%--- 2. Engine actually used ---------------------------------------------
if ~isfield(cfg,'estimation') || ~isstruct(cfg.estimation) || ...
        ~isfield(cfg.estimation,'engine_used') || isempty(cfg.estimation.engine_used)
    return;
end
used = lower(strtrim(char(cfg.estimation.engine_used)));
switch used
    case 'cmdstan'
        usedcode = 1;
    case 'fitlme'
        usedcode = 2;
    case 'hmc'
        usedcode = 3;
    otherwise
        return;  %unrecognized name: say nothing rather than guess
end

%the engine preference this replay will run under ([] = psyrat_defaults, auto)
try
    if isempty(opt.engine)
        req = 0;
    else
        req = local_normalize_engine(opt.engine);
    end
catch
    return;  %an invalid engine value is reported by the normalizer later
end

if req == 0
    %auto: CmdStan when present, so anything else means the recorded run fell back
    if usedcode ~= 1
        warning('psyrat_run:engineUsedNotRestored', ...
            ['The recorded run was produced by the ''%s'' engine, but the ' ...
            'run-config restores the engine PREFERENCE (auto), not the engine ' ...
            'that ran. This replay re-derives the cascade from the engines ' ...
            'installed here, so it may use a different one. How to fix: pass ' ...
            '''engine'',''%s'' to force the recorded engine.'],used,used);
    end
elseif usedcode ~= req
    warning('psyrat_run:engineUsedNotRestored', ...
        ['The recorded run was produced by the ''%s'' engine, but this replay ' ...
        'is forced to engine %d. Results will not match the recorded ones. ' ...
        'How to fix: pass ''engine'',''%s'' to force the recorded engine, or ' ...
        'accept the difference deliberately.'],used,req,used);
end
end

function local_check_integer(v,name,minval,howtofix)
%Shared bound check for the integer estimation settings, so chains/warmup/
%sampling/seed all report the same shape of message.
ok = isnumeric(v) && isscalar(v) && isreal(v) && isfinite(v) && ...
    mod(v,1) == 0 && v >= minval;
if ok
    return;
end
if isnumeric(v) && isscalar(v)
    shown = num2str(v);
else
    shown = ['a ' class(v)];
end
error(['psyrat_run:' name], ...
    ['Invalid ''%s'' value (%s). It must be an integer of %g or higher. ' ...
    'How to fix: %s.'],name,shown,minval,howtofix);
end

function [diffrescor,diffwpcov] = local_reconcile_rescor(opt,usingDefaults,cfgfilled)
%Resolve the two names for ONE setting: whether the within-person residual
%covariance between co-occurring difference-score events is estimated.
%
%'diffrescor' and 'diffwpcov' are not two independent knobs. The GUI shows a
%single control ("Estimate residual covariance for co-occurring events") and
%writes both fields from it, and psyrat_computevarcomp's error messages name
%them together as "''diffrescor''=2 / ''diffwpcov''=2".
%
%That engine reconciliation is NOT symmetric, which is why the resolution below
%happens here rather than being left to it: psyrat_computevarcomp resolves a
%LONE diffrescor=2 by promoting diffwpcov to 2, but when BOTH names are supplied
%and disagree it follows diffwpcov and clamps diffrescor with no warning. The
%same precedence is stated at psyrat_startproc's ssrescor gate. Reconciling here
%means the engine never sees a disagreeing pair from this entry point.
%
%The reason this resolver exists: psyrat_computevarcompwarp re-derives
%diffrescor FROM diffwpcov, and psyrat_run always writes proc.diffwpcov. So
%before this, psyrat_run(...,'diffrescor',2) without 'diffwpcov',2 was reset to
%1 on the way to the engine and the run fit the UNCORRELATED-residual model
%with no runtime signal -- every difference-score coefficient, SEM and
%cut-score computed under the wrong residual covariance structure. Writing both
%fields consistently here makes that clamp a no-op.
%
%Precedence follows the documented run-config rule: an explicit argument beats
%a value restored from a sidecar. Two explicit arguments that disagree are an
%error, not a coin flip.

rescor = opt.diffrescor;
wpcov  = opt.diffwpcov;
local_check_onoff('diffrescor',rescor);
local_check_onoff('diffwpcov',wpcov);

%where each value came from: an explicit argument, a run-config sidecar, or
%neither (the parser default). The value alone cannot say.
argRescor = ~ismember('diffrescor',usingDefaults);
argWpcov  = ~ismember('diffwpcov',usingDefaults);
setRescor = argRescor || ismember('diffrescor',cfgfilled);
setWpcov  = argWpcov  || ismember('diffwpcov',cfgfilled);

if setRescor && setWpcov && rescor ~= wpcov
    if argRescor && argWpcov
        error('psyrat_run:diffrescorConflict', ...
            ['Contradictory residual-covariance settings: ''diffrescor'',%d ' ...
            'and ''diffwpcov'',%d. These are one setting under two names ' ...
            '(1 = residual covariance fixed to 0, 2 = estimated), and the two ' ...
            'values fit structurally different models, so PsyRAT will not ' ...
            'pick one for you. How to fix: pass only ''diffrescor'',%d (the ' ...
            'other name follows automatically), or set both to the same ' ...
            'value.'],rescor,wpcov,rescor);
    elseif argRescor
        warning('psyrat_run:diffrescorConfigOverride', ...
            ['The run-config recorded diffwpcov=%d, but ''diffrescor'',%d was ' ...
            'passed explicitly. These are one setting under two names, so the ' ...
            'explicit argument wins and diffwpcov is set to %d.'], ...
            wpcov,rescor,rescor);
        wpcov = rescor;
    elseif argWpcov
        warning('psyrat_run:diffrescorConfigOverride', ...
            ['The run-config recorded diffrescor=%d, but ''diffwpcov'',%d was ' ...
            'passed explicitly. These are one setting under two names, so the ' ...
            'explicit argument wins and diffrescor is set to %d.'], ...
            rescor,wpcov,wpcov);
        rescor = wpcov;
    else
        %both came from the sidecar and they disagree: the recorded
        %configuration is internally inconsistent (a hand-edited or corrupted
        %file), so which model was fit cannot be recovered from it.
        error('psyrat_run:diffrescorConfigConflict', ...
            ['The run-config records contradictory residual-covariance ' ...
            'settings (diffrescor=%d, diffwpcov=%d). These are one setting ' ...
            'under two names, so a sidecar written by PsyRAT always records ' ...
            'them equal; this one cannot say which model was fit. How to fix: ' ...
            'correct the sidecar, or pass ''diffrescor'' (or ''diffwpcov'') ' ...
            'explicitly to override it.'],rescor,wpcov);
    end
elseif setRescor && ~setWpcov
    wpcov = rescor;      %the fix: a lone diffrescor now reaches estimation
elseif setWpcov && ~setRescor
    rescor = wpcov;
end

diffrescor = rescor;
diffwpcov  = wpcov;
end

function ssubjrel = local_reconcile_ssubjrel(opt,usingDefaults,cfgfilled)
%Resolve the two names for ONE setting: subject-level reliability, 'ssubjrel'
%and its legacy alias 'sserrvar'. The two values fit different models (2
%estimates single-subject error variances, 1 does not), so a wrong value is a
%different analysis, not a tuning difference.
%
%The reason this resolver exists: the run-config sidecar records only the
%canonical name (psyrat_write_runconfig writes design.ssubjrel), and
%local_apply_config has no 'sserrvar' row. So on a 'config' replay an explicit
%'sserrvar' did not stop the recorded ssubjrel from being filled in, and a
%resolution that preferred 'ssubjrel' by NAME then dropped the explicit alias
%with no message: the replay fit the model the sidecar recorded, not the one the
%caller asked for (G130).
%
%Precedence therefore follows provenance, as in local_reconcile_rescor: an
%explicit argument beats a value restored from a sidecar, and two explicit
%arguments that disagree are an error, not a coin flip. The sidecar never
%supplies 'sserrvar', so there is no both-from-the-sidecar case here.
%psyrat_canonicalize_proc keeps its own rule for proc structs (the canonical
%name wins); psyrat_run writes both fields equal, so that rule has nothing to
%resolve for a run started here.

%where each value came from: an explicit argument, a run-config sidecar, or
%neither (the parser default, []). The value alone cannot say.
argSubj  = ~ismember('ssubjrel',usingDefaults);
argSserr = ~ismember('sserrvar',usingDefaults);
cfgSubj  = ismember('ssubjrel',cfgfilled);

if argSubj && argSserr
    if ~isequal(opt.ssubjrel,opt.sserrvar)
        error('psyrat_run:ssubjrelConflict', ...
            ['Contradictory subject-level reliability settings: ''ssubjrel'',%g ' ...
            'and ''sserrvar'',%g. These are one setting under two names ' ...
            '(1 = off, 2 = on), and the two values fit different models, so ' ...
            'PsyRAT will not pick one for you. How to fix: pass only ' ...
            '''ssubjrel'',%g (''sserrvar'' is its legacy name), or set both to ' ...
            'the same value.'],opt.ssubjrel,opt.sserrvar,opt.ssubjrel);
    end
    ssubjrel = opt.ssubjrel;
elseif argSubj
    ssubjrel = opt.ssubjrel;
elseif argSserr
    %warn only when the sidecar actually restored a value that differs (a
    %hand-edited "ssubjrel": null is filled in as [], which overrides nothing)
    if cfgSubj && ~isempty(opt.ssubjrel) && ~isequal(opt.ssubjrel,opt.sserrvar)
        warning('psyrat_run:ssubjrelConfigOverride', ...
            ['The run-config recorded ssubjrel=%g, but ''sserrvar'',%g was ' ...
            'passed explicitly. ''sserrvar'' is the legacy name for the same ' ...
            'setting, so the explicit argument wins and ssubjrel is set to %g.'], ...
            opt.ssubjrel,opt.sserrvar,opt.sserrvar);
    end
    ssubjrel = opt.sserrvar;
elseif ~isempty(opt.ssubjrel)
    ssubjrel = opt.ssubjrel;     %restored from the sidecar
else
    ssubjrel = 1;                %the default: off
end
end

function opt = local_reconcile_dynrel(opt,usingDefaults,cfgfilled)
%Honor an explicit static request, 'dynrel',1, against the dimension columns.
%
%A Dimension-1 column switches dynamic reliability on (the coupling at the call
%site), and a 'config' replay restores dim1col and dim2col from the sidecar like
%every other option. So an explicit 'dynrel',1 on a replay of a dynamic run lost
%to the restored dim1col, and the replay fit the dynamic model with no message
%(G131). Owner ruling, 2026-10-11:
% - 'dynrel',1 passed together with an explicit non-empty dim1col or dim2col is
%   a contradiction. It stops the call, plain or replayed, before estimation.
% - Otherwise each non-empty dimension column restored from the sidecar is
%   cleared, with ONE warning naming them all, so the loader, the engine, the
%   saved result and the new sidecar all see a static run.
%Nothing here applies without an explicit 'dynrel',1: a restored dynrel, an
%explicit 'dynrel',2, and an explicit dim1col with dynrel left to the default
%or the sidecar all keep the coupling. Explicit (including an explicit '') and
%restored are told apart by usingDefaults and cfgfilled, as in the other
%resolvers; the value alone cannot say. No range check on dynrel is added here.

if ismember('dynrel',usingDefaults) || ~isequal(opt.dynrel,1)
    return;     %no explicit static request
end

names = {'dim1col','dim2col'};
conflict = {};      %explicit non-empty columns
discarded = {};     %non-empty columns restored from the sidecar
for k = 1:numel(names)
    col = char(opt.(names{k}));
    if isempty(col)
        continue;
    end
    if ~ismember(names{k},usingDefaults)
        conflict{end+1} = sprintf('''%s'',''%s''',names{k},col); %#ok<AGROW>
    elseif ismember(names{k},cfgfilled)
        discarded{end+1} = sprintf('%s ''%s''',names{k},col); %#ok<AGROW>
    end
end

if ~isempty(conflict)
    error('psyrat_run:dynrelConflict', ...
        ['Contradictory dynamic-reliability settings: ''dynrel'',1 (off) was ' ...
        'passed together with %s. A dimension column switches dynamic ' ...
        'reliability on, so the two select different models, and PsyRAT will ' ...
        'not pick one for you. How to fix: drop ''dynrel'',1 to fit the ' ...
        'dynamic model, or drop the dimension column to fit the static one.'], ...
        strjoin(conflict,' and '));
end

if ~isempty(discarded)
    warning('psyrat_run:dynrelConfigOverride', ...
        ['''dynrel'',1 was passed explicitly, so the dimension column(s) ' ...
        'restored from the run-config are not used: %s. This run fits the ' ...
        'static (non-dynamic) model, and its saved result and run-config ' ...
        'record a static run.'],strjoin(discarded,', '));
    for k = 1:numel(names)
        if ismember(names{k},usingDefaults) && ismember(names{k},cfgfilled)
            opt.(names{k}) = '';
        end
    end
end
end

function opt = local_reconcile_splits(opt,usingDefaults,cfgfilled)
%Refuse a weight column ('weightcol') when 'splits' is 1 (single-trial).
%
%A weight column holds the number of items (trials) averaged into each split
%mean, so naming one says the rows are split means. 'splits' is what tells the
%engine so: 2 = Parallel (equal items per split), 3 = Nonparallel (unequal
%items per split, the weighted observed-design model). Before this resolver,
%naming 'weightcol' while 'splits' stayed at its default of 1 stored the header
%and nothing else: the engine fit a single-trial model to split means, the
%preflight splits checks never ran (they run only when splits is 2 or 3), and
%the result was labeled in trials (G137). Owner ruling, option (a), REFUSE:
% - A non-empty weight column with 'splits' at 1 stops the call before
%   estimation, whether 'splits' is the default, passed explicitly as 1, or
%   restored as 1 from a run-config sidecar. The weight column is NOT read as a
%   declaration of Parallel (the GUI's coupling): which splits model applies is
%   the caller's declaration, and inferring it would change what existing
%   scripts fit.
% - The one exception follows the G131 resolver (local_reconcile_dynrel): on a
%   'config' replay, a weight column RESTORED from the sidecar together with an
%   EXPLICIT 'splits',1 is dropped, with ONE warning naming it, so the loader,
%   the engine, the saved result and the new sidecar all see a single-trial
%   run. An explicit weight column with an explicit 'splits',1 is a
%   contradiction and is refused.
%A sidecar that records a weight column with splits = 1 comes from a scripted
%run made before this resolver, a direct call of the wrapper, or a hand edit
%(psyrat_startproc sets splits to 2 or 3 whenever it records a weight column),
%so replaying one is refused rather than repeating that fit. Explicit and restored are told apart by usingDefaults and
%cfgfilled, as in the other resolvers; the value alone cannot say. Other
%'splits' values are left to the existing checks; no range check is added here.

col = char(opt.weightcol);
%An EMPTY splits counts as 1 here: the wrapper reads an empty setting as 1
%(single-trial), and a hand-edited sidecar can restore one ("splits": null).
if isempty(col) || ~(isempty(opt.splits) || isequal(opt.splits,1))
    return;     %no weight column, or a splits declaration (2 or 3) was made
end

argSplits = ~ismember('splits',usingDefaults);
argWeight = ~ismember('weightcol',usingDefaults);

if argSplits && ~argWeight && ismember('weightcol',cfgfilled)
    %explicit 'splits',1 on a replay that restored a weight column: drop it
    warning('psyrat_run:weightcolConfigOverride', ...
        ['''splits'',1 was passed explicitly, so the weight column restored ' ...
        'from the run-config is not used: weightcol ''%s''. This run fits the ' ...
        'single-trial model, and its saved result and run-config record a ' ...
        'single-trial run.'],col);
    opt.weightcol = '';
    return;
end

%where the splits value of 1 came from, for the message
if argSplits
    src = 'passed explicitly';
elseif ismember('splits',cfgfilled)
    src = 'restored from the run-config';
else
    src = 'the default';
end
error('psyrat_run:weightcolWithoutSplits', ...
    ['A weight column was supplied (''weightcol'',''%s''), but ''splits'' is 1 ' ...
    '(%s), which fits a single-trial model. A weight column holds the number ' ...
    'of items averaged into each split mean, and PsyRAT will not guess which ' ...
    'splits model applies. How to fix: pass ''splits'',2 (Parallel: equal ' ...
    'items per split) or ''splits'',3 (Nonparallel: unequal items per split) ' ...
    'together with ''weightcol'', or drop ''weightcol'' to analyze single-trial ' ...
    'scores. On a ''config'' replay, passing ''splits'',1 alone drops a weight ' ...
    'column restored from the run-config.'],col,src);
end

function opt = local_reconcile_which(opt,usingDefaults,cfgfilled)
%A list of groups, events or occasions needs the column it refers to (G206).
%
%psyrat_loadfile applies a list only when its column is named. A list without
%a column was therefore ignored: every row was analyzed, while the run-config
%recorded the list. Owner ruling, 2026-12-24:
% - Such a call stops, also when the list and the empty column both come from
%   the run-config of an earlier run of this kind. Repeating that file would
%   give the numbers of all rows under the name of the subset.
% - A replay whose caller empties the column, which is how to pool a facet,
%   drops the restored list with one warning.
pairs = {'whichgroups','groupcol'; 'whichevents','eventcol'; 'whichtimes','timecol'};
for k = 1:size(pairs,1)
    list = pairs{k,1};
    col = pairs{k,2};
    if isempty(opt.(list)) || ~isempty(char(opt.(col)))
        continue;
    end
    if ismember(list,cfgfilled) && ~ismember(col,usingDefaults)
        warning('psyrat_run:whichConfigOverride', ...
            ['''%s'' was passed as empty, so the list that the run-config holds ' ...
            'for it (''%s'') is not used.'],col,list);
        opt.(list) = {};
    else
        error('psyrat_run:whichWithoutColumn', ...
            ['''%s'' selects what to analyze, but ''%s'' does not name the column. ' ...
            'How to fix: pass ''%s'' with the name of the column, or pass ''%s'',{} ' ...
            'to analyze all rows. (Earlier versions ignored such a list and ' ...
            'analyzed all rows, also in the run that wrote this run-config, if ' ...
            'you are repeating one.)'],list,col,col,list);
    end
end
end

function priors = local_check_priors(priors,restored)
%Refuse prior settings that PsyRAT does not know (G209).
%
%The engine lays the given settings over the defaults by name, so a misspelled
%name changed nothing, while the exported tables and the run-config said that
%the priors were custom. A name that the caller typed stops the call. One that
%was restored from a run-config is removed with a warning, because the run that
%wrote the file ignored it as well.
if ~isstruct(priors) || ~isscalar(priors)
    error('psyrat_run:priors', ...
        ['''priors'' must be a structure with one structure for each family of ' ...
        'settings, for example struct(''single'',struct(''sig_u'',20)). See ' ...
        'documentation/priors_and_sensitivity.md for the names.']);
end
known = psyrat_default_priors();
%read by psyrat_gamma_difftrt_prefit in development runs; it has no default
known.gamma.dynamic_trt_fixed_centers = [];

unknown = {}; unread = {};
families = fieldnames(priors);
for k = 1:numel(families)
    fam = families{k};
    if isfield(known,fam) && ~isstruct(priors.(fam))
        if ~restored
            error('psyrat_run:priors', ...
                ['priors.%s must be a structure with one field for each setting. See ' ...
                'documentation/priors_and_sensitivity.md for the names.'],fam);
        end
        unread{end+1} = fam; %#ok<AGROW>
        priors = rmfield(priors,fam);
        continue;
    elseif ~isfield(known,fam)
        unknown{end+1} = fam; %#ok<AGROW>
        priors = rmfield(priors,fam);
        continue;
    end
    names = setdiff(fieldnames(priors.(fam)),fieldnames(known.(fam)));
    unknown = [unknown,strcat([fam '.'],names(:)')]; %#ok<AGROW>
    priors.(fam) = rmfield(priors.(fam),names);
end
if ~isempty(unread)
    warning('psyrat_run:unreadPriorDropped', ...
        ['The run-config holds a family of prior settings that PsyRAT cannot read: ' ...
        '%s. It is not a structure. The defaults are used.'],strjoin(unread,', '));
end
if isempty(unknown)
    return;
end
if ~restored
    error('psyrat_run:unknownPrior', ...
        ['PsyRAT has no prior setting with this name: %s. How to fix: check the ' ...
        'spelling against documentation/priors_and_sensitivity.md. A setting is ' ...
        'named by its family and its own name, for example ' ...
        'priors.single.sig_u.'],strjoin(unknown,', '));
end
warning('psyrat_run:unknownPriorDropped', ...
    ['The run-config holds a prior setting that PsyRAT does not know: %s. It ' ...
    'is not used, as in the run that wrote the file.'],strjoin(unknown,', '));
end

function ssrescor = local_check_ssrescor(ssrescor,proc,restored)
%'ssrescor',2 needs four other settings (G210).
%
%A residual correlation for each participant exists only for dynamic difference
%scores with participant-level errors and residual covariance. The wrapper sets
%the 2 to 1 without a message when one of these is missing. That is right for the
%setup screen, whose control keeps its value while it is switched off, but a
%script got another model than the one it named. A 2 that the caller typed now
%stops the call. A restored 2 only warns: it can be such a leftover.
if ~isequal(ssrescor,2)
    return;
end
needs = {'''dim1col''',proc.dynrel; '''diffest'',2',proc.diffest; ...
    '''ssubjrel'',2',proc.ssubjrel; '''diffrescor'',2',proc.diffwpcov};
missing = needs(~cellfun(@(v) isequal(v,2),needs(:,2)),1);
if isempty(missing)
    return;
end
missing = strjoin(missing',', ');
if ~restored
    error('psyrat_run:ssrescorIncomplete', ...
        ['''ssrescor'',2 estimates a residual correlation for each participant, ' ...
        'and that model also needs %s. How to fix: add what is missing, or leave ' ...
        'out ''ssrescor''.'],missing);
end
warning('psyrat_run:ssrescorConfigOverride', ...
    ['The run-config asks for a residual correlation for each participant ' ...
    '(''ssrescor'',2), which needs %s. It is set to 1 in this run.'],missing);
ssrescor = 1;
end

function local_check_onoff(name,v)
%Both names of the residual-covariance setting are 1 (off) or 2 (on); reject
%anything else here so a typo cannot fall through to the engine as a silent 1.
if ~(isnumeric(v) && isscalar(v) && any(v == [1 2]))
    if isnumeric(v) && isscalar(v)
        shown = num2str(v);
    else
        shown = ['a ' class(v)];
    end
    error(['psyrat_run:' name], ...
        ['Invalid ''%s'' value (%s). It must be 1 (residual covariance fixed ' ...
        'to 0) or 2 (residual covariance estimated). How to fix: pass ' ...
        '''%s'',1 or ''%s'',2, or omit it for the default (1).'], ...
        name,shown,name,name);
end
end
