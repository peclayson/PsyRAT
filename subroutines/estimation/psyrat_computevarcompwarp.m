function psyrat_data = psyrat_computevarcompwarp(varargin)
%Function to parse inputs from the toolbox into psyrat_computevarcomp
%
%psyrat_data = psyrat_computevarcompwarp('psyrat_prefs',psyrat_prefs,'psyrat_data',psyrat_data)
%
%
%Input (both required, passed as name/value pairs)
% psyrat_prefs - toolbox preferences (see psyrat_defaults). This function
%  reads psyrat_prefs.proc:
%   nchains, nwarmup, nsampling - chains and iterations per chain (a legacy
%    niter alone is split into warmup and sampling); verbose; traceplots
%    (2 = offer trace plots after an interactive run)
%   ssubjrel (legacy name sserrvar), diffest, diffrescor and diffwpcov (one
%    setting under two names; see psyrat_canonicalize_proc), withinchain,
%    dynrel, splits, ssrescor, family - the design
%   seed (default 12345), adapt_delta, max_treedepth, engine,
%    bootstrap_reps, hmc_gradient - estimation settings
%   dispersion, gammascale, priors - forwarded only when set (priors only
%    when they differ from psyrat_default_priors)
%   dodset, dodmap, dodmapcol, inp.event - the ERP_1..ERP_4 mapping, read
%    only when diffest = 3
% psyrat_data - toolbox data. This function reads psyrat_data.proc:
%   data - the long-format table (loaded with psyrat_loadfile when absent)
%   savepath, savename - an existing folder and a file name, neither with
%    whitespace (CmdStan does not accept it)
%   measheader - the measurement name, used in messages
%   interactive - false for a headless run (default true)
%   batchmode - true to raise an error instead of saving a result that failed
%    the convergence check (default false)
%
%Output
% psyrat_data - the input with the engine result, including the convergence
%  check from psyrat_checkconv, in psyrat_data.rel.
%
%Files
% A temporary folder (psyrat_stan_<name>) is created inside savepath and is the
%  current folder during estimation. After estimation, and before the result is
%  saved or the batch-mode error below is raised, the folder is removed (a failed
%  removal is printed and does not stop the run; an error raised inside
%  estimation leaves the folder in place).
% The files CmdStan reads and writes go into a second folder of that name, inside
%  PsyRAT_CmdStan on the Desktop, so that two runs at the same time never share a
%  file (G168). It is deleted after the save and kept when the run is not saved;
%  set the environment variable PSYRAT_KEEP_CMDSTAN_FILES to 1 to keep it always.
%  Without a Desktop folder these files go into the temporary folder above.
%  Gamma 21 makes its own folders and keeps them.
% The result is saved as fullfile(savepath,savename), holding the variable
%  psyrat_data. Gamma 21 reserves the output stem for the duration of the run,
%  including the sidecar write, so simultaneous runs need distinct stems.
% A run-configuration sidecar, <savename without extension>_runconfig.json,
%  is written next to it by psyrat_write_runconfig. A failure to write the
%  sidecar is printed and does not discard the saved result.
%
%Convergence check and reruns
% After each fit psyrat_checkconv judges R-hat and the effective sample size.
%  On a failure an interactive run asks whether to rerun; a headless run
%  (interactive = false) reruns automatically up to 4 times. Each rerun
%  doubles the warmup and sampling iterations (500 each when the doubled
%  total is below 1000).
% Gamma analyses 15 and 16 follow their own rule instead (psyrat_gamma_difftrt_prefit,
%  psyrat_gamma_difftrt_postfit, psyrat_gamma_difftrt_finalize): a shipped setting of
%  1,000 warmup and 2,000 sampling iterations unless the counts were chosen, a precision
%  gate after every fit, at most two doublings with the same seed, no rerun after a
%  divergence, a saturated tree depth, a low E-BFMI or an unavailable diagnostic, and a
%  stored qualification record. An interactive run is asked before every rerun.
% Gamma analysis 21 is never refitted here (psyrat_gamma_ssrho_norerun): its estimator has
%  one numerical retry of its own, applied by the engine. Whether it has a result is decided
%  by its stored stage record. A complete result is saved even when the check above failed,
%  with that verdict stored; failed stages raise the batch-mode error below with the stage
%  rule's reason, or are saved as a record without participant G or D.
% If the check still fails:
%  - with batchmode true, the error 'psyrat:modelDidNotConverge' is raised and
%    nothing is saved. Its message names the measurement and lists the
%    entries that failed the check with their R-hat and ESS (at most 10 are
%    shown; entries without a value, such as 'diagnostics_unavailable', are
%    printed without a number). It ends with the advice to increase the
%    warmup and sampling iterations only when at least one failing entry, in
%    the full list, is a parameter with a finite R-hat or ESS in some fit's
%    table; otherwise (only entries without a finite value, only the named
%    placeholder rows such as 'convergence_unavailable', or the fitlme
%    engine) it says that more iterations will not change this result and
%    that the data and model specification should be checked. The rule is
%    deliberately narrow: some marker rows that keep a field or parameter
%    name (a native-engine 'returned.*' row, a row the text parser could
%    not read) still bring the iterations advice, as before.
%  - otherwise the non-converged result is saved with a printed notice.
%  - Gamma analyses 15/16: a replay that stopped where the user of the run it
%    replays stopped (decision reason 'stopped_as_recorded') is saved, also with
%    batchmode true, because that run was saved at the same fit. Its stored
%    qualification record marks it unqualified.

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

[psyrat_prefs, psyrat_data] = psyrat_findprefsdata(varargin);

%In case psyrat_computevarcompwarp was executed using the CLI, check to make sure
%the data are set up.

%check for psyrat_prefs
if isempty(psyrat_prefs)
    error('psyrat_prefs:notfound',...
        ['Input ''psyrat_prefs'' was not provided. ' ...
        'How to fix: call psyrat_computevarcompwarp with both ',...
        '''psyrat_prefs'' and ''psyrat_data'' arguments.']);
end

%check for psyrat_data
if isempty(psyrat_data)
    error('psyrat_data:notfound',...
        ['Input ''psyrat_data'' was not provided. ' ...
        'How to fix: call psyrat_computevarcompwarp with both ',...
        '''psyrat_prefs'' and ''psyrat_data'' arguments.']);
end
  
%check that data are loaded
if ~isfield(psyrat_data.proc,'data')
    %if the data have not been loaded where they are expected, try loading
    %the file specified in psyrat_data
    try
        psyrat_data.proc.data = psyrat_loadfile('psyrat_prefs',psyrat_prefs,...
        'psyrat_data',psyrat_data);
    catch
        error('psyrat_data:datanotfound',...
            ['Loaded dataset was not found in psyrat_data.proc.data and ',...
            'automatic load failed. How to fix: ensure input file metadata ',...
            'are set correctly, then run psyrat_loadfile or restart from ',...
            'psyrat_startproc.']);
    end
end

%reconcile the two alias pairs (diffrescor/diffwpcov and ssubjrel/sserrvar)
%in the shared canonicalizer; the policy tables and rationale live there (the
%two inline blocks that used to sit here were extracted verbatim, end states
%pinned by TestCanonicalizeProc's golden table against the pre-change code).
%This call site keeps the warp's historical warn-on-conflict behavior as the
%backstop for callers that build psyrat_prefs by hand: psyrat_run reconciles
%before calling here and the GUI writes both names of each pair from one
%control, so both entry points arrive consistent and this is a no-op for them.
psyrat_prefs.proc = psyrat_canonicalize_proc(psyrat_prefs.proc);
psyrat_prefs.proc = psyrat_sync_samplingprefs(psyrat_prefs.proc);

%check if there is a name of the dataset to be saved
if ~isfield(psyrat_data.proc,'savename')
    error('psyrat_data:savename',...
        strcat('Output filename is missing.\n\n',...
        'Set psyrat_data.proc.savename to a non-empty filename, such as',...
        ' ''study.psyrat'', then rerun.'));
else
    %ensure something is in savename
    if isempty(psyrat_data.proc.savename)
        error('psyrat_data:savename',...
            strcat('Output filename is missing.\n\n',...
            'Set psyrat_data.proc.savename to a non-empty filename, such as',...
            ' ''study.psyrat'', then rerun.'));
    end
    %check for whitespace for cmdstan
    if any(isspace(psyrat_data.proc.savename))
        error('psyrat_data:savename',...
            strcat('Output filename contains whitespace: ''',psyrat_data.proc.savename,'''\n\n',...
            'CmdStan does not accept whitespace in filenames.\n',...
            'Rename the file to remove spaces and rerun.'));
    end
end

%check if the path for the new dataset exists
if ~isfield(psyrat_data.proc,'savepath')
    error('psyrat_data:savepath',...
        strcat('Output save path is missing.\n\n',...
        'Set psyrat_data.proc.savepath to an existing directory path, then rerun.'));
else
    %check if the path is in savepath
    if isempty(psyrat_data.proc.savepath)
        error('psyrat_data:savepath',...
            strcat('Output save path is empty.\n\n',...
            'Set psyrat_data.proc.savepath to an existing directory path, then rerun.'));
    end
    %check if the path exists
    if ~exist(psyrat_data.proc.savepath,'dir')
        error('psyrat_data:savepath',...
            strcat('Output save path does not exist: ''',psyrat_data.proc.savepath,'''\n\n',...
            'Create this directory or choose a different existing folder, then rerun.'));
    end
    %check for whitespace for cmdstan
    if any(isspace(psyrat_data.proc.savepath))
        error('psyrat_data:savepath',...
            strcat('Output save path contains whitespace: ''',psyrat_data.proc.savepath,'''\n\n',...
            'CmdStan does not accept whitespace in paths.\n',...
            'Use a save path without spaces and rerun.'));
    end
end

%resolve the dynamic/conditional-reliability flag (Rast & Clayson; default off,
%1) before the preflight so the dynamic-reliability relaxations apply in the GUI
%path: the subject-level two-facet difference combinations (sserrvar = 2 with a
%time facet) are valid only under dynrel. The engine's own preflight
%(psyrat_computevarcomp) already passes dynrel; mirror it here. The while loop
%below re-reads dynrel defensively for the engine call.
if isfield(psyrat_prefs,'proc') && isfield(psyrat_prefs.proc,'dynrel') && ...
        ~isempty(psyrat_prefs.proc.dynrel)
    dynrel = psyrat_prefs.proc.dynrel;
else
    dynrel = 1;
end

%resolve the reliability-with-splits flag (data splits; default off, 1) before
%the preflight so the splits checks (n_i column required, n_i-variation gate)
%apply in the GUI path, mirroring dynrel above. The while loop below re-reads it
%defensively for the engine call.
if isfield(psyrat_prefs,'proc') && isfield(psyrat_prefs.proc,'splits') && ...
        ~isempty(psyrat_prefs.proc.splits)
    splits = psyrat_prefs.proc.splits;
else
    splits = 1;
end

%resolve the observation-likelihood family ('gaussian' default / 'gamma') before
%the preflight so the gamma positivity guard applies in the GUI path (a legacy
%prefs struct without the field therefore defaults to Gaussian). The family is
%forwarded to psyrat_computevarcomp for the engine call below.
if isfield(psyrat_prefs,'proc') && isfield(psyrat_prefs.proc,'family') && ...
        ~isempty(psyrat_prefs.proc.family)
    family = lower(char(psyrat_prefs.proc.family));
else
    family = 'gaussian';
end

%The engine routes a one-facet, concurrent dynamic difference with
%participant-specific errors and correlations to Gamma 21. Use the resolved
%wrapper flags, excluding the occasion column that routes to Gamma 22.
proc = psyrat_prefs.proc;
gamma21 = strcmp(family,'gamma') && isequal(dynrel,2) && isequal(proc.diffest,2) && ...
        isequal(proc.ssubjrel,2) && isequal(proc.diffrescor,2) && ...
        isfield(proc,'ssrescor') && isscalar(proc.ssrescor) && proc.ssrescor == 2 && ...
        istable(psyrat_data.proc.data) && ~any(strcmpi('time',psyrat_data.proc.data.Properties.VariableNames));
%Validate reserved names before the generic preflight can suggest moving
%a directory which may be a live reservation for another Gamma 21 fit.
if gamma21
    local_gamma21_validate_name(psyrat_data.proc);
end

%run consolidated preflight checks so CLI and GUI workflows share logic (row 31: checkOutputNames refuses, before the fit, an output whose files cannot be created in savepath)
preflight = psyrat_preflight_validate(...
    'datatable', psyrat_data.proc.data, ...
    'sserrvar', psyrat_prefs.proc.ssubjrel, ...
    'diffest', psyrat_prefs.proc.diffest, ...
    'diffwpcov', psyrat_prefs.proc.diffwpcov, ...
    'diffrescor', psyrat_prefs.proc.diffrescor, ...
    'dynrel', dynrel, ...
    'splits', splits, ...
    'family', family, ...
    'savename', psyrat_data.proc.savename, ...
    'savepath', psyrat_data.proc.savepath, ...
    'requireSaveName', true, ...
    'requireSavePath', true, 'checkOutputNames', true);
if ~preflight.ok
    diag = preflight.errors(1);
    error(diag.id,'%s',diag.message);
end

%Non-fatal preflight warnings (few participants, a low median trial count,
%incomplete event x occasion cells; see psyrat_preflight_validate) were
%computed and dropped here before the pre-beta batch, because only errors(1)
%was read (council G8). Print them so the scripted route sees them before the
%fit; the GUI additionally raises them as a modal dialog before calling this
%function (psyrat_startproc). They never stop the run.
for wk = 1:numel(preflight.warnings)
    fprintf('\nPreflight warning (%s): %s\n', ...
        preflight.warnings(wk).id, preflight.warnings(wk).message);
end

%DoD runs require an explicit ERP_1..ERP_4 mapping.
dodmap = {};
if isfield(psyrat_prefs.proc,'diffest') && psyrat_prefs.proc.diffest == 3
    [dodmap,map_valid,map_msg] = psyrat_resolve_dodmap_pref(...
        psyrat_prefs.proc,psyrat_data.proc.data);
    if ~map_valid
        error('psyrat_prefs:dodmap',['DoD contrast mapping is invalid. ' map_msg]);
    end
end

%Determine whether this run may show interactive GUI dialogs. Headless/batch
%runs (psyrat_data.proc.interactive == false, set by psyrat_run) must never
%block on a prompt: on non-convergence they auto-rerun with more iterations up
%to a fixed cap, then stop and let the post-loop logic report the
%non-convergence. Runs without the field default to interactive, so the GUI's
%existing rerun/trace-plot behavior is unchanged.
if isfield(psyrat_data.proc,'interactive') && ~isempty(psyrat_data.proc.interactive)
    interactive = logical(psyrat_data.proc.interactive);
else
    interactive = true;
end
%Gamma analyses 15/16 only. Substitutes the shipped 1,000 + 2,000 iterations when the
%selection resolves to Gamma 15/16 and the iteration counts were not chosen by the user.
%For every other design the preferences come back unchanged and gstate is empty.
[psyrat_prefs,gstate] = psyrat_gamma_difftrt_prefit(psyrat_prefs,psyrat_data,interactive);
%The two blocks above run BEFORE the scratch folder is created so that a run refused by
%psyrat_gamma_difftrt_prefit (a development-only input in an interactive run) leaves no
%empty psyrat_stan_* folder behind. Neither block reads anything set below this point.

if gamma21
    if ~java.io.File(psyrat_data.proc.savepath).isAbsolute()
        %Java counts '~/results' as a relative path, fileattrib does not
        [~,folder] = fileattrib(psyrat_data.proc.savepath);
        psyrat_data.proc.savepath = folder.Name;
    end
    [output_reservation,sidecar_stage] = local_gamma21_reserve_output(psyrat_data.proc); %#ok<ASGLU>
    if isfield(proc,'replay_no_overwrite') && proc.replay_no_overwrite
        local_gamma21_check_replay_output(psyrat_data.proc);
    end
end

%Change working dir for temporary Stan files
%change to vaoid problems with running multiple instances
tempdir = tempname(psyrat_data.proc.savepath);
[~,tempdir] = fileparts(tempdir);
tempdir = ['psyrat_stan_' tempdir];
scratch = fullfile(psyrat_data.proc.savepath,tempdir);
if gamma21
    scratchdir = local_gamma21_file(scratch);
    if ~scratchdir.mkdir()
        error('psyrat_gamma_ssrho:attemptDirectory', ...
            'Could not create a new Gamma 21 working directory at "%s". Check folder permissions.',scratch);
    end
else
    mkdir(psyrat_data.proc.savepath,tempdir);
end

% if ~exist(fullfile(psyrat_data.proc.savepath,'Temp_StanFiles'), 'dir')
%   mkdir(psyrat_data.proc.savepath,'Temp_StanFiles');
% end
origdir = cd(scratch);

%Restore the working directory on EVERY exit path, including an error thrown by
%estimation below. The explicit cd() near the end of this function covers the
%normal path only; when psyrat_computevarcomp throws (a rejected option, a
%preflight failure, a CmdStan error) that line never runs and MATLAB is left
%INSIDE this temp directory. The directory is then removed, so the damage lands
%on the NEXT run that gets far enough to restore: it records the dangling path as
%its own origdir and dies in cd() with 'MATLAB:cd:NonExistentFolder' naming a
%directory from an unrelated earlier analysis. onCleanup fires on normal return
%and on error alike.
restoredir = onCleanup(@() psyrat_restore_dir(origdir)); %#ok<NASGU>

%Give this run its own folder for the files CmdStan reads and writes. The engine's default
%folder (HOME/Desktop/PsyRAT_CmdStan) is shared and its file names are fixed (temp.data.R,
%output-<k>.csv), so two sessions fitting at the same time could load each other's draws.
%Gamma 21 makes its own folders. With no Desktop folder the default is already inside scratch.
cmdstan_dir = '';
if ~gamma21
    cmdstan_dir = local_run_cmdstan_dir(tempdir);
end
cmdstan_arg = {};
if ~isempty(cmdstan_dir)
    cmdstan_arg = {'cmdstanoutdir',cmdstan_dir};
    reportdir = onCleanup(@() local_report_cmdstan_dir(cmdstan_dir)); %#ok<NASGU>
end

maxreruns = 4;       %cap on automatic iteration-doublings for non-interactive runs
rerunattempt = 0;    %count of automatic reruns already performed

%set initial state of rerun to 1
%this will run psyrat_computevarcomp
%if chains properly converged then rerun will be changed to 0 and the while
%loop will be exited
rerun = 1;

%whether chains converged will be checked each time psyrat_computevarcomp is run
while rerun ~= 0
    
    if isfield(psyrat_prefs,'proc') && isfield(psyrat_prefs.proc,'diffrescor')
        diffrescor = psyrat_prefs.proc.diffrescor;
    else
        diffrescor = 1;
    end

    if isfield(psyrat_prefs,'proc') && isfield(psyrat_prefs.proc,'withinchain')
        withinchain = psyrat_prefs.proc.withinchain;
    else
        withinchain = 1;
    end

    if isfield(psyrat_prefs,'proc') && isfield(psyrat_prefs.proc,'seed') && ...
            ~isempty(psyrat_prefs.proc.seed)
        seed = psyrat_prefs.proc.seed;
    else
        seed = 12345;
    end

    %optional CmdStan sampler overrides. Empty ([]) is the intended default
    %(keep each model's tuned adapt_delta / CmdStan's max_depth=10), so a missing
    %field maps to [] and estimation behavior is unchanged.
    if isfield(psyrat_prefs,'proc') && isfield(psyrat_prefs.proc,'adapt_delta')
        adapt_delta = psyrat_prefs.proc.adapt_delta;
    else
        adapt_delta = [];
    end

    if isfield(psyrat_prefs,'proc') && isfield(psyrat_prefs.proc,'max_treedepth')
        max_treedepth = psyrat_prefs.proc.max_treedepth;
    else
        max_treedepth = [];
    end

    %estimation engine and native-engine knobs. Default 0 (auto) for the
    %GUI/CLI path so CmdStan is used whenever present (unchanged behavior) and a
    %native fallback is used only when CmdStan is unavailable. A legacy prefs
    %struct without these fields therefore defaults to auto. See
    %psyrat_resolve_engine.
    if isfield(psyrat_prefs,'proc') && isfield(psyrat_prefs.proc,'engine') && ...
            ~isempty(psyrat_prefs.proc.engine)
        engine = psyrat_prefs.proc.engine;
    else
        engine = 0;
    end
    if isfield(psyrat_prefs,'proc') && isfield(psyrat_prefs.proc,'bootstrap_reps') && ...
            ~isempty(psyrat_prefs.proc.bootstrap_reps)
        bootstrap_reps = psyrat_prefs.proc.bootstrap_reps;
    else
        bootstrap_reps = 1000;
    end
    if isfield(psyrat_prefs,'proc') && isfield(psyrat_prefs.proc,'hmc_gradient') && ...
            ~isempty(psyrat_prefs.proc.hmc_gradient)
        hmc_gradient = psyrat_prefs.proc.hmc_gradient;
    else
        hmc_gradient = 'auto';
    end

    %dynamic/conditional reliability (Rast & Clayson); default off (1).
    if isfield(psyrat_prefs,'proc') && isfield(psyrat_prefs.proc,'dynrel') && ...
            ~isempty(psyrat_prefs.proc.dynrel)
        dynrel = psyrat_prefs.proc.dynrel;
    else
        dynrel = 1;
    end

    %reliability with data splits (1 = off/single-trial, 2 = parallel,
    %3 = nonparallel); default off (1).
    if isfield(psyrat_prefs,'proc') && isfield(psyrat_prefs.proc,'splits') && ...
            ~isempty(psyrat_prefs.proc.splits)
        splits = psyrat_prefs.proc.splits;
    else
        splits = 1;
    end

    %residual-correlation parameterization for the subject-level concurrent
    %dynamic difference variants; default Population (1). Per-subject (2) selects
    %cases 21/22.
    if isfield(psyrat_prefs,'proc') && isfield(psyrat_prefs.proc,'ssrescor') && ...
            ~isempty(psyrat_prefs.proc.ssrescor)
        ssrescor = psyrat_prefs.proc.ssrescor;
    else
        ssrescor = 1;
    end
    %Per-subject (2) is only valid for the subject-level concurrent dynamic
    %difference combination (dynrel=2, diffest=2, sserrvar=2, diffrescor=2); the
    %engine hard-errors otherwise. Clamp to Population (1) for any other run so a
    %stale Per-subject selection (the main-window popup keeps its value when
    %disabled, or no Dimension is selected) cannot trigger that error from the GUI
    %path. The engine combination guard remains the backstop for direct calls.
    if ssrescor == 2 && ~(dynrel == 2 && ...
            isfield(psyrat_prefs.proc,'diffest') && psyrat_prefs.proc.diffest == 2 && ...
            isfield(psyrat_prefs.proc,'ssubjrel') && psyrat_prefs.proc.ssubjrel == 2 && ...
            diffrescor == 2)
        ssrescor = 1;
    end

    %copula residual-dispersion parameterization for the GROUP-LEVEL concurrent gamma
    %difference designs. Forward the user's explicit choice VERBATIM; when unset, omit
    %it so the engine applies its context-aware default (GLOBAL for that design,
    %per-person elsewhere). The engine is the single authority on which designs accept
    %dispersion=2: it hard-errors ('varargin:dispersion') on an explicit 2 outside the
    %group-level design. Do NOT clamp/drop the value here - silently substituting a
    %different parameterization would fit a structurally different model than the user
    %asked for, and the sidecar written below would then record a value the run never
    %used. (No GUI control sets proc.dispersion, so a non-empty value is always a
    %deliberate CLI argument or a replayed config, never a stale popup selection.)
    dispersion_arg = {};
    if isfield(psyrat_prefs,'proc') && isfield(psyrat_prefs.proc,'dispersion') && ...
            ~isempty(psyrat_prefs.proc.dispersion)
        dispersion_arg = {'dispersion', psyrat_prefs.proc.dispersion};
    end

    %gamma scale parameterization (1 = log-nu dispersion, 2 = log residual SD) for the
    %one-facet dynamic designs. Forwarded VERBATIM on the same terms as dispersion
    %above: the engine is the single authority on which designs accept gammascale=2 and
    %hard-errors ('varargin:gammascale') elsewhere, so clamping here would fit a
    %different estimand than the user asked for. Omitting it when unset lets the engine
    %apply its CONTEXT-AWARE default: since rulings 33-36 (2026-08-07) that is
    %location-scale on the designs that support it and log-nu everywhere else, NOT a
    %flat 1 as this comment previously said. Omitting is therefore the correct
    %behavior for an unset value, and the reason the GUI's "Automatic" option stores
    %[] rather than a concrete number - the engine is the only place that knows which
    %designs are movable. Without this forwarding the option would be unreachable from
    %the GUI/CLI route entirely.
    gammascale_arg = {};
    if isfield(psyrat_prefs,'proc') && isfield(psyrat_prefs.proc,'gammascale') && ...
            ~isempty(psyrat_prefs.proc.gammascale)
        gammascale_arg = {'gammascale', psyrat_prefs.proc.gammascale};
    end

    %population-level priors. Forwarded on the same conditional terms as dispersion
    %and gammascale above, with one extra clause: proc.priors is NEVER empty on a
    %normal run (psyrat_defaults seeds it with the full psyrat_default_priors
    %struct), so emptiness alone cannot distinguish "user customized the priors"
    %from "untouched defaults". The isequal test makes a pure default run emit
    %exactly the argument list it emits today - the engine then applies
    %psyrat_default_priors itself - while a customized struct (set via
    %psyrat_run('priors',...) or a replayed sidecar) is merged onto the defaults
    %by psyrat_merge_priors inside the engine, so partial overrides stay safe.
    %isequal ignores struct field order, which keeps a jsondecode'd replay of a
    %default sidecar on the default path. The isstruct clause matters because the
    %engine performs no validation of 'priors' (a non-struct would be silently
    %dropped back to the defaults - the exact defect class this forwarding fixes).
    %Without this forwarding, priors set through psyrat_run or a replayed config
    %were recorded in the sidecar but never reached the engine (finding G33).
    priors_arg = {};
    if isfield(psyrat_prefs,'proc') && isfield(psyrat_prefs.proc,'priors') && ...
            ~isempty(psyrat_prefs.proc.priors) && ...
            isstruct(psyrat_prefs.proc.priors) && ...
            ~isequal(psyrat_prefs.proc.priors, psyrat_default_priors)
        priors_arg = {'priors', psyrat_prefs.proc.priors};
    end

    %pass the data to psyrat_computevarcomp for analysis
    REL = psyrat_computevarcomp('data',psyrat_data.proc.data,...
        'chains',psyrat_prefs.proc.nchains,...
        'warmup',psyrat_prefs.proc.nwarmup,...
        'sampling',psyrat_prefs.proc.nsampling,...
        'verbose',psyrat_prefs.proc.verbose,...
        'sserrvar',psyrat_prefs.proc.ssubjrel,...
        'diffest',psyrat_prefs.proc.diffest,...
        'diffrescor',diffrescor,...
        'withinchain',withinchain,...
        'diffwpcov',psyrat_prefs.proc.diffwpcov,...
        'dodmap',dodmap,...
        'dynrel',dynrel,...
        'ssrescor',ssrescor,...
        dispersion_arg{:},...
        gammascale_arg{:},...
        priors_arg{:},...
        cmdstan_arg{:},...
        'splits',splits,...
        'family',family,...
        'seed',seed,...
        'adapt_delta',adapt_delta,...
        'max_treedepth',max_treedepth,...
        'engine',engine,...
        'bootstrap_reps',bootstrap_reps,...
        'hmc_gradient',hmc_gradient,...
        'showgui',1);
    
    if isfield(psyrat_prefs.proc,'recorded_fitlme_point') && strcmpi(REL.engine,'fitlme')
        REL.engine_meta.coefficient_point_estimator = psyrat_prefs.proc.recorded_fitlme_point;
    end

    if isfield(psyrat_prefs.proc,'recorded_case24_sem_interval') && ...
            strcmpi(REL.engine,'fitlme') && strcmp(REL.analysis,'trt_splits')
        REL.engine_meta.case24_observed_sem_interval = psyrat_prefs.proc.recorded_case24_sem_interval;
    end

    %check convergence of chains
    RELout = psyrat_checkconv(REL);
    %Gamma analyses 15/16 only: precision gate and bounded refit decision. gamma_rerun is
    %[] (the generic logic below decides), 0 (stop) or 1 (refit with doubled iterations).
    %It is always [] for every other design, whose path below is then unchanged.
    [RELout,gstate,gamma_rerun] = psyrat_gamma_difftrt_postfit(RELout,gstate,interactive);
    %Gamma analysis 21 only: its estimator has one frozen retry of its own, which the
    %engine has already applied, so this loop never refits it (gamma_rerun becomes 0).
    %g21 says whether its stage rule produced a result. For every other design g21 is []
    %and gamma_rerun passes through unchanged (see psyrat_gamma_ssrho_norerun).
    [gamma_rerun,g21] = psyrat_gamma_ssrho_norerun(RELout,gamma_rerun);

    %total the per-fit HMC divergent-transition counts psyrat_storeconv stamped
    %into each convergence table, and report them. This is independent of the
    %converged flag above: divergences are informational and do not trigger a
    %rerun, but they signal possible posterior bias even when R-hat looks fine.
    %Store an aggregate only for a complete count. A positive subtotal still
    %warrants a warning. The original tables travel in the saved result.
    known = NaN;
    complete = false;
    if isfield(RELout.out.conv,'data')
        [known, complete] = psyrat_total_divergences(RELout.out.conv.data);
    end
    RELout.out.conv.ndivergent = NaN;
    if complete
        RELout.out.conv.ndivergent = known;
    end
    if known > 0
        count = sprintf('%.0f',known);
        if ~complete
            count = ['at least ' count];
        end
        %Gamma analysis 21 refuses an Adapt delta, so its advice leaves it out.
        raise = 'a higher Adapt delta than this run used, ';
        if ~isempty(g21)
            raise = '';
        end
        fprintf(['\nWarning: %s divergent transition(s) detected. Variance ' ...
            'components and reliability estimates may be biased; consider %s' ...
            'more warmup iterations, or stronger priors.\n'], count, raise);
    end

    if ~isempty(gamma_rerun)
        %Gamma analyses 15/16: the decision was made in psyrat_gamma_difftrt_postfit.
        %Gamma analysis 21: never refitted (psyrat_gamma_ssrho_norerun).
        rerun = gamma_rerun;
    elseif RELout.out.conv.converged == 0

        if isfield(RELout,'engine') && strcmpi(RELout.engine,'fitlme')
            %A REML fit gives the same result every time and has no iterations to add,
            %so it is neither repeated nor offered again (G158).
            rerun = 0;
        elseif interactive
            %interactive run: ask the user whether to rerun with more iterations
            psyrat_reruncheck;
            psyrat_gui = findobj('Tag','psyrat_gui');
            if isempty(psyrat_gui)
                %the dialog is already gone (council G13): read that as
                %"do not rerun" rather than erroring after a finished fit
                rerun = 0;
            else
                rerun = guidata(psyrat_gui);
                close(psyrat_gui);
                delete(psyrat_gui);
            end
        else
            %headless/batch run: never prompt. Automatically rerun (iterations
            %are doubled below) up to maxreruns, then stop and let the post-loop
            %logic report the non-convergence.
            rerunattempt = rerunattempt + 1;
            if rerunattempt > maxreruns
                rerun = 0;
                fprintf(['\nEstimation diagnostic check failed after %d automatic reruns ' ...
                    '(non-interactive run); stopping.\n'],maxreruns);
            else
                rerun = 1;
                fprintf(['\nEstimation diagnostic check failed; non-interactive run, ' ...
                    'automatically rerunning (attempt %d of %d).\n'], ...
                    rerunattempt,maxreruns);
            end
        end

    else

        %if chains converged, do not rerun
        rerun = 0;
        scope_lines=psyrat_diagnostic_lines(RELout);
        fprintf('\n%s\n%s\n',scope_lines{1},scope_lines{2});

    end
    
    %check if the user wanted to see the trace plots (interactive runs only;
    %the trace-plot prompt is a GUI dialog, so headless runs skip it)
    if psyrat_prefs.proc.traceplots == 2 && isfield(RELout,'engine') && ...
            strcmpi(RELout.engine,'fitlme')
        fprintf('\nMCMC trace plots do not apply to REML parametric-bootstrap refits.\n');
    elseif interactive && psyrat_prefs.proc.traceplots == 2 && rerun == 0 && ...
            strcmp(RELout.analysis,'ic')
        
        psyrat_checktraceplots(RELout,'askuser',1);
        
        %close gui after pulling input from user
        psyrat_gui = findobj('Tag','psyrat_gui');
        if isempty(psyrat_gui)
            %the prompt is already gone (tracker G149, the trace-plot twin of
            %G13 above): read that as "do not rerun" rather than erroring in
            %guidata on an empty handle after a finished fit. The prompt's
            %own close handler normally keeps the figure alive, so this
            %branch is the backstop for any other way it disappears. The
            %trace-plot cleanup below still runs on this branch.
            rerun = 0;
        else
            rerun = guidata(psyrat_gui);
            close(psyrat_gui);
            delete(psyrat_gui);
        end

        %close window for trace plots
        psyrat_tplots = findobj('Tag','psyrat_tplots');
        if ~isempty(psyrat_tplots)
            close(psyrat_tplots);
            delete(psyrat_tplots);
        end
        
    elseif psyrat_prefs.proc.traceplots == 2 && rerun == 0 && ...
            (strcmp(RELout.analysis,'trt') || strcmp(RELout.analysis,'trt_sserrvar'))
        fprintf('\nViewing trace plots for trt analyses is not currently supported\n');
    elseif psyrat_prefs.proc.traceplots == 2 && rerun == 0 && ...
            strcmp(RELout.analysis,'ic_sserrvar')
        fprintf(strcat('\nViewing trace plots for subject-level',...
            ' reliability analyses is not currently supported\n'));
    elseif psyrat_prefs.proc.traceplots == 2 && rerun == 0 && ...
            (strcmp(RELout.analysis,'ic_diff') || ...
            strcmp(RELout.analysis,'ic_diff_sserrvar') || ...
            strcmp(RELout.analysis,'ic_dodiff'))
        fprintf(strcat('\nViewing trace plots for difference score',...
            ' reliability analyses is not currently supported\n'));
    elseif psyrat_prefs.proc.traceplots == 2 && rerun == 0 && ...
            contains(RELout.analysis,'dynrel')
        %dynamic/conditional reliability family (Rast & Clayson, cases 11-22).
        %Every dynamic-reliability analysis name contains 'dynrel'. Trace plots
        %are not rendered for these (as for the difference/subject-level
        %analyses); print an informative message so the run is never a silent
        %no-op. Convergence was already enforced by the rerun loop above.
        if ~isempty(g21)
            %Gamma analysis 21 is not refitted by this loop, so neither sentence below
            %about the early-workflow check and the rerun loop describes it.
            fprintf('\nTrace plots are not currently rendered for the dynamic/conditional reliability family.\n');
        elseif isfield(RELout,'out') && isfield(RELout.out,'conv') && ...
                isfield(RELout.out.conv,'converged') && isequal(RELout.out.conv.converged,0)
            %No further fit follows, and the check failed: a rerun was declined, or the
            %limit of the automatic reruns (or of Gamma analyses 15/16) was reached.
            fprintf(strcat('\nTrace plots are not currently rendered for the',...
                ' dynamic/conditional reliability family.\nThe early-workflow check did',...
                ' not pass; see the diagnostic messages of this run.\n'));
        else
            fprintf(strcat('\nTrace plots are not currently rendered for the',...
                ' dynamic/conditional reliability family.\nThe early-workflow check passed',...
                ' (the run loop reruns with more iterations until it does).\n'));
        end
    elseif psyrat_prefs.proc.traceplots == 2 && rerun == 0
        %any other analysis with trace plots requested: avoid a silent no-op.
        fprintf(strcat('\nTrace plots are not currently supported for this',...
            ' analysis type (',RELout.analysis,').\n'));
    end
    
    %if convergence was not met and the user would like to rerun the model,
    %double the number of iterations (if the doubled number is less than
    %1000, then run 1000 iterations; Gamma analyses 15/16 only double)
    if rerun == 1
        psyrat_prefs.proc.nwarmup = psyrat_prefs.proc.nwarmup * 2;
        psyrat_prefs.proc.nsampling = psyrat_prefs.proc.nsampling * 2;
        psyrat_prefs.proc.niter = psyrat_prefs.proc.nwarmup + ...
            psyrat_prefs.proc.nsampling;
        %The 1,000-iteration floor is the GENERIC rule. A refit of Gamma analysis 15 or
        %16 (gstate is a struct only for those runs) doubles both counts and does nothing
        %else (psyrat_gamma_difftrt_policy, refit.iteration_factor; specification 3.3), so
        %the floor must not change its counts or their ratio: 100 + 200 refits at
        %200 + 400, not at 500 + 500. psyrat_gamma_difftrt_postfit announces the doubled
        %counts (local_next_counts), and the two must agree.
        if psyrat_prefs.proc.niter < 1000 && ~isstruct(gstate)
            psyrat_prefs.proc.nwarmup = 500;
            psyrat_prefs.proc.nsampling = 500;
            psyrat_prefs.proc.niter = 1000;
        end
        fprintf('\nIncreasing warmup to %d and sampling to %d (total iterations=%d)\n',...
            psyrat_prefs.proc.nwarmup,psyrat_prefs.proc.nsampling,...
            psyrat_prefs.proc.niter);
    end
end

%sometimes the psyrat_gui doesn't close
psyrat_gui = findobj('Tag','psyrat_gui');
if ~isempty(psyrat_gui)
    close(psyrat_gui);
end
    
%change the working directory back to the original directory 
%(the onCleanup registered next to origdir also covers this, so the call here is
%the normal-path restore and the cleanup is the error-path safety net)
psyrat_restore_dir(origdir);

%attempt to remove the temporary directory and its files
try
    
    rmdir(fullfile(psyrat_data.proc.savepath,tempdir),'s');

catch
    
    fprintf('\n\nTemporary directory could not be removed.');
    fprintf('\nPath: %s\n',scratch);
end

%if the chains did not converge send the user back to psyrat_startproc_gui
%Gamma analysis 21: whether a result exists is decided by its own stage rule (g21.failed)
%and not by the early-workflow check, whose verdict stays in out.conv as it was set.
if (isempty(g21) && RELout.out.conv.converged == 0) || (~isempty(g21) && g21.failed)

    %Gamma analyses 15/16 only: a replay that stopped where the user of the run it
    %replays stopped (psyrat_gamma_difftrt_postfit, 'stopped_as_recorded') is not an
    %error. That run was saved at this fit, unqualified, and the replay must end the
    %same way. The reason arises only when the caller set proc.gamma_stop_after_fit.
    %In the toolbox only psyrat_run sets it, after checking that this run is the
    %recorded run (local_recorded_stop), so no other headless psyrat_run reaches this;
    %a direct call of this wrapper that sets the field is treated the same.
    %The else branch below saves it and names the reason; finalize marks it
    %unqualified because its early check failed.
    gamma_recorded_stop = isstruct(gstate) && isfield(gstate,'attempts') && ...
        ~isempty(gstate.attempts) && ...
        strcmp(gstate.attempts(end).decision_reason,'stopped_as_recorded');
    if isfield(psyrat_data.proc,'batchmode') && psyrat_data.proc.batchmode && ~gamma_recorded_stop
        %Nothing is saved on this path, so the message is the only place the
        %user can see which parameters failed the check (tracker G140). The
        %list psyrat_checkconv built is formatted by psyrat_failing_list below
        %and passed as a %s argument, so a parameter name can never be read
        %as a format directive.
        %
        %The closing advice depends on what failed (tracker G151). More
        %warmup and sampling iterations can only move a measured R-hat or
        %ESS. They cannot supply a missing table or row or change the fitlme
        %engine's REML validity sentinel, which is not an MCMC diagnostic at
        %all. The classification is by entry name and value and is not
        %complete: an entry counts when its name has a finite value in ANY
        %fit's table, including a fit where it passed, and a row the text
        %parser could not read keeps its parameter name and counts. psyrat_failing_list therefore also
        %reports whether any entry in the full list (not only the ten it
        %prints) has a measured value, and the iterations advice is kept, word
        %for word, only in that case.
        [failtxt,hasmeasured] = psyrat_failing_list(RELout);
        if hasmeasured
            advice = ['How to fix: increase warmup/sampling iterations and ' ...
                'rerun this measurement.'];
        elseif isfield(RELout,'engine') && strcmpi(RELout.engine,'fitlme')
            advice = ['How to fix: more warmup/sampling iterations will not ' ...
                'change this result, because the fitlme engine''s REML fit ' ...
                'is not an MCMC fit. Check the data and the model specification ' ...
                'for this measurement.'];
        else
            advice = ['How to fix: more warmup/sampling iterations will not ' ...
                'change this result, because no failing entry has a measured ' ...
                'R-hat or ESS (an ESS of 0 on a placeholder row is a marker, ' ...
                'not a measurement). Check the data and the model ' ...
                'specification for this measurement.'];
        end
        if isstruct(gstate) && isfield(gstate,'attempts') && ~isempty(gstate.attempts)
            %Gamma analyses 15/16: the bounded refit policy decided the last fit.
            advice = sprintf(['%s Gamma analysis %d stopped after %d fit(s) under its ' ...
                'bounded refit policy (last decision: %s).'],advice,gstate.analysis, ...
                numel(gstate.attempts),gstate.attempts(end).decision_reason);
        end
        if ~isempty(g21)
            %Gamma analysis 21: the stage rule decided, so the message gives its reason
            %and not the entries of the early-workflow table, which may all have passed.
            failtxt = g21.message;
            advice = g21.advice;
        end
        error('psyrat:modelDidNotConverge',...
            ['Estimation diagnostic check failed for measurement ''%s''.\n\n',...
            '%s\n\n',...
            '%s'],...
            psyrat_data.proc.measheader,failtxt,advice);
    else
        if ~isempty(g21)
            %Gamma analysis 21: no rerun was offered or declined. Its stages failed, and
            %the reason was printed after the fit (psyrat_gamma_ssrho_norerun).
            fprintf(['\nGamma analysis 21 produced no result (reason above). Saving the record ' ...
                'of this run; it holds no participant G or D.\n']);
        elseif isstruct(gstate) && isfield(gstate,'attempts') && ~isempty(gstate.attempts)
            %Gamma analyses 15/16: the run may have stopped without a rerun being offered
            %(a reason that more iterations do not cure, or the two-doubling limit), or
            %because a rerun was declined. The recorded reason says which.
            fprintf(['\nEstimation diagnostic check failed. Saving the current non-converged ' ...
                'result of Gamma analysis %d; the run stopped (%s).\n'], ...
                gstate.analysis,gstate.attempts(end).decision_reason);
        elseif isfield(RELout,'engine') && strcmpi(RELout.engine,'fitlme')
            fprintf(['\nEstimation diagnostic check failed. Saving the current result; more ' ...
                'iterations do not change a REML fit, so no rerun was offered.\n']);
        else
            fprintf('\nEstimation diagnostic check failed. Saving the current non-converged result because rerun was declined.\n');
        end
    end
    
else
    
    %chains converged. Let the user know.
    %str = 'Models successfully converged with %d chains and %d iterations';
    %fprintf(strcat('\n',str,'\n'),procpref.nchains,procprefs.niter);
    
end

fprintf('\nSaving Processed Data...\n\n');

%Gamma analyses 15/16 only: store the gate record, the refit history and the qualification.
%Returns RELout unchanged when gstate is empty (every other design).
RELout = psyrat_gamma_difftrt_finalize(RELout,gstate);
psyrat_data.rel = RELout;

%Save the result with psyrat_save_result, not with save directly. It writes
%the result to a temporary file beside the target with the same plain save as
%before (no format flag), checks that the file lists psyrat_data, saves again
%as version 7.3 when the default version 7 format skipped it (a variable of
%2 GB or more is skipped with only a warning), and only then renames the
%checked file over the target. On any failure before the rename it raises an
%error and leaves an earlier file of the same name exactly as it was. When the
%rename succeeded and the file cannot be read back afterward, the replacement
%is committed: it raises the warning psyrat:resultReadBackFailed and returns,
%so that the run-config below is written for the result that is now there.
psyrat_save_result(fullfile(psyrat_data.proc.savepath,psyrat_data.proc.savename),psyrat_data);

%The result is saved, so remove this run's CmdStan folder, which holds a copy of the scores
%(temp.data.R). It stays after an error, so the draws of a run that was not saved are not lost.
%Set PSYRAT_KEEP_CMDSTAN_FILES to 1 to keep it, for example for a release check. A Gamma 15/16
%run that is being recorded keeps it too, because the recording names files in it.
if ~isempty(cmdstan_dir) && isfolder(cmdstan_dir) && ...
        isempty(getenv('PSYRAT_GAMMA_DIFFTRT_RECORD_DIR')) && ...
        ~strcmp(getenv('PSYRAT_KEEP_CMDSTAN_FILES'),'1')
    [~,~] = rmdir(cmdstan_dir,'s');   %local_report_cmdstan_dir names it if this failed
end

%write a human-readable run-configuration sidecar next to the .psyrat output so
%any run (GUI or CLI) records its seed and settings and can be replayed with
%psyrat_run('config',...). Best-effort: a sidecar failure must not discard the
%just-computed results.
%Pin the RESOLVED copula dispersion (the engine applies a context-aware default when
%the user does not pass one) so the sidecar records the estimand that was actually
%fit. Writing the unset [] instead would make a replay re-derive whatever default the
%running version happens to have, which is not the same guarantee.
if isfield(REL,'dispersion') && ~isempty(REL.dispersion)
    psyrat_prefs.proc.dispersion = REL.dispersion;
end
%Pin the RESOLVED gamma scale parameterization for the same reason. This one matters
%more than dispersion: gammascale=1 and 2 are different estimands whose results are not
%comparable, so a sidecar that omitted it would replay into whichever default the
%running version happens to have and silently produce different variance components.
if isfield(REL,'gammascale') && ~isempty(REL.gammascale)
    psyrat_prefs.proc.gammascale = REL.gammascale;
end
%Pin the priors the engine ACTUALLY FIT (REL.priors is the merged result of
%psyrat_merge_priors, or the defaults when nothing was forwarded) so the sidecar
%records what ran rather than the raw preference. Before this pin the sidecar
%could claim a custom prior set on a run that fit the defaults (finding G33).
%isfield-guarded because the headless test engine stubs return a REL without it.
if isfield(REL,'priors') && ~isempty(REL.priors)
    psyrat_prefs.proc.priors = REL.priors;
end
%Gamma analyses 15/16 only: the doubling block above leaves the counts of the LAST fit in
%psyrat_prefs. Record instead the counts the run started from, so that replaying the sidecar
%repeats the whole run (first fit, then the same bounded refits with the same seed) and ends
%at the same final fit. The saved result itself already holds the counts of every fit.
if isstruct(gstate) && isfield(gstate,'requested')
    psyrat_prefs.proc.nwarmup = gstate.requested.num_warmup;
    psyrat_prefs.proc.nsampling = gstate.requested.num_samples;
    psyrat_prefs.proc.niter = gstate.requested.num_warmup + gstate.requested.num_samples;
end
try
    if gamma21
        psyrat_write_runconfig(psyrat_data,psyrat_prefs,sidecar_stage);
    else
        psyrat_write_runconfig(psyrat_data,psyrat_prefs);
    end
catch sidecarME
    [~,stem] = fileparts(psyrat_data.proc.savename);
    fprintf(['\nRun-config sidecar could not be written: %s\nIf %s_runconfig.json exists in the ' ...
        'save folder, do not use it: it is incomplete or belongs to an earlier run.\n'], ...
        sidecarME.message,stem);
end

end

function local_gamma21_validate_name(proc)
name = char(proc.savename);
if any(name == '/' | name == '\') || any(strcmp(name,{'.','..'})) || ...
        (ispc && (contains(name,':') || endsWith(name,'.')))
    error('psyrat_gamma_ssrho:outputName', ...
        ['Set the Gamma 21 output folder with savepath. Give savename as a filename in that folder ' ...
         'with no trailing period on Windows.']);
end
if startsWith(name,'.') && endsWith(name,'_g21.lock','IgnoreCase',true)
    error('psyrat_gamma_ssrho:reservationName', ...
        'Choose a different result filename. Gamma 21 reserves .<stem>_g21.lock for output reservations.');
end
if endsWith(name,'_runconfig.json','IgnoreCase',true)
    error('psyrat_gamma_ssrho:sidecarName', ...
        'Gamma 21 reserves names ending in _runconfig.json for run configurations. Choose a different result filename.');
end
end

function [reservation,stage] = local_gamma21_reserve_output(proc)
%Both `stem.psyrat` and `stem_runconfig.json` are published under this
%reservation. Lock the stem even if the requested result has a different
%extension, since both runs would otherwise write the same sidecar.
[~,stem] = fileparts(char(proc.savename));
path = fullfile(proc.savepath,['.' stem '_g21.lock']);
lock = local_gamma21_file(path);
if ~lock.mkdir()
    if lock.isFile()
        error('psyrat_gamma_ssrho:reservationOccupied', ...
            'A file occupies the reservation path "%s". Keep the file and choose a different output name.',path);
    end
    if lock.isDirectory()
        error('psyrat_gamma_ssrho:outputBusy', ...
            ['The Gamma 21 output stem "%s" is reserved at "%s". Use a different output name ' ...
             'or wait for the other run to finish. Preserve any existing files.'],stem,char(lock.getPath()));
    end
    error('psyrat_gamma_ssrho:outputReservation', ...
        'Could not reserve Gamma 21 output at "%s". Check the save folder permissions.',char(lock.getPath()));
end
reservation = onCleanup(@() local_gamma21_release_output(lock));
stage = char(lock.getPath());
end

function file = local_gamma21_file(path)
%MATLAB's cd does not reliably update Java's default working directory.
file = java.io.File(path);
if ~file.isAbsolute()
    file = java.io.File(fullfile(pwd,path));
end
end

function local_gamma21_release_output(lock)
%File.delete removes an empty directory only. Never remove user files.
if ~lock.delete() && lock.exists()
    warning('psyrat_gamma_ssrho:outputReservation', ...
        'Could not remove the Gamma 21 output reservation at "%s".',char(lock.getPath()));
end
end

function local_gamma21_check_replay_output(proc)
%The first CLI check happens before any data is loaded. Repeat it after
%acquiring the reservation, in case another run has since published here.
[~,stem] = fileparts(proc.savename);
targets = {fullfile(proc.savepath,proc.savename), ...
    fullfile(proc.savepath,[stem '_runconfig.json'])};
existing = targets(cellfun(@isfile,targets));
if ~isempty(existing)
    error('psyrat_run:replayWouldOverwrite', ...
        ['This replay would overwrite "%s". Choose a new output name or pass both ' ...
         '''savepath'' and ''savename'' explicitly to replace it deliberately.'],existing{1});
end
end

function psyrat_restore_dir(origdir)
%Return to the directory the run started in. Tolerant on purpose: if origdir has
%been removed while the run was in progress, fall back to a directory that exists
%rather than throwing. This is called from a cleanup path, where an exception
%would either mask the real error or leave the session stranded in the very temp
%directory it was supposed to escape - which is the failure mode a bare cd() here
%produced ('MATLAB:cd:NonExistentFolder' naming an unrelated run's directory).
if exist(origdir,'dir') == 7
    cd(origdir);
else
    fprintf(['\n\nThe directory this run started in is no longer available, so '...
        'PsyRAT\nreturned to your home directory instead. The missing '...
        'directory was:\n  %s\n'],origdir);
    cd(psyrat_fallback_dir());
end
end

function [txt,hasmeasured] = psyrat_failing_list(RELout)
%Format the convergence check's list of failing entries for the batch-mode
%error message (tracker G140). Read-only: it changes nothing in RELout.
%
%The second output, hasmeasured (tracker G151), is true only when at least
%one entry in the FULL list, including entries past the display cap, is a
%parameter name with a measured value: a row of that name, in any table, whose
%R-hat or ESS is a finite real numeric scalar. Four placeholder names and the
%'required_shape.' prefix are skipped (see the loop). It is false for the
%value-free entries described below, for an empty list, and always for the fitlme
%engine, whose table row is a validity sentinel rather than an MCMC
%diagnostic. The caller uses it to decide whether advising more iterations
%makes sense. A NaN or Inf value does not count as measured: a failure that
%consists only of such values (for example a constant parameter the table did
%not permit) is not one that more draws are expected to repair.
%
%Where the list comes from. psyrat_checkconv stores every entry that failed
%the check in RELout.out.conv.invalid, de-duplicated across fits, so one name
%may stand for a failure in any of several convergence tables. Each name is
%therefore looked up in EVERY table of out.conv.data and its values are shown
%per fit (labeled "fit k" only when there is more than one table). Column 2
%of a table is the effective sample size (ESS) and column 3 is R-hat, the same
%columns psyrat_checkconv reads.
%
%Entries that have no value print without any number:
% - 'diagnostics_unavailable' and 'malformed_diagnostic_row' are tokens
%   psyrat_checkconv adds for an unreadable table or row; they are
%   printed as they are, with a short reason, and never looked up as names.
% - a name a table declares as expected (its metadata's expected_names) but
%   does not contain prints as "expected row absent" for that fit.
% - the native fitlme engine's row is a compatibility sentinel, not an R-hat
%   or an ESS, so it prints a reason and no numbers.
% - a value that is not a real numeric scalar prints as "unreadable".
%
%To keep the message readable, at most maxshown entries are printed (for the
%gamma family, reported parameters before sampler coordinates), and the rest
%are counted.
maxshown = 10;
hasmeasured = false;   %set below once the tables are in hand (G151)

conv = RELout.out.conv;
if isfield(conv,'invalid'); invalid = conv.invalid; else; invalid = {}; end
if isempty(invalid)
    %the check can fail with nothing listed: no convergence table at all, or
    %every row excluded as a constant by construction
    txt = ['The check failed, but no individual parameter was listed ' ...
        '(no convergence table was available, or no parameter was assessed).'];
    return;
end

%Reported parameters first. Some gamma designs also check the coordinates the
%sampler works in, often one or more per participant, and level_total, which is
%computed from them. They come early in the file and appear in no results
%table, so they could fill every printed line.
%Gaussian designs keep the file order: their reported correlations are computed
%from L_id.
if isfield(RELout,'family') && strcmpi(RELout.family,'gamma')
    invalid = invalid(:);
    iscoord = ~cellfun(@isempty,regexp(cellfun(@char,invalid,'UniformOutput',false), ...
        '^(u_po|w_|L_|level_total|sd_\w*_unit\>)','once'));
    invalid = [invalid(~iscoord);invalid(iscoord)];
end

%put the tables in the same one-row cell layout psyrat_checkconv uses: a
%nested cell holds one table per fit; a single table is wrapped as one fit
if isfield(conv,'data'); tables = conv.data; else; tables = {}; end
if isempty(tables); tables = {};
elseif iscell(tables) && all(cellfun(@iscell,tables(:))); tables = reshape(tables,1,[]);
else; tables = {tables}; end
labelfits = numel(tables) > 1;

isfitlme = isfield(RELout,'engine') && strcmpi(RELout.engine,'fitlme');

%G151: decide whether any failing entry has a measured R-hat or ESS. This
%pass covers the whole list, not only the first maxshown entries printed
%below, so a measured failure listed eleventh still keeps the iterations
%advice. It mirrors the display loop's lookup (same tokens skipped, same
%row-name test) but only reads values. The fitlme engine is skipped entirely,
%since its row is a validity sentinel and the sampler settings do not apply.
if ~isfitlme
    for i = 1:numel(invalid)
        name = char(invalid{i});
        if any(strcmp(name,{'diagnostics_unavailable','malformed_diagnostic_row'}))
            continue;   %value-free tokens, never names
        end
        %Placeholder rows. When a diagnostic table could not be built or
        %read, the code that builds it writes a row under one of these names
        %with ESS 0 and R-hat Inf so that the check fails. The 0 is a marker,
        %not a measurement, so these names do not count. The names are
        %matched, not the 0/Inf values, because a parameter whose chains
        %never moved can also show ESS 0 and R-hat Inf, and that is a
        %sampler failure. This list is not complete: the native engine's
        %'returned.*' rows and rows the text parser could not read are also
        %written with 0 and Inf, keep a field or parameter name, and still
        %count, so for them the message keeps the iterations advice it had
        %before this change.
        if any(strcmp(name,{'convergence_unavailable','diagnostic_parse_failure', ...
                'diagnostic_inventory_unavailable', ...
                'native_output_contract_unavailable'})) || ...
                strncmp(name,'required_shape.',numel('required_shape.'))
            continue;
        end
        for k = 1:numel(tables)
            tbl = tables{k};
            if ~(iscell(tbl) && size(tbl,1) >= 2 && size(tbl,2) >= 3)
                continue;
            end
            for j = 2:size(tbl,1)
                rowname = tbl{j,1};
                if (ischar(rowname) || (isstring(rowname) && isscalar(rowname))) && ...
                        strcmp(char(rowname),name) && ...
                        (psyrat_is_measured(tbl{j,3}) || psyrat_is_measured(tbl{j,2}))
                    hasmeasured = true;
                    break;
                end
            end
            if hasmeasured; break; end
        end
        if hasmeasured; break; end
    end
end

%state the thresholds the check applied (Rhat/ESS for the MCMC engines)
header = 'Entries that failed the check on the final attempt';
if labelfits
    %with several fits, a listed entry shows its values in each fit that
    %holds it, including fits where it passed, so say so rather than imply
    %each value failed
    header = [header ' in at least one fit; each fit that lists an entry shows its values'];
end
if ~isfitlme && isfield(conv,'thresholds') && ...
        isfield(conv.thresholds,'rhat_less_than') && isfield(conv.thresholds,'ess_at_least')
    header = sprintf('%s (pass requires R-hat below %g and ESS at least %g)', ...
        header,conv.thresholds.rhat_less_than,conv.thresholds.ess_at_least);
end
lines = {[header ':']};

nshow = min(numel(invalid),maxshown);
for i = 1:nshow
    name = char(invalid{i});
    switch name
        case 'diagnostics_unavailable'
            lines{end+1} = ['  ' name ' (a convergence table was unreadable ' ...
                'or had no parameter rows)']; %#ok<AGROW>
            continue;
        case 'malformed_diagnostic_row'
            lines{end+1} = ['  ' name ' (a convergence-table row had an ' ...
                'unreadable name, R-hat or ESS)']; %#ok<AGROW>
            continue;
    end
    if isfitlme && strcmp(name,'fitlme_reml')
        lines{end+1} = ['  ' name ' (the REML fit was not valid; fitlme is ' ...
            'not an MCMC engine, so no R-hat or ESS applies)']; %#ok<AGROW>
        continue;
    end
    %collect this name's values from every table that holds it, and mark the
    %tables that expected it but do not hold it
    parts = {};
    for k = 1:numel(tables)
        tbl = tables{k};
        if labelfits; fitlabel = sprintf('fit %d: ',k); else; fitlabel = ''; end
        found = false;
        if iscell(tbl) && size(tbl,1) >= 2 && size(tbl,2) >= 3
            for j = 2:size(tbl,1)
                rowname = tbl{j,1};
                if (ischar(rowname) || (isstring(rowname) && isscalar(rowname))) && ...
                        strcmp(char(rowname),name)
                    found = true;
                    parts{end+1} = sprintf('%sR-hat = %s, ESS = %s',fitlabel, ...
                        psyrat_fmt_diag(tbl{j,3}),psyrat_fmt_diag(tbl{j,2})); %#ok<AGROW>
                end
            end
        end
        if ~found
            m = psyrat_diagnostic_metadata(tbl);
            if any(strcmp(name,m.expected_names))
                parts{end+1} = [fitlabel 'expected row absent']; %#ok<AGROW>
            end
        end
    end
    if isempty(parts)
        %defensive: a listed name the tables do not explain
        parts = {'no value recorded'};
    end
    lines{end+1} = sprintf('  %s: %s',name,strjoin(parts,'; ')); %#ok<AGROW>
end
if numel(invalid) > nshow
    lines{end+1} = sprintf('  ...and %d more failing entries not listed.', ...
        numel(invalid)-nshow);
end
txt = strjoin(lines,newline);
end

function s = psyrat_fmt_diag(v)
%Print one R-hat or ESS value. %g keeps up to six significant digits, so a
%value just inside or outside a threshold (for example 1.09995) is not rounded
%onto it, and NaN and Inf print as NaN and Inf. Anything that is not a real
%numeric scalar prints as "unreadable" rather than as an invented number.
if isnumeric(v) && isscalar(v) && isreal(v)
    s = sprintf('%g',v);
else
    s = 'unreadable';
end
end

function tf = psyrat_is_measured(v)
%True for an R-hat or ESS cell that holds a finite real numeric scalar
%(tracker G151). Text, empty cells, complex values, NaN and Inf are all
%false. A finite value is necessary, not sufficient: the caller also skips
%the placeholder rows it names, whose ESS of 0 is a marker.
tf = isnumeric(v) && isscalar(v) && isreal(v) && isfinite(v);
end

function d = psyrat_fallback_dir()
%A directory that is essentially always present, for the fallback above.
d = userpath;
if isempty(d) || exist(d,'dir') ~= 7
    if ispc
        d = getenv('USERPROFILE');
    else
        d = getenv('HOME');
    end
end
if isempty(d) || exist(d,'dir') ~= 7
    d = tempdir;
end
end

function proc = psyrat_sync_samplingprefs(proc)
%Ensure warmup/sampling preferences are available from legacy niter.

if ~isfield(proc,'niter') || isempty(proc.niter)
    proc.niter = 10000;
end

%optional sampler overrides default to empty ([]) when absent from legacy
%preference files; empty preserves current behavior (see psyrat_computevarcomp)
if ~isfield(proc,'adapt_delta')
    proc.adapt_delta = [];
end
if ~isfield(proc,'max_treedepth')
    proc.max_treedepth = [];
end

if ~isfield(proc,'nwarmup') || isempty(proc.nwarmup) || ...
        ~isfield(proc,'nsampling') || isempty(proc.nsampling)
    total_iters = max(round(proc.niter),2);
    proc.nwarmup = max(floor(total_iters/2),1);
    proc.nsampling = total_iters - proc.nwarmup;
end

proc.nwarmup = max(0,round(proc.nwarmup));
proc.nsampling = max(1,round(proc.nsampling));
proc.niter = proc.nwarmup + proc.nsampling;
end

function [dodmap,map_valid,msg] = psyrat_resolve_dodmap_pref(proc,datatable)
%Validate DoD mapping in processing preferences against loaded event labels.

dodmap = {};
map_valid = false;
msg = 'How to fix: set diffest=3 and configure "DoD Contrast" before running analysis.';

if ~istable(datatable) || ...
        ~any(strcmpi(datatable.Properties.VariableNames,'event'))
    msg = ['The processed data table does not include an event column. ',...
        'How to fix: define an event column and select exactly four events.'];
    return;
end

eventnames = cellstr(string(unique(datatable.event(:),'stable')));
if numel(eventnames) ~= 4
    msg = sprintf(['DoD requires exactly 4 selected events, but %d event type(s) were found. ',...
        'How to fix: select exactly four events for this run.'],numel(eventnames));
    return;
end

if ~isfield(proc,'dodset') || proc.dodset ~= 1
    msg = ['DoD contrast has not been configured for this run. ',...
        'How to fix: click "DoD Contrast..." and map ERP_1..ERP_4.'];
    return;
end

if ~isfield(proc,'dodmap') || numel(proc.dodmap) ~= 4
    msg = ['DoD mapping is missing or incomplete. ',...
        'How to fix: configure all four ERP mapping fields in the Configure DoD Contrast window.'];
    return;
end

if isfield(proc,'dodmapcol') && isfield(proc,'inp') && isfield(proc.inp,'event') && ...
        ~isempty(proc.dodmapcol) && ~isempty(proc.inp.event) && ...
        proc.dodmapcol ~= proc.inp.event
    msg = ['The event column changed after DoD contrast configuration. ',...
        'How to fix: click "DoD Contrast..." and save ERP_1..ERP_4 again.'];
    return;
end

dodmap = cell(1,4);
for i = 1:4
    dodmap{i} = char(string(proc.dodmap{i}));
end

if numel(unique(dodmap)) ~= 4
    dodmap = {};
    msg = ['DoD mapping must contain four unique events. ',...
        'How to fix: assign a different event to each ERP slot.'];
    return;
end

if ~all(ismember(dodmap,eventnames))
    dodmap = {};
    msg = ['DoD mapping does not match currently selected events. ',...
        'How to fix: click "DoD Contrast..." and remap ERP_1..ERP_4.'];
    return;
end

map_valid = true;
msg = '';
end

function folder = local_run_cmdstan_dir(name)
%This run's own folder inside the engine's default CmdStan folder. Empty when the home folder
%has no Desktop folder (see psyrat_default_cmdstan_output_dir in psyrat_computevarcomp).
if ispc
    homepath = getenv('USERPROFILE');
else
    homepath = getenv('HOME');
end
if isempty(homepath)
    homepath = char(java.lang.System.getProperty('user.home'));
end
folder = '';
if exist(fullfile(homepath,'Desktop'),'dir')
    folder = fullfile(homepath,'Desktop','PsyRAT_CmdStan',name);
end
end

function local_report_cmdstan_dir(folder)
%At the end of a run: remove this run's CmdStan folder if it is empty (the native engine), and
%otherwise say where it is, because it holds the scores.
if isfolder(folder) && ~rmdir(folder)
    fprintf('\nThe CmdStan files of this run, including its scores, are still in:\n%s\n',folder);
end
end
