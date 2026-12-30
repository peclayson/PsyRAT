function [psyrat_prefs,gstate] = psyrat_gamma_difftrt_prefit(psyrat_prefs,psyrat_data,interactive)
%PSYRAT_GAMMA_DIFFTRT_PREFIT Apply the shipped sampler setting of the Gamma analyses 15/16.
%   [PSYRAT_PREFS,GSTATE] = PSYRAT_GAMMA_DIFFTRT_PREFIT(PSYRAT_PREFS,PSYRAT_DATA,INTERACTIVE)
%   is called once by psyrat_computevarcompwarp, after the preferences are
%   canonicalized and before the fit loop. It does three things, and only
%   when psyrat_gamma_difftrt_selected says that the engine will resolve the
%   run to Gamma analysis 15 or 16:
%
%   1. ITERATION COUNTS. The release specification fixes a shipped setting
%      for these two analyses: "Four chains; 1,000 warmup and 2,000 sampling
%      iterations; adaptation target 0.95; maximum tree depth 12;
%      initialization radius 0.1" (R4_SPEC_CONSOLIDATED.md, section 3.3,
%      "Shipped setting, analyses 15 and 16 only"; ADOPTED_INSTRUCTION, item
%      5). The toolbox default for every other design stays 5,000 + 5,000.
%      When the user did not choose the iteration counts, they are replaced
%      by the policy's 1,000 + 2,000 (psyrat_gamma_difftrt_policy, field
%      sampler) and one console line says so. When the user chose them, they
%      are fitted as requested (section 3.3, "What is saved": "A fit with
%      user-supplied priors or sampler settings is fitted as requested and
%      never shows a validated label").
%      WHO CHOSE THE COUNTS. psyrat_run records it in
%      proc.iter_explicit (true when 'warmup' or 'sampling' was passed or
%      read from a run-configuration sidecar). The GUI records it too: the
%      settings dialog sets proc.iter_explicit = true when the user saves a
%      warmup or sampling count other than the one the dialog showed
%      (psyrat_startproc, psyrat_prefs_save), so a deliberate 5,000 + 5,000
%      is fitted as requested. Without that field (a GUI session in which
%      the counts were never changed, or preferences built by hand) the
%      counts count as not chosen exactly when both equal the toolbox
%      defaults of psyrat_defaults. Consequence: a DIRECT caller of
%      psyrat_computevarcompwarp (a script or a validation driver that
%      builds psyrat_prefs itself) who passes counts equal to the toolbox
%      defaults gets the shipped counts instead, unless it also sets
%      proc.iter_explicit = true.
%      CHAINS are never changed: the toolbox default is already the shipped
%      four, and any other number the user chose is honored and recorded as
%      not shipped.
%      THE OTHER THREE SETTINGS are not set here. psyrat_computevarcomp
%      applies them inside the Gamma branch of cases 15 and 16 (target 0.95
%      and tree depth 12 in stan_control, search "stan_control.max_treedepth
%      = 12"; init radius 0.1 in gamma_init_args, search "gamma_init_args =
%      {'init',0.1}"). A user's adapt_delta or max_treedepth replaces the
%      first two through psyrat_apply_sampler_overrides (the user's value
%      wins); the radius has no user override. What the sampler actually
%      used is captured after the fit (REL.out.sampler_diag{s}.args, by
%      psyrat_gamma_difftrt_capture), and psyrat_gamma_difftrt_finalize
%      compares THOSE values with the shipped setting.
%
%   2. DEVELOPMENT-ONLY INPUTS (specification section 3.1, item 8: "recorded
%      in the result and refused by the interactive path").
%        - fixed intercept prior centers, the optional field
%          priors.gamma.dynamic_trt_fixed_centers (read by
%          psyrat_gamma_difftrt_centers; never a field of
%          psyrat_default_priors);
%        - the wall-clock cap, the environment variable
%          PSYRAT_GAMMA_DIFFTRT_WALLCAP_SECONDS (read by
%          psyrat_gamma_difftrt_wait for each stratum).
%      An interactive run with either is refused here, before any fit, with
%      the error psyrat:gammaDiffTrt:devInputInteractive. A headless run is
%      fitted, one console line names the input, and GSTATE records it.
%
%   3. THE RUN RECORD. GSTATE is created and returned. It travels through the
%      fit loop to psyrat_gamma_difftrt_postfit (one attempt is appended per
%      fit) and ends in psyrat_gamma_difftrt_finalize, which stores it.
%
%   FOR EVERY OTHER DESIGN: PSYRAT_PREFS is returned unchanged, GSTATE is [],
%   nothing is printed, nothing is read from the environment, and the wrapper's
%   path is exactly what it was before this function existed.
%
%   No random number is drawn and no state is kept between calls.
%
%   Inputs
%     PSYRAT_PREFS  toolbox preferences (psyrat_prefs.proc is read and, for
%                   15/16 with counts not chosen, nwarmup, nsampling and
%                   niter are written)
%     PSYRAT_DATA   toolbox data (psyrat_data.proc.data is read)
%     INTERACTIVE   logical; true for the GUI and psyrat_run('interactive',true)
%
%   Outputs
%     PSYRAT_PREFS  the preferences the fit loop uses
%     GSTATE        [] for any other design; for 15/16 a struct:
%       schema, policy_version
%       analysis, analysis_name   15 or 16, and the engine's name for it
%       resolved                  the settings the predicate read
%       interactive
%       setting_source            'shipped' (the counts were substituted) or
%                                 'user' (the counts were chosen)
%       explicit_rule             'iter_explicit' or 'equal_to_psyrat_defaults'
%       counts_before             num_warmup, num_samples as received
%       requested                 what the first fit is asked for: num_warmup,
%                                 num_samples, nchains, adapt_delta,
%                                 max_treedepth, withinchain, seed
%       chains_shipped            nchains equals the shipped four
%       dev_inputs                fixed_centers (logical), fixed_centers_value,
%                                 wall_cap_set (logical), wall_cap_value (text)
%       stop_after_fit            [] or, in a replay of a run its user
%                                 stopped, the number of the fit after which
%                                 it was stopped (proc.gamma_stop_after_fit,
%                                 which psyrat_run sets from the sidecar's
%                                 estimation.gamma_difftrt_stop_after_fit);
%                                 psyrat_gamma_difftrt_postfit reads it
%       attempts                  empty; one element per fit, by postfit
%       final_gate, final_gate_timing
%                                 [] until postfit evaluates the gate
%       gate_calls                0; counts the gate evaluations of the run
%       final_decision            ''
%       fit_files_at_start        psyrat_gamma_difftrt_certificate('fit_files'):
%                                 the fit side of the certificate closure as
%                                 installed when the run starts; finalize
%                                 refuses the fit certificate if it changed
%                                 by the end of the run ([] if hashing failed)
%
%   See also PSYRAT_GAMMA_DIFFTRT_SELECTED, PSYRAT_GAMMA_DIFFTRT_POSTFIT,
%   PSYRAT_GAMMA_DIFFTRT_FINALIZE, PSYRAT_GAMMA_DIFFTRT_POLICY.

% Copyright (C) 2026 Peter E. Clayson
% SPDX-License-Identifier: GPL-3.0-or-later

gstate = [];
if nargin < 3 || isempty(interactive)
    interactive = true;   %the wrapper's own default (WARP, "interactive = true")
end

%--- 1. Is this a Gamma 15/16 run? ----------------------------------------
[tf,analysis,resolved] = psyrat_gamma_difftrt_selected(psyrat_prefs,psyrat_data);
if ~tf
    %Every other design: nothing changes and nothing is printed.
    return
end

P = psyrat_gamma_difftrt_policy();
p = psyrat_prefs.proc;
if analysis == 15
    analysis_name = 'ic_diff_dynrel_trt';
else
    analysis_name = 'ic_diff_dynrel_sserrvar_trt';
end

%--- 2. Development-only inputs (spec 3.1, item 8) ------------------------
%Fixed intercept prior centers: an optional field of priors.gamma that only
%psyrat_gamma_difftrt_centers reads. The wrapper forwards proc.priors to the
%engine whenever it differs from psyrat_default_priors, which it does as
%soon as this field is present.
fixed_centers_value = [];
if isfield(p,'priors') && isstruct(p.priors) && isscalar(p.priors) && ...
        isfield(p.priors,'gamma') && isstruct(p.priors.gamma) && ...
        isscalar(p.priors.gamma) && isfield(p.priors.gamma,'dynamic_trt_fixed_centers')
    fixed_centers_value = p.priors.gamma.dynamic_trt_fixed_centers;
end
fixed_centers = ~isempty(fixed_centers_value);
%The wall-clock cap: psyrat_gamma_difftrt_wait reads this variable for each
%stratum and treats a value that is empty after trimming as "no cap".
wall_cap_value = strtrim(getenv('PSYRAT_GAMMA_DIFFTRT_WALLCAP_SECONDS'));
wall_cap_set = ~isempty(wall_cap_value);
if interactive && (fixed_centers || wall_cap_set)
    used = {};
    if fixed_centers
        used{end+1} = 'fixed intercept prior centers (priors.gamma.dynamic_trt_fixed_centers)';
    end
    if wall_cap_set
        used{end+1} = 'a wall-clock cap (environment variable PSYRAT_GAMMA_DIFFTRT_WALLCAP_SECONDS)';
    end
    error('psyrat:gammaDiffTrt:devInputInteractive', ...
        ['Gamma analysis %d: the interactive path refuses development-only ' ...
        'inputs, and this run uses %s. Nothing was fitted. How to fix: remove ' ...
        '%s, or run headless with psyrat_run.'], analysis, strjoin(used,' and '), ...
        local_plural(numel(used),'it','them'));
end

%--- 3. Iteration counts (spec 3.3, "Shipped setting") --------------------
w0 = local_field(p,'nwarmup',[]);
s0 = local_field(p,'nsampling',[]);
if isfield(p,'iter_explicit') && ~isempty(p.iter_explicit)
    %psyrat_run records whether 'warmup' or 'sampling' was passed or read
    %from a sidecar (psyrat_run.m, the block after proc.family is set).
    explicit_rule = 'iter_explicit';
    explicit = logical(p.iter_explicit(1));
else
    %The GUI and hand-built preferences: counts equal to the toolbox
    %defaults were not chosen.
    explicit_rule = 'equal_to_psyrat_defaults';
    D = psyrat_defaults();
    explicit = ~(isequal(w0,D.proc.nwarmup) && isequal(s0,D.proc.nsampling));
end
if explicit
    setting_source = 'user';
else
    setting_source = 'shipped';
    psyrat_prefs.proc.nwarmup = P.sampler.num_warmup;
    psyrat_prefs.proc.nsampling = P.sampler.num_samples;
    psyrat_prefs.proc.niter = P.sampler.num_warmup + P.sampler.num_samples;
    fprintf(['\nGamma analysis %d: using the shipped sampler setting of %s warmup and ' ...
        '%s sampling iterations per chain (the toolbox default of %s + %s applies ' ...
        'to other designs). Pass iteration counts explicitly to fit other counts.\n'], ...
        analysis, ...
        local_count(P.sampler.num_warmup), local_count(P.sampler.num_samples), ...
        local_count(w0), local_count(s0));
end
if fixed_centers || wall_cap_set
    used = {};
    if fixed_centers
        used{end+1} = 'fixed intercept prior centers'; %#ok<AGROW>
    end
    if wall_cap_set
        used{end+1} = sprintf('a wall-clock cap of %s seconds per stratum',wall_cap_value); %#ok<AGROW>
    end
    fprintf(['\nGamma analysis %d: development-only input in use (%s). The result ' ...
        'records it.\n'], analysis, strjoin(used,'; '));
end

%--- 4. The run record ----------------------------------------------------
pp = psyrat_prefs.proc;
gstate = struct();
gstate.schema = 1;
gstate.policy_version = P.version;
gstate.analysis = analysis;
gstate.analysis_name = analysis_name;
gstate.resolved = resolved;
gstate.interactive = logical(interactive);
gstate.setting_source = setting_source;
gstate.explicit_rule = explicit_rule;
%Every value is wrapped in {} so that struct() builds a scalar whatever the
%value is (a cell value would otherwise make a struct array).
gstate.counts_before = struct('num_warmup',{w0},'num_samples',{s0});
gstate.requested = struct( ...
    'num_warmup',{local_field(pp,'nwarmup',[])}, ...
    'num_samples',{local_field(pp,'nsampling',[])}, ...
    'nchains',{local_field(pp,'nchains',[])}, ...
    'adapt_delta',{local_field(pp,'adapt_delta',[])}, ...
    'max_treedepth',{local_field(pp,'max_treedepth',[])}, ...
    'withinchain',{local_field(pp,'withinchain',[])}, ...
    'seed',{local_field(pp,'seed',[])});
gstate.chains_shipped = isequal(gstate.requested.nchains,P.sampler.nchains);
gstate.dev_inputs = struct('fixed_centers',fixed_centers, ...
    'fixed_centers_value',{fixed_centers_value}, ...
    'wall_cap_set',wall_cap_set,'wall_cap_value',wall_cap_value);
%A REPLAY OF A RUN ITS USER STOPPED: the number of the fit after which the
%recorded run was stopped, so that the replay stops there too
%(psyrat_gamma_difftrt_postfit, 'stopped_as_recorded'). Anything that is not
%a positive whole number is taken as "no recorded stop", and the policy
%alone decides, as in every run that is not such a replay.
gstate.stop_after_fit = [];
v = local_field(p,'gamma_stop_after_fit',[]);
if isnumeric(v) && isscalar(v) && isreal(v) && isfinite(v) && v >= 1 && v == round(v)
    gstate.stop_after_fit = double(v);
end
%One element per fit is appended by psyrat_gamma_difftrt_postfit, which
%builds every element from the same template.
gstate.attempts = [];
gstate.final_gate = [];
gstate.final_gate_timing = [];
gstate.gate_calls = 0;
gstate.final_decision = '';
%The fit side as installed now, at the start of the run (unit 9). Never
%throws; a failure leaves [] and the fit certificate is then refused.
try
    gstate.fit_files_at_start = psyrat_gamma_difftrt_certificate('fit_files');
catch
    gstate.fit_files_at_start = [];
end
end

% =========================================================================

function v = local_field(s,name,default)
%s.(name) when the field exists, else DEFAULT.
v = default;
if isstruct(s) && isfield(s,name)
    v = s.(name);
end
end

function txt = local_count(n)
%An iteration count with a thousands separator (5000 -> '5,000'); anything
%that is not a finite scalar is printed as it is.
if isnumeric(n) && isscalar(n) && isfinite(n) && n == round(n)
    txt = sprintf('%d',n);
    k = numel(txt) - 3;
    while k > 0 && ~(k == 1 && txt(1) == '-')
        txt = [txt(1:k) ',' txt(k+1:end)];
        k = k - 3;
    end
elseif isnumeric(n) || islogical(n)
    txt = mat2str(n);
else
    txt = '(not a number)';
end
end

function txt = local_plural(n,one,many)
if n == 1
    txt = one;
else
    txt = many;
end
end
