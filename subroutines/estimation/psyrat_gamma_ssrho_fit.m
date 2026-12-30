function [R, info] = psyrat_gamma_ssrho_fit(runfit, data, spec)
%PSYRAT_GAMMA_SSRHO_FIT The three stages of Gamma design 21 with their single retry.
%
%   [R, info] = psyrat_gamma_ssrho_fit(runfit, data, spec)
%
%Gamma design 21 estimates, for each participant, the generalizability (G)
%and dependability (D) of the difference between two events measured on the
%same trials at one visit, when the scores follow Gamma distributions whose
%means and residual SDs depend on a participant-level moderator and each
%participant has an own residual (Gaussian-copula) correlation between the
%two events. The method was fixed by a feasibility study before its
%evaluation; every setting comes from psyrat_gamma_ssrho_policy.
%
%The estimator has three stages:
%  1. Margins. An ordinary CmdStan fit of the Gamma location-scale model of
%     the two events, without any residual correlation (runfit does this).
%     Its saved draws are read from the chain files and must pass the
%     marginal checks (psyrat_gamma_ssrho_diagnostics).
%  2. Conditional hierarchy. For a fixed, equally spaced subset of the saved
%     draws, one joint draw of the population of participant correlations
%     and of every participant's correlation (psyrat_gamma_ssrho_stage2).
%  3. Components. For the same draws, the variance components of each
%     participant's difference score (psyrat_gamma_ssrho_stage3). G and D
%     for a chosen number of trial pairs are computed from them when the
%     result is summarized (psyrat_gamma_ssrho_rescore).
%
%THE SINGLE RETRY. The frozen rule allows one numerical retry per fit,
%shared by the stages, in this order:
%  - If the margins fail their checks, they are fitted once more with twice
%    the warmup and saved iterations, a higher target acceptance and a
%    different seed. That uses the retry. If they fail again there is no
%    result: stage 2 is not run.
%  - If stage 2 fails its numerical checks and the retry has not been used,
%    stage 2 is run once more on the same margins with twice as many
%    retained draws and the doubled grid. That uses the retry.
%  - If neither happened, the scorer may recompute unusable coefficients at
%    higher integration orders (see psyrat_gamma_ssrho_rescore).
%Nothing is ever fitted a third time, and a failed stage is reported as
%failed. It is not replaced by a fallback estimate.
%Only these failures spend the retry: margins whose draws fail their checks
%or whose output files are not usable output of the request, a CmdStan chain
%process that exits with a code from 1 to 128 (the frozen worker counts any
%positive exit code as a failed marginal attempt), and a conditional stage
%that raises psyrat_gamma_ssrho:stage2Numerical. Every other error stops the
%run with its own identifier: a fit that cannot be started, a chain stopped
%from outside (psyrat_gamma_ssrho:chainInterrupted), a chain that ended but
%was never loaded (psyrat_gamma_ssrho:chainNotLoaded), a chain file that
%cannot be opened, and any software or input error. A chain stopped from
%outside is recognized by its exit code, which is above 128 on Linux and
%macOS. On Windows the stopping program sets the code, and a code from 1 to
%128 there spends the retry instead; that case has not been tested on Windows.
%
%Inputs
% runfit - function handle, out = runfit(att). It runs one marginal fit with
%          the settings in the struct att and returns a struct with a field
%          files: a cell array with the path of each chain's CmdStan output
%          file, in chain order. It may also return a field failure: a text
%          that is not empty when a chain process exited with an error code
%          of its own (see psyrat_gamma_ssrho_wait). That attempt is then
%          counted as failed with this text, and files is not read. Other
%          fields are passed back untouched in info (the caller usually
%          returns its fit object there). att has the fields
%            number    1 for the first attempt, 2 for the retry
%            chains, warmup, saved, seed
%            delta     target acceptance (adapt delta)
%            max_depth tree-depth limit
%            init      initialization radius
%            sig_figs  significant figures of the output files
%          The chain files must exist when runfit returns and are read
%          before runfit is called again.
% data   - the Stan data struct of the fit: NOBS, NSUB, NTRL, KDIM, ID, TRL,
%          Xdim_vec, meas1, meas2, mu_offset, log_sigma_offset. Rows are
%          trial pairs: meas1(k) and meas2(k) are the two events on the same
%          trial of participant ID(k).
% spec   - struct of what the caller asked for:
%            seed     analysis seed (whole number)
%            chains   number of chains
%            warmup   warmup iterations per chain of the first attempt
%            saved    saved iterations per chain of the first attempt
%                     (at least 64, the most the second stage keeps)
%          and optionally
%            retry_seed  seed of the margins retry (default seed + 1)
%            ufun        handle u = ufun(chain, draw) that supplies the
%                        stage-2 uniforms in place of the built-in stream
%                        (used to replay an archived run). Default: the
%                        SHA-256 stream of psyrat_gamma_ssrho_uniform with
%                        the prefix 'psyrat-gamma21/<seed>'.
%            uniform_label  text recorded as the source of the uniforms
%                        when ufun is given
%            context     struct of facts about the run that this function
%                        cannot see and only records: default_priors
%                        (logical) and threaded (logical). The CmdStan
%                        version is never taken from here; it is read from
%                        the chain files (see evaluated below)
%            verbose     true to print one line per stage (default false)
%
%Outputs
% R    - struct stored by the caller as the Gamma 21 result of one stratum:
%   policy_version, freeze_sha256, cutoffs_sha256 - the frozen specification
%   status     - 'complete', 'margins_failed' or 'conditional_failed'
%   message    - '' or the reason there is no result
%   attempts   - struct array, one element per stage attempt, in order:
%                stage ('margins' or 'conditional'), attempt (1 or 2),
%                passed, error, detail (the stage's own record)
%   retried    - true when a margins or conditional retry was made, so the
%                scorer's higher-order retry is no longer available
%   margins    - record of the accepted (or last) margins attempt:
%                settings, files (name and SHA-256 per chain), header (the
%                sampler settings recorded in each file), diagnostics
%   input_sha256 - SHA-256 of the fitted data (see local_data_hash)
%   nsub, npairs (N-by-1 pairs per participant), fitted_pairs (NTRL)
%   evaluated  - whether the run matches the configuration the feasibility
%                study evaluated: one logical per criterion and matched.
%                Its field cmdstan_version is the version written in the
%                chain files of the last marginal attempt ('' when a file
%                does not record one or the files disagree). It is not a
%                criterion of matched, but the calibrated spread decision
%                is made only for draws from the build the cutoffs were
%                calibrated with or from a build that reproduced the
%                calibration (psyrat_gamma_ssrho_decision)
%   uniform_source - text naming the stream of the stage-2 uniforms
%   The remaining fields exist only when status is 'complete':
%   keys       - chain and draw (saved iteration) of each retained draw
%   linehash   - SHA-256 of the raw line of each retained draw
%   conditional - stage-2 record: statistic, retained, clipped, refinement,
%                half_difference, hyper_edge, person_edge, grid, ref_grid,
%                isretry
%   rho        - D-by-N participant correlations
%   hyper      - D-by-2 drawn population [location, spread] (Fisher-z scale)
%   mass       - D-by-nt spread-bin probabilities
%   par        - parameters of the retained draws that stage 3 needs
%   comp       - stage-3 components at the two base integration orders
%   z          - N-by-1 moderator value of each participant
% info - what the last call of runfit returned (for example the fit object
%        of the accepted margins).
%
%Rows of rho, hyper, mass, par and comp are the retained draws in chain
%order and, within a chain, in sampling order. They are identified by keys
%and linehash and are NOT aligned with any other stored set of draws.
%
%See also PSYRAT_GAMMA_SSRHO_POLICY, PSYRAT_GAMMA_SSRHO_DIAGNOSTICS,
%PSYRAT_GAMMA_SSRHO_STAGE2, PSYRAT_GAMMA_SSRHO_STAGE3,
%PSYRAT_GAMMA_SSRHO_RESCORE, PSYRAT_GAMMA_SSRHO_SUMMARY.

% SPDX-License-Identifier: GPL-3.0-or-later

P = psyrat_gamma_ssrho_policy();
spec = local_check_spec(spec);
[N, npairs] = local_check_data(data);
say = @(varargin) local_say(spec.verbose, varargin{:});

R = struct('policy_version', P.version, 'freeze_sha256', P.freeze_sha256, ...
    'cutoffs_sha256', P.cutoffs_sha256, 'status', 'margins_failed', 'message', '', ...
    'attempts', struct('stage', {}, 'attempt', {}, 'passed', {}, 'error', {}, 'detail', {}), ...
    'retried', false, 'margins', [], 'input_sha256', local_data_hash(data), ...
    'nsub', N, 'npairs', npairs, 'fitted_pairs', double(data.NTRL), ...
    'evaluated', local_evaluated(P, spec, N, npairs, data), ...
    'uniform_source', spec.uniform_label);
info = [];

%--- Stage 1: margins, with at most one refit --------------------------------
used = false;        % has the single retry been used?
chains = [];
for number = 1:2
    att = local_attempt(P, spec, number);
    say('Gamma 21 margins, attempt %d: %d warmup and %d saved iterations per chain, target acceptance %.2f.', ...
        number, att.warmup, att.saved, att.delta);
    [M, chains, info, record] = local_margins(runfit, att, P);
    R.attempts(end + 1) = struct('stage', 'margins', 'attempt', number, ...
        'passed', M.passed, 'error', local_reason(M), 'detail', M);
    R.margins = record;
    %The CmdStan version written in the chain files is the record of what
    %produced the draws, and the calibrated spread decision depends on it.
    %Each attempt replaces it, so it always belongs to the files of the
    %last attempt ('' when they do not all record one version).
    R.evaluated.cmdstan_version = local_stan_version(record);
    if M.passed
        break
    end
    say('The margins did not pass their checks (%s).', local_reason(M));
    used = true;
end
R.retried = used;
if ~M.passed
    R.message = ['The marginal fit did not pass its checks on the first attempt or on the single retry, ' ...
        'so no participant correlation, G or D is reported. Last reason: ' local_reason(M) '.'];
    return
end

%--- Stage 2: conditional hierarchy, with the retry if it is still unused ----
R.status = 'conditional_failed';
names = chains(1).names;
if isempty(spec.ufun)
    prefix = sprintf('psyrat-gamma21/%d', spec.seed);
    pairskey = double(data.NTRL);
    ufun = @(c, j) psyrat_gamma_ssrho_uniform(prefix, pairskey, c, j, 0:N);
else
    ufun = spec.ufun;
end
accepted = [];
for stage = 1:2
    isretry = stage == 2;
    say('Gamma 21 conditional stage, attempt %d.', stage);
    %Stage 2 turns its own numerical failures
    %(psyrat_gamma_ssrho:stage2Numerical) into a failed result, which the
    %retry rule below handles. Any other error is a software or input fault:
    %it is not caught here and stops the run with its own identifier. The
    %frozen worker also retried four Python error classes (floating point,
    %assertion, value, index) raised anywhere in its conditional stage. MATLAB
    %errors do not map onto those classes, so only the stage's own numerical
    %checks spend the retry here.
    if isretry
        count = P.cond.retry_thin;
    else
        count = P.cond.thin;
    end
    sel = psyrat_gamma_ssrho_thin(att.saved, count);
    [rows, keys, linehash] = local_retained(chains, sel);
    par = psyrat_gamma_ssrho_params(names, rows, data);
    S = psyrat_gamma_ssrho_stage2(par, keys, data, ufun, P.cond, isretry);
    if S.passed && S.retained ~= numel(chains) * count
        %Cannot happen with the thinning rule above; kept as the frozen
        %method's own count check.
        S.passed = false;
        S.error = sprintf('Stage 2 retained %d draws; %d were expected.', S.retained, numel(chains) * count);
    end
    failure = S.error;
    R.attempts(end + 1) = struct('stage', 'conditional', 'attempt', stage, ...
        'passed', S.passed, 'error', failure, 'detail', local_conditional_record(S, isretry));
    if S.passed
        accepted = S;
        break
    end
    say('The conditional stage did not pass (%s).', failure);
    if used
        break
    end
    used = true;
end
R.retried = used;
if isempty(accepted)
    R.message = ['The conditional stage did not pass its numerical checks and the single retry was ' ...
        'already used or also failed, so no participant correlation, G or D is reported. Last reason: ' ...
        failure '.'];
    return
end

%--- Stage 3: components of each participant's difference score ---------------
say('Gamma 21 components for %d retained draws and %d participants.', size(accepted.rho, 1), N);
comp = psyrat_gamma_ssrho_stage3(par, accepted.rho, P.score.orders);
R.status = 'complete';
R.keys = keys;
R.linehash = linehash;
R.conditional = local_conditional_record(accepted, isretry);
R.rho = accepted.rho;
R.hyper = accepted.hyper;
R.mass = accepted.mass;
R.par = struct('alpha', par.alpha, 'own', par.own, 'sd', par.sd, 'sd_id', par.sd_id, ...
    'sd_trl', par.sd_trl, 'cor_p', par.cor_p, 'cor_i', par.cor_i);
R.comp = comp;
R.z = par.z;
end

%==============================================================================
function spec = local_check_spec(spec)
%Checks the caller's request and fills the optional fields.
for need = {'seed', 'chains', 'warmup', 'saved'}
    v = [];
    if isfield(spec, need{1}), v = spec.(need{1}); end
    if ~(isnumeric(v) && isscalar(v) && isfinite(v) && v == fix(v) && v >= 0)
        error('psyrat_gamma_ssrho:fitSpec', ...
            'spec.%s must be a whole number that is not negative.', need{1});
    end
    spec.(need{1}) = double(v);
end
if spec.chains < 2
    error('psyrat_gamma_ssrho:fitSpec', ...
        ['Gamma design 21 needs at least two chains: its marginal checks compare chains, ' ...
        'and none can be made on a single one.']);
end
%The GUI's Preferences accept 0 warmup iterations and any positive number of
%sampling iterations, so the two refusals below name the GUI field as well as
%the option of psyrat_run and psyrat_computevarcomp ('warmup', 'sampling').
if spec.warmup < 1
    error('psyrat_gamma_ssrho:fitSpec', ...
        ['Gamma design 21 needs at least 1 warmup iteration per chain. How to fix: in the ' ...
        'GUI, open Preferences and set "Warmup iterations:" to at least 1; in a script, ' ...
        'pass ''warmup'' with a value of at least 1.']);
end
%The conditional stage keeps a fixed number of saved iterations per chain,
%and twice as many if it has to be repeated on the same margins. A request
%that cannot supply them is refused here, before any fit is run.
P = psyrat_gamma_ssrho_policy();
if spec.saved < P.cond.retry_thin
    error('psyrat_gamma_ssrho:fitSpec', ...
        ['Gamma design 21 needs at least %d saved iterations per chain (%d were requested): ' ...
        'its second stage keeps %d of them per chain, and %d if that stage is repeated. ' ...
        'How to fix: in the GUI, open Preferences and set "Sampling iterations:" to at ' ...
        'least %d; in a script, pass ''sampling'' with a value of at least %d.'], ...
        P.cond.retry_thin, spec.saved, P.cond.thin, P.cond.retry_thin, P.cond.retry_thin, ...
        P.cond.retry_thin);
end
defaults = struct('retry_seed', spec.seed + 1, 'ufun', [], 'uniform_label', '', ...
    'context', struct(), 'verbose', false);
for name = fieldnames(defaults)'
    if ~isfield(spec, name{1}) || (isempty(spec.(name{1})) && ~strcmp(name{1}, 'ufun'))
        spec.(name{1}) = defaults.(name{1});
    end
end
if isempty(spec.ufun)
    spec.uniform_label = sprintf('SHA-256 key stream psyrat-gamma21/%d', spec.seed);
elseif ~isa(spec.ufun, 'function_handle')
    error('psyrat_gamma_ssrho:fitSpec', 'spec.ufun must be a function handle.');
elseif isempty(spec.uniform_label)
    spec.uniform_label = 'supplied by the caller';
end
if spec.retry_seed == spec.seed
    error('psyrat_gamma_ssrho:fitSpec', 'The retry seed must differ from the seed of the first attempt.');
end
end

function [N, npairs] = local_check_data(data)
%The data must be complete trial pairs of positive scores, with a moderator
%that is one value per participant. These are properties of the input, so
%they are refused here, before any fit, and are never counted as a failed
%stage.
for need = {'NSUB', 'NTRL', 'KDIM', 'ID', 'TRL', 'Xdim_vec', 'meas1', 'meas2', 'mu_offset', 'log_sigma_offset'}
    if ~isfield(data, need{1})
        error('psyrat_gamma_ssrho:fitData', 'The data struct has no field %s.', need{1});
    end
end
N = double(data.NSUB);
id = double(data.ID(:));
n = numel(id);
if double(data.KDIM) ~= 1 || numel(data.Xdim_vec) ~= n
    error('psyrat_gamma_ssrho:fitData', ...
        'Gamma design 21 takes exactly one moderator, with one value per data row.');
end
if numel(data.meas1) ~= n || numel(data.meas2) ~= n || numel(data.TRL) ~= n
    error('psyrat_gamma_ssrho:fitData', ...
        'The two events, the participant index and the trial index must have one value per trial pair.');
end
y = [double(data.meas1(:)); double(data.meas2(:))];
if any(~isfinite(y)) || any(y <= 0)
    error('psyrat_gamma_ssrho:fitData', ...
        'Every score must be a positive finite number under the Gamma family.');
end
if any(id ~= fix(id)) || any(id < 1) || any(id > N)
    error('psyrat_gamma_ssrho:fitData', 'Participant indices must be whole numbers from 1 to NSUB.');
end
npairs = accumarray(id, 1, [N 1]);
%Among its trial-count checks, preflight refuses only data in which no
%participant has a trial of each event, and a low median count per cell
%draws only a warning, so a participant with one trial of each event reaches
%this check from the GUI too; the message says what to change.
%Trials are paired by position, so pairs = trials of each event.
if any(npairs < 2)
    error('psyrat_gamma_ssrho:fitData', ...
        ['Every participant needs at least two trial pairs to have a residual correlation; ' ...
        '%d participant(s) contribute fewer than two. How to fix: remove the participants ' ...
        'with fewer than two trials of each event from the data.'], sum(npairs < 2));
end
z = double(data.Xdim_vec(:));
if any(~isfinite(z)) || any(accumarray(id, z, [N 1], @(v) max(v) - min(v)) ~= 0)
    error('psyrat_gamma_ssrho:fitData', ...
        'The moderator must be one finite value per participant.');
end
end

function att = local_attempt(P, spec, number)
%Sampler settings of the first attempt (1) and of the single retry (2).
att = struct('number', number, 'chains', spec.chains, 'warmup', spec.warmup, ...
    'saved', spec.saved, 'seed', spec.seed, 'delta', P.sampler.adapt_delta, ...
    'max_depth', P.sampler.max_depth, 'init', P.sampler.init_radius, ...
    'sig_figs', P.sampler.sig_figs);
if number == 2
    att.warmup = P.sampler.retry_iter_factor * spec.warmup;
    att.saved = P.sampler.retry_iter_factor * spec.saved;
    att.delta = P.sampler.retry_adapt_delta;
    att.seed = spec.retry_seed;
end
end

function [M, chains, info, record] = local_margins(runfit, att, P)
%Runs one marginal fit, reads its chain files and applies the marginal
%checks. These are properties of this attempt's output, so each is a failed
%attempt with its reason and nothing is raised; the retry rule decides what
%follows: a chain process that exited with an error code of its own (runfit
%reports it in failure), too few chain files, a file whose header or rows
%are not CmdStan output, a header that does not match the request, and a
%failed check. Everything else passes on with its own identifier and spends
%no retry: a fit that cannot be run at all (CmdStan missing, a model that
%does not compile, a chain stopped from outside or never loaded), a chain
%file that cannot be opened, and any other error while reading the files.
M = psyrat_gamma_ssrho_diagnostics(struct([]), P.diag);   % the "no files" record
chains = [];
record = struct('settings', att, 'files', struct('name', {}, 'sha256', {}), ...
    'header', {{}}, 'diagnostics', M);
info = runfit(att);
if isstruct(info) && isfield(info, 'failure') && ~isempty(info.failure)
    M.error = info.failure;
    M.reasons = {'chain exit'};
    record.diagnostics = M;
    return
end
try
    files = info.files;
    if ~iscell(files) || numel(files) ~= att.chains
        error('psyrat_gamma_ssrho:fitFiles', ...
            'The fit returned %d chain files; %d chains were requested.', numel(files), att.chains);
    end
    for c = 1:numel(files)
        one = psyrat_gamma_ssrho_csvrows(files{c});
        if c == 1
            chains = one;
        else
            chains(c) = one; %#ok<AGROW>
        end
        [~, name, ext] = fileparts(files{c});
        record.files(c) = struct('name', [name ext], 'sha256', one.sha256);
        record.header{c} = one.meta;
    end
catch err
    if ~any(strcmp(err.identifier, {'psyrat_gamma_ssrho:fitFiles', ...
            'psyrat_gamma_ssrho:csvHeader', 'psyrat_gamma_ssrho:csvRow'}))
        rethrow(err);
    end
    M.error = sprintf('The output of the marginal fit could not be used: %s (%s)', err.message, err.identifier);
    M.reasons = {'files'};
    record.diagnostics = M;
    chains = [];
    return
end
problem = local_check_header(chains, att);
if ~isempty(problem)
    M.error = problem;
    M.reasons = {'files'};
else
    M = psyrat_gamma_ssrho_diagnostics(chains, P.diag, struct('saved', att.saved, 'seed', att.seed));
end
record.diagnostics = M;
end

function problem = local_check_header(chains, att)
%The settings recorded in each output file must be the ones this attempt
%asked for. A file from another run, or a setting that did not reach
%CmdStan, would otherwise be analyzed as if it were this fit.
problem = '';
want = {'num_samples', att.saved; 'num_warmup', att.warmup; 'delta', att.delta; ...
    'max_depth', att.max_depth; 'init', att.init; 'sig_figs', att.sig_figs};
for c = 1:numel(chains)
    meta = chains(c).meta;
    %Chain c of the request must be chain c of the files: the retained
    %draws are identified by chain number, and the stage-2 uniforms are
    %keyed by it.
    if ~isfield(meta, 'id') || str2double(meta.id) ~= c
        problem = sprintf('The output file in position %d does not record chain id %d.', c, c);
        return
    end
    for k = 1:size(want, 1)
        name = want{k, 1};
        if ~isfield(meta, name)
            problem = sprintf('The output file of chain %d does not record the setting %s.', c, name);
            return
        end
        got = str2double(meta.(name));
        if ~(abs(got - want{k, 2}) <= 1e-12 * max(1, abs(want{k, 2})))
            problem = sprintf('The output file of chain %d records %s = %s; %g was requested.', ...
                c, name, meta.(name), want{k, 2});
            return
        end
    end
    if isfield(meta, 'save_warmup') && ~any(strcmp(meta.save_warmup, {'false', '0'}))
        problem = sprintf('The output file of chain %d also holds warmup draws.', c);
        return
    end
    if isfield(meta, 'thin') && str2double(meta.thin) ~= 1
        problem = sprintf('The output file of chain %d was thinned by CmdStan (thin = %s).', c, meta.thin);
        return
    end
end
end

function version = local_stan_version(record)
%The CmdStan version recorded in the chain files of one marginal attempt,
%as 'major.minor.patch'. Empty when a file does not record it or when the
%files disagree, so that nothing is stated that the files do not all show.
version = '';
found = cell(1, numel(record.header));
for c = 1:numel(record.header)
    meta = record.header{c};
    part = cell(1, 3);
    names = {'stan_version_major', 'stan_version_minor', 'stan_version_patch'};
    for k = 1:3
        if ~isstruct(meta) || ~isfield(meta, names{k}) || isempty(regexp(meta.(names{k}), '^\d+$', 'once'))
            return
        end
        part{k} = meta.(names{k});
    end
    found{c} = strjoin(part, '.');
end
if ~isempty(found) && all(strcmp(found, found{1}))
    version = found{1};
end
end

function [rows, keys, linehash] = local_retained(chains, sel)
%The retained draws of every chain, in chain order and then sampling order,
%with the chain and saved iteration of each and the hash of its raw line.
C = numel(chains);
n = numel(sel);
rows = zeros(C * n, numel(chains(1).names));
keys = struct('chain', zeros(C * n, 1), 'draw', zeros(C * n, 1));
linehash = cell(C * n, 1);
for c = 1:C
    at = (c - 1) * n + (1:n);
    rows(at, :) = chains(c).draws(sel, :);
    keys.chain(at) = c;
    keys.draw(at) = sel(:);
    linehash(at) = chains(c).linehash(sel);
end
end

function rec = local_conditional_record(S, isretry)
%The part of a stage-2 result that is kept in the attempt list.
rec = struct('isretry', isretry, 'statistic', NaN, 'retained', NaN, 'clipped', NaN, ...
    'refinement', NaN, 'half_difference', NaN, 'hyper_edge', NaN, 'person_edge', NaN, ...
    'grid', [], 'ref_grid', []);
for name = fieldnames(rec)'
    if isfield(S, name{1}) && ~strcmp(name{1}, 'isretry')
        rec.(name{1}) = S.(name{1});
    end
end
end

function ev = local_evaluated(P, spec, N, npairs, data)
%Does this run match the configuration the feasibility study evaluated?
%One logical per criterion, and matched when all hold. The calibrated
%spread cutoffs apply only when matched is true, and only to draws from the
%build they were calibrated with or from a build that reproduced the
%calibration (psyrat_gamma_ssrho_decision).
E = P.evaluated;
balanced = all(npairs == npairs(1)) && npairs(1) == double(data.NTRL);
ctx = spec.context;
flag = @(name, default) local_field(ctx, name, default);
ev = struct();
ev.participants = N == E.nsub;
ev.complete_pairs = balanced && any(npairs(1) == E.pairs);
ev.chains = spec.chains == E.chains;
ev.warmup = spec.warmup == E.warmup;
ev.saved = spec.saved == E.saved;
%Unknown facts count as not matched: the label must not claim more than
%the caller established.
ev.default_priors = isequal(flag('default_priors', false), true);
ev.unthreaded = isequal(flag('threaded', true), false);
ev.matched = ev.participants && ev.complete_pairs && ev.chains && ev.warmup && ev.saved && ...
    ev.default_priors && ev.unthreaded;
ev.pairs = NaN;
if balanced
    ev.pairs = npairs(1);
end
%Filled from the chain files of each marginal attempt, never from the
%caller: it decides whether the calibrated cutoffs apply.
ev.cmdstan_version = '';
end

function v = local_field(s, name, default)
v = default;
if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
    v = s.(name);
end
end

function hex = local_data_hash(data)
%SHA-256 of the fitted data, so a result can be tied to its input. The
%bytes are the IEEE doubles, in this order, of: NSUB, NTRL, the row count,
%then ID, TRL, the moderator, event 1, event 2, the two location offsets
%and the two log-SD offsets, each as a column.
col = @(x) double(x(:));
v = [col(data.NSUB); col(data.NTRL); numel(data.ID); col(data.ID); col(data.TRL); ...
    col(data.Xdim_vec); col(data.meas1); col(data.meas2); col(data.mu_offset); ...
    col(data.log_sigma_offset)];
hex = psyrat_gamma_ssrho_sha256(typecast(v, 'uint8'));
end

function text = local_reason(M)
%One line that says why a margins attempt failed ('' when it passed).
text = '';
if M.passed
    return
end
if ~isempty(M.error)
    text = M.error;
else
    text = strjoin(M.reasons, ', ');
end
end

function local_say(verbose, varargin)
if verbose
    fprintf([varargin{1} '\n'], varargin{2:end});
end
end
