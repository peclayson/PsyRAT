function summary = psyrat_gamma_ssrho_summary(REL, varargin)
%PSYRAT_GAMMA_SSRHO_SUMMARY Summary of a Gamma design 21 result.
%
%   summary = psyrat_gamma_ssrho_summary(REL)
%   summary = psyrat_gamma_ssrho_summary(REL, 'CI', .95, 'obs', [], 'ngrid', 25)
%
%Gamma design 21 estimates, for each participant, the generalizability (G)
%and dependability (D) of the difference between two events measured on the
%same trials at one visit, with Gamma-distributed scores, a participant-level
%moderator, and one residual (Gaussian-copula) correlation per participant.
%Its result is stored in REL.out.ssrho by psyrat_gamma_ssrho_fit. This
%function turns that stored result into the summary struct that the dynamic
%reliability viewer, the report and the table exports read, so a Gamma 21
%result opens in the same places as the other dynamic designs.
%psyrat_dynrel_summary hands every result that carries REL.out.ssrho to this
%function.
%
%WHAT IS REPORTED
% - A table with one row per participant: G and D of a difference of n
%   trial pairs, each with its posterior median and a central interval.
%   By default n is 24 for every participant: the score length the
%   feasibility study evaluated in both of its arms, which fitted 24 and 40
%   pairs. With 'obs' it is each participant's own number of observed pairs
%   ('observed') or one number for everyone. The record stores the scored
%   and the fitted lengths side by side.
% - The posterior median of the population spread (SD, on the Fisher-z
%   scale) of the participants' residual correlations, and whether it
%   exceeds the calibrated cutoff. The cutoffs exist only for the
%   configuration the feasibility study evaluated and hold only for draws
%   from the CmdStan build they were calibrated with or from a build that
%   reproduced the calibration (psyrat_gamma_ssrho_decision). Outside either limit the flag reads
%   'not_calibrated' and the limits that apply are named.
% - Whether the run matched that evaluated configuration.
%
%WHAT IS NOT REPORTED, AND WHY
% - No reliability curve over the moderator. The feasibility study
%   evaluated participant coefficients, not a typical-person or
%   population curve, so the surface fields are filled with NaN.
% - No intraclass correlations and no standard errors of measurement. The
%   frozen method defines validity rules for G and D only. Those table
%   columns are NaN. (G for one pair is available with 'obs', 1.)
% - Nothing at all when a stage of the fit failed. The table then holds NaN
%   for every participant and summary.ssrho.message says which stage failed.
%   A failed stage is never replaced by a fallback estimate.
% - A median or an interval end point that cannot be resolved is NaN. A
%   coefficient of a retained draw is usable when it agrees at two
%   integration orders. A draw that is not usable could lie anywhere in
%   [0, 1], and a quantile is reported only when it is the same whichever
%   end such draws are put at (psyrat_gamma_ssrho_score).
%
%Inputs
% REL - result struct of psyrat_computevarcomp for Gamma analysis 21:
%       REL.out.ssrho (one stratum), REL.out.ssinfo, REL.out.labels,
%       REL.dim_names.
%
%Optional name-value inputs
% CI    - width of the central intervals, in (0, 1). Default .95.
% obs   - number of trial pairs of the scored difference. Default [] (or an
%         empty text) scores every participant at 24 pairs, the length the
%         feasibility study evaluated. 'observed' (any letter case, as text
%         or string) scores each participant at their own number of
%         observed pairs. One positive number is used for every participant;
%         it is rounded to a whole number of at least 1, as
%         psyrat_dynrel_summary does for the other dynamic designs.
% ngrid - number of points of the (empty) moderator axis. Default 25.
% Other options of psyrat_dynrel_summary are accepted and have no effect.
%
%Output: struct summary, with the fields of psyrat_dynrel_summary
% ndim (1), dim_names, ci, marginal (0), isgamma (true), isgamma_ls (true),
% surface_target (''), gamma_target ([]), d_occasion_notice (''),
% copula_labels ([]), dod_labels ([])
% ssrho  - the Gamma 21 record:
%   status, message      - 'complete', or which stage failed and why
%   policy_version       - the frozen specification the result was computed under
%   retried              - whether the fit used its single retry
%   retained             - number of retained draws (0 when not complete)
%   evaluated            - the evaluated-configuration record of the fit
%   score_pairs          - N-by-1 pairs each participant was scored at
%   score_pairs_source   - 'default' (24 pairs), 'observed' or 'obs'
%   fitted_pairs         - N-by-1 complete trial pairs each participant
%                          contributed to the fit
%   spread               - struct: statistic, ll, ul, pairs, cutoff, flag
%                          ('detected', 'not_detected', 'not_calibrated' or
%                          'unavailable'), limits (why no decision is made:
%                          'configuration', 'cmdstan_version' or
%                          'cmdstan_version_unknown'), cmdstan_version (the
%                          build of the draws, '' when not recorded),
%                          calibration_cmdstan_version, location (median,
%                          ll, ul)
%   rho                  - struct: pt, ll, ul (1-by-N medians and interval
%                          end points of the participant correlations)
%   unusable_first, unusable_final, recomputed, can_retry - scorer counts
%   unresolved           - struct: G and D, the number of participants with
%                          a median or an end point that is not resolved
% strata - one stratum: label, obs, obs_ev, nocc, z1, z2, G, D, ICCg, ICCd,
%          sige_pt, varcomp, ssrel_table, quaddiag, rescov_diag,
%          copula_flags, dod_flags
%
%See also PSYRAT_GAMMA_SSRHO_FIT, PSYRAT_GAMMA_SSRHO_RESCORE,
%PSYRAT_GAMMA_SSRHO_LINES, PSYRAT_DYNREL_SUMMARY.

% SPDX-License-Identifier: GPL-3.0-or-later

ciperc = psyrat_opt(varargin, 'CI', .95);
ngrid = psyrat_opt(varargin, 'ngrid', 25);
obs_in = psyrat_opt(varargin, 'obs', []);
if ~(isnumeric(ciperc) && isscalar(ciperc) && ciperc > 0 && ciperc < 1)
    error('psyrat_gamma_ssrho:summaryCI', ...
        'The interval width (''CI'') must lie strictly between 0 and 1.');
end
if ~(isnumeric(ngrid) && isscalar(ngrid) && ngrid == fix(ngrid) && ngrid >= 2)
    error('psyrat_gamma_ssrho:summaryGrid', '''ngrid'' must be a whole number of at least 2.');
end
%The score length is asked for in one of three ways: nothing (the default,
%the length the feasibility study evaluated), the word 'observed', or one
%positive number.
P = psyrat_gamma_ssrho_policy();
if isstring(obs_in) && isscalar(obs_in)
    obs_in = char(obs_in);
end
if isempty(obs_in)
    obs_mode = 'default';
elseif ischar(obs_in) && isrow(obs_in) && strcmpi(strtrim(obs_in), 'observed')
    obs_mode = 'observed';
elseif isnumeric(obs_in) && isscalar(obs_in) && isreal(obs_in) && isfinite(obs_in) && obs_in > 0
    obs_mode = 'obs';
else
    error('psyrat_gamma_ssrho:summaryObs', ...
        ['For Gamma analysis 21, ''obs'' is the number of trial pairs of the scored difference: ' ...
        '[] for the default (%d pairs, the length the feasibility study evaluated), ''observed'' for ' ...
        'each participant''s own number of observed pairs, or one positive number.'], ...
        P.evaluated.score_pairs);
end

%--- The stored result --------------------------------------------------------
if ~isfield(REL, 'out') || ~isstruct(REL.out) || ~isfield(REL.out, 'ssrho')
    error('psyrat_gamma_ssrho:summaryInput', 'The result holds no Gamma analysis 21 record (REL.out.ssrho).');
end
ss = REL.out.ssrho;
if iscell(ss)
    if numel(ss) ~= 1
        error('psyrat_gamma_ssrho:summaryInput', ...
            'Gamma analysis 21 supports a single stratum; this result holds %d.', numel(ss));
    end
    ss = ss{1};
end
N = double(ss.nsub);
ssinfo = REL.out.ssinfo{1};
%Row r of the participant table must be participant index r of the fit,
%and must describe the same data. Both are checked, so that a coefficient
%can never be printed beside another participant's label.
if height(ssinfo) ~= N || ~isequal(double(ssinfo.id2(:)'), 1:N)
    error('psyrat_gamma_ssrho:summaryMapping', ...
        'The participant table of the result does not list participant indices 1 to %d in order.', N);
end
if ~isequal(double(ssinfo.trls1(:)), double(ss.npairs(:))) || ...
        ~isequal(double(ssinfo.trls2(:)), double(ss.npairs(:)))
    error('psyrat_gamma_ssrho:summaryMapping', ...
        'The participant table and the fitted data disagree about the number of trial pairs per participant.');
end
complete = strcmp(ss.status, 'complete');
if complete && any(abs(double(ssinfo.z1(:)) - ss.z(:)) > 1e-12)
    error('psyrat_gamma_ssrho:summaryMapping', ...
        'The participant table and the fitted data disagree about the moderator values.');
end

%--- Participant G and D -------------------------------------------------------
%The feasibility study scored a future difference of 24 pairs in both of its
%arms (24 and 40 fitted pairs), so that length is the default whatever was
%fitted. The fitted length is kept beside it.
fitted_pairs = double(ss.npairs(:));
switch obs_mode
    case 'default'
        score_pairs = repmat(P.evaluated.score_pairs, N, 1);
    case 'observed'
        score_pairs = fitted_pairs;
    otherwise
        %A whole number of pairs, at least one: the rule psyrat_dynrel_summary
        %applies to 'obs' for every other dynamic design.
        score_pairs = repmat(max(1, round(double(obs_in))), N, 1);
end
source = obs_mode;
q = nan(3, N, 2);
%The calibrated decision about between-participant variation, or the limits
%of the calibration that keep it from being made.
decision = psyrat_gamma_ssrho_decision(ss);
rec = struct('status', ss.status, 'message', ss.message, 'policy_version', ss.policy_version, ...
    'retried', ss.retried, 'retained', 0, 'evaluated', ss.evaluated, ...
    'score_pairs', score_pairs, 'score_pairs_source', source, 'fitted_pairs', fitted_pairs, ...
    'spread', struct('statistic', NaN, 'll', NaN, 'ul', NaN, 'pairs', ss.evaluated.pairs, ...
    'cutoff', decision.cutoff, 'flag', decision.flag, 'limits', {decision.limits}, ...
    'cmdstan_version', decision.cmdstan_version, ...
    'calibration_cmdstan_version', decision.calibration_cmdstan_version, ...
    'location', struct('median', NaN, 'll', NaN, 'ul', NaN)), ...
    'rho', struct('pt', nan(1, N), 'll', nan(1, N), 'ul', nan(1, N)), ...
    'unusable_first', NaN, 'unusable_final', NaN, 'recomputed', NaN, 'can_retry', false, ...
    'unresolved', struct('G', NaN, 'D', NaN));
varcomp = table(cell(0, 1), cell(0, 1), zeros(0, 1), zeros(0, 1), zeros(0, 1), ...
    'VariableNames', {'component', 'symbol', 'estimate', 'ci_lower', 'ci_upper'});
probs = [(1 - ciperc) / 2, 0.5, 1 - (1 - ciperc) / 2];
if complete
    sc = psyrat_gamma_ssrho_rescore(ss, score_pairs, ciperc);
    q = sc.q;
    rec.retained = size(ss.rho, 1);
    rec.unusable_first = sc.first_bad;
    rec.unusable_final = sc.final_bad;
    rec.recomputed = sc.recomputed;
    rec.can_retry = sc.can_retry;
    rec.unresolved = struct('G', nnz(any(isnan(q(:, :, 1)), 1)), 'D', nnz(any(isnan(q(:, :, 2)), 1)));

    %Participant correlations: median and interval of the retained draws.
    rq = local_quantile(ss.rho, probs);
    rec.rho = struct('pt', rq(2, :), 'll', rq(1, :), 'ul', rq(3, :));

    %Population spread. Its median is the detection statistic the fit
    %stored. The interval end points are read off the same distribution:
    %the equal-weight mixture, over retained draws, of the spread-bin
    %probabilities. The median is recomputed here only to confirm that the
    %stored draws and the stored statistic belong together.
    sq = local_mixture_quantile(ss.mass, P.cond.sd_max, probs);
    if ~(abs(sq(2) - ss.conditional.statistic) <= 1e-12)
        error('psyrat_gamma_ssrho:summaryInconsistent', ...
            ['The stored spread statistic (%.15g) is not the median of the stored spread ' ...
            'probabilities (%.15g). The result has been altered or is damaged.'], ...
            ss.conditional.statistic, sq(2));
    end
    lq = local_quantile(ss.hyper(:, 1), probs);
    rec.spread.statistic = ss.conditional.statistic;
    rec.spread.ll = sq(1);
    rec.spread.ul = sq(3);
    rec.spread.location = struct('median', lq(2), 'll', lq(1), 'ul', lq(3));

    name = {'Population location of the participant residual correlations (Fisher z; one draw per retained draw)'; ...
        'Population spread (SD) of the participant residual correlations (Fisher z)'};
    sym = {'mu_h(copula)'; 'tau_h(copula)'};
    varcomp = table(name, sym, [lq(2); rec.spread.statistic], [lq(1); sq(1)], [lq(3); sq(3)], ...
        'VariableNames', {'component', 'symbol', 'estimate', 'ci_lower', 'ci_upper'});
end

%--- Participant table, in the column layout of the other dynamic designs ------
T = ssinfo;
T.gen_pt = q(2, :, 1)'; T.gen_ll = q(1, :, 1)'; T.gen_ul = q(3, :, 1)';
T.dep_pt = q(2, :, 2)'; T.dep_ll = q(1, :, 2)'; T.dep_ul = q(3, :, 2)';
blank = nan(N, 1);
for name = {'iccg', 'iccd', 'sem_gen', 'sem_dep'}
    for suffix = {'pt', 'll', 'ul'}
        T.([name{1} '_' suffix{1}]) = blank;
    end
end

%--- The stratum, with an empty moderator curve --------------------------------
z = double(ssinfo.z1(:));
lo = min(z); hi = max(z);
if ~(hi > lo)
    %A moderator without variation still needs an axis the viewer can draw.
    lo = lo - 0.5; hi = hi + 0.5;
end
nothing = struct('ll', nan(1, ngrid), 'pt', nan(1, ngrid), 'ul', nan(1, ngrid));
st = struct();
st.label = REL.out.labels{1};
%The stratum's score length: the one asked for, or the median of the
%participants' own, as a whole number (as the other dynamic designs report
%it; the figure title prints it). Each participant's own score length is in
%summary.ssrho.score_pairs.
st.obs = max(1, round(median(score_pairs)));
st.obs_ev = [];
st.nocc = [];
st.z1 = linspace(lo, hi, ngrid);
st.z2 = [];
st.G = nothing; st.D = nothing; st.ICCg = nothing; st.ICCd = nothing;
st.sige_pt = [];
st.varcomp = varcomp;
st.ssrel_table = T;
st.quaddiag = [];
st.rescov_diag = [];
st.copula_flags = [];
st.dod_flags = [];

summary = struct();
summary.ndim = 1;
summary.dim_names = REL.dim_names;
summary.ci = ciperc;
summary.marginal = 0;
summary.isgamma = true;
summary.isgamma_ls = true;
summary.surface_target = '';
summary.gamma_target = [];
summary.d_occasion_notice = '';
summary.copula_labels = [];
summary.dod_labels = [];
summary.ssrho = rec;
summary.strata = st;
end

%==============================================================================
function q = local_mixture_quantile(masses, sd_max, probs)
%Quantiles of the equal-weight mixture of the retained draws' spread
%distributions: average the bin probabilities, accumulate, and invert
%between bin edges by linear interpolation. This is the construction of the
%detection statistic in psyrat_gamma_ssrho_stage2, evaluated at other
%probabilities as well.
mass = mean(masses, 1);
cdf = [0, cumsum(mass / sum(mass))];
nt = numel(mass);
edges = (0:nt) * (sd_max / nt);
edges(end) = sd_max;
q = zeros(1, numel(probs));
for k = 1:numel(probs)
    x = probs(k);
    j = find(cdf <= x, 1, 'last');
    if j == nt + 1 || cdf(j) == x
        q(k) = edges(j);
    else
        slope = (edges(j + 1) - edges(j)) / (cdf(j + 1) - cdf(j));
        q(k) = slope * (x - cdf(j)) + edges(j);
    end
end
end

function q = local_quantile(X, probs)
%Quantiles of each column of X by linear interpolation between order
%statistics, position (n-1)*p counted from zero: the rule of
%psyrat_gamma_ssrho_score.
n = size(X, 1);
Xs = sort(X, 1);
q = zeros(numel(probs), size(X, 2));
for k = 1:numel(probs)
    h = (n - 1) * probs(k);
    lo = floor(h);
    t = h - lo;
    a = Xs(lo + 1, :);
    b = Xs(min(lo + 2, n), :);
    if t >= 0.5
        q(k, :) = b - (b - a) * (1 - t);
    else
        q(k, :) = a + (b - a) * t;
    end
end
end
