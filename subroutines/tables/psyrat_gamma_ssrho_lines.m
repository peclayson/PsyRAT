function lines = psyrat_gamma_ssrho_lines(carrier, what)
%PSYRAT_GAMMA_SSRHO_LINES Disclosure lines of a Gamma design 21 result.
%
%   lines = psyrat_gamma_ssrho_lines(summary)
%   lines = psyrat_gamma_ssrho_lines(summary, what)
%   lines = psyrat_gamma_ssrho_lines(REL)
%
%Gamma design 21 reports each participant's generalizability (G) and
%dependability (D) of the difference between two events measured on the same
%trials, with a participant-specific residual (Gaussian-copula) correlation.
%Its estimator has three stages with a single shared retry, and its evidence
%covers one evaluated configuration. A reader of a table or a figure cannot
%see any of that from the numbers, so every output carries these lines. One
%writer serves the report, the viewer and the table exports, so the three
%cannot drift apart.
%
%Two carriers, two sets of lines, so that a header which holds both does
%not say anything twice:
% - A SUMMARY (psyrat_gamma_ssrho_summary) gives the lines that depend on
%   how the result was summarized. WHAT selects the output they describe:
%     'participants' (default) - the participant table: what it estimates,
%                    the number of trial pairs it was scored at and the
%                    number each participant contributed to the fit, the
%                    interval width, how many values are unresolved, and
%                    what is not reported
%     'components' - the component table: what its two rows are, and that
%                    they come from the fitted trial pairs, whatever the
%                    score length
%     'figure'     - the figure: why it has no curve and what its points are
%     'all'        - the participant lines followed by the component lines
%                    (a report that holds both tables)
%     'spread'     - the population spread statistic of this fit with its
%                    calibrated decision, or the limits of the calibration
%                    that keep the decision from being made: the sentence
%                    the result lines give, for a window that shows the
%                    component table on screen (the exports carry it in
%                    their result lines already)
%   A summary of a run whose stages failed gives one line in every case:
%   that nothing is reported, and why.
% - A RESULT (REL, with REL.out.ssrho) gives the lines that belong to the
%   fit: the frozen specification, what each stage did and the settings of
%   the marginal fit that was analyzed, whether the run matched the
%   evaluated configuration in design size, sampler settings and priors
%   (and what that label cannot check), the population spread statistic
%   with its calibrated decision or the limits of the calibration that keep
%   the decision from being made (psyrat_gamma_ssrho_decision), and the
%   input fingerprint.
%Anything else returns no lines.
%
%Output
% lines - N-by-1 cell array of character vectors (0-by-1 when the carrier
%         is not a Gamma 21 summary or result).
%
%See also PSYRAT_GAMMA_SSRHO_SUMMARY, PSYRAT_GAMMA_SSRHO_FIT,
%PSYRAT_PROVENANCE_LINES.

% SPDX-License-Identifier: GPL-3.0-or-later

lines = cell(0, 1);
if ~isstruct(carrier) || ~isscalar(carrier)
    return
end
if nargin < 2
    what = 'participants';
end
if isfield(carrier, 'ssrho') && isfield(carrier, 'strata')
    if ~(ischar(what) && any(strcmp(what, {'participants', 'components', 'figure', 'all', 'spread'})))
        error('psyrat_gamma_ssrho:linesWhat', ...
            ['The second input must be ''participants'', ''components'', ''figure'', ''all'' ' ...
            'or ''spread''.']);
    end
    r = carrier.ssrho;
    if ~strcmp(r.status, 'complete')
        %The message of a failed chain holds its last console lines, one per
        %line; a note and the report's one-line estimand need it on one line.
        lines = {['Estimand: none reported (Gamma analysis 21). ' local_oneline(r.message)]};
        return
    end
    switch what
        case 'participants'
            lines = local_summary_lines(carrier);
        case 'components'
            lines = local_component_lines(carrier);
        case 'figure'
            lines = local_figure_lines(carrier);
        case 'all'
            lines = [local_summary_lines(carrier); local_component_lines(carrier)];
        case 'spread'
            %The summary's spread record holds the decision's fields
            %(psyrat_gamma_ssrho_summary copies them from
            %psyrat_gamma_ssrho_decision), so the sentence is the one the
            %result lines give.
            lines = {local_spread_text(r.spread)};
    end
elseif isfield(carrier, 'out') && isstruct(carrier.out) && isfield(carrier.out, 'ssrho')
    lines = local_result_lines(carrier);
end
end

%==============================================================================
function lines = local_summary_lines(summ)
%Lines of the participant table of a complete result.
r = summ.ssrho;
lines = cell(0, 1);
N = numel(r.score_pairs);
lines{end + 1, 1} = ['Estimand: per-participant table = each participant''s generalizability (G) and ' ...
    'dependability (D) of the difference between the two events over n trial pairs ' ...
    '(Gamma analysis 21). Signal: population variance of the person contrast at the ' ...
    'participant''s moderator value. Error: the population person-by-trial variance of the ' ...
    'contrast plus the participant''s own residual variance of one difference, with their ' ...
    'location, residual SDs and residual (Gaussian-copula) correlation held fixed and the ' ...
    'within-trial residual covariance averaged over future trial effects; D also counts the ' ...
    'trial variance of the contrast'];
lines{end + 1, 1} = ['Score length: ' local_score_length(r) '. Fitted length: ' ...
    local_fitted_length(r) '. ' local_score_evidence(r)];
lines{end + 1, 1} = sprintf(['Point estimates are posterior medians and intervals are central %s%% intervals ' ...
    'over %d retained draws. A median or an end point that does not resolve is left empty: ' ...
    'G for %d and D for %d of %d participants'], local_num(100 * summ.ci), r.retained, ...
    r.unresolved.G, r.unresolved.D, N);
if r.can_retry
    retry = 'available';
else
    retry = 'not available, the fit used its single retry';
end
lines{end + 1, 1} = sprintf(['Coefficients not usable at the base integration orders: %d of %d; ' ...
    'still not usable after the higher-order retry (%s): %d'], r.unusable_first, ...
    2 * r.retained * N, retry, r.unusable_final);
lines{end + 1, 1} = ['Not reported for this design: a reliability curve over the moderator, ' ...
    'intraclass correlations and standard errors of measurement (the frozen method defines ' ...
    'participant G and D only)'];
end

function text = local_score_length(r)
%The number of trial pairs the participants were scored at, in words, and
%how that length was chosen: the default, one number, or each participant's
%own number of observed pairs. A script asks with 'obs' and a viewer user
%with the Trials field, and one export may follow either, so both are named.
switch r.score_pairs_source
    case 'default'
        text = sprintf('n = %s trial pairs for every participant (the default)', ...
            local_num(r.score_pairs(1)));
    case 'obs'
        text = sprintf(['n = %s trial pairs for every participant (chosen in the viewer''s Trials ' ...
            'field or with ''obs'')'], local_num(r.score_pairs(1)));
    otherwise
        if min(r.score_pairs) == max(r.score_pairs)
            text = sprintf(['n = %s trial pairs, each participant''s number of observed pairs ' ...
                '(chosen as observed in the viewer''s Trials field or with ''obs'', ''observed'')'], ...
                local_num(r.score_pairs(1)));
        else
            text = sprintf(['each participant''s own number of observed trial pairs ' ...
                '(%s to %s; chosen as observed in the viewer''s Trials field or with ''obs'', ' ...
                '''observed'')'], local_num(min(r.score_pairs)), local_num(max(r.score_pairs)));
        end
end
end

function text = local_fitted_length(r)
%The number of complete trial pairs each participant contributed to the fit,
%which need not be the length the participants were scored at.
if min(r.fitted_pairs) == max(r.fitted_pairs)
    text = sprintf('%s complete trial pairs per participant', local_num(r.fitted_pairs(1)));
else
    text = sprintf('%s to %s complete trial pairs per participant', ...
        local_num(min(r.fitted_pairs)), local_num(max(r.fitted_pairs)));
end
end

function text = local_score_evidence(r)
%Whether the score length is the one the feasibility study evaluated. The
%study scored a future difference of one length in both of its arms, so G
%and D at any other length are the same formulas without its evidence.
P = psyrat_gamma_ssrho_policy();
n = P.evaluated.score_pairs;
if all(r.score_pairs == n)
    text = sprintf(['This is the score length at which the feasibility study evaluated G and D ' ...
        '(%d trial pairs)'], n);
else
    text = sprintf(['The feasibility study evaluated G and D for a score of %d trial pairs only; at ' ...
        'another score length they are computed by the same formulas without that evidence ' ...
        '(the default, a blank Trials field or an omitted ''obs'', gives the evaluated length)'], n);
end
end

function lines = local_component_lines(summ)
%Lines of the component table of a complete result. The two rows come from
%the fit, so the second line names the fitted length. The shared component
%builder (psyrat_dynrel_varcomp_concat) writes the summary's score length
%into the n_trials column of a saved table, as it does for every dynamic
%design; the line says what that column is, so a saved table of a 40-pair
%fit with n_trials = 24 cannot be read as a fit of 24 pairs.
r = summ.ssrho;
P = psyrat_gamma_ssrho_policy();
lines = cell(0, 1);
lines{end + 1, 1} = sprintf(['Components (Gamma analysis 21): the two rows describe the population of the ' ...
    'participants'' residual (Gaussian-copula) correlations on the Fisher-z scale. Location: median and ' ...
    'central %s%% interval of one population draw per retained draw. Spread (SD): median and central ' ...
    '%s%% interval of the equal-weight mixture, over the retained draws, of the spread distributions; ' ...
    'that median is the detection statistic, which is compared with a calibrated cutoff only for a ' ...
    'fit in the evaluated configuration whose draws come from CmdStan %s. Only that median was ' ...
    'evaluated by the feasibility study; the location row and the intervals of both rows are ' ...
    'descriptive'], local_num(100 * summ.ci), local_num(100 * summ.ci), local_accepted(P));
lines{end + 1, 1} = sprintf(['Both rows were estimated from %s and do not depend on the score length; ' ...
    'the n_trials column of a saved component table gives the score length of the participant table ' ...
    '(its rounded median when participants differ)'], local_fitted_length(r));
lines{end + 1, 1} = ['Not tabulated for this design: the variance components of the Gamma margins ' ...
    '(the frozen method defines participant G and D and the spread statistic only)'];
end

function lines = local_figure_lines(summ)
%Caption of the figure of a complete result.
r = summ.ssrho;
P = psyrat_gamma_ssrho_policy();
lines = cell(0, 1);
lines{end + 1, 1} = ['Gamma analysis 21: no reliability curve over the moderator is reported ' ...
    '(the frozen method defines participant coefficients only).'];
lines{end + 1, 1} = sprintf(['Points: each participant''s posterior median of the selected coefficient at ' ...
    'their own moderator value; score length: %s; fitted length: %s; the feasibility study ' ...
    'evaluated G and D for a score of %d trial pairs. A participant whose median does not ' ...
    'resolve is not drawn.'], local_score_length(r), local_fitted_length(r), ...
    P.evaluated.score_pairs);
end

function lines = local_result_lines(rel)
ss = rel.out.ssrho;
if iscell(ss)
    if numel(ss) ~= 1
        lines = cell(0, 1);
        return
    end
    ss = ss{1};
end
P = psyrat_gamma_ssrho_policy();
lines = cell(0, 1);
lines{end + 1, 1} = sprintf(['Gamma analysis 21: three-stage estimator (Gamma margins, conditional ' ...
    'hierarchy of participant residual correlations, variance components) that implements the ' ...
    'frozen specification %s (SHA-256 of its source manifest: %s).'], ss.policy_version, ...
    ss.freeze_sha256);

%What each stage attempt did.
parts = cell(1, numel(ss.attempts));
for k = 1:numel(ss.attempts)
    a = ss.attempts(k);
    if a.passed
        parts{k} = sprintf('%s attempt %d passed', a.stage, a.attempt);
    else
        parts{k} = sprintf('%s attempt %d failed (%s)', a.stage, a.attempt, local_oneline(a.error));
    end
end
if ss.retried
    used = 'used';
else
    used = 'not used';
end
lines{end + 1, 1} = sprintf('Stages: %s. Single numerical retry: %s.%s', strjoin(parts, '; '), used, ...
    local_margins_text(ss));

complete = strcmp(ss.status, 'complete');
if complete
    lines{end + 1, 1} = sprintf(['Retained draws: %d, each identified by chain, saved iteration and the ' ...
        'SHA-256 of its line in the chain file. Stage-2 uniforms: %s.'], size(ss.rho, 1), ss.uniform_source);
    lines{end + 1, 1} = ['Cut posterior: the participant correlations are estimated conditionally on the ' ...
        'retained marginal draws, with no feedback to the margins, so the intervals are not full ' ...
        'joint-posterior credible intervals.'];
else
    lines{end + 1, 1} = ['No participant correlation, G or D is stored. ' local_oneline(ss.message)];
end

%Evaluated configuration.
ev = ss.evaluated;
E = P.evaluated;
studied = sprintf(['%d participants with %d or %d complete trial pairs each, %d unthreaded chains, ' ...
    '%d warmup and %d saved iterations per chain, default priors'], E.nsub, E.pairs(1), E.pairs(2), ...
    E.chains, E.warmup, E.saved);
if isequal(ev.matched, true)
    %The label compares design size, sampler settings and whether the
    %default priors were used. It cannot compare the data, the CmdStan build
    %or the score length with the study's, so the line says what the
    %study's were.
    lines{end + 1, 1} = sprintf(['Evaluated configuration: matched in design size, sampler settings and priors ' ...
        '(%s; this run has %s pairs). The label cannot check the data. The feasibility study used ' ...
        'simulated Gamma data from one generator (median participant residual correlation %s, ' ...
        'between-participant spread %s or %s on the Fisher-z scale) fitted with CmdStan %s, and ' ...
        'scored G and D for %d trial pairs.'], studied, local_num(ev.pairs), ...
        local_num(P.evidence.median_rho), local_num(P.evidence.spread(1)), ...
        local_num(P.evidence.spread(2)), P.evidence.cmdstan_version, E.score_pairs);
else
    names = {'participants', 'complete_pairs', 'chains', 'warmup', 'saved', 'default_priors', 'unthreaded'};
    words = {'number of participants', 'complete trial pairs', 'number of chains', 'warmup iterations', ...
        'saved iterations', 'priors (not default, or not recorded)', 'threading (threaded, or not recorded)'};
    off = cellfun(@(n) ~isequal(ev.(n), true), names);
    lines{end + 1, 1} = sprintf(['Evaluated configuration: not matched (differs in: %s). The feasibility ' ...
        'study evaluated %s. Outside that configuration participant G and D are reported without ' ...
        'that evidence, and the decision about variation between participants is not calibrated.'], ...
        strjoin(words(off), '; '), studied);
end

%Population spread, and its calibrated decision or the limits of the
%calibration that keep the decision from being made.
if complete
    lines{end + 1, 1} = local_spread_text(psyrat_gamma_ssrho_decision(ss));
end

text = sprintf('Input fingerprint (SHA-256 of the fitted data): %s.', ss.input_sha256);
if isfield(ev, 'cmdstan_version') && ischar(ev.cmdstan_version) && ~isempty(ev.cmdstan_version)
    if strcmp(ev.cmdstan_version, P.evidence.cmdstan_version)
        text = sprintf('%s CmdStan version: %s.', text, ev.cmdstan_version);
    else
        text = sprintf('%s CmdStan version: %s (the feasibility study used %s).', text, ...
            ev.cmdstan_version, P.evidence.cmdstan_version);
    end
end
lines{end + 1, 1} = text;
end

function text = local_spread_text(d)
%The population spread statistic of a complete fit, with its calibrated
%decision or the limits of the calibration that keep the decision from
%being made. D holds the fields psyrat_gamma_ssrho_decision returns
%(statistic, flag, cutoff, pairs, limits, cmdstan_version,
%calibration_cmdstan_version); the summary's spread record holds the same
%fields, so the result lines and a summary say the same sentence.
switch d.flag
    case {'detected', 'not_detected'}
        %The decision compares the full-precision numbers, so the printed
        %numbers get the decimals it takes to tell them apart.
        [st, ct] = local_distinct(d.statistic, d.cutoff);
        if strcmp(d.flag, 'detected')
            verdict = ['The statistic is above it: variation of the residual correlation between ' ...
                'participants is detected.'];
        else
            verdict = ['The statistic is not above it: variation of the residual correlation between ' ...
                'participants is not detected.'];
        end
        text = sprintf(['Population spread (SD, Fisher z) of the participant residual correlations, ' ...
            'posterior median: %s. Calibrated cutoff for %d fitted pairs: %s. %s'], st, d.pairs, ct, verdict);
        %Draws from a build that reproduced the calibration: say why the
        %cutoffs of another build apply to them.
        if ~strcmp(d.cmdstan_version, d.calibration_cmdstan_version)
            P = psyrat_gamma_ssrho_policy();
            text = sprintf(['%s The cutoffs were calibrated with draws from CmdStan %s; CmdStan %s, ' ...
                'which produced this fit''s draws, reproduced all %d calibration fits draw for draw on the ' ...
                'cluster the calibration ran on.'], ...
                text, d.calibration_cmdstan_version, d.cmdstan_version, P.cutoff.reproduced_fits);
        end
    otherwise
        text = [sprintf(['Population spread (SD, Fisher z) of the participant residual correlations, ' ...
            'posterior median: %.4f.'], d.statistic) local_limits_text(d)];
end
end

function [a, b] = local_distinct(x, y)
%X and Y as text with four decimals, or with as many more as it takes for
%the two texts to differ when the numbers differ, so that a printed
%statistic and cutoff always support the decision stated beside them. A
%17-significant-digit form tells any two doubles apart. Equal numbers (a
%tie, which is not a detection) print equal.
for k = 4:16
    a = sprintf('%.*f', k, x);
    b = sprintf('%.*f', k, y);
    if x == y || ~strcmp(a, b)
        return
    end
end
a = sprintf('%.17g', x);
b = sprintf('%.17g', y);
end

function text = local_limits_text(d)
%Why no decision about variation between participants is made, for a
%complete fit (psyrat_gamma_ssrho_decision lists the limits). The
%configuration limit keeps its own sentence; a build limit is named after
%it, or alone, with the builds the cutoffs apply to.
P = psyrat_gamma_ssrho_policy();
basis = sprintf(['the cutoffs were calibrated with draws from CmdStan %s and apply also to CmdStan %s, ' ...
    'which reproduced all %d calibration fits draw for draw on the cluster the calibration ran on'], ...
    d.calibration_cmdstan_version, ...
    strjoin(P.cutoff.reproduced_cmdstan_versions, ' and '), P.cutoff.reproduced_fits);
if any(strcmp(d.limits, 'cmdstan_version'))
    build = sprintf('this fit''s draws come from CmdStan %s', d.cmdstan_version);
elseif any(strcmp(d.limits, 'cmdstan_version_unknown'))
    build = 'the chain files of this fit do not record one CmdStan version';
else
    build = '';
end
if any(strcmp(d.limits, 'configuration'))
    text = [' No calibrated cutoff applies to this configuration, so no decision about variation ' ...
        'between participants is made.'];
    if ~isempty(build)
        text = sprintf('%s The cutoffs also apply only to draws from CmdStan %s; %s.', text, ...
            local_accepted(P), build);
    end
elseif any(strcmp(d.limits, 'cmdstan_version'))
    text = sprintf([' No decision about variation between participants is made: %s; %s, which has ' ...
        'not been shown to reproduce the calibration.'], basis, build);
else
    text = sprintf(' No decision about variation between participants is made: %s; %s.', basis, build);
end
end

function text = local_accepted(P)
%The CmdStan builds whose draws get the calibrated decision, as text: the
%calibration build, then the builds that reproduced it ('2.36.0 or 2.38.0').
text = strjoin([{P.cutoff.cmdstan_version}, P.cutoff.reproduced_cmdstan_versions], ' or ');
end

function text = local_margins_text(ss)
%The sampler settings of the marginal fit that was analyzed ('' when the
%record does not hold them). After a margins retry the draws come from the
%retry, whose seed and iteration counts are not the ones the request
%stored in the result's general fields, so they are said here.
text = '';
if ~(isfield(ss, 'margins') && isstruct(ss.margins) && isscalar(ss.margins) && ...
        isfield(ss.margins, 'settings') && isstruct(ss.margins.settings) && ...
        isscalar(ss.margins.settings))
    return
end
a = ss.margins.settings;
if ~all(isfield(a, {'number', 'seed', 'warmup', 'saved', 'delta'}))
    return
end
text = sprintf([' Marginal fit analyzed: attempt %d, seed %s, %s warmup and %s saved iterations per ' ...
    'chain, target acceptance %.2f'], a.number, local_num(a.seed), local_num(a.warmup), ...
    local_num(a.saved), a.delta);
if a.number > 1
    text = [text ' (the single retry; its seed and iteration counts are not the requested ones)'];
end
text = [text '.'];
end

function t = local_num(x)
%A number without trailing zeros (24, 0.5, 95).
t = sprintf('%.10g', x);
end

function t = local_oneline(t)
%Collapses line breaks and repeated blanks, so a message stays one line.
t = strtrim(regexprep(char(t), '\s+', ' '));
end
