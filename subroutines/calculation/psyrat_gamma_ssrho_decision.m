function d = psyrat_gamma_ssrho_decision(ss)
%PSYRAT_GAMMA_SSRHO_DECISION Calibrated spread decision of a Gamma 21 result.
%
%   d = psyrat_gamma_ssrho_decision(ss)
%
%Every complete Gamma design 21 fit reports the posterior median of the
%population spread (SD, Fisher z) of the participants' residual
%correlations. The feasibility study calibrated a cutoff for that statistic
%(rank 490 of 499 panels without between-participant variation) in one
%configuration and with one CmdStan build, and a second build reproduced
%that calibration draw for draw. The decision whether variation
%between participants is detected is therefore made only where that
%calibration applies:
% - the run matches the evaluated configuration (80 participants with 24 or
%   40 complete trial pairs each, four unthreaded chains, 750 warmup and 500
%   saved iterations per chain, default priors), so a cutoff exists for its
%   fitted number of pairs; and
% - the chain files of the analyzed marginal fit record the CmdStan build
%   the cutoffs were calibrated with (2.36.0) or a build that reproduced
%   every calibration fit draw for draw (2.38.0; psyrat_gamma_ssrho_policy
%   lists them and the evidence). Another build has not been shown to
%   reproduce the calibration, and the false-positive rate of the cutoffs
%   was estimated with 2.36.0 draws only. A completed fit under another
%   build shows that the build runs, not that it reproduces the
%   calibration.
%Where both hold, variation is detected when the statistic is strictly
%greater than the cutoff of the fitted number of pairs; a tie is not a
%detection. Elsewhere the statistic is still reported and each limit of the
%calibration that applies is named. The summary and the disclosure lines
%both read this function, so they cannot disagree.
%
%Input
% ss - one stored Gamma 21 record (REL.out.ssrho{1}) of
%      psyrat_gamma_ssrho_fit.
%
%Output: struct d
% flag      - 'detected' or 'not_detected' (a decision was made),
%             'not_calibrated' (a complete fit, no decision) or
%             'unavailable' (no statistic: a stage of the fit failed)
% limits    - 1-by-k cell array of the reasons no decision is made, in this
%             order: 'configuration' (the run does not match the evaluated
%             configuration, or no cutoff exists for its number of pairs),
%             then 'cmdstan_version' (the draws come from a CmdStan build
%             that is neither the calibration build nor one that reproduced
%             the calibration) or 'cmdstan_version_unknown' (the chain files do not
%             record one build). Empty when a decision is made and when the
%             flag is 'unavailable'.
% statistic - the spread statistic (NaN when unavailable)
% cutoff    - the cutoff applied (NaN when no decision is made)
% pairs     - the fitted number of pairs that cutoff belongs to (NaN likewise)
% cmdstan_version - the CmdStan build recorded with the result ('' when
%             none is recorded)
% calibration_cmdstan_version - the build the cutoffs were calibrated with
%
%See also PSYRAT_GAMMA_SSRHO_POLICY, PSYRAT_GAMMA_SSRHO_SUMMARY,
%PSYRAT_GAMMA_SSRHO_LINES.

% SPDX-License-Identifier: GPL-3.0-or-later

P = psyrat_gamma_ssrho_policy();
ev = ss.evaluated;

%The build that produced the draws, as psyrat_gamma_ssrho_fit read it from
%the chain files. A record without one counts as unknown.
version = '';
if isfield(ev, 'cmdstan_version') && ischar(ev.cmdstan_version)
    version = ev.cmdstan_version;
end
d = struct('flag', 'unavailable', 'limits', {cell(1, 0)}, 'statistic', NaN, ...
    'cutoff', NaN, 'pairs', NaN, 'cmdstan_version', version, ...
    'calibration_cmdstan_version', P.cutoff.cmdstan_version);
if ~strcmp(ss.status, 'complete')
    return
end
d.statistic = ss.conditional.statistic;

%Limit 1: a cutoff exists only inside the evaluated configuration, one per
%fitted number of pairs.
at = [];
if isequal(ev.matched, true)
    at = find(P.cutoff.pairs == ev.pairs, 1);
end
if isempty(at)
    d.limits{end + 1} = 'configuration';
end
%Limit 2: the cutoffs hold only for draws of the calibration build and of
%the builds that reproduced the calibration, matched exactly: a patch
%release of either is another build.
if isempty(version)
    d.limits{end + 1} = 'cmdstan_version_unknown';
elseif ~any(strcmp(version, [{P.cutoff.cmdstan_version}, P.cutoff.reproduced_cmdstan_versions]))
    d.limits{end + 1} = 'cmdstan_version';
end
if ~isempty(d.limits)
    d.flag = 'not_calibrated';
    return
end

%The decision: strict exceedance of the cutoff of the fitted number of pairs.
d.cutoff = P.cutoff.value(at);
d.pairs = P.cutoff.pairs(at);
if d.statistic > d.cutoff
    d.flag = 'detected';
else
    d.flag = 'not_detected';
end
end
