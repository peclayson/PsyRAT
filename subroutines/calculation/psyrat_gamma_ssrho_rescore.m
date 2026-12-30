function [sc, ss] = psyrat_gamma_ssrho_rescore(ss, npairs, ci)
%PSYRAT_GAMMA_SSRHO_RESCORE Participant G and D of a stored Gamma 21 result.
%
%   [sc, ss] = psyrat_gamma_ssrho_rescore(ss, npairs)
%   [sc, ss] = psyrat_gamma_ssrho_rescore(ss, npairs, ci)
%
%A Gamma design 21 result (psyrat_gamma_ssrho_fit) stores, for every
%retained draw and participant, the variance components of the difference
%score. The generalizability (G) and dependability (D) of a difference of
%npairs trial pairs follow from them without refitting, so the number of
%pairs is chosen when the result is summarized. This function does that
%scoring with the frozen validity and retry rules.
%
%The higher-order retry. A coefficient of a draw is usable when it agrees at
%the two base integration orders (psyrat_gamma_ssrho_score). When the fit
%did not use its single retry for the margins or for the conditional stage,
%unusable coefficients may be recomputed at the two higher orders. Which
%coefficients are unusable depends on npairs, so the higher-order
%covariances are computed here, on demand, for the participants of a draw
%that need them, and are kept in the returned ss so that they are not
%computed twice. When the fit already used its retry, nothing is recomputed
%and unusable coefficients stay unusable.
%
%Inputs
% ss     - a complete Gamma 21 result of one stratum (status 'complete').
% npairs - number of trial pairs of the scored difference: a positive
%          scalar, or one positive value per participant.
% ci     - optional interval width in (0, 1); default the frozen 0.95.
%
%Outputs
% sc - struct from psyrat_gamma_ssrho_score (coef, valid, q, quantiles,
%      first_bad, final_bad, retried), with two more fields:
%      can_retry  - whether the higher-order retry was available
%      recomputed - number of draw-by-participant covariances recomputed
%                   at the higher orders in this call
% ss - the input with comp.cov_retry and comp.retry_done updated.
%
%See also PSYRAT_GAMMA_SSRHO_FIT, PSYRAT_GAMMA_SSRHO_SCORE,
%PSYRAT_GAMMA_SSRHO_STAGE3, PSYRAT_GAMMA_SSRHO_SUMMARY.

% SPDX-License-Identifier: GPL-3.0-or-later

P = psyrat_gamma_ssrho_policy();
if ~isstruct(ss) || ~isfield(ss, 'status') || ~strcmp(ss.status, 'complete')
    error('psyrat_gamma_ssrho:rescoreStatus', ...
        'G and D can be scored only for a Gamma design 21 result whose three stages completed.');
end
if ~isfield(ss, 'policy_version') || ~strcmp(ss.policy_version, P.version)
    error('psyrat_gamma_ssrho:rescorePolicy', ...
        ['This result was computed under the frozen specification "%s"; this version of the ' ...
        'toolbox implements "%s". The result cannot be scored under a different specification.'], ...
        local_text(ss, 'policy_version'), P.version);
end
if nargin < 3
    ci = [];
end
can_retry = ~ss.retried;
sc = psyrat_gamma_ssrho_score(ss.comp, npairs, P.score, can_retry, ci);
recomputed = 0;
if can_retry && any(sc.need(:))
    %Higher-order covariance for the participants of a draw that need it.
    extra = psyrat_gamma_ssrho_stage3(ss.par, ss.rho, P.score.retry_orders, sc.need);
    [D, N] = size(ss.rho);
    if ~isfield(ss.comp, 'cov_retry') || isempty(ss.comp.cov_retry)
        ss.comp.cov_retry = nan(D, N, numel(P.score.retry_orders));
        ss.comp.retry_done = false(D, N);
    end
    for m = 1:numel(P.score.retry_orders)
        page = ss.comp.cov_retry(:, :, m);
        new = extra.cov(:, :, m);
        page(sc.need) = new(sc.need);
        ss.comp.cov_retry(:, :, m) = page;
    end
    ss.comp.retry_done = ss.comp.retry_done | sc.need;
    recomputed = nnz(sc.need);
    sc = psyrat_gamma_ssrho_score(ss.comp, npairs, P.score, can_retry, ci);
    if any(sc.need(:))
        %Every needed covariance was just supplied, so nothing can remain.
        error('psyrat_gamma_ssrho:rescoreInternal', ...
            'The higher-order retry left %d coefficients without a recomputed covariance.', nnz(sc.need));
    end
end
sc.can_retry = can_retry;
sc.recomputed = recomputed;
end

function t = local_text(s, name)
t = '(not recorded)';
if isfield(s, name) && ischar(s.(name))
    t = s.(name);
end
end
