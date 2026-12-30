function sc = psyrat_gamma_ssrho_score(comp, npairs, score, can_retry, ci)
%PSYRAT_GAMMA_SSRHO_SCORE Participant G and D with the frozen validity rules.
%
%   sc = psyrat_gamma_ssrho_score(comp, npairs, score, can_retry)
%   sc = psyrat_gamma_ssrho_score(comp, npairs, score, can_retry, ci)
%
%Turns the stage-3 components of Gamma design 21 into each participant's
%generalizability (G) and dependability (D) for a difference score of
%npairs trial pairs, draw by draw, and summarizes the draws by their median
%and a central interval.
%
%For retained draw k and participant p, with the trial-averaged residual
%covariance cov,
%   error = interaction + sumvar - 2*cov
%   G = signal / (signal + error/npairs)
%   D = signal / (signal + (error + trial)/npairs)
%
%Validity. The covariance is integrated at a coarse and a fine Hermite
%order. A coefficient of a draw is usable when both versions are finite, lie
%in [0, 1] and differ by less than score.tol. When the fit's single
%numerical retry is still available (can_retry) and higher-order
%covariances are supplied for an affected participant (comp.cov_retry), an
%unusable coefficient is replaced by the higher-order fine value, and counts
%as usable if the higher-order pair meets the same rule.
%
%Summary. An unusable draw could lie anywhere in [0, 1]. Each quantile is
%therefore computed twice, once with every unusable draw set to 0 and once
%with every unusable draw set to 1. The quantile is reported when the two
%agree exactly, because then it does not depend on the unusable draws, and
%is NaN (unresolved) otherwise. This is a strict rule. Moving a draw from
%one extreme to the other shifts every order statistic between them by one
%place, so unless neighboring draws are tied, a single unusable draw leaves
%the median and both end points of that participant's coefficient
%unresolved. The three quantiles are still judged one by one: with ties, a
%median can be reported while an end point is not.
%
%Inputs
% comp      - struct from psyrat_gamma_ssrho_stage3: signal, trial,
%             interaction, sumvar (D-by-N), cov (D-by-N-by-2: coarse, fine).
%             Optional higher-order retry: cov_retry (D-by-N-by-2) and
%             retry_done (D-by-N logical, true where cov_retry was computed).
% npairs    - number of trial pairs in the scored difference: a scalar, or
%             an N-by-1 vector with one count per participant.
% score     - the score field of psyrat_gamma_ssrho_policy.
% can_retry - true when the single retry has not been used by an earlier
%             stage of this fit.
% ci        - optional interval width in (0, 1). Default: the frozen
%             quantiles in score.quantiles (0.025, 0.5, 0.975).
%
%Output: struct sc
% coef      - D-by-N-by-2 fine-order coefficients after the retry rule;
%             page 1 is G, page 2 is D.
% valid     - D-by-N-by-2 logical; usable coefficients.
% need      - D-by-N logical; participants of a draw with an unusable
%             coefficient for which no higher-order covariance was supplied.
%             Nonempty only when can_retry is true. The caller computes
%             those covariances with psyrat_gamma_ssrho_stage3 and scores
%             again.
% q         - 3-by-N-by-2 [lower; median; upper], NaN where unresolved.
% quantiles - the three probabilities used.
% first_bad - number of draw-by-participant coefficients unusable at the
%             first two orders.
% final_bad - number still unusable after the retry rule.
% retried   - true when any higher-order value was used.
%
%See also PSYRAT_GAMMA_SSRHO_STAGE3, PSYRAT_GAMMA_SSRHO_SUMMARY.

% SPDX-License-Identifier: GPL-3.0-or-later

[D, N] = size(comp.signal);
npairs = double(npairs(:))';
if isscalar(npairs)
    npairs = repmat(npairs, 1, N);
end
if numel(npairs) ~= N || any(~isfinite(npairs)) || any(npairs <= 0)
    error('psyrat_gamma_ssrho:scorePairs', ...
        'The number of trial pairs must be a positive scalar or one positive value per participant.');
end
probs = score.quantiles;
if nargin >= 5 && ~isempty(ci)
    if ~isscalar(ci) || ~(ci > 0 && ci < 1)
        error('psyrat_gamma_ssrho:scoreCI', 'The interval width must lie strictly between 0 and 1.');
    end
    %The default width reproduces the frozen probabilities exactly.
    if abs(ci - (probs(3) - probs(1))) > 1e-12
        probs = [(1 - ci) / 2, 0.5, 1 - (1 - ci) / 2];
    end
end

coarse = local_coef(comp, comp.cov(:, :, 1), npairs);
fine = local_coef(comp, comp.cov(:, :, 2), npairs);
ok = local_valid(coarse, fine, score.tol);
first_bad = nnz(~ok);
coef = fine;
need = false(D, N);
retried = false;
if can_retry && first_bad > 0
    %Participants of a draw with any unusable coefficient are the ones the
    %retry recomputes at the higher orders.
    affected = ~all(ok, 3);
    have = false(D, N);
    if isfield(comp, 'retry_done') && ~isempty(comp.retry_done)
        have = logical(comp.retry_done);
    end
    use = affected & have;
    need = affected & ~have;
    if any(use(:))
        coarse2 = local_coef(comp, comp.cov_retry(:, :, 1), npairs);
        fine2 = local_coef(comp, comp.cov_retry(:, :, 2), npairs);
        ok2 = local_valid(coarse2, fine2, score.tol);
        use3 = repmat(use, 1, 1, 2);
        %Keep an already usable coefficient; replace an unusable one.
        swap = use3 & ~ok;
        coef(swap) = fine2(swap);
        ok(use3) = ok(use3) | ok2(use3);
        retried = true;
    end
end

sc = struct('coef', coef, 'valid', ok, 'need', need, 'q', [], 'quantiles', probs, ...
    'first_bad', first_bad, 'final_bad', nnz(~ok), 'retried', retried);

%Quantiles with unusable draws at both extremes; keep those that agree.
low = coef; low(~ok) = 0;
high = coef; high(~ok) = 1;
qlow = local_quantile(reshape(low, D, []), probs);
qhigh = local_quantile(reshape(high, D, []), probs);
q = qlow;
q(qlow ~= qhigh) = NaN;
sc.q = reshape(q, 3, N, 2);
end

function coef = local_coef(comp, cov, npairs)
%G and D for the given covariance. npairs is 1-by-N.
err = comp.interaction + comp.sumvar - 2 * cov;
coef = cat(3, comp.signal ./ (comp.signal + err ./ npairs), ...
    comp.signal ./ (comp.signal + (err + comp.trial) ./ npairs));
end

function ok = local_valid(coarse, fine, tol)
ok = isfinite(coarse) & isfinite(fine) & coarse >= 0 & coarse <= 1 & ...
    fine >= 0 & fine <= 1 & abs(fine - coarse) < tol;
end

function q = local_quantile(X, probs)
%Quantiles of each column of X by linear interpolation between order
%statistics: position (n-1)*p counted from zero. The interpolation is
%evaluated from the nearer end, which is the reference implementation's
%rule, so the two agree bit for bit.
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
