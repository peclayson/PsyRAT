function [k, info] = psyrat_pareto_khat(x, tail, ndraws_tail, r_eff)
%Estimate the generalized-Pareto shape k of the tail of a set of draws.
%
% [k, info] = psyrat_pareto_khat(x, tail, ndraws_tail, r_eff)
%
%The largest draws of a posterior quantity are treated as exceedances over a
%cutoff, a generalized Pareto distribution is fitted to them, and its shape k
%is returned. For a generalized Pareto tail the mean exists when k is below
%1, and the variance is finite only when k is below 0.5. A k at or above
%0.5 therefore describes a tail with infinite variance: the sample mean
%still converges, but slowly, and a Monte Carlo standard error that rests
%on the central limit theorem is not reliable for it. k is estimated from a
%finite set of draws and has sampling error of its own, so it is a warning
%about a Monte Carlo estimate. It does not show that a posterior moment is
%infinite, and the caller chooses the threshold that it applies.
%
%A caller must test for NaN, or write its rule in the positive form
%(ok = k < 0.5). Every comparison with NaN is false, so a rule written as
%failed = k >= 0.5 would let an unavailable estimate pass.
%
%Inputs
% x           - draws. Any numeric array; it is pooled as x(:). An
%               iterations-by-chains matrix (chains in columns, draws in
%               sampling order) is needed only for the default r_eff below.
% tail        - 'right' (default) fits the largest draws, 'left' fits the
%               smallest draws, and 'both' fits each tail and returns the
%               larger k.
% ndraws_tail - number of tail draws to fit. [] (default) applies the
%               package rule described under "Tail length". A supplied value
%               is truncated toward zero, and r_eff is then not used.
% r_eff       - relative efficiency used by the tail-length rule: effective
%               sample size divided by the number of draws. [] (default) uses
%               the tail effective sample size of x divided by the number of
%               draws, which requires x to be iterations by chains.
%
%Outputs
% k    - the regularized shape estimate, or NaN when it is unavailable.
% info - struct with fields
%   tail          the tail requested
%   ndraws        number of pooled draws
%   ndraws_tail   tail length used (NaN when it could not be determined)
%   r_eff         relative efficiency used by the tail-length rule (NaN when
%                 ndraws_tail was supplied or r_eff was unavailable)
%   k_right, k_left             estimate for each fitted tail (NaN otherwise)
%   cutoff_right, cutoff_left   cutoff of each fitted tail on the scale of x:
%                 the largest draw below the upper tail, and the smallest
%                 draw above the lower tail
%   sigma_right, sigma_left     fitted generalized-Pareto scale of each tail
%   cutoff, sigma, side         cutoff, scale, and name of the tail that
%                 supplied k ('' when k is NaN)
%   reason_right, reason_left   reason code when that tail is unavailable
%   reason        '' when k is available; otherwise one of
%       'invalid_input'           x is not a nonempty real numeric array
%       'nonfinite_draws'         x contains NaN or Inf
%       'constant_draws'          all draws are equal
%       'invalid_tail_length'     ndraws_tail is not a finite real scalar
%       'r_eff_unavailable'       r_eff is not a finite positive scalar, or
%                                 the default could not be computed
%       'too_few_tail_draws'      fewer than 5 tail draws
%       'tail_longer_than_draws'  no draw is left below the tail as a cutoff
%       'constant_tail'           all tail draws are equal
%       'degenerate_tail_fit'     the likelihood profile is undefined (see
%                                 "Ties" below)
%     With tail 'both', reason is the reason of the right tail if that tail
%     is unavailable, and otherwise the reason of the left tail.
%
%Unusable data never raise an error; they return k = NaN with a reason, so a
%loop over many quantities is not interrupted. An unrecognized tail name is a
%programming error and does raise one.
%
%Method
% The estimator is the empirical Bayes estimator of Zhang and Stephens
% (2009), with the weakly informative prior on k added by Vehtari, Simpson,
% Gelman, Yao, and Gabry (2024). In the notation used here the generalized
% Pareto distribution has shape k (positive k is a heavy tail) and scale
% sigma, and theta = -k / sigma.
%
% 1. Sort the draws. With m tail draws, the cutoff is the largest draw below
%    the tail, and the exceedances y(1) <= ... <= y(m) are the tail draws
%    minus the cutoff. Subtracting the cutoff means the draws need not be
%    positive, and no logarithm of a draw is taken.
% 2. For fixed theta, the maximum likelihood shape is
%       k(theta) = mean(log(1 - theta * y)),
%    and the profile log-likelihood is
%       L(theta) = m * (log(-theta / k(theta)) - k(theta) - 1).
% 3. Evaluate L on a grid of G = 30 + floor(sqrt(m)) values,
%       theta(j) = 1/y(m) + (1 - sqrt(G / (j - 0.5))) / (3 * y(q)),
%    where y(q) is the first-quartile exceedance, q = floor(m/4 + 0.5).
% 4. theta_hat is the average of the grid weighted by exp(L), which is the
%    posterior mean of theta under the data-dependent prior that the grid
%    represents.
% 5. k_raw = mean(log(1 - theta_hat * y)) and sigma = -k_raw / theta_hat.
% 6. Regularize toward 0.5 with the weight of ten prior observations:
%       k = (m * k_raw + 10 * 0.5) / (m + 10).
%    sigma is reported from step 5 and is not regularized.
%
%Tail length
% When ndraws_tail is not supplied, with N pooled draws:
%    N > 225:   m = ceil(3 * sqrt(N / r_eff))
%    N <= 225:  m = floor(N / 5)
% For 'both', m is then limited to floor(N / 2) and raised to at least 5.
% For one tail, fewer than 5 tail draws gives k = NaN.
%
%Conventions and where they come from
% The conventions above (tail-length rule, default r_eff, minimum of five
% tail draws, cutoff, grid, and regularization) are those of R package
% posterior, version 1.6.0, confirmed by reading its installed source:
% pareto_khat.default, pareto_smooth.default, .pareto_smooth_tail,
% ps_tail_length, and gpdfit. This file is an independent implementation of
% the published algorithm. tests/fixtures/mc_precision/ holds reference
% values from that package, and tests/TestMcmcPrecision.m requires agreement
% at the package default tail length and at pinned arguments.
%
%Every deliberate difference from posterior 1.6.0
% Differences a, b, d, and e return NaN with a reason where the package
% returns a number. Difference c returns a different number. Difference f
% assesses input that the package treats as constant.
% a. Ties. If the first-quartile exceedance is zero (a quarter or more of
%    the tail is tied with the cutoff), or a grid value of theta is exactly
%    zero, the profile is undefined. The package returns k = Inf. This
%    function returns NaN with reason 'degenerate_tail_fit', so that every
%    unavailable estimate is represented the same way.
% b. 'both' with one tail unavailable. The package returns the k of the
%    other tail. This function returns NaN, because a caller that asked
%    about both tails should not be told that a half-assessed quantity was
%    assessed. Both per-tail values remain in info.
% c. N <= 225 and N not divisible by 5. The package's tail length N/5 is
%    then fractional, and its index arithmetic leaves the largest draw out
%    of the tail. This function fits the floor(N/5) largest draws. The two
%    agree whenever N is divisible by 5.
% d. r_eff when N <= 225. The package's tail length for N <= 225 does not
%    use r_eff, so the package returns a k even when r_eff is unavailable
%    (for example when the tail effective sample size is undefined because
%    of ties). This function requires a finite, positive r_eff whenever
%    ndraws_tail is not supplied, at every N, and returns NaN with reason
%    'r_eff_unavailable' otherwise. Supplying ndraws_tail avoids the
%    requirement.
% e. A tail of N or more draws. The package has no defined behavior for one
%    tail; this function returns NaN with reason 'tail_longer_than_draws'.
% f. Constant input and constant tails are detected by exact equality. The
%    package uses an absolute tolerance of about 2.2e-16, which depends on
%    the scale of the draws.
%
%The files under bundled_dependents/MatlabStan-2.15.1.0/psis/ implement an
%earlier estimator without step 6 and with a different grid size. They are
%not used here and give different numbers.
%
%References
% Zhang, J., & Stephens, M. A. (2009). A new and efficient estimation method
%   for the generalized Pareto distribution. Technometrics, 51, 316-325.
% Vehtari, A., Simpson, D., Gelman, A., Yao, Y., & Gabry, J. (2024). Pareto
%   smoothed importance sampling. Journal of Machine Learning Research,
%   25(72), 1-58.
% Buerkner, P.-C., Gabry, J., Kay, M., & Vehtari, A. posterior: Tools for
%   working with posterior distributions. R package version 1.6.0.
%
%See also psyrat_mcmc_precision.

% Copyright (C) 2026 Peter E. Clayson
% SPDX-License-Identifier: GPL-3.0-or-later

% ---------------------------------------------------------------------------
% Arguments
% ---------------------------------------------------------------------------
if nargin < 2 || isempty(tail)
    tail = 'right';
end
if nargin < 3
    ndraws_tail = [];
end
if nargin < 4
    r_eff = [];
end
is_text = ischar(tail) || (isstring(tail) && isscalar(tail));
if ~is_text || ~any(strcmp(char(tail), {'right', 'left', 'both'}))
    error('psyrat_pareto_khat:invalidTail', ...
        'tail must be ''right'', ''left'', or ''both''.');
end
tail = char(tail);

% Every exit below returns this struct, so a caller can read any field
% without first checking whether the estimate succeeded.
k = NaN;
info = struct('tail', tail, 'ndraws', 0, 'ndraws_tail', NaN, 'r_eff', NaN, ...
    'k_right', NaN, 'k_left', NaN, ...
    'cutoff_right', NaN, 'cutoff_left', NaN, ...
    'sigma_right', NaN, 'sigma_left', NaN, ...
    'cutoff', NaN, 'sigma', NaN, 'side', '', ...
    'reason_right', '', 'reason_left', '', 'reason', '');

% ---------------------------------------------------------------------------
% Draws
% ---------------------------------------------------------------------------
if ~isnumeric(x) || ~isreal(x) || isempty(x)
    info.reason = 'invalid_input';
    return
end
draws = double(x(:));
n_draws = numel(draws);
info.ndraws = n_draws;
if any(~isfinite(draws))
    info.reason = 'nonfinite_draws';
    return
end
% One ascending sort serves both tails.
sorted = sort(draws);
if sorted(n_draws) == sorted(1)
    info.reason = 'constant_draws';
    return
end

% ---------------------------------------------------------------------------
% Tail length
% ---------------------------------------------------------------------------
if ~isempty(ndraws_tail)
    % Supplied by the caller. r_eff plays no part, as in the package.
    if ~isnumeric(ndraws_tail) || ~isreal(ndraws_tail) || ...
            ~isscalar(ndraws_tail) || ~isfinite(ndraws_tail)
        info.reason = 'invalid_tail_length';
        return
    end
    n_tail = fix(double(ndraws_tail));
else
    if isempty(r_eff)
        % Package default: tail effective sample size over the number of
        % draws. The chain-aware kernel computes it and is asked to skip its
        % own tail descriptors, so the two functions do not call each other
        % in a loop. If x has no usable chain structure (a pooled vector,
        % one chain, a stuck chain), ess_tail is NaN and so is r_eff.
        chain_diagnostics = psyrat_mcmc_precision(x, 'tail', 'none');
        r_eff = chain_diagnostics.ess_tail / n_draws;
    end
    if ~isnumeric(r_eff) || ~isreal(r_eff) || ~isscalar(r_eff) || ...
            ~isfinite(r_eff) || r_eff <= 0
        info.reason = 'r_eff_unavailable';
        return
    end
    r_eff = double(r_eff);
    info.r_eff = r_eff;
    if n_draws > 225
        n_tail = ceil(3 * sqrt(n_draws / r_eff));
    else
        n_tail = floor(n_draws / 5);
    end
end
if strcmp(tail, 'both')
    % Two tails cannot overlap, and each needs at least five draws.
    n_tail = min(n_tail, floor(n_draws / 2));
    n_tail = max(n_tail, 5);
end
info.ndraws_tail = n_tail;
if n_tail < 5
    info.reason = 'too_few_tail_draws';
    return
end
if n_tail > n_draws - 1
    % The cutoff is the draw just below the tail, so one must remain.
    info.reason = 'tail_longer_than_draws';
    return
end

% ---------------------------------------------------------------------------
% Fit the requested tail or tails
% ---------------------------------------------------------------------------
fit_right = any(strcmp(tail, {'right', 'both'}));
fit_left = any(strcmp(tail, {'left', 'both'}));
if fit_right
    [info.k_right, info.cutoff_right, info.sigma_right, info.reason_right] = ...
        local_fit_upper_tail(sorted, n_tail);
end
if fit_left
    % The lower tail of x is the upper tail of -x. Negating the sorted
    % draws and reversing their order leaves them sorted ascending.
    negated = -sorted(n_draws:-1:1);
    [info.k_left, negated_cutoff, info.sigma_left, info.reason_left] = ...
        local_fit_upper_tail(negated, n_tail);
    info.cutoff_left = -negated_cutoff;
end

% ---------------------------------------------------------------------------
% Combine
% ---------------------------------------------------------------------------
if fit_right && ~isempty(info.reason_right)
    info.reason = info.reason_right;
    return
end
if fit_left && ~isempty(info.reason_left)
    info.reason = info.reason_left;
    return
end
% Every requested tail has an estimate. Report the larger one; with a single
% tail the comparison is against -Inf and returns that tail.
k_right = info.k_right;
k_left = info.k_left;
if ~fit_right
    k_right = -Inf;
end
if ~fit_left
    k_left = -Inf;
end
if k_right >= k_left
    k = info.k_right;
    info.side = 'right';
    info.cutoff = info.cutoff_right;
    info.sigma = info.sigma_right;
else
    k = info.k_left;
    info.side = 'left';
    info.cutoff = info.cutoff_left;
    info.sigma = info.sigma_left;
end
end

% ===========================================================================
% Local functions
% ===========================================================================

function [k, cutoff, sigma, reason] = local_fit_upper_tail(sorted, n_tail)
%Fit the n_tail largest values of an ascending column vector.
%The caller guarantees 5 <= n_tail <= numel(sorted) - 1.
k = NaN;
sigma = NaN;
reason = '';
n_draws = numel(sorted);
tail_draws = sorted(n_draws - n_tail + 1:n_draws);
% The largest draw that is not in the tail. With ties it can equal the
% smallest tail draw, which gives exceedances of exactly zero.
cutoff = sorted(n_draws - n_tail);
if tail_draws(n_tail) == tail_draws(1)
    reason = 'constant_tail';
    return
end
exceedances = tail_draws - cutoff;
[k_raw, sigma_raw] = local_gpd_profile_fit(exceedances);
if ~isfinite(k_raw) || ~isfinite(sigma_raw)
    reason = 'degenerate_tail_fit';
    return
end
% Weakly informative prior on k: ten prior observations at 0.5 (Vehtari et
% al., 2024; the constants are those of posterior 1.6.0 gpdfit). It
% stabilizes k for short tails.
prior_weight = 10;
prior_center = 0.5;
k = (n_tail * k_raw + prior_weight * prior_center) / (n_tail + prior_weight);
sigma = sigma_raw;
end

function [k_raw, sigma] = local_gpd_profile_fit(y)
%Zhang and Stephens (2009) estimate for ascending, nonnegative exceedances.
%Returns NaN for both outputs when the profile is undefined. The largest
%exceedance is positive because the caller excluded a constant tail.
k_raw = NaN;
sigma = NaN;
n = numel(y);
y_row = reshape(y, 1, n);

% First-quartile exceedance. It scales the grid, so it must be positive;
% zero means a quarter or more of the tail is tied with the cutoff. This
% check is also what prevents a division by zero in the grid below.
first_quartile = y_row(floor(n / 4 + 0.5));
if ~(first_quartile > 0)
    return
end

% Grid of theta values, as a column. The largest grid value is below
% 1 / max(y), so 1 - theta * y stays positive for every exceedance.
n_grid = 30 + floor(sqrt(n));
grid_index = reshape(1:n_grid, n_grid, 1);
theta = 1 / y_row(n) + ...
    (1 - sqrt(n_grid ./ (grid_index - 0.5))) / (3 * first_quartile);

% Shape that maximizes the likelihood at each theta (one row per grid
% value, one column per exceedance). theta and the shape have opposite
% signs, so their ratio below, which equals 1 / sigma, is positive. A grid
% value of exactly zero gives 0/0 = NaN, which fails the test and leaves
% the estimate unavailable; the test also keeps log() away from a
% nonpositive argument.
shape_at_theta = mean(log1p(-theta * y_row), 2);
inverse_scale = -theta ./ shape_at_theta;
if any(~(inverse_scale > 0)) || any(~isfinite(inverse_scale))
    return
end

% Profile log-likelihood at each grid value, then normalized weights.
% Subtracting the maximum first keeps exp() in range.
log_profile = n * (log(inverse_scale) - shape_at_theta - 1);
weights = exp(log_profile - max(log_profile));
weights = weights / sum(weights);
theta_hat = sum(theta .* weights);
if ~isfinite(theta_hat) || theta_hat == 0
    return
end
k_raw = mean(log1p(-theta_hat * y_row));
sigma = -k_raw / theta_hat;
end
