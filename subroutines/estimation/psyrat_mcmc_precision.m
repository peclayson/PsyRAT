function d = psyrat_mcmc_precision(x, varargin)
%Chain-aware precision of the posterior mean of one quantity, with the
%convergence and tail diagnostics that a precision gate needs beside it.
%
% d = psyrat_mcmc_precision(x)
% d = psyrat_mcmc_precision(x, 'thresholds', t, 'tail', 'right')
%
%The question this function answers is how well the arithmetic mean of the
%draws estimates the posterior mean. That is a statement about the
%untransformed draws, so it is answered with the Monte Carlo standard error
%(MCSE) of the untransformed mean. A rank-normalized bulk effective sample
%size is NOT a substitute for it: ranks do not change when the largest draws
%are made ten times larger, and the mean does. Heavy-tailed positive draws
%can therefore have a large bulk ESS and an R-hat near 1 while their mean is
%imprecise. ess_bulk and ess_mean are returned as separate fields for that
%reason, and the tail-driven fixture in tests/TestMcmcPrecision.m shows a
%case where they lead to different conclusions.
%
%HOW A CALLER MUST READ THE OUTPUT
% 1. Test d.status first. An output that could not be computed is NaN.
% 2. Write every threshold in the positive form, the form that is true only
%    for an acceptable value:
%        ok = d.khat < 0.5;     ok = d.rhat < 1.01;     ok = d.ess_bulk >= 400;
%    Every comparison with NaN is false. A rule written as a failure test,
%    such as failed = d.khat >= 0.5, is therefore false for an unavailable
%    k and would let it pass.
% 3. status 'assessed' covers only what was requested. With 'tail','none' it
%    says nothing about khat or top1_share, and without thresholds it says
%    nothing about the effective sample size at an interval endpoint. A
%    gate for a positive, unbounded quantity has to request those outputs
%    and check them.
% 4. This function applies no cutoff of its own. Every number is returned
%    for the caller's policy to judge.
%
%Inputs
% x - post-warmup draws of one scalar quantity, iterations by chains. Chains
%     are columns. Rows are in sampling order within each chain. The result
%     depends on that order: shuffled draws give a different and wrong MCSE.
%
%Optional inputs (name-value pairs)
% 'thresholds' - numeric array t, default []. For each t(j) the effective
%                sample size of the indicator x <= t(j) is returned. Pass
%                the interval endpoints at full precision, exactly as they
%                were computed from these draws. An endpoint rounded for
%                display defines a different indicator, and one rounded
%                past the nearest draw can change which draws it counts.
%                The quantile convention behind the endpoints is the
%                caller's; this function only uses the numbers it is given.
% 'tail'       - 'right' (default), 'both', or 'none'. Selects the tail
%                that khat describes. 'none' skips khat and top1_share,
%                which are meant for positive, unbounded quantities.
%
%Output: struct d
% mean       - arithmetic mean of all draws.
% sd         - standard deviation of all draws (divisor N - 1).
% rhat       - rank-normalized split R-hat: the larger of the bulk version
%              (ranks of the draws) and the tail version (ranks of the draws
%              folded about their median), as in Vehtari et al. (2021).
% ess_bulk   - effective sample size of the rank-normalized split chains.
% ess_tail   - the smaller of the effective sample sizes of the indicators
%              x <= q05 and x <= q95, with q the type-7 sample quantiles of
%              the pooled draws. It concerns the 5% and 95% quantiles and
%              says nothing direct about other interval endpoints.
% ess_mean   - effective sample size for the mean of the untransformed
%              draws, from the split chains.
% mcse_mean  - sd / sqrt(ess_mean): the chain-aware Monte Carlo standard
%              error of the arithmetic mean.
% ess_at     - effective sample size of the indicator x <= t(j) for each
%              supplied threshold; same size as the thresholds.
% khat       - generalized-Pareto shape of the requested tail from
%              psyrat_pareto_khat, at that function's default tail length
%              with r_eff = ess_tail / (number of draws). For 'both' it is
%              the larger of the right and left estimates, and it is NaN if
%              either tail cannot be fitted (the reference package would
%              return the other tail). NaN for 'none'.
% top1_share - share of the sum of the positive draws that the largest 1%
%              of draws contribute. Exact rule: with N draws, take the
%              ceil(N / 100) largest draws; divide the sum of those among
%              them that are positive by the sum of all positive draws.
%              Draws that are zero or negative add nothing to either sum.
%              NaN when no draw is positive, and NaN for tail 'none'. This
%              is a descriptive quantity defined here, not a package value.
% longest_repeat_run - the largest number of consecutive, exactly equal
%              draws within any single chain: 1 when no draw equals the
%              draw before it, and the number of iterations when a chain
%              is constant. Descriptive; see "Repeated draws" below. It is
%              reported whenever x is a finite numeric matrix, including
%              when status is 'unavailable' for another reason, and it
%              does not enter status.
% status     - 'assessed'    every requested output is finite
%              'partial'     the chain diagnostics were computed, and at
%                            least one requested output is unavailable
%              'unavailable' the input failed a precondition; only mean,
%                            sd, and longest_repeat_run are reported, when
%                            they are defined
% reasons    - 1-by-K cell array of reason codes, empty when status is
%              'assessed'.
%
%Reason codes
% Preconditions (status 'unavailable'). Several can apply at once.
%   'invalid_input'    x is not a nonempty real numeric matrix
%   'nonfinite_draws'  x contains NaN or Inf (mean and sd are then NaN too)
%   'too_few_draws'    fewer than 12 iterations per chain
%   'single_chain'     fewer than two chains
%   'constant_draws'   every draw is equal (mean is that value, sd is 0)
%   'constant_chain'   at least one chain never moves while the draws are
%                      not all equal
% Individual outputs (status 'partial').
%   'rhat_zero_within_variance'    every split chain is constant
%   'ess_bulk_unavailable', 'ess_mean_unavailable'
%                                  the split chains hold a single value
%   'ess_tail_constant_indicator'  a 5% or 95% indicator is the same for
%                                  every draw (heavy ties at an extreme)
%   'ess_at_constant_indicator'    a threshold lies outside the draws, or is
%                                  NaN, so its indicator is constant
%   'khat_<reason>'                psyrat_pareto_khat returned NaN; <reason>
%                                  is its reason code
%   'top1_share_no_positive_draws'
%   'nonfinite_output'             a requested output is not finite and no
%                                  other code explains it
%
%What is treated as a failure, and why
% Unusable data never raise an error, because this function is called in a
% loop over a few hundred quantities and one bad quantity must not stop the
% rest. Unavailable outputs are NaN, never zero and never Inf, and each comes
% with a reason. An unrecognized option is a programming error and does
% raise one.
%
% A chain that sits at one value while other chains move is reported as
% 'constant_chain' and nothing is assessed. It is not dropped and the
% remaining chains are not assessed without it. The reference package
% returns finite values for such input, and several of them can look
% acceptable (see the stuck-chain fixture), which is why the check is
% explicit. Whether a quantity that is constant in every draw is a permitted
% structural constant is decided by the caller from the model contract; this
% function reports 'constant_draws' and makes no exception itself.
%
% Limit of that check: it is exact and covers a whole chain. A chain that
% moves even once is assessed. What then signals the problem depends on
% where the chain is stuck. In the stuck-chain fixture, where the stuck
% value is the pooled median, changing one draw of the stuck chain leaves
% R-hat as the only signal (1.52, with bulk and tail ESS near 2,000). A
% chain stuck at a value away from the center also lowers the bulk ESS.
%
% The minimum of 12 iterations per chain is a numerical floor, not a
% statement about adequacy. Each split half then has six draws, the shortest
% length at which the autocorrelation sum examines a lag pair beyond lags 0
% and 1. The caller's thresholds on ESS decide adequacy.
%
%Repeated draws (longest_repeat_run)
% A chain that freezes for part of a run is not detected by R-hat, ESS, or
% the MCSE of the mean. In the fixture 'frozen_tail' (500 by 4 standard
% normal draws, one chain held at one value for its last 100 iterations),
% R-hat is 1.0035, bulk ESS 1335, tail ESS 1946, and the MCSE is 2.7% of the
% SD, while 5% of all draws are one repeated value. longest_repeat_run
% reports the stretch directly: 101 for that fixture.
%
% What it is for: a check made once per fit on lp__, the log density that
% the sampler reports. For a model whose parameters are all continuous,
% lp__ takes a different value at every distinct position, so equal
% consecutive values of lp__ mean that a transition ended where it started.
% An isolated repeat may occur in a healthy fit; a long run is a stretch in
% which the sampler did not move. The caller chooses the cutoff and should
% calibrate it on fits known to be healthy. This function applies none.
%
% What it must not be used for: a quantity that can legitimately repeat. A
% count, an indicator, a rounded quantity, or a quantity bounded at a value
% that it reaches (a variance component at zero, a correlation at one) has
% repeated draws with no fault in the sampler. For such quantities the
% number is still returned and is correct as a description (the Poisson
% fixture has a run of 5), and it carries no diagnostic meaning.
%
% Equality is exact equality of the stored doubles. CmdStan writes draws to
% its output files with a limited number of significant digits, set by its
% sig_figs output argument (default 8 since CmdStan 2.37.0; about 6 before
% that and with sig_figs = -1), so runs are counted in the rounded values.
% Rounding can make two distinct neighboring draws equal, which is rare for
% lp__ at 8 digits, and it cannot break a true run. The sampler's energy__
% column is not a substitute for lp__ here: the momentum is redrawn at
% every iteration, so the energy changes even when the position repeats.
%
%Method and conventions
% The estimators are those of Vehtari, Gelman, Simpson, Carpenter, and
% Buerkner (2021): each chain is split in half (an odd chain leaves out its
% middle draw for the split only), ranks are averaged over ties and mapped
% to normal scores with the offset 3/8, and the effective sample size sums
% autocorrelations with Geyer's initial positive and initial monotone
% sequence rules. The numerical conventions follow R package posterior,
% version 1.6.0 (rhat, ess_bulk, ess_tail, ess_mean, mcse_mean, ess_basic,
% ess_quantile), whose values are the reference in
% tests/fixtures/mc_precision/.
%
%Every deliberate difference from posterior 1.6.0
% Items 1, 4, 5, 7, and 8 return NaN with a reason where the package
% returns a number. Item 2 assesses input whose total range is below
% 2.2e-16, which the package treats as constant. Item 6 returns a different
% number. Item 3 adds outputs. Items 4 to 8 are implemented in
% psyrat_pareto_khat and are listed in its header as well.
%  1. One chain, a chain that never moves, and fewer than 12 iterations per
%     chain are refused (NaN with a reason). The package returns numbers.
%  2. Constant input is detected by exact equality. The package uses an
%     absolute tolerance of about 2.2e-16, which depends on the scale.
%  3. longest_repeat_run and top1_share have no counterpart in the package.
%  4. khat is NaN with 'khat_degenerate_tail_fit' where the package returns
%     Inf (a quarter or more of the tail tied with its cutoff).
%  5. With 'both', khat is NaN if either tail cannot be fitted. The package
%     returns the k of the other tail.
%  6. With 225 draws or fewer and a count not divisible by 5, the tail is
%     the floor(N / 5) largest draws. The package's tail length N / 5 is
%     then fractional, and its index arithmetic leaves the largest draw
%     out of the tail.
%  7. With 225 draws or fewer the package's tail length does not use r_eff,
%     so the package returns a k even when the tail ESS is unavailable.
%     This function requires a finite, positive r_eff at every N and
%     returns NaN with 'khat_r_eff_unavailable' otherwise.
%  8. A tail length that leaves no draw below the tail gives NaN with
%     'khat_tail_longer_than_draws'. The package has no defined behavior.
% One package convention is kept although it is an artifact: when no lag
% pair beyond lags 0 and 1 is examined, the effective sample size is N / 2
% (see local_ess).
%
%This is an independent kernel. It does not call psyrat_rank_diagnostics,
%whose output struct is stored by other results, and it uses a sort-based
%rank so that no Statistics Toolbox function is needed.
%tests/TestMcmcPrecision.m requires the two kernels to agree on the fixtures
%they share.
%
%No random numbers are drawn and no state is kept between calls.
%
%References
% Vehtari, A., Gelman, A., Simpson, D., Carpenter, B., & Buerkner, P.-C.
%   (2021). Rank-normalization, folding, and localization: An improved R-hat
%   for assessing convergence of MCMC (with discussion). Bayesian Analysis,
%   16(2), 667-718. https://doi.org/10.1214/20-BA1221
% Buerkner, P.-C., Gabry, J., Kay, M., & Vehtari, A. posterior: Tools for
%   working with posterior distributions. R package version 1.6.0.
%
%See also psyrat_pareto_khat, psyrat_nuts_diag.

% Copyright (C) 2026 Peter E. Clayson
% SPDX-License-Identifier: GPL-3.0-or-later

% Numerical floor on the iterations per chain (see the header).
MIN_ITERATIONS = 12;

% ---------------------------------------------------------------------------
% Options
% ---------------------------------------------------------------------------
thresholds = [];
tail = 'right';
if mod(numel(varargin), 2) ~= 0
    error('psyrat_mcmc_precision:invalidOption', ...
        'Options must be given as name-value pairs.');
end
for a = 1:2:numel(varargin)
    name = varargin{a};
    value = varargin{a + 1};
    if ~(ischar(name) || (isstring(name) && isscalar(name)))
        error('psyrat_mcmc_precision:invalidOption', ...
            'Option names must be text.');
    end
    switch lower(char(name))
        case 'thresholds'
            thresholds = value;
        case 'tail'
            tail = value;
        otherwise
            error('psyrat_mcmc_precision:invalidOption', ...
                'Unknown option ''%s''.', char(name));
    end
end
tail_is_text = ischar(tail) || (isstring(tail) && isscalar(tail));
if ~tail_is_text || ~any(strcmp(char(tail), {'right', 'both', 'none'}))
    error('psyrat_mcmc_precision:invalidOption', ...
        'tail must be ''right'', ''both'', or ''none''.');
end
tail = char(tail);
if ~(isnumeric(thresholds) && isreal(thresholds))
    error('psyrat_mcmc_precision:invalidOption', ...
        'thresholds must be a real numeric array.');
end
thresholds = double(thresholds);

% ---------------------------------------------------------------------------
% Output template: everything unavailable until it has been computed
% ---------------------------------------------------------------------------
d = struct('mean', NaN, 'sd', NaN, 'rhat', NaN, ...
    'ess_bulk', NaN, 'ess_tail', NaN, 'ess_mean', NaN, 'mcse_mean', NaN, ...
    'ess_at', NaN(size(thresholds)), 'khat', NaN, 'top1_share', NaN, ...
    'longest_repeat_run', NaN, ...
    'status', 'unavailable', 'reasons', {cell(1, 0)});

% ---------------------------------------------------------------------------
% Preconditions
% ---------------------------------------------------------------------------
if ~isnumeric(x) || ~isreal(x) || isempty(x) || ~ismatrix(x)
    d.reasons = {'invalid_input'};
    return
end
x = double(x);
[n_iterations, n_chains] = size(x);
n_draws = n_iterations * n_chains;
if any(~isfinite(x(:)))
    % A mean or SD of draws that include NaN or Inf is not an estimate of
    % anything, so they stay NaN as well.
    d.reasons = {'nonfinite_draws'};
    return
end

% Reported for every finite input, whatever the checks below decide.
d.longest_repeat_run = local_longest_repeat_run(x);

% The pooled draws in ascending order are used for the constant check, the
% tail quantiles, and the top-1% share.
pooled = sort(x(:));
reasons = cell(1, 0);
if n_iterations < MIN_ITERATIONS
    reasons{end + 1} = 'too_few_draws';
end
if n_chains < 2
    reasons{end + 1} = 'single_chain';
end
if pooled(n_draws) == pooled(1)
    reasons{end + 1} = 'constant_draws';
elseif any(max(x, [], 1) == min(x, [], 1))
    reasons{end + 1} = 'constant_chain';
end

if pooled(n_draws) == pooled(1)
    % Stated exactly. A computed mean of N equal values need not return
    % that value in floating point, and the SD would then not be zero.
    d.mean = pooled(1);
    d.sd = 0;
else
    d.mean = mean(x(:));
    d.sd = std(x(:));
end
if ~isempty(reasons)
    d.reasons = reasons;
    return
end

% ---------------------------------------------------------------------------
% Rank-normalized split R-hat and bulk effective sample size
% ---------------------------------------------------------------------------
halves = local_split(x);
z_bulk = local_normal_scores(halves);
% Folding about the median turns a difference in scale between chains into
% a difference in location, which the R-hat statistic can detect.
folded = abs(x - median(x(:)));
z_tail = local_normal_scores(local_split(folded));
rhat_bulk = local_rhat(z_bulk);
rhat_tail = local_rhat(z_tail);
if isnan(rhat_bulk) || isnan(rhat_tail)
    reasons{end + 1} = 'rhat_zero_within_variance';
else
    d.rhat = max(rhat_bulk, rhat_tail);
end

d.ess_bulk = local_ess(z_bulk);
if isnan(d.ess_bulk)
    reasons{end + 1} = 'ess_bulk_unavailable';
end

% ---------------------------------------------------------------------------
% Tail effective sample size (5% and 95% quantile indicators)
% ---------------------------------------------------------------------------
ess_q05 = local_indicator_ess(x, local_quantile7(pooled, 0.05));
ess_q95 = local_indicator_ess(x, local_quantile7(pooled, 0.95));
if isnan(ess_q05) || isnan(ess_q95)
    reasons{end + 1} = 'ess_tail_constant_indicator';
else
    d.ess_tail = min(ess_q05, ess_q95);
end

% ---------------------------------------------------------------------------
% Precision of the arithmetic mean: untransformed draws, split chains
% ---------------------------------------------------------------------------
d.ess_mean = local_ess(halves);
if isnan(d.ess_mean)
    reasons{end + 1} = 'ess_mean_unavailable';
else
    % ess_mean is positive and finite here, so the division is safe.
    d.mcse_mean = d.sd / sqrt(d.ess_mean);
end

% ---------------------------------------------------------------------------
% Indicator effective sample size at the caller's thresholds
% ---------------------------------------------------------------------------
for j = 1:numel(thresholds)
    d.ess_at(j) = local_indicator_ess(x, thresholds(j));
end
if any(isnan(d.ess_at(:)))
    reasons{end + 1} = 'ess_at_constant_indicator';
end

% ---------------------------------------------------------------------------
% Tail descriptors
% ---------------------------------------------------------------------------
requested = [d.mean, d.sd, d.rhat, d.ess_bulk, d.ess_tail, d.ess_mean, ...
    d.mcse_mean, reshape(d.ess_at, 1, [])];
if ~strcmp(tail, 'none')
    % The package default relative efficiency. If ess_tail is NaN, so is
    % r_eff, and psyrat_pareto_khat reports 'r_eff_unavailable'.
    r_eff = d.ess_tail / n_draws;
    [d.khat, khat_info] = psyrat_pareto_khat(x, tail, [], r_eff);
    if isnan(d.khat)
        reasons{end + 1} = ['khat_' khat_info.reason];
    end

    % Share of the positive total held by the largest 1% of draws.
    n_top = ceil(n_draws / 100);
    positive_total = sum(pooled(pooled > 0));
    if positive_total > 0
        top_draws = pooled(n_draws - n_top + 1:n_draws);
        d.top1_share = sum(top_draws(top_draws > 0)) / positive_total;
    else
        reasons{end + 1} = 'top1_share_no_positive_draws';
    end
    requested = [requested, d.khat, d.top1_share];
end

% ---------------------------------------------------------------------------
% Status
% ---------------------------------------------------------------------------
if all(isfinite(requested))
    d.status = 'assessed';
else
    d.status = 'partial';
    if isempty(reasons)
        reasons{end + 1} = 'nonfinite_output';
    end
end
d.reasons = reasons;
end

% ===========================================================================
% Local functions
% ===========================================================================

function longest = local_longest_repeat_run(x)
%Largest number of consecutive, exactly equal draws within any one chain.
%
%Mark every draw that equals the draw before it in the same chain. A run of
%L equal draws is a block of L - 1 consecutive marks. Padding each column
%with an unmarked row above and below makes every block start and stop
%inside its own column, so in the column-wise differences each block shows
%as one +1 (its start) followed by one -1 (just past its end). Read in
%column-major order, the k-th start and the k-th stop belong to the same
%block, and their distance is the block length. One pass over the draws.
n_chains = size(x, 2);
repeats_previous = x(2:end, :) == x(1:end - 1, :);
padded = [false(1, n_chains); repeats_previous; false(1, n_chains)];
change = diff(double(padded), 1, 1);
block_start = find(change == 1);
block_stop = find(change == -1);
if isempty(block_start)
    % No draw repeats its predecessor.
    longest = 1;
else
    longest = max(block_stop - block_start) + 1;
end
end

function halves = local_split(x)
%Split every chain into its first and second half.
%An iterations-by-chains matrix becomes floor(iterations/2) rows by twice
%the chains. With an odd number of iterations the middle draw belongs to
%neither half. Comparing halves lets R-hat detect a chain that drifts.
n_iterations = size(x, 1);
half = floor(n_iterations / 2);
halves = [x(1:half, :), x(n_iterations - half + 1:n_iterations, :)];
end

function ranks = local_average_ranks(v)
%Ranks 1..N of a column vector, with tied values sharing their mean rank.
%Sort once, find where each run of equal values starts and ends, and give
%every member of a run the midpoint of the positions the run occupies.
n = numel(v);
[sorted, order] = sort(v);
starts_run = [true; sorted(2:n) ~= sorted(1:n - 1)];
first_position = find(starts_run);
last_position = [first_position(2:end) - 1; n];
run_of_each = cumsum(starts_run);
mean_rank_of_run = (first_position + last_position) / 2;
ranks = zeros(n, 1);
ranks(order) = mean_rank_of_run(run_of_each);
end

function z = local_normal_scores(y)
%Rank-normalize: pooled ranks mapped to standard normal quantiles.
%The rank r of N values maps to probability p = (r - 3/8) / (N + 1/4), and
%z is the standard normal quantile of p. For a standard normal variable,
%P(Z <= z) = erfc(-z / sqrt(2)) / 2, so z = -sqrt(2) * erfcinv(2 * p). The
%upper half is computed from 1 - p = (N + 5/8 - r) / (N + 1/4), formed
%directly from the rank, so that both tails keep full precision and the
%scores are exactly antisymmetric.
n = numel(y);
ranks = local_average_ranks(y(:));
z = zeros(n, 1);
lower_half = ranks <= (n + 1) / 2;
p_lower = (ranks(lower_half) - 3/8) / (n + 1/4);
p_upper = (n + 5/8 - ranks(~lower_half)) / (n + 1/4);
z(lower_half) = -sqrt(2) * erfcinv(2 * p_lower);
z(~lower_half) = sqrt(2) * erfcinv(2 * p_upper);
z = reshape(z, size(y));
end

function r = local_rhat(y)
%Potential scale reduction for the columns of y (already split chains).
%   W = mean of the within-chain variances
%   B = n * variance of the chain means
%   R-hat = sqrt(((n - 1) / n * W + B / n) / W) = sqrt((B / W + n - 1) / n)
%NaN when W is zero, which would otherwise be a division by zero.
n = size(y, 1);
within = mean(var(y, 0, 1));
between = n * var(mean(y, 1), 0, 2);
if ~(within > 0)
    r = NaN;
    return
end
r = sqrt((between / within + n - 1) / n);
end

function e = local_indicator_ess(x, threshold)
%Effective sample size of the 0/1 indicator x <= threshold, split chains.
e = local_ess(local_split(double(x <= threshold)));
end

function e = local_ess(y)
%Effective sample size for the mean of the columns of y (split chains).
%
%With n draws in each of m chains, ESS = n * m / tau, where tau is the
%integrated autocorrelation time, 1 + 2 * (sum of the autocorrelations at
%lags 1, 2, ...). The autocorrelations are estimated from all chains
%together (Vehtari et al., 2021):
%   rho(t) = 1 - (W - mean over chains of the lag-t autocovariance) / V
%   W = mean within-chain variance, V = (n - 1) / n * W + variance of the
%   chain means.
%The sum is truncated with Geyer's rules, because estimates at long lags
%are noise: sums of adjacent pairs rho(2j) + rho(2j + 1) are positive and
%decreasing for a reversible chain, so the sum stops at the first pair that
%is not positive, and each pair is capped at the pair before it.
%
%NaN when there are fewer than three draws per chain or all values are
%equal. A chain that is constant while others vary contributes zero
%autocovariance and is kept; this happens for indicators.
[n, m] = size(y);
if n < 3 || max(y(:)) == min(y(:))
    e = NaN;
    return
end

% Autocovariance of every chain at lags 0..n-1 by the Wiener-Khinchin
% relation: the inverse transform of the power spectrum. Zero padding to at
% least 2n - 1 points keeps the circular products from wrapping around. The
% divisor is n at every lag (the biased estimator), as in the reference.
n_fft = 2 ^ nextpow2(2 * n);
centered = y - mean(y, 1);
spectrum = fft(centered, n_fft, 1);
autocovariance = real(ifft(spectrum .* conj(spectrum), [], 1));
autocovariance = autocovariance(1:n, :) / n;
mean_autocovariance = mean(autocovariance, 2);

% Index 1 holds lag 0, the biased within-chain variance.
within = mean_autocovariance(1) * n / (n - 1);
total = mean_autocovariance(1) + var(mean(y, 1), 0, 2);

% Autocorrelation at every lag. total is positive because the values are
% not all equal. Lag 0 is 1 by definition.
rho = 1 - (within - mean_autocovariance) / total;
rho(1) = 1;

% Initial positive sequence. lag is zero based and always even; the pair
% at (lag, lag + 1) sits at indices (lag + 1, lag + 2). kept holds the
% autocorrelations that enter the sum; everything else stays zero. A pair
% whose sum is exactly zero is kept and then ends the search. The bound
% n - 5 keeps the last lags, which rest on very few products, out of the sum.
kept = zeros(n, 1);
kept(1:2) = rho(1:2);
lag = 0;
pair_sum = rho(1) + rho(2);
while lag < n - 5 && pair_sum > 0
    lag = lag + 2;
    pair_sum = rho(lag + 1) + rho(lag + 2);
    if pair_sum >= 0
        kept(lag + 1:lag + 2) = rho(lag + 1:lag + 2);
    end
end
last_lag = lag;
% The even member of the final pair still counts when it is positive, even
% if the pair as a whole was rejected.
if rho(last_lag + 1) > 0
    kept(last_lag + 1) = rho(last_lag + 1);
end

% Initial monotone sequence: no pair may exceed the pair before it.
lag = 0;
while lag <= last_lag - 4
    lag = lag + 2;
    previous_pair = kept(lag - 1) + kept(lag);
    if kept(lag + 1) + kept(lag + 2) > previous_pair
        kept(lag + 1) = previous_pair / 2;
        kept(lag + 2) = previous_pair / 2;
    end
end

% Integrated autocorrelation time: lags 0..last_lag-1 counted twice, minus
% one for lag 0, plus lag last_lag once.
if last_lag == 0
    % No pair beyond lags 0 and 1 was examined. That needs
    % 1 + rho(lag 1) <= 0, a sequence that alternates almost perfectly in
    % every chain. The reference package's value in this corner comes from
    % how R evaluates the index range 1:0, and psyrat_rank_diagnostics
    % reproduces it. It is kept so that the three implementations agree.
    doubled_sum = kept(1);
else
    doubled_sum = sum(kept(1:last_lag));
end
tau = -1 + 2 * doubled_sum + kept(last_lag + 1);

% Negatively correlated draws can give tau below 1, and so an ESS above the
% number of draws. The reference caps ESS at N * log10(N) to keep such
% estimates stable.
n_values = n * m;
tau = max(tau, 1 / log10(n_values));
e = n_values / tau;
end

function q = local_quantile7(sorted, p)
%Type-7 sample quantile (the default in R) of an ascending column vector.
%The quantile sits at fractional position 1 + (N - 1) * p and is linearly
%interpolated between the two neighboring order statistics. When those two
%are equal no arithmetic is done, so a quantile that falls among tied
%values is exactly the tied value and the indicator x <= q includes them.
n = numel(sorted);
position = 1 + (n - 1) * p;
below = floor(position);
above = ceil(position);
q = sorted(below);
if position > below && sorted(above) ~= q
    weight = position - below;
    q = (1 - weight) * q + weight * sorted(above);
end
end
