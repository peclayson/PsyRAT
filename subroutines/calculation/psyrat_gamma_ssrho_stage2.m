function S = psyrat_gamma_ssrho_stage2(par, keys, data, ufun, cond, isretry)
%PSYRAT_GAMMA_SSRHO_STAGE2 Conditional hierarchy of participant correlations.
%
%   S = psyrat_gamma_ssrho_stage2(par, keys, data, ufun, cond, isretry)
%
%Stage 2 of Gamma design 21. For each retained draw of the Gamma marginal
%model, the paired scores of the two events are turned into normal scores
%with that draw's Gamma distributions (the probability integral transform).
%A Gaussian copula with one correlation per participant is then fitted to
%the paired normal scores. The participant correlations are modeled on the
%Fisher-z scale, h = atanh(rho), as normal with a population location and a
%population spread (SD). The priors are N(0, 1) on the location and
%half-Student-t(3, scale 1) on the spread.
%
%Everything is integrated on fixed midpoint grids, so there is no sampler
%and nothing to tune:
% 1. For every participant, the copula likelihood of the paired scores is
%    evaluated on the grid of Fisher-z points.
% 2. For every (location, spread) cell, each participant's likelihood is
%    averaged over the normal population density for that cell. The log of
%    those averages, summed over participants, plus the log prior, is the
%    log posterior of the cell given this marginal draw.
% 3. One (location, spread) cell is drawn from that posterior, and then one
%    Fisher-z value per participant from the participant's conditional
%    distribution given the cell, by inverting the piecewise-linear
%    distribution function. This is one joint draw of the population and of
%    every participant.
%Marginal draws keep equal weights: each retained draw contributes exactly
%one joint draw, whatever its copula likelihood. That is what makes this a
%cut posterior and not a joint one.
%
%The detection statistic is the posterior median of the population spread.
%The spread-bin probabilities of all retained draws are averaged with equal
%weights, and the mixture distribution function is inverted at 0.5 with
%linear interpolation between bin edges. It does not depend on the uniforms.
%
%Inputs
% par     - parameters of the retained draws (psyrat_gamma_ssrho_params).
% keys    - struct naming the retained draws: .chain and .draw (the saved
%           iteration within the chain) as D-by-1 numeric vectors, row k
%           describing row k of par. Each draw is named once, and the
%           first saved draw of every chain must be among them, because
%           the grid refinement check is made on that draw. The rows may
%           come in any order: results are returned row for row, and the
%           checks that depend on an order use chain order and, within a
%           chain, sampling order.
% data    - Stan data struct: NSUB, ID, TRL, Xdim_vec, meas1, meas2,
%           mu_offset, log_sigma_offset.
% ufun    - function handle. u = ufun(chain, draw) returns 1-by-(1+N)
%           uniforms in (0, 1): the first selects the population cell, the
%           others are the participants in index order.
% cond    - the cond field of psyrat_gamma_ssrho_policy.
% isretry - false for the first attempt, true for the retry (doubled grid,
%           checked against the finest grid).
%
%Output: struct S
% rho             - D-by-N participant correlations, one row per retained draw.
% hyper           - D-by-2 drawn population [location, spread] (Fisher-z scale).
% mass            - D-by-nt spread-bin probabilities of each retained draw.
% statistic       - posterior median of the population spread (NaN on failure).
% retained        - D.
% clipped         - number of probability transforms outside
%                   [clip, 1 - clip], which were clipped.
% refinement      - largest change of the median spread, mean location and
%                   mean spread on the check draws (first saved draw of each
%                   chain) against the finer reference grid.
% half_difference - difference between the statistic from the odd and from
%                   the even retained positions, counted in chain order
%                   and then sampling order.
% hyper_edge      - largest posterior mass on the outer population cells.
% person_edge     - largest participant mass beyond the outer Fisher-z bound.
% grid, ref_grid  - the grids used.
% passed          - true when every numerical check passed.
% error           - '' or the reason for a numerical failure.
%
%A numerical failure (a non-finite or unnormalized posterior, a uniform
%beyond the accumulated mass) does not raise an error. It returns
%passed = false with the reason, because the caller decides whether the
%single retry is still available. Inputs that break the contract above
%(keys that do not match par, a draw named twice, a chain without its first
%saved draw, a uniform source of the wrong size) do raise an error, with an
%identifier that starts with psyrat_gamma_ssrho:stage2.
%
%See also PSYRAT_GAMMA_SSRHO_POLICY, PSYRAT_GAMMA_SSRHO_FIT.

% SPDX-License-Identifier: GPL-3.0-or-later

if isretry
    gridsize = cond.retry_grid; refsize = cond.retry_ref_grid;
else
    gridsize = cond.grid; refsize = cond.ref_grid;
end
N = double(data.NSUB);
D = numel(keys.draw);
S = struct('rho', nan(D, N), 'hyper', nan(D, 2), 'mass', nan(D, gridsize(3)), ...
    'statistic', NaN, 'retained', D, 'clipped', 0, 'refinement', 0, ...
    'half_difference', NaN, 'hyper_edge', 0, 'person_edge', 0, ...
    'grid', gridsize, 'ref_grid', refsize, 'passed', false, 'error', '');
try
    S = local_run(S, par, keys, data, ufun, cond, gridsize, refsize);
catch err
    %Only this function's own numerical failures are turned into a failed
    %result. Anything else is a programming or input error and must surface.
    if ~strcmp(err.identifier, 'psyrat_gamma_ssrho:stage2Numerical')
        rethrow(err);
    end
    S.passed = false;
    S.statistic = NaN;
    S.error = err.message;
end
end

function S = local_run(S, par, keys, data, ufun, cond, gridsize, refsize)
N = double(data.NSUB);
D = numel(keys.draw);
id = double(data.ID(:));
trl = double(data.TRL(:));
zobs = double(data.Xdim_vec(:));
meas = [double(data.meas1(:)), double(data.meas2(:))];
canon = local_check_keys(keys, size(par.b, 1));
mu_offset = reshape(double(data.mu_offset), 1, 2);
ls_offset = reshape(double(data.log_sigma_offset), 1, 2);
npairs = accumarray(id, 1, [N 1]);

G = local_grid(gridsize, cond, true);
Gref = local_grid(refsize, cond, false);
edges = [G.h - G.dh / 2, G.h(end) + G.dh / 2];
outer = abs(G.h) > cond.edge_person;

for d = 1:D
    %--- Normal scores of the paired observations under this draw ---------
    score = zeros(numel(id), 2);
    for e = 1:2
        rid = reshape(par.r_id(d, :, :), N, 4);
        rtrl = reshape(par.r_trl(d, :, :), [], 2);
        mu = exp(mu_offset(e) + par.b(d, e) + zobs * par.b_dim(d, e) + rid(id, e) + rtrl(trl, e));
        sd = exp(ls_offset(e) + par.b_sigma(d, e) + zobs * par.b_sigma_dim(d, e) + rid(id, e + 2));
        %Gamma with mean mu and SD sd: shape (mu/sd)^2 and scale sd^2/mu.
        %MATLAB's gammainc takes (x, shape) and returns the lower tail.
        u = gammainc(meas(:, e) .* mu ./ sd.^2, (mu ./ sd).^2);
        %A transform that is not a number must stop the stage here. MATLAB's
        %min and max ignore NaN, so the clip below would otherwise replace it
        %with the clip value and the failure would go unseen.
        if any(~isfinite(u))
            local_fail('A probability transform was not finite at retained draw %d.', d);
        end
        S.clipped = S.clipped + nnz(u < cond.clip | u > 1 - cond.clip);
        u = min(max(u, cond.clip), 1 - cond.clip);
        score(:, e) = -sqrt(2) * erfcinv(2 * u);
    end
    if any(~isfinite(score(:)))
        local_fail('A probability transform was not finite at retained draw %d.', d);
    end
    %Sufficient statistics of the bivariate normal likelihood, per person.
    Sab = accumarray(id, score(:, 1) .* score(:, 2), [N 1]);
    Sq = accumarray(id, score(:, 1) .* score(:, 1) + score(:, 2) .* score(:, 2), [N 1]);

    %--- Posterior of the population cell given this draw -------------------
    [like, prob] = local_posterior(G, Sab, Sq, npairs);
    spread_mass = sum(reshape(prob, G.nt, G.nm), 2)';

    %--- Grid refinement check on the first saved draw of each chain -------
    if keys.draw(d) == 1
        [~, check] = local_posterior(Gref, Sab, Sq, npairs);
        refmass = sum(reshape(check, Gref.nt, Gref.nm), 2)';
        S.refinement = max([S.refinement, ...
            abs(local_median(spread_mass, cond.sd_max) - local_median(refmass, cond.sd_max)), ...
            abs(prob * G.loc' - check * Gref.loc'), ...
            abs(prob * G.sd' - check * Gref.sd')]);
    end
    S.hyper_edge = max(S.hyper_edge, sum(prob(G.edge)));

    %--- One joint draw: population cell, then every participant -----------
    u = ufun(keys.chain(d), keys.draw(d));
    if numel(u) ~= N + 1 || any(~(u > 0 & u < 1))
        error('psyrat_gamma_ssrho:stage2Uniforms', ...
            'The uniform source must return %d values strictly inside (0, 1).', N + 1);
    end
    k = find(cumsum(prob) >= u(1), 1, 'first');
    if isempty(k)
        local_fail('The population uniform lies beyond the accumulated posterior mass at retained draw %d.', d);
    end
    weights = like .* G.W(:, k)';
    weights = weights ./ sum(weights, 2);
    S.person_edge = max(S.person_edge, max(sum(weights(:, outer), 2)));
    cdf = [zeros(N, 1), cumsum(weights, 2)];
    for p = 1:N
        S.rho(d, p) = tanh(local_interp(u(p + 1), cdf(p, :), edges));
    end
    S.hyper(d, :) = [G.loc(k), G.sd(k)];
    S.mass(d, :) = spread_mass;
end

if any(~isfinite(S.rho(:))) || any(~isfinite(S.mass(:)))
    local_fail('A participant correlation or a spread probability was not finite.');
end
if any(abs(sum(S.mass, 2) - 1) > cond.mass_sum_tol)
    local_fail('The spread probabilities of a retained draw do not sum to one.');
end
%Odd and even retained positions, counted in chain order and then sampling
%order, whatever order the caller supplied the draws in. The statistic is
%averaged in that same order, so it is the same number bit for bit however
%the rows were arranged.
ordered = S.mass(canon, :);
S.half_difference = abs(local_median(ordered(1:2:end, :), cond.sd_max) - ...
    local_median(ordered(2:2:end, :), cond.sd_max));
S.statistic = local_median(ordered, cond.sd_max);
S.passed = S.refinement < cond.refinement_max && S.half_difference < cond.half_diff_max && ...
    max(S.hyper_edge, S.person_edge) < cond.edge_mass_max;
if ~S.passed
    S.error = sprintf(['A stage-2 numerical check was not met: refinement %.3g (limit %.3g), '...
        'odd/even difference %.3g (limit %.3g), boundary mass %.3g (limit %.3g).'], ...
        S.refinement, cond.refinement_max, S.half_difference, cond.half_diff_max, ...
        max(S.hyper_edge, S.person_edge), cond.edge_mass_max);
end
end

function canon = local_check_keys(keys, nrows)
%Checks that the keys name every retained draw once and include the first
%saved draw of each chain, and returns the row order that puts the draws in
%chain order and, within a chain, in sampling order.
chain = double(keys.chain(:));
draw = double(keys.draw(:));
if numel(chain) ~= numel(draw) || numel(draw) ~= nrows
    error('psyrat_gamma_ssrho:stage2Keys', ...
        'The keys name %d chains and %d saved iterations for %d retained draws.', ...
        numel(chain), numel(draw), nrows);
end
if any(~isfinite(chain)) || any(~isfinite(draw)) || any(chain ~= fix(chain)) || ...
        any(draw ~= fix(draw)) || any(chain < 1) || any(draw < 1)
    error('psyrat_gamma_ssrho:stage2Keys', ...
        'Chain numbers and saved iterations must be positive whole numbers.');
end
[sorted, canon] = sortrows([chain, draw]);
if any(all(diff(sorted, 1, 1) == 0, 2))
    error('psyrat_gamma_ssrho:stage2Keys', 'A retained draw is named twice.');
end
%The grid refinement check is made on the first saved draw of each chain.
%Without that draw the check would not run and would look as if it passed.
for c = unique(chain)'
    if ~any(chain == c & draw == 1)
        error('psyrat_gamma_ssrho:stage2Keys', ...
            ['The first saved draw of chain %d is not among the retained draws, '...
            'so the grid refinement check cannot be made.'], c);
    end
end
end

function G = local_grid(gridsize, cond, keepweights)
%Midpoint grids. loc and sd list the (location, spread) cells with the
%spread index running fastest, so reshape(prob, nt, nm) has one column per
%location and one row per spread.
nh = gridsize(1); nm = gridsize(2); nt = gridsize(3);
G = struct('nh', nh, 'nm', nm, 'nt', nt);
G.h = -cond.h_max + ((0:nh - 1) + .5) * (2 * cond.h_max) / nh;
G.dh = (2 * cond.h_max) / nh;
locs = -cond.loc_max + ((0:nm - 1) + .5) * (2 * cond.loc_max) / nm;
sds = ((0:nt - 1) + .5) * cond.sd_max / nt;
G.loc = repelem(locs, nt);
G.sd = repmat(sds, 1, nm);
G.prior = -.5 * G.loc.^2 - 2 * log1p(G.sd.^2 / 3);
G.edge = abs(G.loc) > cond.edge_hyper | G.sd > cond.edge_hyper;
G.cell_sum_tol = cond.cell_sum_tol;
if keepweights
    %Normal density of each Fisher-z point under each cell, up to the
    %constant 1/sqrt(2*pi) and the grid step, which cancel in every use.
    G.W = exp(-.5 * ((G.h' - G.loc) ./ G.sd).^2) ./ G.sd;
else
    G.W = [];
end
end

function [like, prob] = local_posterior(G, Sab, Sq, npairs)
%Copula log likelihood of each participant on the Fisher-z grid. For n
%pairs with correlation r: -n/2 log(1 - r^2) + (r Sab - r^2 (Saa + Sbb)/2)
%/ (1 - r^2), dropping terms that do not depend on r.
r = tanh(G.h);
v = 1 - r .* r;
ll = -.5 * npairs .* log(v) + (Sab .* r - .5 * Sq .* r .* r) ./ v;
like = exp(ll - max(ll, [], 2));
if isempty(G.W)
    %Reference grid: the weight matrix is large and used on four draws
    %only, so it is built in column blocks and never stored.
    K = numel(G.loc);
    logavg = zeros(1, K);
    block = 2048;
    for a = 1:block:K
        cols = a:min(a + block - 1, K);
        Wb = exp(-.5 * ((G.h' - G.loc(cols)) ./ G.sd(cols)).^2) ./ G.sd(cols);
        logavg(cols) = sum(log(like * Wb), 1);
    end
else
    logavg = sum(log(like * G.W), 1);
end
evidence = logavg + G.prior;
top = max(evidence);
prob = exp(evidence - (top + log(sum(exp(evidence - top)))));
if any(~isfinite(prob)) || abs(sum(prob) - 1) >= G.cell_sum_tol
    local_fail('The posterior of the population cells was not finite or not normalized.');
end
end

function m = local_median(masses, sd_max)
%Median of the equal-weight mixture of spread distributions: average the
%bin probabilities, accumulate, and invert at 0.5 between bin edges.
mass = mean(masses, 1);
cdf = [0, cumsum(mass / sum(mass))];
nt = numel(mass);
edges = (0:nt) * (sd_max / nt);
edges(end) = sd_max;
m = local_interp(0.5, cdf, edges);
end

function y = local_interp(x, xp, fp)
%Linear interpolation of fp over the nondecreasing knots xp, at one point.
%Outside the knots the nearest end value is returned. Flat stretches of xp
%are allowed (a bin with zero mass): the interval used is the last one
%whose left knot is at or below x.
n = numel(xp);
if x > xp(n)
    y = fp(n);
    return
end
if x < xp(1)
    y = fp(1);
    return
end
j = find(xp <= x, 1, 'last');
if j == n || xp(j) == x
    y = fp(j);
    return
end
slope = (fp(j + 1) - fp(j)) / (xp(j + 1) - xp(j));
y = slope * (x - xp(j)) + fp(j);
end

function local_fail(varargin)
error('psyrat_gamma_ssrho:stage2Numerical', varargin{:});
end
