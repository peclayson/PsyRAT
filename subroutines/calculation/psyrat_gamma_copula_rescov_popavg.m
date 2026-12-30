function out = psyrat_gamma_copula_rescov_popavg(alpha_a, alpha_b, lsig_a, lsig_b, ...
    vloc, cloc, clv, ssd, cv, rho, tolerance, levels, strict)
%PSYRAT_GAMMA_COPULA_RESCOV_POPAVG Population-average within-cell residual
% covariance of two concurrent scaled-chi-square events coupled by a Gaussian
% copula, for ONE posterior draw and a vector of dimension-grid points.
%
%   out = psyrat_gamma_copula_rescov_popavg(alpha_a, alpha_b, lsig_a, lsig_b, ...
%             vloc, cloc, clv, ssd, cv, rho)
%   out = psyrat_gamma_copula_rescov_popavg(..., tolerance, levels, strict)
%
% WHAT IT RETURNS. The expected conditional covariance of the two events'
% scores on the observed score scale,
%
%   E[ Cov(Y_a, Y_b | all random effects) ],
%
% with the expectation taken over EVERY random effect of the model: all location
% effects of both events (person, and each non-person facet and interaction)
% and both person log residual-SD effects. This is the copula part of the
% group-level cross-event residual covariance of the concurrent gamma
% location-scale difference designs (analyses 19 and 20). The mean-surface
% interaction cross term is a separate, closed-form quantity and is added by
% the caller (PSYRAT_GAMMA_CROSSCOV_RESCOR and its two-facet twin).
%
% WHY THIS FUNCTION EXISTS (G150; owner ruling of 2026-11-12, and rulings 19 and
% 21 of the scale-submodel decision record). Before this function the group
% surface converted the copula correlation at ONE point, the typical person's
% expected means and typical residual SD (PSYRAT_GAMMA_COPULA_RESCOV called
% once), while the residual VARIANCE beside it was averaged over the person
% population. The two terms therefore described different populations. The
% residual (within-cell) covariance of a randomly drawn cell is the AVERAGE of
% the conditional covariance over cells, and that average is not, in general,
% the conditional covariance at the typical cell, because the conditional
% covariance is a nonlinear function of the cell's mean and residual SD. The
% one-point value stays available from the calling kernels as a labeled
% mean-matched diagnostic.
%
% DIRECTION OF THE DIFFERENCE. Neither value is always the larger. The exact
% prefactor below exceeds the typical-person one by exp(Var(v_a + v_b)/2), which
% raises the magnitude of the population average; averaging the within-cell
% correlation over the shapes usually lowers it. With appreciable person
% residual-SD heterogeneity the first effect dominated in every case examined.
% With none, the population average is slightly the smaller of the two.
%
% THE MODEL, per event k = a, b, for one cell:
%
%   log mu_k    = alpha_k + L_k      L_k = sum of that event's location effects
%   log sigma_k = lsig_k  + v_k      v_k = person log residual-SD effect
%   Y_k | mu_k, sigma_k  ~ scaled chi-square, mean mu_k, variance sigma_k^2,
%                          shape a_k = (mu_k/sigma_k)^2  (nu_k = 2*a_k)
%   (Y_a, Y_b) coupled by a Gaussian copula with correlation rho.
%
% (L_a, L_b, v_a, v_b) is multivariate normal with mean zero. Only the person
% location effects covary with the scale effects.
%
% THE DERIVATION. Within a cell, Cov(Y_a, Y_b | effects) = sigma_a * sigma_b *
% kappa(rho; a_a, a_b), where kappa is the correlation of the two scores under
% the copula. kappa depends on the effects only through the shapes, and
% log a_k = 2*(alpha_k - lsig_k) + 2*d_k with d_k = L_k - v_k. The weight
% sigma_a*sigma_b = exp(lsig_a + lsig_b + s) with s = v_a + v_b. For jointly
% normal (s, d) and any integrable h, E[exp(s)*h(d)] = exp(Var(s)/2) *
% E[h(d + g)] with g = Cov(s, d) (complete the square in the normal density).
% Hence
%
%   E[Cov] = exp(lsig_a + lsig_b + Var(s)/2) * kappa_bar,
%   kappa_bar = E_{d ~ N(0, Sigma_d)} kappa(rho; a_a(d_a + g_a), a_b(d_b + g_b)),
%
%   Var(s)       = ssd_a^2 + ssd_b^2 + 2*cv
%   Var(d_k)     = vloc_k + ssd_k^2 - 2*clv(k,k)
%   Cov(d_a,d_b) = cloc - clv(1,2) - clv(2,1) + cv
%   g_k          = clv(k,1) + clv(k,2) - Cov(v_k, v_a) - Cov(v_k, v_b).
%
% The prefactor is exact. kappa_bar is a bounded quantity (|kappa| <= |rho| and
% kappa has the sign of rho) with no closed form. The values agree with direct
% simulation from the model (frozen in
% TestGammaCopulaRescovPopavg/testMatchesDirectSimulation); the G150 entry of
% the findings ledger records that check and a derivation from a statement of
% the model alone.
%
% HOW kappa_bar IS COMPUTED. Three nested steps, for one draw:
%   1. A table of kappa on a uniform m x m grid of (log a_a, log a_b) that
%      covers every shape the outer rule below can request at any grid point.
%      Each entry is the tensor Gauss-Hermite integral PSYRAT_GAMMA_COPULA_RESCOV
%      uses (n nodes per axis), arranged so that the m shapes of event a and the
%      m shapes of event b are each transformed once: m*(n + n^2) quantile
%      evaluations for the whole table rather than m^2 * (n + n^2).
%   2. A cubic-spline interpolant of the table. kappa is smooth in the log
%      shapes, so a modest table suffices.
%   3. A K x K Gauss-Hermite rule over d (decorrelated), evaluated on the
%      interpolant at every grid point. Because the table is shared, the cost
%      per draw is nearly independent of the number of grid points.
% The table spans 6 SDs of each log shape on either side of the centres. Outer
% nodes beyond that (they exist for K >= 16) are read at the table edge. The
% probability beyond 6 SDs on either axis is below 4e-9 and |kappa| < 1, so
% this changes kappa_bar by less than 4e-9; without it the table would widen
% with K and its resolution would fall as the levels escalate.
%
% CONVERGENCE. The rule is applied to the ESTIMAND, not to each table entry:
% kappa_bar is computed at two successive levels (m, K, n) and accepted when
% the two agree to `tolerance` at every grid point. Table entries at extreme
% shapes (far corners of the outer rule) can be individually imprecise; they
% carry negligible weight, and the estimand-level comparison bounds what
% that imprecision costs. Entries are held to the mathematical bound
% [min(0,rho), max(0,rho)], and the number of entries the bound corrected by
% more than rounding is returned for inspection. A query outside the table, or
% a non-finite result, is an error and is never replaced by a bound.
%
% Inputs (one posterior draw)
%   alpha_a, alpha_b - log-mean intercepts of the two events at each grid point
%                      (vectors of equal length; the dimension slopes are
%                      already applied)
%   lsig_a, lsig_b   - log residual-SD intercepts at each grid point (same size)
%   vloc             - [1 x 2] total log-scale variance of each event's location
%                      effects, summed over every random location effect
%   cloc             - cross-event covariance of the two total location effects
%   clv              - [2 x 2] clv(k,j) = covariance of event k's PERSON location
%                      effect with event j's person log residual-SD effect
%   ssd              - [1 x 2] person log residual-SD SDs
%   cv               - covariance of the two person log residual-SD effects
%   rho              - Gaussian-copula correlation, |rho| < 1
%   tolerance        - absolute agreement required in kappa_bar between two
%                      successive levels, default 1e-5. kappa_bar is bounded
%                      by |rho| < 1, so this is far below reporting precision.
%                      It is not tighter because, at very large spread of the
%                      log shapes (SDs near 2, shapes below 1 common), the
%                      inner rule itself limits agreement to about 5e-6.
%   levels           - [L x 3] rows of [m K n], escalated in order; default
%                      [25 10 16; 33 12 24; 41 16 32; 49 20 48]
%   strict           - true (default): exhausting the levels is an ERROR.
%                      false: return the last level with converged = false.
%                      The surface kernels (PSYRAT_REL_DIFFDYNREL_GAMMA_LS and
%                      its test-retest sibling) pass false on their default
%                      route and COUNT the unsettled draws (owner ruling of
%                      2026-11-13). The per-participant calculators do the same
%                      with the sibling helper PSYRAT_GAMMA_COPULA_RESCOV,
%                      which they, not this function, call. The strict default is for
%                      direct calls and for the tests, where an unsettled
%                      value should not pass unnoticed.
%
% Output struct out
%   value     - E[Cov(Y_a, Y_b | effects)] at each grid point, observed scale
%   kappa_bar - the averaged within-cell correlation at each grid point
%   prefactor - exp(lsig_a + lsig_b + Var(s)/2) at each grid point
%   level     - row of `levels` whose result is returned
%   error     - largest absolute difference in kappa_bar between the last two
%               levels compared (0 when rho is numerically zero)
%   converged - whether `error` met `tolerance`
%   nclamped  - table entries the bound corrected by more than 1e-10 at the
%               returned level
%
% BASE MATLAB ONLY (gammaincinv, erfc, griddedInterpolant).
%
% See also PSYRAT_GAMMA_COPULA_RESCOV, PSYRAT_GAUSS_HERMITE,
% PSYRAT_REL_DIFFDYNREL_GAMMA_LS, PSYRAT_REL_DIFFDYNREL_TRT_GAMMA_LS.

% Copyright (C) 2016-2026 Peter E. Clayson
%
%     This program is free software: you can redistribute it and/or modify
%     it under the terms of the GNU General Public License as published by
%     the Free Software Foundation, either version 3 of the License, or
%     any later version.
%
%     This program is distributed in the hope that it will be useful,
%     but WITHOUT ANY WARRANTY; without even the implied warranty of
%     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
%     GNU General Public License for more details.
%
%     You should have received a copy of the GNU General Public License
%     along with this program (gpl.txt). If not, see
%     <http://www.gnu.org/licenses/>.
%

if nargin < 11 || isempty(tolerance), tolerance = 1e-5; end
if nargin < 12 || isempty(levels)
    levels = [25 10 16; 33 12 24; 41 16 32; 49 20 48];
end
if nargin < 13 || isempty(strict), strict = true; end

% ---- input checks -----------------------------------------------------------
sz = size(alpha_a);
if ~isequal(size(alpha_b), sz) || ~isequal(size(lsig_a), sz) || ~isequal(size(lsig_b), sz)
    error('psyrat_gamma_copula_rescov_popavg:size', ...
        'alpha_a, alpha_b, lsig_a and lsig_b must have the same size (one entry per grid point).');
end
allin = [alpha_a(:); alpha_b(:); lsig_a(:); lsig_b(:); vloc(:); cloc(:); clv(:); ssd(:); cv(:)];
if numel(vloc) ~= 2 || numel(ssd) ~= 2 || ~isequal(size(clv), [2 2]) ...
        || ~isscalar(cloc) || ~isscalar(cv) || any(~isfinite(allin)) ...
        || any(vloc(:) < 0) || any(ssd(:) < 0)
    error('psyrat_gamma_copula_rescov_popavg:input', ...
        ['vloc and ssd must be nonnegative 2-element vectors, clv a 2 x 2 matrix, '...
        'cloc and cv scalars, and every input finite.']);
end
if ~isscalar(rho) || ~isfinite(rho) || abs(rho) >= 1
    error('psyrat_gamma_copula_rescov_popavg:rho', ...
        'The copula correlation must be finite with magnitude below one.');
end
if size(levels,2) ~= 3 || size(levels,1) < 2
    error('psyrat_gamma_copula_rescov_popavg:levels', ...
        'levels must have at least two rows of [m K n].');
end

alpha_a = alpha_a(:); alpha_b = alpha_b(:); lsig_a = lsig_a(:); lsig_b = lsig_b(:);

% ---- exact prefactor: E[sigma_a * sigma_b] ---------------------------------
% Var(s), s = v_a + v_b. A typical-person evaluation uses exp(lsig_a + lsig_b)
% instead, so its prefactor is the smaller one whenever Var(s) > 0.
var_s = ssd(1)^2 + ssd(2)^2 + 2*cv;
prefactor = exp(lsig_a + lsig_b + 0.5*var_s);

% Exactly independent residuals: no integration is needed.
if abs(rho) < 1e-14
    out = struct('value', reshape(zeros(size(alpha_a)), sz), ...
        'kappa_bar', reshape(zeros(size(alpha_a)), sz), ...
        'prefactor', reshape(prefactor, sz), 'level', [0 0 0], ...
        'error', 0, 'converged', true, 'nclamped', 0);
    return
end

% ---- moments of the log-shape deviations d_k = L_k - v_k -------------------
var_d = [vloc(1) + ssd(1)^2 - 2*clv(1,1), vloc(2) + ssd(2)^2 - 2*clv(2,2)];
cov_d = cloc - clv(1,2) - clv(2,1) + cv;
% Tolerate float noise only. A genuinely negative variance, or a correlation
% beyond one, means the moments handed in are not those of a joint normal.
if any(var_d < -1e-12) || cov_d^2 > prod(max(var_d,0)) * (1 + 1e-9) + 1e-18
    error('psyrat_gamma_copula_rescov_popavg:moments', ...
        ['The location and scale moments do not form a valid covariance: '...
        'Var(d) = (%.6g, %.6g), Cov(d_a, d_b) = %.6g. Check that vloc, cloc, '...
        'clv, ssd and cv come from one posterior draw.'], var_d(1), var_d(2), cov_d);
end
sd_d = sqrt(max(var_d, 0));
if all(sd_d > 0)
    r_d = max(min(cov_d / (sd_d(1)*sd_d(2)), 1), -1);
else
    r_d = 0;   % a degenerate axis carries no correlation
end
% Tilt: the sigma_a*sigma_b weighting shifts the centre of each log shape.
% Cov(v_a,v_a) = ssd(1)^2, Cov(v_b,v_b) = ssd(2)^2, Cov(v_a,v_b) = cv.
g = [clv(1,1) + clv(1,2) - ssd(1)^2 - cv, ...
     clv(2,1) + clv(2,2) - cv - ssd(2)^2];
% Centre of log a_k at each grid point (tilt included); log a_k = c_k + 2*d_k.
c_a = 2*(alpha_a - lsig_a + g(1));
c_b = 2*(alpha_b - lsig_b + g(2));

% ---- escalate through the levels -------------------------------------------
prev = []; lastError = NaN;
for L = 1:size(levels,1)
    [kb, nclamped] = localKappaBar(c_a, c_b, sd_d, r_d, rho, ...
        levels(L,1), levels(L,2), levels(L,3));
    if ~isempty(prev)
        lastError = max(abs(kb - prev));
        if lastError <= tolerance
            out = localPack(kb, prefactor, sz, levels(L,:), lastError, true, nclamped);
            return
        end
    end
    prev = kb;
end

if ~strict
    out = localPack(kb, prefactor, sz, levels(end,:), lastError, false, nclamped);
    return
end
error('psyrat_gamma_copula_rescov_popavg:convergence', ...
    ['The population-average copula residual covariance did not converge for '...
    'rho = %.6g: the two largest levels still disagreed by %.6g in the averaged '...
    'within-cell correlation against a tolerance of %.6g. How to fix: widen '...
    '''levels'' or loosen ''tolerance'' deliberately, and record that the '...
    'estimand was evaluated at reduced accuracy - do not accept the '...
    'unconverged value silently.'], rho, lastError, tolerance);

end

% ---------------------------------------------------------------------------
% Local helpers
% ---------------------------------------------------------------------------

function out = localPack(kb, prefactor, sz, level, err, converged, nclamped)
%LOCALPACK Assemble the output struct in the callers' grid shape.
out = struct('value', reshape(prefactor .* kb, sz), 'kappa_bar', reshape(kb, sz), ...
    'prefactor', reshape(prefactor, sz), 'level', level, 'error', err, ...
    'converged', converged, 'nclamped', nclamped);
end

function [kb, nclamped] = localKappaBar(c_a, c_b, sd_d, r_d, rho, m, K, n)
%LOCALKAPPABAR kappa_bar at every grid point for one level (m, K, n).

% Outer rule over d = (d_a, d_b), decorrelated:
%   d_a = sd_a * x_i,   d_b = sd_b * (r_d * x_i + sqrt(1 - r_d^2) * x_j).
[xo, wo] = psyrat_gauss_hermite(K);
[XI, XJ] = ndgrid(xo, xo);
W  = wo * wo';
DA = sd_d(1) * XI;
DB = sd_d(2) * (r_d * XI + sqrt(1 - r_d^2) * XJ);

% Table range: every log shape the outer rule can request, at any grid point,
% up to 6 SDs (see the header). The half-width is padded by one log unit so
% that a degenerate axis (a zero SD) still gives the interpolant a proper
% interval.
reach  = min(max(abs(xo)), 6);
half_a = 2 * sd_d(1) * reach + 1;
half_b = 2 * sd_d(2) * reach * (abs(r_d) + sqrt(1 - r_d^2)) + 1;
grid_a = linspace(min(c_a) - half_a, max(c_a) + half_a, m);
grid_b = linspace(min(c_b) - half_b, max(c_b) + half_b, m);
shape_a = exp(grid_a(:));
shape_b = exp(grid_b(:));

% Inner rule, identical in construction to PSYRAT_GAMMA_COPULA_RESCOV: Z_a on
% the nodes, Z_b = rho*Z_a + sqrt(1 - rho^2)*eps.
[xn, wn] = psyrat_gauss_hermite(n);
% S_a at the n nodes for each of the m shapes of event a (m x n).
S_a = localStandardizedQuantile(repmat(xn', m, 1), repmat(shape_a, 1, n));
% T(k, i) = E_eps[ S_b(rho*x_i + sqrt(1 - rho^2)*eps; shape_b(k)) ]  (m x n).
Z_b = rho * xn + sqrt(1 - rho^2) * xn';       % n x n: rows Z_a node, columns eps node
T = zeros(m, n);
for k = 1:m
    T(k,:) = (localStandardizedQuantile(Z_b, shape_b(k) + zeros(n)) * wn)';
end
% Covariance of the two standardized (mean 1) scores for every shape pair, then
% the correlation: Var(S_k) = 1/shape_k, so kappa = cov * sqrt(shape_a*shape_b).
kappa = ((S_a .* wn') * T' - 1) .* sqrt(shape_a * shape_b');

% Hold the table to the mathematical bound and count the corrections larger
% than rounding (entries at large shapes sit at rho to rounding and are not
% counted). A non-finite ENTRY can arise only at an extreme corner and is set
% to zero and counted; a non-finite RESULT is rejected below.
lo = min(0, rho); hi = max(0, rho);
nclamped = nnz(~isfinite(kappa) | kappa < lo - 1e-10 | kappa > hi + 1e-10);
kappa(~isfinite(kappa)) = 0;
kappa = min(max(kappa, lo), hi);

% No extrapolation: a query outside the table returns NaN, which the check
% after the outer rule turns into an error.
F = griddedInterpolant({grid_a, grid_b}, kappa, 'spline', 'none');

% Outer rule at every grid point: one interpolant evaluation per node pair.
% Queries beyond the 6-SD span are read at the table edge (see the header).
kb = zeros(numel(c_a), 1);
for z = 1:numel(c_a)
    qa = min(max(c_a(z) + 2*DA, c_a(z) - half_a), c_a(z) + half_a);
    qb = min(max(c_b(z) + 2*DB, c_b(z) - half_b), c_b(z) + half_b);
    kb(z) = sum(sum(W .* F(qa, qb)));
end
% min and max would replace a NaN by a bound, so reject it first.
if any(~isfinite(kb))
    error('psyrat_gamma_copula_rescov_popavg:table', ...
        ['The averaged within-cell correlation is not finite: the outer rule '...
        'requested a shape outside the table. This indicates a defect in the '...
        'table range, not a property of the data.']);
end
% The spline can overshoot the bound by rounding where kappa is flat.
kb = min(max(kb, lo), hi);

end

function s = localStandardizedQuantile(z, shape)
%LOCALSTANDARDIZEDQUANTILE Scaled-chi-square quantile at a normal score.
%   Returns F^-1(Phi(z)) for the standardized component with the given shape
%   (rate = shape, hence mean 1 and variance 1/shape). z and shape have the
%   same size. Each tail is taken from its own side so that no probability
%   near 1 is ever formed; this is the method of PSYRAT_GAMMA_COPULA_RESCOV's
%   helper of the same name, repeated here because that helper is local to its
%   file and takes a scalar shape.

s = zeros(size(z));
lower_side = z <= 0;

% Phi(z) = 0.5*erfc(-z/sqrt(2)); accurate for the small (lower) tail.
p_lower = 0.5 * erfc(-z(lower_side)/sqrt(2));
s(lower_side) = gammaincinv(p_lower, shape(lower_side)) ./ shape(lower_side);

% Upper tail: Phi(-z) = 0.5*erfc(z/sqrt(2)), inverted on the upper branch.
q_upper = 0.5 * erfc(z(~lower_side)/sqrt(2));
s(~lower_side) = gammaincinv(q_upper, shape(~lower_side), 'upper') ./ shape(~lower_side);

end
