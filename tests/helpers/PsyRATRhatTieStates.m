classdef PsyRATRhatTieStates
    % The three values the rank-normalized split R-hat can take for one array
    % of draws, depending only on how rounding orders the two middle draws
    % after folding. Test-side helper; it changes nothing in production.
    %
    % WHY THERE ARE THREE VALUES. psyrat_mcmc_precision reports R-hat as the
    % larger of a "bulk" value (normal scores of the ranks of the draws) and a
    % "folded" value (normal scores of the ranks of |draw - pooled median|),
    % as in Vehtari et al. (2021). With an even number N of draws the median
    % is the midpoint of the two middle draws, x_lo and x_hi, so in exact
    % arithmetic both have the same folded value d = (x_hi - x_lo)/2, and it
    % is the smallest folded value. In floating point the two computed folded
    % values are equal or differ in the last place, and the two draws take
    % folded ranks (1.5, 1.5), (1, 2) or (2, 1). Their normal scores differ by
    % about 0.1 to 0.3 standard units at N = 1,000, which moves two split-chain
    % means and so the folded R-hat. Nothing else in the calculation depends
    % on rounding at that level: the bulk ranks and every other folded rank
    % are unchanged by perturbations far larger than rounding.
    % Consequence: two computations of the SAME quantity whose draws agree to
    % rounding (for example the recovery helper's independent algebra and
    % production's calculators) can report R-hat values that differ by up to
    % about 1e-4 at N = 1,000, 5e-5 at N = 2,000 and 5e-6 at N = 8,000, and
    % only when the folded value is the larger one. The audit of existing fits
    % found and handled the same property (audit-existing-fits/METHODS.md,
    % "Why R-hat is compared with three values"; rhat_tie_states.R).
    %
    % S = PsyRATRhatTieStates.compute(X) for X iterations by chains (chains
    % in columns, rows in sampling order). Fields of S:
    %   available    true when the three states are well defined: an even
    %                number of iterations per chain (so no draw is left out of
    %                the split), and the two middle draws remain the two
    %                smallest folded values when one of them is raised by a
    %                relative 1e-12 (false, for example, when a repeated draw
    %                ties with a middle draw).
    %   bulk         bulk R-hat.
    %   folded       folded R-hat as the draws round natively.
    %   native       'tie', 'lower_first' or 'upper_first': the native order of
    %                the two middle draws' folded values.
    %   folded_states   1-by-3 folded R-hat for [tie, lower_first, upper_first].
    %   rhat_states     1-by-3 max(bulk, folded_states): the three values the
    %                   reported R-hat can take.
    %   rhat_native     max(bulk, folded), which must equal the R-hat of
    %                   psyrat_mcmc_precision for X (checked in
    %                   TestGammaDynamicTwoFacetRecoveryPolicy).
    %
    % The estimators follow psyrat_mcmc_precision (split chains, average
    % ranks over ties, normal scores at (r - 3/8)/(N + 1/4), R-hat =
    % sqrt((B/W + n - 1)/n)); they are re-implemented here because the kernel
    % does not return its bulk and folded parts separately. No random numbers.

    methods (Static)
        function S = compute(x)
            x = double(x);
            [niter, nchains] = size(x);
            v = x(:); N = numel(v);
            S = struct('available', false, 'bulk', NaN, 'folded', NaN, 'native', '', ...
                'folded_states', NaN(1, 3), 'rhat_states', NaN(1, 3), 'rhat_native', NaN);
            if ~(all(isfinite(v)) && nchains >= 2 && niter >= 4)
                return
            end
            S.bulk = localRhat(localScores(localSplit(x)));
            f = abs(x - median(v));
            S.folded = localRhat(localScores(localSplit(f)));
            S.rhat_native = max(S.bulk, S.folded);
            if mod(niter, 2) ~= 0 || mod(N, 2) ~= 0
                return
            end
            [~, order] = sort(v);
            lo = order(N / 2); hi = order(N / 2 + 1);
            d = (v(hi) - v(lo)) / 2;          % common folded value, exact arithmetic
            fs = sort(f(:));
            if ~(d * (1 + 1e-12) < fs(3))
                return                         % the middle pair is not isolated
            end
            if f(lo) == f(hi), S.native = 'tie';
            elseif f(lo) < f(hi), S.native = 'lower_first';
            else, S.native = 'upper_first';
            end
            raise = [0 0; 0 1; 1 0];           % rows: tie, lower first, upper first
            for k = 1:3
                g = f;
                g(lo) = d * (1 + 1e-12 * raise(k, 1));
                g(hi) = d * (1 + 1e-12 * raise(k, 2));
                S.folded_states(k) = localRhat(localScores(localSplit(g)));
            end
            S.rhat_states = max(S.bulk, S.folded_states);
            S.available = true;
        end

        function [ok, distance] = isOneOf(value, S, tol)
            % True when VALUE equals one of S.rhat_states within relative
            % tolerance TOL; DISTANCE is the smallest relative distance.
            distance = min(abs(value - S.rhat_states) ./ max(1, abs(S.rhat_states)));
            ok = isfinite(distance) && distance <= tol;
        end
    end
end

function h = localSplit(x)
% First and second half of every chain as separate columns.
n = size(x, 1); half = floor(n / 2);
h = [x(1:half, :), x(n - half + 1:n, :)];
end

function z = localScores(y)
% Normal scores of the pooled average ranks.
n = numel(y);
[s, order] = sort(y(:));
startsRun = [true; s(2:n) ~= s(1:n - 1)];
first = find(startsRun); last = [first(2:end) - 1; n];
run = cumsum(startsRun);
r = zeros(n, 1); r(order) = (first(run) + last(run)) / 2;
% Lower half from p, upper half from 1 - p formed directly from the rank,
% as psyrat_mcmc_precision does (local_normal_scores), so both tails keep
% full precision.
z = zeros(n, 1);
lower = r <= (n + 1) / 2;
z(lower) = -sqrt(2) * erfcinv(2 * (r(lower) - 3/8) / (n + 1/4));
z(~lower) = sqrt(2) * erfcinv(2 * (n + 5/8 - r(~lower)) / (n + 1/4));
z = reshape(z, size(y));
end

function r = localRhat(y)
n = size(y, 1);
within = mean(var(y, 0, 1));
between = n * var(mean(y, 1), 0, 2);
r = sqrt((between / within + n - 1) / n);
end
