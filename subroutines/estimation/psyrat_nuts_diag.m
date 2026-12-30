function s = psyrat_nuts_diag(energy, treedepth, divergent, max_depth)
%Summarize the sampler diagnostics of a NUTS run: E-BFMI, divergent
%transitions, and iterations that reached the tree-depth limit.
%
% s = psyrat_nuts_diag(energy, treedepth, divergent, max_depth)
%
%Inputs (post-warmup, iterations by chains, chains in columns, rows in
%sampling order; the three arrays describe the same draws and must have the
%same size)
% energy    - the sampler's energy__ column.
% treedepth - the sampler's treedepth__ column.
% divergent - the sampler's divergent__ column: 0 or 1, numeric or logical.
% max_depth - the tree-depth limit the run was configured with (a positive
%             scalar). It is an input because a count of saturated
%             iterations has no meaning without the limit that applied.
%
%Output: struct s
% ebfmi             - 1-by-chains E-BFMI, one value per chain.
% ebfmi_min         - the smallest per-chain value. NaN if the value of any
%                     chain is unavailable; it is never taken over the
%                     remaining chains.
% ebfmi_pooled      - the single value that CmdStan's diagnose prints (see
%                     "E-BFMI" below).
% n_divergent       - 1-by-chains count of divergent transitions.
% n_divergent_total - their sum.
% n_max_depth       - 1-by-chains count of iterations with
%                     treedepth >= max_depth.
% n_max_depth_total - their sum.
% max_depth         - the limit used (NaN if it was invalid).
% treedepth_observed_max - 1-by-chains largest tree depth that occurs in
%                     each chain. It does not depend on max_depth. See
%                     "Tree depth and divergences" for what it is for.
% available         - true only when all three diagnostics were computed for
%                     every chain and the inputs agree in size.
% reasons           - 1-by-K cell array of reason codes, empty when
%                     available is true:
%     '<input>_empty'          the input is missing or empty
%     '<input>_invalid'        the input is not a real numeric (or, for
%                              divergent, logical) matrix
%     '<input>_nonfinite'      the input contains NaN or Inf
%     'energy_too_few_draws'   fewer than two iterations
%     'energy_constant_chain'  a chain's energy never changes, so its ratio
%                              is 0/0
%     'divergent_not_binary'   a value other than 0 or 1
%     'max_depth_invalid'      max_depth is not a finite positive scalar
%     'size_mismatch'          the usable inputs differ in size
%   with <input> one of energy, treedepth, divergent.
%
%A diagnostic that cannot be computed is NaN. A count is never reported as
%zero when its input is missing, because zero divergences is the passing
%value and a missing input must not look like a pass. Each diagnostic is
%computed from its own input, so one unusable input does not hide the
%others; available is false whenever anything is missing. A per-chain output
%is a 1-by-chains NaN vector when its input is present but unusable, and
%1-by-0 when the input is empty. No input raises an error.
%
%E-BFMI
% The energy Bayesian fraction of missing information compares how far the
% energy moves between successive iterations with how widely it varies
% overall (Betancourt, 2016). For one chain with energies E(1), ..., E(n):
%
%    E-BFMI = sum_{i=2..n} (E(i) - E(i-1))^2 / sum_{i=1..n} (E(i) - mean(E))^2
%
% Low values mean that the momentum resampling explores the energy
% distribution slowly. The nominal warning threshold in CmdStan is 0.3; the
% caller applies its own threshold.
%
% The normalization was matched to CmdStan 2.38.0, file
% src/cmdstan/diagnose.cpp (the energy__ branch, lines 133 to 149), with the
% variance from stan/src/stan/mcmc/chainset.hpp (chainset::variance). That
% code computes
%
%    mean over the N - 1 successive differences of the squared difference
%    ----------------------------------------------------------------------
%    sample variance of the energies, with divisor N - 1
%
% and the two factors of N - 1 cancel, which gives the ratio of sums above.
% CmdStan applies the formula once, to the draws of all chains laid end to
% end in chain order. Its N is therefore the total number of draws, its mean
% is the pooled mean, and its differences include the step from the last
% draw of one chain to the first draw of the next. That value is returned as
% ebfmi_pooled, so that it can be compared with the output of bin/diagnose.
%
% ebfmi applies the same ratio within each chain. This is what a per-chain
% rule needs, and it is not a number that CmdStan prints.
%
% Which value a rule reads. The gate adopted for the Gamma 15/16 analyses
% requires E-BFMI of at least 0.3 in every chain, so it reads ebfmi (or
% ebfmi_min). CmdStan applies its nominal 0.3 line to the pooled value. The
% two rules are different, and neither implies the other in general:
%   - When the chains have the same energy distribution, the numerator and
%     denominator of the pooled ratio are close to the sums of the per-chain
%     numerators and denominators. The pooled value then lies near a
%     weighted average of the per-chain values, one chain with poor energy
%     exploration is diluted by the others, and the per-chain rule is the
%     stricter one. bin/diagnose can then pass a fit that the per-chain rule
%     fails.
%   - The pooled ratio also contains terms that no per-chain ratio has. The
%     steps across chain boundaries add to its numerator, and differences
%     between the mean energies of the chains add to its denominator. When
%     chains sit at different energy levels the pooled value can be below
%     every per-chain value (an example is in tests/TestMcmcPrecision.m:
%     0.40 pooled against 3.33 in each of two chains), so a fit can pass the
%     per-chain rule and fail CmdStan's.
% ebfmi_pooled is returned for comparison with bin/diagnose and is not a
% substitute for the per-chain values.
%
%Tree depth and divergences
% An iteration counts as saturated when treedepth >= max_depth, the
% comparison diagnose.cpp uses. Divergent transitions are the sum of the
% divergent__ flags, as in diagnose.cpp, after checking that every flag is 0
% or 1.
%
% max_depth is taken on trust from the caller, and the count is only as
% good as that number. If the caller passes a limit larger than the one the
% fit was run with, saturated iterations are not counted and the result
% looks clean. This function cannot detect that, because a fit that never
% reached its limit looks the same. treedepth_observed_max is returned so
% that the caller can compare: a largest observed depth well below
% max_depth is consistent either with no saturation or with a max_depth
% that is too large, and the caller should confirm the limit from the
% fit's own configuration. A largest observed depth above max_depth shows
% that the passed limit is smaller than the one the fit used.
%
%Reference
% Betancourt, M. (2016). Diagnosing suboptimal cotangent disintegrations in
%   Hamiltonian Monte Carlo. arXiv:1604.00695.
%
%See also psyrat_mcmc_precision.

% Copyright (C) 2026 Peter E. Clayson
% SPDX-License-Identifier: GPL-3.0-or-later

% Missing trailing arguments are treated as empty inputs.
if nargin < 1, energy = []; end
if nargin < 2, treedepth = []; end
if nargin < 3, divergent = []; end
if nargin < 4, max_depth = []; end

s = struct('ebfmi', zeros(1, 0), 'ebfmi_min', NaN, 'ebfmi_pooled', NaN, ...
    'n_divergent', zeros(1, 0), 'n_divergent_total', NaN, ...
    'n_max_depth', zeros(1, 0), 'n_max_depth_total', NaN, ...
    'max_depth', NaN, 'treedepth_observed_max', zeros(1, 0), ...
    'available', false, 'reasons', {cell(1, 0)});
reasons = cell(1, 0);
% Sizes of the inputs that are usable, for the consistency check at the end.
usable_sizes = zeros(0, 2);

% ---------------------------------------------------------------------------
% E-BFMI
% ---------------------------------------------------------------------------
[energy_ok, reason] = local_check_matrix(energy, 'energy', false);
if ~energy_ok
    reasons{end + 1} = reason;
    s.ebfmi = local_nan_per_chain(energy);
else
    energy = double(energy);
    [n_iterations, n_chains] = size(energy);
    usable_sizes(end + 1, :) = [n_iterations, n_chains];
    s.ebfmi = NaN(1, n_chains);
    if n_iterations < 2
        % One draw has no successive difference and no variance.
        reasons{end + 1} = 'energy_too_few_draws';
    else
        % Per chain: squared successive differences over squared
        % deviations from that chain's mean.
        steps = diff(energy, 1, 1);
        step_sum = sum(steps .^ 2, 1);
        deviation_sum = sum((energy - mean(energy, 1)) .^ 2, 1);
        % A chain whose energy never changes has a zero denominator. Its
        % value stays NaN, which avoids dividing by zero.
        moving = deviation_sum > 0;
        s.ebfmi(moving) = step_sum(moving) ./ deviation_sum(moving);
        if all(moving)
            s.ebfmi_min = min(s.ebfmi);
        else
            reasons{end + 1} = 'energy_constant_chain';
        end

        % Pooled, as CmdStan's diagnose computes it: all chains end to end
        % in column order, one pooled mean, boundary steps included.
        pooled = energy(:);
        pooled_deviation_sum = sum((pooled - mean(pooled)) .^ 2);
        if pooled_deviation_sum > 0
            s.ebfmi_pooled = sum(diff(pooled) .^ 2) / pooled_deviation_sum;
        end
    end
end

% ---------------------------------------------------------------------------
% Divergent transitions
% ---------------------------------------------------------------------------
[divergent_ok, reason] = local_check_matrix(divergent, 'divergent', true);
if ~divergent_ok
    reasons{end + 1} = reason;
    s.n_divergent = local_nan_per_chain(divergent);
else
    divergent = double(divergent);
    usable_sizes(end + 1, :) = size(divergent);
    if any(divergent(:) ~= 0 & divergent(:) ~= 1)
        % Not a flag column. Summing it would not count transitions.
        reasons{end + 1} = 'divergent_not_binary';
        s.n_divergent = NaN(1, size(divergent, 2));
    else
        s.n_divergent = sum(divergent, 1);
        s.n_divergent_total = sum(s.n_divergent);
    end
end

% ---------------------------------------------------------------------------
% Tree-depth saturation
% ---------------------------------------------------------------------------
depth_limit_ok = isnumeric(max_depth) && isreal(max_depth) && ...
    isscalar(max_depth) && isfinite(max_depth) && max_depth > 0;
if depth_limit_ok
    s.max_depth = double(max_depth);
else
    reasons{end + 1} = 'max_depth_invalid';
end
[treedepth_ok, reason] = local_check_matrix(treedepth, 'treedepth', false);
if ~treedepth_ok
    reasons{end + 1} = reason;
    s.n_max_depth = local_nan_per_chain(treedepth);
    s.treedepth_observed_max = local_nan_per_chain(treedepth);
else
    treedepth = double(treedepth);
    usable_sizes(end + 1, :) = size(treedepth);
    % Reported whether or not max_depth is valid.
    s.treedepth_observed_max = max(treedepth, [], 1);
    if depth_limit_ok
        s.n_max_depth = sum(treedepth >= s.max_depth, 1);
        s.n_max_depth_total = sum(s.n_max_depth);
    else
        s.n_max_depth = NaN(1, size(treedepth, 2));
    end
end

% ---------------------------------------------------------------------------
% The usable inputs must describe the same draws
% ---------------------------------------------------------------------------
if size(unique(usable_sizes, 'rows'), 1) > 1
    reasons{end + 1} = 'size_mismatch';
end

s.reasons = reasons;
s.available = isempty(reasons);
end

% ===========================================================================
% Local functions
% ===========================================================================

function [ok, reason] = local_check_matrix(a, label, allow_logical)
%True when a is a nonempty, real, finite, numeric (or logical) matrix.
%Otherwise reason is the code to report, prefixed with the input's name.
ok = false;
reason = '';
if isempty(a)
    reason = [label '_empty'];
    return
end
right_class = isnumeric(a) || (allow_logical && islogical(a));
if ~right_class || ~isreal(a) || ~ismatrix(a)
    reason = [label '_invalid'];
    return
end
if any(~isfinite(a(:)))
    reason = [label '_nonfinite'];
    return
end
ok = true;
end

function v = local_nan_per_chain(a)
%Per-chain placeholder for an unusable input: one NaN per column when the
%input is a nonempty matrix, and 1-by-0 when there are no columns to count.
if isempty(a) || ~ismatrix(a)
    v = zeros(1, 0);
else
    v = NaN(1, size(a, 2));
end
end
