function M = psyrat_gamma_ssrho_diagnostics(chains, diag, expect)
%PSYRAT_GAMMA_SSRHO_DIAGNOSTICS Marginal sampler checks of Gamma design 21.
%
%   M = psyrat_gamma_ssrho_diagnostics(chains, diag)
%   M = psyrat_gamma_ssrho_diagnostics(chains, diag, expect)
%
%Stage 1 of Gamma design 21 is an ordinary CmdStan fit of the Gamma
%location-scale marginal model. Stages 2 and 3 are deterministic functions
%of its saved draws, so the whole result is only as good as those draws.
%This function applies the frozen acceptance rule to ALL saved draws of all
%chains, and says whether the margins may be used.
%
%The margins pass when every one of these holds:
%  - no chain has a divergent transition;
%  - no chain has an iteration that reached the tree-depth limit recorded
%    in its own output file;
%  - every chain has an energy Bayesian fraction of missing information
%    (E-BFMI) of at least diag.ebfmi_min;
%  - every monitored quantity can be assessed (it is finite and it moves in
%    every chain);
%  - the largest rank-normalized, folded, split R-hat is at most
%    diag.rhat_retry;
%  - the smallest bulk effective sample size is at least diag.ess_retry.
%Two further counts are reported and do not decide anything: quantities
%with R-hat above diag.rhat_flag and with bulk effective sample size below
%diag.ess_flag.
%
%Monitored quantities. Every column of the output file is monitored, with
%two exceptions. Sampler columns (names that end in two underscores) are
%left out, except lp__, which is monitored. Entries of Cholesky factors and
%correlation matrices (names that start with L_ or cor_) whose range over
%all draws is below diag.const_ptp are structural constants, such as a
%diagonal of ones, and are left out.
%
%R-hat and effective sample size come from psyrat_rank_diagnostics, which
%implements the same rank-based definitions as the reference
%implementation of the frozen method. E-BFMI and the two counts come from
%psyrat_nuts_diag.
%
%Inputs
% chains - 1-by-C struct array, one element per chain in chain order, as
%          returned by psyrat_gamma_ssrho_csvrows.
% diag   - the diag field of psyrat_gamma_ssrho_policy.
% expect - optional struct of facts the files must agree with:
%          .saved  number of saved draws per chain
%          .seed   the seed the chains were run with
%          A field that is absent or empty is not checked.
%
%Output: struct M
% passed          - true when the margins may be used.
% error           - '' or the reason the files could not be assessed at all
%                   (an incomplete file, a non-finite draw, a header that
%                   does not match). passed is then false.
% reasons         - cell array naming every criterion that was not met.
% chain           - 1-by-C struct array: id, saved, divergences, depth_hits,
%                   ebfmi, max_depth.
% monitored       - number of monitored quantities.
% invalid         - number of them that could not be assessed.
% largest_rhat    - struct with name and value (over assessed quantities).
% lowest_bulk_ess - struct with name and value (over assessed quantities).
% rhat_above_flag - number of assessed quantities with R-hat above the flag.
% ess_below_flag  - number of quantities with bulk ESS below the flag
%                   (a quantity that could not be assessed counts).
% names, rhat, ess_bulk, status - the per-quantity table, in file order.
%
%The function does not throw for a property of the files. It returns
%passed = false with the reason, because the caller decides whether the
%single retry of the analysis is still available.
%
%See also PSYRAT_GAMMA_SSRHO_CSVROWS, PSYRAT_RANK_DIAGNOSTICS, PSYRAT_NUTS_DIAG.

% SPDX-License-Identifier: GPL-3.0-or-later

if nargin < 3 || isempty(expect)
    expect = struct();
end
C = numel(chains);
M = struct('passed', false, 'error', '', 'reasons', {cell(1, 0)}, ...
    'chain', struct('id', cell(1, 0), 'saved', [], 'divergences', [], 'depth_hits', [], ...
    'ebfmi', [], 'max_depth', []), ...
    'monitored', 0, 'invalid', 0, ...
    'largest_rhat', struct('name', '', 'value', NaN), ...
    'lowest_bulk_ess', struct('name', '', 'value', NaN), ...
    'rhat_above_flag', NaN, 'ess_below_flag', NaN, ...
    'names', {cell(1, 0)}, 'rhat', zeros(1, 0), 'ess_bulk', zeros(1, 0), 'status', {cell(1, 0)});

%--- The files must describe one complete, finite set of chains -------------
problem = local_check_files(chains, expect);
if ~isempty(problem)
    M.error = problem;
    M.reasons = {'files'};
    return
end
names = chains(1).names;
N = chains(1).nrows;
%Draws as iterations by columns by chains.
X = cat(3, chains.draws);

%--- Sampler checks, per chain -----------------------------------------------
col = @(name) find(strcmp(names, name), 1);
energy = reshape(X(:, col('energy__'), :), N, C);
depth = reshape(X(:, col('treedepth__'), :), N, C);
divergent = reshape(X(:, col('divergent__'), :), N, C);
maxdepth = arrayfun(@(c) str2double(c.meta.max_depth), chains);
ids = arrayfun(@(c) str2double(c.meta.id), chains);
for c = 1:C
    %Each chain is counted against the limit in its own file.
    s = psyrat_nuts_diag(energy(:, c), depth(:, c), divergent(:, c), maxdepth(c));
    if ~s.available
        M.error = sprintf('The sampler columns of chain %d could not be assessed (%s).', ...
            c, strjoin(s.reasons, ', '));
        M.reasons = {'files'};
        return
    end
    M.chain(c) = struct('id', ids(c), 'saved', N, 'divergences', s.n_divergent_total, ...
        'depth_hits', s.n_max_depth_total, 'ebfmi', s.ebfmi, 'max_depth', maxdepth(c));
end

%--- Rank-based checks of every monitored quantity ---------------------------
K = numel(names);
keep = false(1, K);
rhat = nan(1, K); ess = zeros(1, K); status = cell(1, K);
for k = 1:K
    name = names{k};
    if numel(name) >= 2 && strcmp(name(end - 1:end), '__') && ~strcmp(name, 'lp__')
        continue
    end
    x = reshape(X(:, k, :), N, C);
    if (strncmp(name, 'L_', 2) || strncmp(name, 'cor_', 4)) && ...
            max(x(:)) - min(x(:)) < diag.const_ptp
        continue
    end
    d = psyrat_rank_diagnostics(x);
    keep(k) = true;
    status{k} = d.status;
    if isfinite(d.rhat)
        rhat(k) = d.rhat;
        ess(k) = d.ess_bulk;
    else
        %Not assessable: no R-hat, and an effective sample size of zero.
        status{k} = local_status(d.status);
    end
end
M.names = names(keep);
M.rhat = rhat(keep);
M.ess_bulk = ess(keep);
M.status = status(keep);
M.monitored = nnz(keep);
good = isfinite(M.rhat) & isfinite(M.ess_bulk);
M.invalid = M.monitored - nnz(good);
M.rhat_above_flag = nnz(M.rhat(good) > diag.rhat_flag);
M.ess_below_flag = nnz(~good) + nnz(M.ess_bulk(good) < diag.ess_flag);
if any(good)
    idx = find(good);
    [v, j] = max(M.rhat(idx));
    M.largest_rhat = struct('name', M.names{idx(j)}, 'value', v);
    [v, j] = min(M.ess_bulk(idx));
    M.lowest_bulk_ess = struct('name', M.names{idx(j)}, 'value', v);
end

%--- The acceptance rule ------------------------------------------------------
reasons = cell(1, 0);
if any([M.chain.divergences] > 0), reasons{end + 1} = 'divergences'; end
if any([M.chain.depth_hits] > 0), reasons{end + 1} = 'tree depth'; end
%Written as a negated >= so that an E-BFMI that is not a number fails.
if any(~([M.chain.ebfmi] >= diag.ebfmi_min)), reasons{end + 1} = 'E-BFMI'; end
if M.invalid > 0 || M.monitored == 0, reasons{end + 1} = 'quantity not assessable'; end
if ~(M.largest_rhat.value <= diag.rhat_retry), reasons{end + 1} = 'R-hat'; end
if ~(M.lowest_bulk_ess.value >= diag.ess_retry), reasons{end + 1} = 'bulk ESS'; end
M.reasons = reasons;
M.passed = isempty(reasons);
end

function problem = local_check_files(chains, expect)
%Returns '' when the chain files form one complete and finite set, and the
%reason otherwise.
problem = '';
if isempty(chains)
    problem = 'No chain files were supplied.';
    return
end
names = chains(1).names;
ids = nan(1, numel(chains));
for c = 1:numel(chains)
    R = chains(c);
    if ~R.complete
        problem = sprintf('The output file of chain %d has no timing footer, so the run did not finish.', c);
    elseif R.nrows < 1
        problem = sprintf('The output file of chain %d holds no saved draws.', c);
    elseif R.nrows ~= chains(1).nrows
        problem = sprintf('Chain %d holds %d saved draws and chain 1 holds %d.', c, R.nrows, chains(1).nrows);
    elseif ~isequal(R.names, names)
        problem = sprintf('The columns of chain %d differ from those of chain 1.', c);
    elseif any(~isfinite(R.draws(:)))
        problem = sprintf('Chain %d holds a draw that is not finite.', c);
    elseif ~all(isfield(R.meta, {'id', 'seed', 'max_depth'}))
        problem = sprintf('The header of chain %d does not record the chain id, the seed and the tree-depth limit.', c);
    elseif ~(str2double(R.meta.max_depth) >= 1) || isnan(str2double(R.meta.id))
        problem = sprintf('The header of chain %d records an unusable chain id or tree-depth limit.', c);
    elseif isfield(expect, 'saved') && ~isempty(expect.saved) && R.nrows ~= expect.saved
        problem = sprintf('Chain %d holds %d saved draws; %d were requested.', c, R.nrows, expect.saved);
    elseif isfield(expect, 'seed') && ~isempty(expect.seed) && str2double(R.meta.seed) ~= expect.seed
        problem = sprintf('Chain %d was run with seed %s; seed %d was requested.', c, R.meta.seed, expect.seed);
    end
    if ~isempty(problem)
        return
    end
    ids(c) = str2double(R.meta.id);
end
if numel(unique(ids)) ~= numel(ids)
    problem = 'Two chain files record the same chain id.';
    return
end
for required = {'energy__', 'treedepth__', 'divergent__', 'lp__'}
    if ~any(strcmp(names, required{1}))
        problem = sprintf('The chain files have no column named %s.', required{1});
        return
    end
end
end

function s = local_status(s)
%A quantity whose R-hat is not finite is reported as such, unless the rank
%kernel already gave a more specific reason.
if strcmp(s, 'assessed') || strcmp(s, 'tail_unassessed')
    s = 'nonfinite_rhat';
end
end
