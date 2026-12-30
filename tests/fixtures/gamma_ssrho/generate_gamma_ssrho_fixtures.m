function info = generate_gamma_ssrho_fixtures(pilotdir, verifydir, preflightfile, outdir)
%GENERATE_GAMMA_SSRHO_FIXTURES Build the Gamma 21 kernel fixtures from the archived evidence.
%
%   info = generate_gamma_ssrho_fixtures(pilotdir, verifydir, preflightfile, outdir)
%
%The fixtures in this folder are reference values that were produced OUTSIDE
%the toolbox, by the Python programs of the Gamma 21 feasibility study. Three
%programs of its frozen source set produced them, and they are not
%interchangeable:
%  - the pilot scripts (pilot_stage2.py, pilot_score.py) produced the
%    participant correlations, the drawn population cells, the per-draw G
%    and D and the participant quantiles, with the pilot's uniform stream;
%  - the frozen fitter (conditional.py, run by preflight.py) produced the
%    spread statistic and the values of the numerical checks; none of those
%    depends on the uniforms;
%  - the reference integrator (reference.py) produced the fixed-parameter
%    values.
%The marginal diagnostics come from the study's diagnostics program
%(marginal.py). The fixtures are what the tests in
%tests/TestGammaSsrhoKernels.m and tests/TestGammaSsrhoDiagnostics.m compare
%the toolbox against. This function copies them out of the archived evidence; it
%computes nothing that a test later checks. The only toolbox code it calls
%reads files (psyrat_gamma_ssrho_csvrows, psyrat_gamma_ssrho_thin) and
%hashes bytes, and each of those is checked here against the archive: the
%selected iterations and the row hashes must equal the ones the reference
%implementation recorded, or the function stops.
%
%Inputs
% pilotdir      - the unpacked pilot archive (folders 24 and 40). Only the
%                 24-pair arm is used.
% verifydir     - the fixed-parameter verification folder (fixtures.csv and
%                 results/comparisons.csv).
% preflightfile - preflight.json of the frozen method (the spread statistic
%                 and the numerical-check values of the pilot arms from the
%                 frozen fitter).
% outdir        - where the fixtures are written (this folder).
%
%Files written
% pilot24_replay.mat           retained marginal draws of the 24-pair pilot
%                              arm, the Stan data, and the reference values
% pilot24_chain1_excerpt.csv   the first two saved draws of chain 1 with the
%                              file's own header and footer, byte for byte
% pilot24_diagnostics.mat      all 500 saved draws of the four chains for a
%                              few columns, with the reference R-hat, bulk
%                              effective sample size and sampler summaries
% fixed_parameter_fixtures.csv the seven fixed-parameter cases
% fixed_parameter_reference.csv their reference values and tolerances
%The folder also holds thinning_reference.csv, which make_thinning_reference.py
%writes with NumPy. This function does not write it; it records its hash.
% provenance.csv               SHA-256 of every file read (source) and of
%                              every file written (fixture)
%
%The pilot data are simulated. No participant-level research data are in
%any of these files.

% SPDX-License-Identifier: GPL-3.0-or-later

arm = fullfile(pilotdir, '24');
nchain = 4; keep = 32; N = 80;

%--- Retained marginal draws -------------------------------------------------
data = jsondecode(fileread(fullfile(arm, 'data.json')));
rows = []; chain = []; draw = []; linehash = {}; chainsha = cell(nchain, 1);
for c = 1:nchain
    R = psyrat_gamma_ssrho_csvrows(fullfile(arm, sprintf('chain%d.csv', c)));
    assert(R.complete && R.nrows == 500, 'Chain %d of the pilot is not a complete 500-draw file.', c);
    sel = psyrat_gamma_ssrho_thin(R.nrows, keep);
    rows = [rows; R.draws(sel, :)]; %#ok<AGROW>
    chain = [chain; repmat(c, keep, 1)]; %#ok<AGROW>
    draw = [draw; sel(:)]; %#ok<AGROW>
    linehash = [linehash; R.linehash(sel)]; %#ok<AGROW>
    chainsha{c} = R.sha256;
    names = R.names;
    %All saved draws of a few columns, for the marginal diagnostics. The
    %selection holds the sampler columns, the quantity with the largest
    %R-hat and the smallest effective sample size in the reference table
    %(b.1), ordinary parameters of each kind, and matrix entries that are
    %structural constants (L_id.1.1, L_id.1.2, cor_id.1.1) next to entries
    %that are not (L_id.2.1, cor_id.2.1).
    dnames = {'lp__', 'accept_stat__', 'stepsize__', 'treedepth__', 'n_leapfrog__', ...
        'divergent__', 'energy__', 'b.1', 'b.2', 'b_sigma.1', 'sd_id.1', 'sd_id.3', ...
        'sd_trl.2', 'cor_p', 'cor_i', 'r_id.1.1', 'r_id.80.4', 'r_trl.24.2', ...
        'L_id.1.1', 'L_id.2.1', 'L_id.1.2', 'cor_id.1.1', 'cor_id.2.1'};
    [found, dcol] = ismember(dnames, R.names);
    assert(all(found), 'A diagnostics column is missing from the pilot chains.');
    dchains(c) = struct('file', sprintf('chain%d.csv', c), 'sha256', R.sha256, ...
        'names', {dnames}, 'draws', R.draws(:, dcol), 'linehash', {cell(0, 1)}, ...
        'meta', R.meta, 'complete', R.complete, 'nrows', R.nrows); %#ok<AGROW>
end
%Reference diagnostics of the selected columns, from the reference
%implementation's table and summary of the same chains.
DT = readtable(fullfile(arm, 'marginal-diagnostics.csv'), 'TextType', 'string', 'Delimiter', ',');
[inref, drow] = ismember(string(dnames), DT.name);
dsum = jsondecode(fileread(fullfile(arm, 'marginal-diagnostics.json')));
dref = struct('names', {dnames(inref)}, 'rhat', DT.rank_folded_split_rhat(drow(inref))', ...
    'bulk_ess', DT.bulk_ess(drow(inref))', 'not_monitored', {dnames(~inref)}, ...
    'ebfmi', [dsum.chains.ebfmi], 'divergences', [dsum.chains.divergences], ...
    'depth_hits', [dsum.chains.depth_hits], 'monitored_in_full_table', dsum.monitored, ...
    'largest_rhat_name', dsum.largest_rhat.name, 'largest_rhat', dsum.largest_rhat.rank_folded_split_rhat, ...
    'lowest_bulk_ess_name', dsum.lowest_bulk_ess.name, 'lowest_bulk_ess', dsum.lowest_bulk_ess.bulk_ess);
chains = dchains; ref = dref;
save(fullfile(outdir, 'pilot24_diagnostics.mat'), 'chains', 'ref', '-v7');
clear chains ref
%Keep only the columns the toolbox reads, to keep the fixture small.
wanted = [{'b.1', 'b.2', 'b_sigma.1', 'b_sigma.2', 'b_dim1.1', 'b_dim2.1', ...
    'b_sigma_dim1.1', 'b_sigma_dim2.1', 'sd_id.1', 'sd_id.2', 'sd_id.3', 'sd_id.4', ...
    'sd_trl.1', 'sd_trl.2', 'cor_p', 'cor_i'}, ...
    local_names('r_id.%d.%d', N, 4), local_names('r_trl.%d.%d', double(data.NTRL), 2)];
[found, col] = ismember(wanted, names);
assert(all(found), 'A column the toolbox reads is missing from the pilot chains.');
names = wanted;
rows = rows(:, col);
D = numel(draw);

%--- Reference values, joined by chain, saved iteration and participant ------
T = readtable(fullfile(arm, 'paired.csv'), 'TextType', 'string');
G = readtable(fullfile(arm, 'reliability-draws.csv'), 'TextType', 'string');
ref = struct('rho', zeros(D, N), 'hyper', zeros(D, 2), 'G', zeros(D, N), 'D', zeros(D, N));
for d = 1:D
    sub = sortrows(T(T.chain == chain(d) & T.draw == draw(d), :), 'person');
    assert(height(sub) == N && isequal(sub.person', 1:N), 'paired.csv is not complete for a retained draw.');
    %The reference implementation selected the same iterations and hashed
    %the same bytes.
    assert(all(sub.draw_sha256 == string(linehash{d})), 'Row hash differs from the reference at chain %d draw %d.', chain(d), draw(d));
    ref.rho(d, :) = sub.rho';
    ref.hyper(d, :) = [sub.location(1), sub.spread(1)];
    gd = sortrows(G(G.chain == chain(d) & G.draw == draw(d), :), 'person');
    assert(height(gd) == N && all(gd.rho == sub.rho), 'reliability-draws.csv does not match paired.csv.');
    assert(all(gd.score_pairs == 24), 'The archived scores are not for 24 pairs.');
    ref.G(d, :) = gd.G';
    ref.D(d, :) = gd.D';
end
assert(height(T) == D * N, 'paired.csv holds draws that the thinning rule does not select.');
ref.data_sha256 = char(T.data_sha256(1));
Q = readtable(fullfile(arm, 'participant-GD.csv'));
assert(isequal(Q.person', 1:N));
ref.q = cat(3, [Q.G025'; Q.G50'; Q.G975'], [Q.D025'; Q.D50'; Q.D975']);
Qr = readtable(fullfile(arm, 'participant-rho.csv'));
assert(isequal(Qr.person', 1:N));
ref.rho_q = [Qr.lower_025'; Qr.median'; Qr.upper_975'];
pre = jsondecode(fileread(preflightfile));
ref.statistic = pre.x24.statistic;
%Numerical-check values of the frozen fitter on the same chains. They do not
%depend on the uniforms, so the toolbox must reproduce them. (person_edge
%does depend on the uniforms and is not stored.)
ref.frozen = struct('retained', pre.x24.retained, 'clipped', pre.x24.clipped, ...
    'refinement', pre.x24.refinement, 'half_difference', pre.x24.half_difference, ...
    'hyper_edge', pre.x24.hyper_edge, 'passed', logical(pre.x24.passed));
ref.score_pairs = 24;

keys = struct('chain', chain, 'draw', draw);
source = struct('description', ['24-pair arm of the Gamma 21 pilot (simulated data). Correlations, cells, ' ...
    'G, D and quantiles from the pilot scripts; statistic and numerical checks from the frozen fitter'], ...
    'uniform_prefix', 'g21-pilot-01', 'pairs', 24, ...
    'chain_sha256', {chainsha}, ...
    'data_json_sha256', psyrat_hash_file(fullfile(arm, 'data.json')), ...
    'paired_csv_sha256', psyrat_hash_file(fullfile(arm, 'paired.csv')), ...
    'reliability_draws_csv_sha256', psyrat_hash_file(fullfile(arm, 'reliability-draws.csv')), ...
    'participant_GD_csv_sha256', psyrat_hash_file(fullfile(arm, 'participant-GD.csv')), ...
    'participant_rho_csv_sha256', psyrat_hash_file(fullfile(arm, 'participant-rho.csv')), ...
    'preflight_json_sha256', psyrat_hash_file(preflightfile));
save(fullfile(outdir, 'pilot24_replay.mat'), 'names', 'rows', 'keys', 'linehash', 'data', 'ref', 'source', '-v7');

%--- Byte-exact excerpt of chain 1: header, two saved draws, footer ----------
fid = fopen(fullfile(arm, 'chain1.csv'), 'r'); bytes = fread(fid, inf, '*uint8')'; fclose(fid);
feed = find(bytes == 10);
first = [1, feed(1:end - 1) + 1]; last = feed;
iscomment = bytes(first) == uint8('#');
plain = find(~iscomment);                       % header line, then the draws
tail = find(iscomment & first > first(plain(end)));
keeplines = [1:plain(3), tail];                 % through the second draw, then the footer
fid = fopen(fullfile(outdir, 'pilot24_chain1_excerpt.csv'), 'w');
for k = keeplines
    fwrite(fid, bytes(first(k):last(k)), 'uint8');
end
fclose(fid);

%--- Fixed-parameter cases and their reference values ------------------------
copyfile(fullfile(verifydir, 'fixtures.csv'), fullfile(outdir, 'fixed_parameter_fixtures.csv'));
A = readtable(fullfile(verifydir, 'results', 'comparisons.csv'), 'TextType', 'string', ...
    'VariableNamingRule', 'preserve');
assert(height(A) == 49, 'The archived comparison table does not hold 49 rows.');
fid = fopen(fullfile(outdir, 'fixed_parameter_reference.csv'), 'w');
fprintf(fid, 'fixture,metric,reference,tolerance\n');
acase = A.("case");
for k = 1:height(A)
    fprintf(fid, '%s,%s,%.17g,%.17g\n', acase(k), A.metric(k), A.reference(k), A.tolerance(k));
end
fclose(fid);

%--- Provenance: what was read and what was written --------------------------
read = [arrayfun(@(c) sprintf('24/chain%d.csv', c), 1:nchain, 'UniformOutput', false), ...
    {'24/data.json', '24/paired.csv', '24/reliability-draws.csv', '24/participant-GD.csv', ...
    '24/participant-rho.csv', '24/marginal-diagnostics.csv', '24/marginal-diagnostics.json'}];
fid = fopen(fullfile(outdir, 'provenance.csv'), 'w');
fprintf(fid, 'role,file,sha256\n');
for k = 1:numel(read)
    fprintf(fid, 'source,pilot/%s,%s\n', read{k}, psyrat_hash_file(fullfile(pilotdir, read{k})));
end
fprintf(fid, 'source,frozen/preflight.json,%s\n', psyrat_hash_file(preflightfile));
fprintf(fid, 'source,verification/fixtures.csv,%s\n', psyrat_hash_file(fullfile(verifydir, 'fixtures.csv')));
fprintf(fid, 'source,verification/results/comparisons.csv,%s\n', ...
    psyrat_hash_file(fullfile(verifydir, 'results', 'comparisons.csv')));
%thinning_reference.csv is written by make_thinning_reference.py, not here.
assert(exist(fullfile(outdir, 'thinning_reference.csv'), 'file') == 2, ...
    'thinning_reference.csv is missing; run make_thinning_reference.py first.');
written = {'pilot24_replay.mat', 'pilot24_chain1_excerpt.csv', 'pilot24_diagnostics.mat', ...
    'fixed_parameter_fixtures.csv', 'fixed_parameter_reference.csv', 'thinning_reference.csv'};
for k = 1:numel(written)
    fprintf(fid, 'fixture,%s,%s\n', written{k}, psyrat_hash_file(fullfile(outdir, written{k})));
end
fclose(fid);

info = struct('draws', D, 'columns', numel(names), 'excerpt_lines', numel(keeplines), ...
    'comparisons', height(A), 'source', source);
end

function names = local_names(pattern, n, m)
%Column names pattern(i, j) for i = 1..n and j = 1..m, in the order i within j.
names = cell(1, n * m);
k = 0;
for j = 1:m
    for i = 1:n
        k = k + 1;
        names{k} = sprintf(pattern, i, j);
    end
end
end
