classdef TestFixtureHashes < PsyRATTestBase
    % G238: the sha256 values stored beside the frozen fixtures in tests/fixtures
    % match the files they name, and each manifest lists as many files as it
    % should (a dropped row would otherwise leave a file unchecked).
    % Hashes are of the raw bytes (psyrat_hash_file). Ignored on purpose:
    % golden_sha256 and fixture_creation_manifest_sha256 (they name files that
    % live outside the repository) and the excluded_invalid_sources entry.

    methods (Test)
        function testStoredHashesMatchTheFiles(t)
            root = fullfile(t.projectRoot(), 'tests', 'fixtures');
            cs = fullfile('constant_source');
            groups = { ...
                'gamma_difftrt_gate manifest',  localBlock(root, 'gamma_difftrt_gate', 'manifest.json'), 4; ...
                'gamma_difftrt_gate derived',   localBlock(root, 'gamma_difftrt_gate', 'derived_manifest.json'), 3; ...
                'gamma_difftrt_occ_marginal',   localDrawFixtures(root), 7; ...
                'mc_precision',                 localBlock(root, 'mc_precision', 'manifest.json'), 35; ...
                'rank_diagnostics',             localRank(root), 28; ...
                'constant_source expression',   localFixtureList(root, fullfile(cs, 'expression_cases')), 16; ...
                'constant_source zero_scope',   localFixtureList(root, fullfile(cs, 'zero_scope_cases')), 8; ...
                'constant_source alias_scope',  localFixtureList(root, fullfile(cs, 'alias_scope_cases')), 7; ...
                'constant_source parent_order', localFixtureList(root, fullfile(cs, 'parent_order_cases')), 5; ...
                'constant_source string_legal', localFixtureList(root, fullfile(cs, 'string_legal_cases')), 3; ...
                'constant_aliases',             localFixtureList(root, 'constant_aliases'), 7};
            for g = 1:size(groups, 1)
                entries = groups{g, 2};
                t.assertSize(entries, [groups{g, 3} 2], ...
                    [groups{g, 1} ': number of stored hashes']);
                for k = 1:size(entries, 1)
                    f = fullfile(root, entries{k, 1});
                    t.assertTrue(isfile(f), ['missing fixture file ' entries{k, 1}]);
                    t.verifyEqual(psyrat_hash_file(f), lower(entries{k, 2}), ...
                        ['sha256 differs: ' entries{k, 1}]);
                end
            end
        end
    end
end

function e = localBlock(root, folder, jsonName)
% Entries of the "sha256" block of a manifest, {path below root, hash}. The names
% hold dots, which jsondecode would rewrite, so the block is read as text.
txt = fileread(fullfile(root, folder, jsonName));
blk = regexp(txt, '"sha256"\s*:\s*\{([^}]*)\}', 'tokens', 'once');
e = cell(0, 2);
if isempty(blk), return; end
tok = regexp(blk{1}, '"([^"]+)"\s*:\s*"([0-9a-f]{64})"', 'tokens');
e = cell(numel(tok), 2);
for k = 1:numel(tok)
    e(k, :) = {fullfile(folder, tok{k}{1}), tok{k}{2}};
end
end

function e = localDrawFixtures(root)
folder = 'gamma_difftrt_occ_marginal';
m = jsondecode(fileread(fullfile(root, folder, 'draw_fixtures.json')));
names = fieldnames(m.files);
e = cell(numel(names), 2);
for k = 1:numel(names)
    e(k, :) = {fullfile(folder, m.files.(names{k}).file), m.files.(names{k}).sha256};
end
end

function e = localRank(root)
folder = 'rank_diagnostics';
m = jsondecode(fileread(fullfile(root, folder, 'binary_manifest.json')));
names = fieldnames(m);
e = cell(0, 2);
for k = 1:numel(names)
    e(end+1, :) = {fullfile(folder, [names{k} '.csv']), m.(names{k}).source_csv_sha256}; %#ok<AGROW>
    e(end+1, :) = {fullfile(folder, [names{k} '.bin']), m.(names{k}).binary_sha256};     %#ok<AGROW>
end
end

function e = localFixtureList(root, folder)
m = jsondecode(fileread(fullfile(root, folder, 'manifest.json')));
n = numel(m.fixtures);
e = cell(n, 2);
for k = 1:n
    f = m.fixtures(k); if iscell(f); f = f{1}; end
    e(k, :) = {fullfile(folder, f.file), f.sha256};
end
end
