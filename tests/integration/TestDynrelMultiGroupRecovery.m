classdef TestDynrelMultiGroupRecovery < PsyRATTestBase
    % Live CmdStan known-truth recovery for MULTI-GROUP dynamic reliability
    % (dynrel = 2 with a group column). Fills the coverage gap for the per-group
    % stratification path and confirms the maintainer-decided estimand
    % (2026-06-24): the subject-level dimension is GRAND-mean centered across the
    % whole sample (one common z scale), then each group is fit as its own
    % stratum. Two groups with different dimension means are simulated from the
    % SAME true location-scale parameters; the model must (a) detect two strata,
    % (b) recover sigma_p and the scale slope beta_sigma in each, and (c) carry a
    % grand-centered z (overall mean ~0 with the between-group offset preserved,
    % i.e. NOT centered within group).
    %
    % Skips cleanly (Incomplete, not Failed) when CmdStan/MatlabStan are
    % unavailable. Slow (compiles + samples per group); lives in
    % tests/integration so the unit lane (runAllUnitTests) excludes it.

    methods (TestClassSetup)
        function configureDependencies(testCase)
            PsyRATCmdStanDependencySetup.configure(testCase);
        end
    end

    methods (TestClassTeardown)
        function cleanupCmdStanArtifacts(testCase)
            localCleanupArtifacts(localCmdStanOutputDir(testCase.projectRoot()));
        end
    end

    methods (Test)
        function testTwoGroupsGrandCenteredRecoverTruth(testCase)
            % ---- known truth (shared across both groups); generator in tests/helpers,
            % ONE set of trial effects for all participants, as the fitted model has ----
            [T, truth] = psyrat_sim_dynrel_multigroup();
            bSigma = truth.bSigma;

            rel = localRunDynrelGrouped(testCase, T, 'dynrecov_multigroup');
            psyrat_assume_converged(testCase, rel, 'dynrel multigroup');

            % ---- two strata detected ----
            testCase.assertEqual(rel.analysis, 'ic_dynrel');
            testCase.assertNumElements(rel.out.gro_sds, 2, ...
                'Multi-group dynrel must produce one stratum per group.');

            % ---- grand-mean centering carried through the full pipeline ----
            zAll = rel.data.Dim1_z;
            testCase.verifyEqual(mean(zAll), 0, 'AbsTol', 1e-6, ...
                'Pipeline dimension must be grand-mean centered (overall mean 0).');
            gAll = rel.data.group;
            testCase.verifyLessThan(mean(zAll(strcmp(gAll, 'A'))), -0.3, ...
                'Low-mean group must stay below 0 on the common scale.');
            testCase.verifyGreaterThan(mean(zAll(strcmp(gAll, 'B'))), 0.3, ...
                'High-mean group must stay above 0 on the common scale.');

            % ---- per-group recovery of the universe-score SD and scale slope ----
            for s = 1:2
                gro  = cell2mat(rel.out.gro_sds{s});    % draws x 2
                bsig = cell2mat(rel.out.b_sigma{s});    % draws x 1
                lbl  = char(string(rel.out.labels{s}));
                inGroup = strcmp(truth.grp, lbl);
                testCase.assertEqual(nnz(inGroup), 40, ['No simulated group for stratum ' lbl]);
                simSigP = std(truth.nu_p(inGroup));     % SD of the simulated person effects
                testCase.verifyEqual(mean(gro(:, 1)), simSigP, 'AbsTol', 1.3, ...
                    sprintf('sigma_p not recovered in group %s (simulated %.2f, planted %.2f).', ...
                    lbl, simSigP, truth.sigP));
                testCase.verifyEqual(mean(bsig(:, 1)), bSigma, 'AbsTol', 0.3, ...
                    sprintf('scale slope not recovered in group %s.', lbl));
            end
        end
    end
end

function rel = localRunDynrelGrouped(testCase, dataTbl, tag)
% Run the dynamic-reliability pipeline (dynrel = 2) on grouped data; the group
% column is auto-detected by psyrat_computevarcomp (ngroup > 0 -> per-stratum).
baseDir = localCmdStanOutputDir(testCase.projectRoot());
outDir = fullfile(baseDir, tag);
if ~exist(outDir, 'dir'), mkdir(outDir); end
rel = psyrat_computevarcomp( ...
    'data', dataTbl, ...
    'dynrel', 2, ...
    'chains', 2, ...
    'warmup', 600, ...
    'sampling', 600, ...
    'seed', 12345, ...
    'verbose', 1, ...
    'showgui', 1, ...
    'cmdstanoutdir', outDir);
testCase.verifyEqual(rel.analysis, 'ic_dynrel');
end

function outdir = localCmdStanOutputDir(projectRoot)
outdir = fullfile(projectRoot, 'tests', 'integration', 'cmdstan_artifacts');
if ~exist(outdir, 'dir')
    mkdir(outdir);
end
end

function localCleanupArtifacts(baseDir)
p = fullfile(baseDir, 'dynrecov_multigroup');
if isfolder(p)
    try
        rmdir(p, 's');
    catch
        warning('tests:cleanupDirFailed', ...
            ['Could not remove recovery artifact directory ''%s''. ', ...
            'How to fix: close any process using it and delete it manually.'], p);
    end
end
pats = {'cmdstan*.stan', 'cmdstan*.hpp', 'cmdstan18-*', 'output-*.csv', 'temp.data.R'};
for i = 1:numel(pats)
    files = dir(fullfile(baseDir, pats{i}));
    for j = 1:numel(files)
        if ~files(j).isdir
            delete(fullfile(baseDir, files(j).name));
        end
    end
end
dirs = dir(fullfile(baseDir, 'cmdstan_*'));
dirs = dirs([dirs.isdir]);
dirs = dirs(~ismember({dirs.name}, {'.', '..'}));
for i = 1:numel(dirs)
    try
        rmdir(fullfile(baseDir, dirs(i).name), 's');
    catch
        % best-effort cleanup
    end
end
end
