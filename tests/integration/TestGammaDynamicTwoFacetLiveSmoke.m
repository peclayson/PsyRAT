classdef TestGammaDynamicTwoFacetLiveSmoke < PsyRATTestBase
    % Short live fits of the Gamma location-scale two-facet dynamic difference
    % designs (analyses 15 and 16) through the production entry point, with two
    % strata.
    %
    % This is a plumbing test, not a recovery test. The snapshot hook that the
    % emission tests use stops at the first stratum and before CmdStan starts,
    % so it cannot see whether the program accepts the data it is given, whether
    % the second stratum gets its own data-derived intercept prior centers, or
    % whether extraction and storage run to the end. A fit of a few hundred
    % iterations on a tiny table answers those questions. It also shows that
    % the convergence table carries the sampled coordinates of the emitted
    % (cell-coordinate) program. Nothing here judges convergence or estimates.
    properties (TestParameter)
        Level = struct('group', 1, 'participant', 2);
    end

    methods (TestClassSetup)
        function requireDependencies(testCase)
            p = PsyRATCmdStanDependencySetup.resolvePaths(testCase.projectRoot());
            testCase.assertTrue(isfolder(p.cmdstan) && isfolder(p.matlabstan) && isfolder(p.mpm), ...
                'The live smoke test needs CmdStan, the bundled MatlabStan, and MatlabProcessManager.');
            addpath(genpath(p.matlabstan)); addpath(genpath(p.mpm));
            setenv('PSYRAT_TEST_CMDSTAN_PATH', p.cmdstan); setenv('STAN_HOME', p.cmdstan);
        end
    end

    methods (Test)
        function testTwoStrataFitAndStoreTheirOwnCenters(testCase, Level)
            [tbl, factor] = localTwoStrata();
            destination = tempname; mkdir(destination);
            testCase.addTeardown(@() rmdir(destination, 's'));
            oldThreads = getenv('STAN_NUM_THREADS'); setenv('STAN_NUM_THREADS', '1');
            testCase.addTeardown(@() setenv('STAN_NUM_THREADS', oldThreads));

            rel = psyrat_computevarcomp('data', tbl, 'family', 'gamma', 'gammascale', 2, ...
                'diffest', 2, 'diffrescor', 1, 'dynrel', 2, 'sserrvar', Level, ...
                'engine', 1, 'withinchain', 1, 'chains', 2, 'warmup', 150, 'sampling', 50, ...
                'seed', 20261116, 'verbose', 1, 'showgui', 1, ...
                'cmdstanoutdir', fullfile(destination, 'cmdstan'));

            % One column of centers per stratum, each from that stratum's own rows,
            % to the seven significant digits the data writer transmits.
            quantize = @(v) arrayfun(@(x) str2double(sprintf('%e', x)), v);
            testCase.assertEqual(size(rel.out.mu_prior_center), [2 2]);
            testCase.assertEqual(size(rel.out.log_sigma_prior_center), [2 2]);
            groups = {'A', 'B'};
            for g = 1:2
                rows = strcmp(tbl.group, groups{g});
                first = rows & strcmp(tbl.event, 'A'); second = rows & strcmp(tbl.event, 'B');
                logmean = [log(mean(tbl.meas(first))); log(mean(tbl.meas(second)))];
                testCase.verifyEqual(rel.out.mu_prior_center(:, g), quantize(logmean), ...
                    sprintf('Stratum %s does not carry its own log-mean centers.', groups{g}));
                testCase.verifyEqual(rel.out.log_sigma_prior_center(:, g), quantize(logmean + 0.5 * log(2 / 18)), ...
                    sprintf('Stratum %s does not carry its own log residual-SD centers.', groups{g}));
            end
            % The second stratum is the first with every score multiplied by a constant.
            testCase.verifyEqual(rel.out.mu_prior_center(:, 2) - rel.out.mu_prior_center(:, 1), log(factor) * [1; 1], 'AbsTol', 1e-5);

            % Extraction ran to the end for both strata and returned finite draws.
            for name = {'b', 'b_sigma', 'b_dim', 'b_sigma_dim', 'sd_id', 'sd_occ', 'cor_id', 'r_id'}
                testCase.assertEqual(numel(rel.out.(name{1})), 2, sprintf('Missing stratum in %s.', name{1}));
                for g = 1:2
                    draws = cell2mat(rel.out.(name{1}){g});
                    testCase.verifyTrue(all(isfinite(draws(:))), sprintf('Nonfinite draws in %s, stratum %d.', name{1}, g));
                    testCase.verifyEqual(size(draws, 1), 100, sprintf('Unexpected number of draws in %s.', name{1}));
                end
            end
            testCase.verifyEqual(numel(rel.out.conv.data), 2);

            % The convergence table of each stratum monitors the sampled state of
            % the emitted program.
            for g = 1:2
                conv = rel.out.conv.data{g};
                names = conv(2:end, 1);
                for prefix = {'w_pop[', 'u_po1[', 'u_po2[', 'w_disp_mean[', 'w_disp[', 'w_trl[', 'w_tid[', 'w_to[', ...
                        'sd_occ_unit[', 'L_id[', 'level_total[', 'r_id['}
                    testCase.verifyTrue(any(strncmp(names, prefix{1}, numel(prefix{1}))), ...
                        sprintf('Stratum %d: no monitored quantity begins with %s.', g, prefix{1}));
                end
            end

            % Each stratum's intercept draws lie near its own centers (three prior
            % SDs is 1.5), which they could not if the strata shared one center:
            % the two strata are log(factor) apart.
            for g = 1:2
                b = cell2mat(rel.out.b{g});
                testCase.verifyLessThan(abs(mean(b, 1)' - rel.out.mu_prior_center(:, g)), 1.5);
            end
            testCase.assertGreaterThan(log(factor), 3);

            % The fitted program is the snapshot program.
            golden = fileread(fullfile(testCase.projectRoot(), 'tests', 'golden', 'stan', 'dynrel_gamma_ls_diff_trt_onefacet.stan'));
            fitted = rel.stan_in{1};
            if iscell(fitted), fitted = strjoin(reshape(fitted, 1, []), newline); end
            testCase.verifyEqual(strtrim(fitted), strtrim(golden));

            % Provenance names the centers of each stratum.
            lines = psyrat_provenance_lines(struct('rel', rel));
            hit = lines(startsWith(lines, 'Intercept prior centers (data-derived'));
            testCase.verifyNumElements(hit, 2);
            testCase.verifySubstring(hit{1}, 'stratum A'); testCase.verifySubstring(hit{2}, 'stratum B');

            % Ruling R3: each stratum was fitted with two occasion levels (O1, O2),
            % so the few-occasion notice is printed once and names both strata.
            testCase.verifyEqual(rel.out.nocc, [2 2]);
            few = lines(contains(lines, 'Few occasions'));
            testCase.verifyNumElements(few, 1);
            if isscalar(few)
                testCase.verifyTrue(startsWith(few{1}, 'Few occasions'));
                testCase.verifySubstring(few{1}, '2 occasion level(s) in stratum A; 2 occasion level(s) in stratum B');
            end
        end
    end
end

function [tbl, factor] = localTwoStrata()
% Two strata of eight participants, two occasions, two events with unequal
% trial counts. Stratum B is stratum A with every score multiplied by FACTOR,
% so its centers must sit log(FACTOR) above those of A.
factor = 50;
stream = RandStream('mt19937ar', 'Seed', 20261116);
id = []; event = {}; time = {}; meas = []; dim1 = [];
for p = 1:8
    for o = 1:2
        for e = 1:2
            for k = 1:(6 + 3 * e)
                id(end+1, 1) = p; event{end+1, 1} = char('A' + e - 1); time{end+1, 1} = sprintf('O%d', o); %#ok<AGROW>
                meas(end+1, 1) = 4 * exp(0.08 * p + 0.05 * o + 0.25 * e) * (-log(rand(stream)) - log(rand(stream)) - log(rand(stream))) / 3; %#ok<AGROW>
                dim1(end+1, 1) = p; %#ok<AGROW>
            end
        end
    end
end
a = table(id, event, time, meas, dim1); a.group = repmat({'A'}, height(a), 1);
b = a; b.group = repmat({'B'}, height(b), 1); b.meas = factor * a.meas;
tbl = [a; b];
end
