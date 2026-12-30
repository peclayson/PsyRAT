classdef TestGammaSsrhoDiagnostics < PsyRATTestBase
    % Tests of the marginal sampler checks of Gamma design 21
    % (psyrat_gamma_ssrho_diagnostics). No CmdStan.
    %
    % WHAT THE REFERENCE VALUES ARE. tests/fixtures/gamma_ssrho/
    % pilot24_diagnostics.mat holds all 500 saved draws of the four chains
    % of a simulated 80-participant, 24-pair data set for 23 columns of the
    % chain files, with the rank-normalized folded split R-hat, the bulk
    % effective sample size and the per-chain sampler summaries that the
    % feasibility study's Python diagnostics program computed from the same
    % chain files. So the first test compares the toolbox with an
    % independent implementation on identical draws.
    %
    % The remaining tests change one property of those chains at a time and
    % check that the acceptance rule responds to that property and to
    % nothing else. A pass says the rule is applied as written. It does not
    % say that the thresholds are the right ones; those were fixed by the
    % feasibility study before its evaluation was run.
    %
    % SPDX-License-Identifier: GPL-3.0-or-later

    methods (Test)

        function testReproducesTheReferenceDiagnostics(testCase)
            fx = localFixture(testCase);
            P = psyrat_gamma_ssrho_policy();
            M = psyrat_gamma_ssrho_diagnostics(fx.chains, P.diag);
            testCase.verifyEmpty(M.error);
            testCase.verifyTrue(M.passed, strjoin(M.reasons, ', '));
            testCase.verifyEmpty(M.reasons);
            % Which columns are monitored: everything except the sampler
            % columns (lp__ is kept) and the matrix entries that are
            % structural constants. The reference table lists the same ones.
            testCase.verifyEqual(M.names, fx.ref.names);
            testCase.verifyEqual(sort(fx.ref.not_monitored), sort({'accept_stat__', 'stepsize__', ...
                'treedepth__', 'n_leapfrog__', 'divergent__', 'energy__', ...
                'L_id.1.1', 'L_id.1.2', 'cor_id.1.1'}));
            testCase.verifyEqual(sort(setdiff(fx.chains(1).names, M.names)), sort(fx.ref.not_monitored));
            testCase.verifyTrue(all(ismember({'lp__', 'L_id.2.1', 'cor_id.2.1'}, M.names)));
            testCase.verifyEqual(M.monitored, numel(fx.ref.names));
            testCase.verifyEqual(M.invalid, 0);
            testCase.verifyTrue(all(strcmp(M.status, 'assessed')));
            % Per-quantity values against the reference program.
            testCase.verifyEqual(M.rhat, fx.ref.rhat, 'AbsTol', 1e-10);
            testCase.verifyEqual(M.ess_bulk, fx.ref.bulk_ess, 'RelTol', 1e-10);
            % Per-chain sampler summaries.
            testCase.verifyEqual([M.chain.id], 1:4);
            testCase.verifyEqual([M.chain.saved], [500 500 500 500]);
            testCase.verifyEqual([M.chain.max_depth], [10 10 10 10]);
            testCase.verifyEqual([M.chain.ebfmi], fx.ref.ebfmi, 'RelTol', 1e-12);
            testCase.verifyEqual([M.chain.divergences], fx.ref.divergences);
            testCase.verifyEqual([M.chain.depth_hits], fx.ref.depth_hits);
            testCase.verifyEqual(fx.ref.divergences, [0 0 0 0]);
            testCase.verifyEqual(fx.ref.depth_hits, [0 0 0 0]);
            % The extremes of the full reference table are in the selection.
            testCase.verifyEqual(M.largest_rhat.name, fx.ref.largest_rhat_name);
            testCase.verifyEqual(M.largest_rhat.value, fx.ref.largest_rhat, 'AbsTol', 1e-10);
            testCase.verifyEqual(M.lowest_bulk_ess.name, fx.ref.lowest_bulk_ess_name);
            testCase.verifyEqual(M.lowest_bulk_ess.value, fx.ref.lowest_bulk_ess, 'RelTol', 1e-10);
            testCase.verifyEqual(fx.ref.largest_rhat, 1.0229532821040594);
            testCase.verifyEqual(fx.ref.lowest_bulk_ess, 187.71208987612232);
            % The two reported counts, which decide nothing. They are
            % computed here from the reference values of the selection, and
            % at least one quantity falls on the reported side of each.
            above = nnz(fx.ref.rhat > P.diag.rhat_flag);
            below = nnz(fx.ref.bulk_ess < P.diag.ess_flag);
            testCase.assertGreaterThan(above, 0);
            testCase.assertGreaterThan(below, 0);
            testCase.assertLessThan(above, numel(fx.ref.names));
            testCase.verifyEqual(M.rhat_above_flag, above);
            testCase.verifyEqual(M.ess_below_flag, below);
        end

        function testEachCriterionFailsOnItsOwn(testCase)
            fx = localFixture(testCase);
            P = psyrat_gamma_ssrho_policy();
            col = @(name) find(strcmp(fx.chains(1).names, name));

            % One divergent transition in one chain.
            c = fx.chains;
            c(2).draws(17, col('divergent__')) = 1;
            M = psyrat_gamma_ssrho_diagnostics(c, P.diag);
            testCase.verifyFalse(M.passed);
            testCase.verifyEqual(M.reasons, {'divergences'});
            testCase.verifyEqual([M.chain.divergences], [0 1 0 0]);

            % One iteration at the tree-depth limit of its file.
            c = fx.chains;
            c(3).draws(5, col('treedepth__')) = 10;
            M = psyrat_gamma_ssrho_diagnostics(c, P.diag);
            testCase.verifyEqual(M.reasons, {'tree depth'});
            testCase.verifyEqual([M.chain.depth_hits], [0 0 1 0]);

            % Each chain is counted against the limit in its own file: the
            % same iteration is not at the limit when that file says 12.
            c(3).meta.max_depth = '12';
            M = psyrat_gamma_ssrho_diagnostics(c, P.diag);
            testCase.verifyTrue(M.passed, strjoin(M.reasons, ', '));
            testCase.verifyEqual([M.chain.max_depth], [10 10 12 10]);
            % And a lower limit in one file turns that file's deepest
            % iterations into hits.
            c = fx.chains;
            deepest = max(c(1).draws(:, col('treedepth__')));
            c(1).meta.max_depth = sprintf('%d', deepest);
            M = psyrat_gamma_ssrho_diagnostics(c, P.diag);
            testCase.verifyEqual(M.reasons, {'tree depth'});
            testCase.verifyEqual(M.chain(1).depth_hits, nnz(c(1).draws(:, col('treedepth__')) == deepest));
            testCase.verifyEqual([M.chain(2:4).depth_hits], [0 0 0]);

            % An energy that drifts: its steps are small against its spread.
            c = fx.chains;
            c(4).draws(:, col('energy__')) = c(4).draws(1, col('energy__')) + (1:500)';
            M = psyrat_gamma_ssrho_diagnostics(c, P.diag);
            testCase.verifyEqual(M.reasons, {'E-BFMI'});
            testCase.verifyLessThan(M.chain(4).ebfmi, 0.01);

            % A quantity that does not move in one chain cannot be assessed.
            c = fx.chains;
            c(1).draws(:, col('b.2')) = c(1).draws(1, col('b.2'));
            M = psyrat_gamma_ssrho_diagnostics(c, P.diag);
            testCase.verifyEqual(M.reasons, {'quantity not assessable'});
            testCase.verifyEqual(M.invalid, 1);
            k = strcmp(M.names, 'b.2');
            testCase.verifyTrue(isnan(M.rhat(k)));
            testCase.verifyEqual(M.ess_bulk(k), 0);
            testCase.verifyEqual(M.status{k}, 'invalid_or_frozen');
            % It counts as below the reported effective-sample-size flag,
            % and it does not enter the largest R-hat.
            others = ~strcmp(fx.ref.names, 'b.2');
            testCase.verifyEqual(M.ess_below_flag, nnz(fx.ref.bulk_ess(others) < P.diag.ess_flag) + 1);
            testCase.verifyEqual(M.rhat_above_flag, nnz(fx.ref.rhat(others) > P.diag.rhat_flag));
            testCase.verifyEqual(M.largest_rhat.name, fx.ref.largest_rhat_name);

            % One chain sits away from the others.
            c = fx.chains;
            k = col('sd_id.1');
            c(1).draws(:, k) = c(1).draws(:, k) + 10 * std(c(1).draws(:, k));
            M = psyrat_gamma_ssrho_diagnostics(c, P.diag);
            testCase.verifyFalse(M.passed);
            testCase.verifyTrue(ismember('R-hat', M.reasons));
            testCase.verifyEqual(M.largest_rhat.name, 'sd_id.1');
            testCase.verifyGreaterThan(M.largest_rhat.value, P.diag.rhat_retry);
        end

        function testLimitsIncludeTheirBoundary(testCase)
            % The rule is: R-hat at most the limit, effective sample size at
            % least the limit, E-BFMI at least the limit. A value equal to
            % its limit passes, and the next representable limit beyond it
            % fails with that criterion alone.
            fx = localFixture(testCase);
            P = psyrat_gamma_ssrho_policy();
            M0 = psyrat_gamma_ssrho_diagnostics(fx.chains, P.diag);
            run = @(d) psyrat_gamma_ssrho_diagnostics(fx.chains, d);

            d = P.diag; d.rhat_retry = M0.largest_rhat.value;
            testCase.verifyTrue(subsref(run(d), substruct('.', 'passed')));
            d.rhat_retry = M0.largest_rhat.value - eps(M0.largest_rhat.value);
            testCase.verifyEqual(subsref(run(d), substruct('.', 'reasons')), {'R-hat'});

            d = P.diag; d.ess_retry = M0.lowest_bulk_ess.value;
            testCase.verifyTrue(subsref(run(d), substruct('.', 'passed')));
            d.ess_retry = M0.lowest_bulk_ess.value + eps(M0.lowest_bulk_ess.value);
            testCase.verifyEqual(subsref(run(d), substruct('.', 'reasons')), {'bulk ESS'});

            lowest = min([M0.chain.ebfmi]);
            d = P.diag; d.ebfmi_min = lowest;
            testCase.verifyTrue(subsref(run(d), substruct('.', 'passed')));
            d.ebfmi_min = lowest + eps(lowest);
            testCase.verifyEqual(subsref(run(d), substruct('.', 'reasons')), {'E-BFMI'});

            % The two reported counts are strict: a quantity exactly at the
            % flag is not counted, and they never decide the outcome.
            d = P.diag; d.rhat_flag = M0.largest_rhat.value; d.ess_flag = M0.lowest_bulk_ess.value;
            M = run(d);
            testCase.verifyEqual([M.rhat_above_flag, M.ess_below_flag], [0 0]);
            d = P.diag; d.rhat_flag = 0; d.ess_flag = Inf;
            M = run(d);
            testCase.verifyEqual([M.rhat_above_flag, M.ess_below_flag], [M.monitored, M.monitored]);
            testCase.verifyTrue(M.passed);
        end

        function testOnlyMatrixEntriesCanBeStructuralConstants(testCase)
            fx = localFixture(testCase);
            P = psyrat_gamma_ssrho_policy();
            col = @(name) find(strcmp(fx.chains(1).names, name));

            % An ordinary parameter that never moves is a failed fit, not a
            % structural constant, even when it is constant in every chain.
            c = fx.chains;
            for k = 1:4
                c(k).draws(:, col('b.2')) = 1;
            end
            M = psyrat_gamma_ssrho_diagnostics(c, P.diag);
            testCase.verifyTrue(ismember('b.2', M.names));
            testCase.verifyEqual(M.reasons, {'quantity not assessable'});

            % A matrix entry whose range is below the tolerance is skipped,
            % and one whose range reaches it is monitored.
            c = fx.chains;
            c(1).draws(250, col('L_id.1.1')) = 1 + 0.5 * P.diag.const_ptp;
            M = psyrat_gamma_ssrho_diagnostics(c, P.diag);
            testCase.verifyFalse(ismember('L_id.1.1', M.names));
            testCase.verifyTrue(M.passed, strjoin(M.reasons, ', '));
            c(1).draws(250, col('L_id.1.1')) = 1 + 4 * P.diag.const_ptp;
            M = psyrat_gamma_ssrho_diagnostics(c, P.diag);
            testCase.verifyTrue(ismember('L_id.1.1', M.names));
            % It moves in one chain only, so it cannot be assessed.
            testCase.verifyEqual(M.reasons, {'quantity not assessable'});

            % Sampler columns are never monitored, whatever they hold;
            % lp__ always is.
            c = fx.chains;
            c(2).draws(:, col('stepsize__')) = 0.1;
            M = psyrat_gamma_ssrho_diagnostics(c, P.diag);
            testCase.verifyTrue(M.passed, strjoin(M.reasons, ', '));
            c(2).draws(:, col('lp__')) = -100;
            M = psyrat_gamma_ssrho_diagnostics(c, P.diag);
            testCase.verifyEqual(M.reasons, {'quantity not assessable'});
        end

        function testFilesThatCannotBeAssessedFailWithoutAnError(testCase)
            % Whatever is wrong with the files, the answer is a result with
            % passed = false and the reason, never an exception, because
            % the caller decides whether the single retry is still
            % available.
            fx = localFixture(testCase);
            P = psyrat_gamma_ssrho_policy();
            col = @(name) find(strcmp(fx.chains(1).names, name));
            cases = cell(0, 2);

            c = fx.chains; c(3).complete = false;
            cases(end + 1, :) = {'no timing footer', c};
            c = fx.chains; c(2).draws = c(2).draws(1:499, :); c(2).nrows = 499;
            cases(end + 1, :) = {'holds 499 saved draws', c};
            c = fx.chains; c(4).names{2} = 'renamed__';
            cases(end + 1, :) = {'columns of chain 4 differ', c};
            c = fx.chains; c(1).draws(40, col('b.1')) = NaN;
            cases(end + 1, :) = {'not finite', c};
            c = fx.chains; c(4).draws(499, col('lp__')) = -Inf;
            cases(end + 1, :) = {'not finite', c};
            c = fx.chains; c(2).meta = rmfield(c(2).meta, 'max_depth');
            cases(end + 1, :) = {'does not record', c};
            c = fx.chains; c(2).meta.max_depth = 'ten';
            cases(end + 1, :) = {'unusable chain id or tree-depth limit', c};
            c = fx.chains; c(2).meta.id = '';
            cases(end + 1, :) = {'unusable chain id or tree-depth limit', c};
            c = fx.chains; c(2).meta.id = '1';
            cases(end + 1, :) = {'same chain id', c};
            c = fx.chains;
            keep = ~strcmp(c(1).names, 'energy__');
            for k = 1:4
                c(k).names = c(k).names(keep); c(k).draws = c(k).draws(:, keep);
            end
            cases(end + 1, :) = {'no column named energy__', c};
            c = fx.chains;
            for k = 1:4
                c(k).draws = c(k).draws([], :); c(k).nrows = 0;
            end
            cases(end + 1, :) = {'holds no saved draws', c};
            cases(end + 1, :) = {'No chain files', fx.chains([])};

            for k = 1:size(cases, 1)
                M = psyrat_gamma_ssrho_diagnostics(cases{k, 2}, P.diag);
                testCase.verifyFalse(M.passed, cases{k, 1});
                testCase.verifyEqual(M.reasons, {'files'}, cases{k, 1});
                testCase.verifySubstring(M.error, cases{k, 1});
                testCase.verifyEqual(M.monitored, 0, cases{k, 1});
            end

            % A divergent__ column that is not 0 or 1 cannot be counted.
            c = fx.chains; c(1).draws(3, col('divergent__')) = 2;
            M = psyrat_gamma_ssrho_diagnostics(c, P.diag);
            testCase.verifyFalse(M.passed);
            testCase.verifyEqual(M.reasons, {'files'});
            testCase.verifySubstring(M.error, 'sampler columns of chain 1');
        end

        function testExpectedSavedDrawsAndSeedAreChecked(testCase)
            % The caller states what it asked CmdStan for. Files from another
            % run (a different length, a different seed) are refused.
            fx = localFixture(testCase);
            P = psyrat_gamma_ssrho_policy();
            seed = str2double(fx.chains(1).meta.seed);
            testCase.assertTrue(isfinite(seed));
            M = psyrat_gamma_ssrho_diagnostics(fx.chains, P.diag, struct('saved', 500, 'seed', seed));
            testCase.verifyTrue(M.passed, M.error);
            M = psyrat_gamma_ssrho_diagnostics(fx.chains, P.diag, struct('saved', 1000, 'seed', seed));
            testCase.verifyFalse(M.passed);
            testCase.verifySubstring(M.error, '1000 were requested');
            M = psyrat_gamma_ssrho_diagnostics(fx.chains, P.diag, struct('saved', 500, 'seed', seed + 1));
            testCase.verifyFalse(M.passed);
            testCase.verifySubstring(M.error, 'was requested');
            % A field left empty is not checked.
            M = psyrat_gamma_ssrho_diagnostics(fx.chains, P.diag, struct('saved', [], 'seed', []));
            testCase.verifyTrue(M.passed, M.error);
        end

        function testChainOrderDoesNotChangeTheResult(testCase)
            % The rank statistics treat the chains symmetrically.
            fx = localFixture(testCase);
            P = psyrat_gamma_ssrho_policy();
            Ma = psyrat_gamma_ssrho_diagnostics(fx.chains, P.diag);
            Mb = psyrat_gamma_ssrho_diagnostics(fx.chains([3 1 4 2]), P.diag);
            testCase.verifyEqual(Mb.rhat, Ma.rhat, 'AbsTol', 1e-12);
            testCase.verifyEqual(Mb.ess_bulk, Ma.ess_bulk, 'RelTol', 1e-12);
            testCase.verifyEqual([Mb.chain.id], [3 1 4 2]);
            testCase.verifyEqual([Mb.chain.ebfmi], fx.ref.ebfmi([3 1 4 2]), 'RelTol', 1e-12);
        end
    end
end

function fx = localFixture(testCase)
folder = fullfile(testCase.projectRoot(), 'tests', 'fixtures', 'gamma_ssrho');
fx = load(fullfile(folder, 'pilot24_diagnostics.mat'));
end
