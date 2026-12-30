classdef TestGammaDifftrtCaptureLive < PsyRATTestBase
    % Live CmdStan check of what psyrat_gamma_difftrt_capture records for the
    % Gamma location-scale two-facet dynamic difference designs (analyses 15
    % and 16), through the production entry point, with two strata.
    %
    % A plumbing test: nothing here judges convergence or estimates. It
    % confirms, on a real fit, the facts the unit tests could only assume
    % with test doubles:
    %   1. draw_index is available and verified against the stored b and
    %      b_sigma draws, with the requested chain and iteration counts;
    %   2. sampler_diag holds iterations-by-chains arrays, a constant
    %      adapted step size, the sampler arguments the fit used (and
    %      CmdStan's echo of them agrees), and finite per-chain timings read
    %      from chain files whose headers match what MatlabStan loaded;
    %   3. r_occ and the joint log-likelihood quantities have the declared
    %      shapes and the total equals the sum of the two events;
    %   4. the design counts equal the counts of each stratum's table;
    %   5. no captured text carries the home, temporary or CmdStan folder;
    %   6. THE DECISIVE CHECK: draws reordered with
    %      psyrat_gamma_difftrt_chainorder_field reproduce, to the precision
    %      stansummary prints, the R-hat and bulk and tail ESS that CmdStan's
    %      stansummary stored in the convergence table for the same
    %      parameter; and the same computation on draws in a wrong order
    %      misses by far more than that tolerance (the check has power);
    %   7. psyrat_nuts_diag runs on the captured sampler arrays;
    %   8. (separate test) a real StanFit whose chain processes exit with a
    %      nonzero code makes psyrat_gamma_difftrt_wait raise
    %      psyrat:gammaDiffTrt:chainFailed promptly, with no process left
    %      running.
    %
    % RUN SIZE. 4 chains, 200 warm-up and 200 sampling iterations:
    %   - 4 chains give between-chain information for R-hat and make a
    %     wrong chain assignment visible; with the usual chain cap, at most
    %     4 CmdStan processes run at once (strata are fitted one after the
    %     other).
    %   - 200 warm-up iterations hold CmdStan's default adaptation windows
    %     (init_buffer 75 + window 25 + term_buffer 50 = 150) without the
    %     rescaling CmdStan applies to shorter warm-ups, so the step size is
    %     adapted the normal way and is then constant.
    %   - 200 sampling iterations per chain clear psyrat_mcmc_precision's
    %     floor of 12, give stansummary 100-draw split chains, and give 800
    %     pooled draws, for which the 5% and 95% type-7 quantile positions
    %     (799 * 0.05 = 39.95, 799 * 0.95 = 759.05) fall strictly between
    %     draws. That matters because stansummary forms the upper tail
    %     indicator as x >= q95 and the MATLAB kernel as x <= q95; their
    %     effective sample sizes agree (an indicator and its complement have
    %     the same ESS) unless a draw equals the quantile.
    %
    % TOLERANCE FOR CHECK 6 AND ITS BASIS.
    %   - Both sides read the same chain CSV text (8 significant digits,
    %     CmdStan 2.38.0's default sig_figs) and so start from the same
    %     doubles. psyrat_storeconv runs stansummary with --sig_figs=8, so
    %     each stored R-hat or ESS carries at most half a unit in its 8th
    %     significant digit (relative error at most 5e-8).
    %   - The estimators are the same: stansummary 2.38.0 computes R_hat as
    %     the larger of the rank-normalized split bulk and folded-tail R-hat
    %     (src/cmdstan/stansummary_helper.hpp:428-429), ESS_bulk from the
    %     rank-normalized split chains and ESS_tail as the smaller ESS of the
    %     5% and 95% indicators (stan/src/stan/analyze/mcmc/
    %     split_rank_normalized_ess.hpp), with Geyer's initial positive and
    %     monotone sequence and the N*log10(N) cap (ess.hpp), ranks averaged
    %     over ties and mapped with (r - 3/8)/(S + 1/4)
    %     (rank_normalization.hpp), and type-7 quantiles
    %     (stan/lib/stan_math/stan/math/prim/fun/quantile.hpp).
    %     psyrat_mcmc_precision follows posterior 1.6.0, which implements the
    %     same estimators except in two branches (R1 and R2 below).
    %   - Outside those branches the remaining differences are
    %     floating-point summation order (about 1e-12 relative).
    %   So the tolerance is a relative difference of 1e-6 for each of R-hat,
    %   bulk ESS and tail ESS: 20 times the print rounding, and far below any
    %   effect of a wrong order.
    %
    % WHERE THE TWO IMPLEMENTATIONS DIFFER (found on the first live run,
    % 2026-11-19, and reproduced with a line-by-line R transcription of the
    % Stan sources against posterior 1.6.0).
    % They agree to about 1e-15 except under two rules:
    %   R1. A split chain that is constant. In
    %       stan/src/stan/analyze/mcmc/autocovariance.hpp the autocorrelation
    %       is divided by its lag-0 value, 0/0 for a constant series, so that
    %       chain's autocovariance is NaN. In ess.hpp the lag-1
    %       autocorrelation is then NaN, the pair loop never runs, and the
    %       truncated sum head(max_t) holds only lag 0, so tau = 2 and the
    %       ESS is exactly N/2 whatever the draws. posterior's
    %       autocovariance returns zeros for a constant series and computes
    %       normally. Rank-normalized and folded draws are never constant, so
    %       R1 reaches only the tail ESS: it applies when some half-chain has
    %       no draw beyond the pooled 5% (or 95%) quantile. stansummary's tail
    %       ESS is then min over the two indicators with N/2 for each affected
    %       one, typically far ABOVE posterior's (observed: 400 against 308).
    %   R2. The Geyer pair loop ends with its last evaluated pair kept (pair
    %       sum >= 0), in practice when it runs out of lags. Stan's
    %       tau = -1 + 2*sum(lags 0..E) + rho_even(E), with the
    %       monotone-adjusted rho(E) inside the sum (ess.hpp: max_t = E + 1,
    %       the fix applied inside the loop, rho_even stored at E + 2);
    %       posterior's tau = -1 + 2*sum(lags 0..E-1) + rho_even(E), with its
    %       separate monotone pass stopping before that pair. Stan's tau is
    %       larger by 2*rho_adj(E), so its ESS is a little smaller (observed:
    %       59.77 against 60.08, 0.5%).
    %   At 100 draws per split chain both are common; with 2,000 draws per
    %   chain neither occurred in simulated AR(1) chains whose bulk ESS was
    %   at least 400 (largest difference 1.2e-14 over 207 such chains); they
    %   appear only where bulk ESS is already far below 400.
    %
    % HOW CHECK 6 USES THAT. For each statistic, the value stansummary must
    % report is predicted from the posterior-convention values: R-hat
    % always (no differing rule); bulk ESS unless R2 applies to the
    % rank-normalized split draws; tail ESS per indicator as N/2 under R1,
    % posterior's value otherwise, unless R2 applies to an indicator or a
    % draw lies exactly on a tail quantile. Every determined prediction is
    % compared at 1e-6, so R1 cases are compared too, and exactly. The few
    % undetermined statistics are printed with the rule that applies. All
    % twelve R-hat values are always compared, so the check stays decisive.
    % POWER: for each compared parameter, three wrong orders (the stored
    % permuted order taken as chain order, a within-chain shuffle of the
    % correct order, and a rotation of the chain labels across iterations)
    % must each move at least one of the three statistics, computed with the
    % same estimator, by more than 100 times the tolerance.
    %
    % PARAMETERS COMPARED IN CHECK 6. b[1], b[2], b_sigma[1], b_sigma[2],
    % sd_occ[1] and sd_occ[2]: stored in REL.out and monitored by
    % psyrat_convprefix for codes 63 and 64. joint_log_lik is not monitored
    % (deliberately), so its diagnostics are printed but not compared.
    %
    % CONVERGENCE TABLE LAYOUT. Data rows are {name, n_eff, r_hat, ess_bulk,
    % ess_tail, mcse_mean} (psyrat_parse_stansummary_csv, row_columns in the
    % metadata at conv{1,8}). The header row's labels at conv{1,5:7} sit one
    % column to the right of the data they name, so this test locates
    % columns through conv{1,8}.row_columns and checks that list.

    properties (TestParameter)
        Level = struct('analysis15', 1, 'analysis16', 2);
    end

    properties (Constant)
        NChains = 4
        NWarmup = 200
        NSampling = 200
        Seed = 20261116
        Tol = 1e-6
        PowerFactor = 100
        CapEnv = 'PSYRAT_GAMMA_DIFFTRT_WALLCAP_SECONDS'
        RecordEnv = 'PSYRAT_GAMMA_DIFFTRT_RECORD_DIR'
        CaptureFields = {'draw_index', 'sampler_diag', 'r_occ', 'r_occ_reason', ...
            'joint_log_lik', 'joint_log_lik_reason', 'joint_log_lik_event', ...
            'joint_log_lik_event_reason', 'gamma_difftrt_design', 'gamma_difftrt_record'}
    end

    methods (TestClassSetup)
        function requireDependencies(testCase)
            p = PsyRATCmdStanDependencySetup.resolvePaths(testCase.projectRoot());
            testCase.assertTrue(isfolder(p.cmdstan) && isfolder(p.matlabstan) && isfolder(p.mpm), ...
                'The live capture test needs CmdStan, the bundled MatlabStan, and MatlabProcessManager.');
            addpath(genpath(p.matlabstan)); addpath(genpath(p.mpm));
            setenv('PSYRAT_TEST_CMDSTAN_PATH', p.cmdstan); setenv('STAN_HOME', p.cmdstan);
        end
    end

    methods (TestMethodSetup)
        function isolateEnvironment(testCase)
            %No recording files; a development wall cap of 30 minutes per
            %stratum so that a hang fails the test instead of the session;
            %one thread per chain, as in the live smoke test. Each original
            %value is restored afterward, even on failure.
            values = {TestGammaDifftrtCaptureLive.RecordEnv, ''; ...
                TestGammaDifftrtCaptureLive.CapEnv, '1800'; 'STAN_NUM_THREADS', '1'};
            for k = 1:size(values, 1)
                old = getenv(values{k, 1});
                testCase.addTeardown(@() setenv(values{k, 1}, old));
                setenv(values{k, 1}, values{k, 2});
            end
        end
    end

    methods (Test)
        function testCapturedRecordsInARealFit(testCase, Level)
            C = TestGammaDifftrtCaptureLive.NChains;
            S = TestGammaDifftrtCaptureLive.NSampling;
            N = C * S;
            tol = TestGammaDifftrtCaptureLive.Tol;
            tbl = localTwoStrata();
            destination = tempname; mkdir(destination);
            testCase.addTeardown(@() rmdir(destination, 's'));
            cmdstanDir = fullfile(destination, 'cmdstan');

            started = tic;
            rel = psyrat_computevarcomp('data', tbl, 'family', 'gamma', 'gammascale', 2, ...
                'diffest', 2, 'diffrescor', 1, 'dynrel', 2, 'sserrvar', Level, ...
                'engine', 1, 'withinchain', 1, 'chains', C, ...
                'warmup', TestGammaDifftrtCaptureLive.NWarmup, 'sampling', S, ...
                'seed', TestGammaDifftrtCaptureLive.Seed, 'verbose', 1, 'showgui', 1, ...
                'cmdstanoutdir', cmdstanDir);
            wall = toc(started);
            out = rel.out;
            fprintf('\n=== Analysis %d (sserrvar %d): psyrat_computevarcomp took %.1f s ===\n', ...
                14 + Level, Level, wall);

            for f = TestGammaDifftrtCaptureLive.CaptureFields
                testCase.assertEqual(numel(out.(f{1})), 2, sprintf('%s does not hold two strata.', f{1}));
            end
            testCase.verifyEqual(rel.sampling_init_radius, 0.1, ...
                'The Gamma 15/16 initialization radius is not the toolbox default.');

            cmdstanSeconds = 0;
            nStrict = 0; nSkipped = 0; skipped = {};
            for s = 1:2
                label = char(string(out.glabels{s}));
                rows = strcmp(tbl.group, label);
                testCase.assertTrue(any(rows), sprintf('Stratum %d label %s matches no rows.', s, label));
                fprintf('\n--- Stratum %d (%s) ---\n', s, label);

                % 1. Draw index ------------------------------------------------
                di = out.draw_index{s};
                testCase.verifyTrue(di.available, sprintf('draw_index{%d}: %s', s, di.reason));
                testCase.verifyTrue(di.verified, sprintf('draw_index{%d} not verified: %s', s, di.reason));
                testCase.verifyEqual(di.schema, 2);
                testCase.verifyEqual(di.stratum, s);
                testCase.verifyEqual(di.nchains, C);
                testCase.verifyEqual(di.niter, S);
                testCase.verifyEqual(di.niter_expected, S);
                testCase.verifyGreaterThan(di.order_distinct_rows, 0);
                fprintf('order_tied_rows [b b_sigma combined] = [%s], distinct rows %d of %d\n', ...
                    num2str(di.order_tied_rows), di.order_distinct_rows, N);

                % 2. Sampler diagnostics ----------------------------------------
                sd = out.sampler_diag{s};
                testCase.verifyTrue(sd.available, sprintf('sampler_diag{%d}: %s', s, strjoin(sd.reasons, ';')));
                testCase.verifyEmpty(sd.reasons, sprintf('sampler_diag{%d} reasons: %s', s, strjoin(sd.reasons, ';')));
                for f = {'divergent', 'treedepth', 'energy', 'n_leapfrog', 'stepsize', 'accept_stat', 'lp'}
                    testCase.verifySize(sd.(f{1}), [S C], sprintf('sampler_diag{%d}.%s', s, f{1}));
                end
                testCase.verifyTrue(all(sd.stepsize == sd.stepsize(1, :), 'all'), ...
                    'The step size changes within a chain after warm-up.');
                testCase.verifyTrue(all(isfinite(sd.stepsize_adapted)) && all(sd.stepsize_adapted > 0));
                a = sd.args;
                testCase.verifyEqual(a.adapt_delta, 0.95, 'adapt_delta is not the Gamma 15/16 default.');
                testCase.verifyEqual(a.max_treedepth, 12, 'max_treedepth is not the Gamma 15/16 default.');
                testCase.verifyEqual(a.init, 0.1, 'The initialization radius is not 0.1.');
                testCase.verifyEqual(a.seed, TestGammaDifftrtCaptureLive.Seed);
                testCase.verifyEqual(a.num_warmup, TestGammaDifftrtCaptureLive.NWarmup);
                testCase.verifyEqual(a.num_samples, S);
                testCase.verifyEqual(a.thin, 1);
                testCase.verifyEqual(a.nchains, C);
                e = sd.args_echo;
                testCase.verifyEqual(e.checked, true(1, C), 'A chain header was not checked against the echo.');
                testCase.verifyEmpty(e.mismatches, sprintf('Echo mismatches: %s', strjoin(e.mismatches, ', ')));
                fprintf('args_missing: %s\n', strjoin(sd.args_missing, ', '));
                fprintf('echo chain ids: %s; echo absent: %s\n', num2str(e.chain_id), ...
                    localList(e.absent));
                testCase.verifyEqual(sd.timing_reasons, repmat({''}, 1, C), ...
                    sprintf('Timing reasons: %s', strjoin(sd.timing_reasons, ', ')));
                testCase.verifyTrue(all(isfinite(sd.warmup_seconds)) && all(sd.warmup_seconds > 0));
                testCase.verifyTrue(all(isfinite(sd.sampling_seconds)) && all(sd.sampling_seconds > 0));
                fprintf('warm-up seconds: %s\nsampling seconds: %s\nchain files: %s\n', ...
                    num2str(sd.warmup_seconds), num2str(sd.sampling_seconds), strjoin(sd.chain_files, ', '));
                fprintf('adapted step sizes: %s\n', num2str(sd.stepsize_adapted));
                testCase.verifyTrue(all(isfinite(sd.lp), 'all'), 'Nonfinite lp__ draws.');
                lpd = psyrat_mcmc_precision(sd.lp, 'tail', 'none');
                fprintf('lp__: longest run of equal consecutive values within a chain %d (printed, not judged)\n', ...
                    lpd.longest_repeat_run);
                cmdstanSeconds = cmdstanSeconds + max(sd.warmup_seconds + sd.sampling_seconds);

                % 3. r_occ and the joint log-likelihood ---------------------------
                testCase.verifyEqual(out.r_occ_reason{s}, '');
                testCase.verifySize(out.r_occ{s}, [N 2 2], 'r_occ is not draws by NOCC (2) by 2.');
                testCase.verifyEqual(out.joint_log_lik_reason{s}, '');
                testCase.verifyEqual(out.joint_log_lik_event_reason{s}, '');
                tot = out.joint_log_lik{s};
                ev = out.joint_log_lik_event{s};
                testCase.verifySize(tot, [N 1]);
                testCase.verifySize(ev, [N 2]);
                testCase.verifyTrue(all(isfinite([tot ev]), 'all'), 'Nonfinite joint log-likelihood draws.');
                %The program computes total = event1 + event2 exactly,
                %but the CSV holds each at a limited number of
                %significant digits, so the stored values agree only within the
                %rounding of the three numbers. The bound uses 6 significant
                %digits (older CmdStan default); 2.38.0 writes 8, so it is
                %conservative and still far below any structural error.
                gap = abs(tot - sum(ev, 2));
                bound = localHalfUnit(tot, 6) + localHalfUnit(ev(:, 1), 6) + ...
                    localHalfUnit(ev(:, 2), 6) + 4 * eps(abs(tot));
                testCase.verifyTrue(all(gap <= bound), sprintf( ...
                    'joint_log_lik differs from the sum of the events beyond rounding (largest gap %.3g).', max(gap)));
                eight = localHalfUnit(tot, 8) + localHalfUnit(ev(:, 1), 8) + localHalfUnit(ev(:, 2), 8);
                fprintf('joint_log_lik - sum(events): %d of %d exactly equal, largest gap %.3g = %.3g of the 8-digit rounding bound\n', ...
                    sum(gap == 0), N, max(gap), max(gap ./ max(eight, realmin)));

                % 4. Design counts -----------------------------------------------
                d = out.gamma_difftrt_design{s};
                testCase.verifyTrue(d.available, d.reason);
                cells = unique(strcat(string(tbl.id(rows)), '|', string(tbl.time(rows))));
                testCase.verifyEqual(d.NSUB, numel(unique(tbl.id(rows))), 'NSUB');
                testCase.verifyEqual(d.NOCC, numel(unique(tbl.time(rows))), 'NOCC');
                testCase.verifyEqual(d.NOBS, sum(rows), 'NOBS');
                testCase.verifyEqual(d.NOID, numel(cells), 'NOID');
                testCase.verifyEqual(d.NOCC, out.nocc(s));
                fprintf('design: NSUB %d, NOCC %d, NOBS %d, NOID %d\n', d.NSUB, d.NOCC, d.NOBS, d.NOID);

                % 6. Stored order is chain order: compare with stansummary --------
                conv = out.conv.data{s};
                info = conv{1, 8};
                testCase.assertTrue(isstruct(info) && isfield(info, 'row_columns'), ...
                    'The convergence table carries no row_columns metadata.');
                testCase.assertEqual(info.row_columns, {'name', 'n_eff', 'r_hat', 'ess_bulk', 'ess_tail', 'mcse_mean'});
                testCase.assertTrue(isfield(info, 'precision_significant_digits') && ...
                    isequal(info.precision_significant_digits, 8), ...
                    ['The convergence table did not come from the 8-digit stansummary CSV route, ' ...
                    'so check 6 cannot be made at its stated tolerance.']);
                col = @(n) find(strcmp(info.row_columns, n), 1);
                cols = [col('r_hat') col('ess_bulk') col('ess_tail')];
                fprintf('%-12s %-14s %-12s %-12s | %-12s %-12s %-12s | %s\n', 'parameter', 'source', ...
                    'R-hat', 'ESS bulk', 'ESS tail', 'relR', 'relBulk', 'relTail', 'status');
                for spec = {'b', 1; 'b', 2; 'b_sigma', 1; 'b_sigma', 2; 'sd_occ', 1; 'sd_occ', 2}'
                    field = spec{1}; k = spec{2};
                    name = sprintf('%s[%d]', field, k);
                    r = find(strcmp(conv(2:end, 1), name)) + 1;
                    testCase.assertNumElements(r, 1, sprintf('No single convergence row %s.', name));
                    ref = cell2mat(conv(r, cols));
                    [x, ok, why] = psyrat_gamma_difftrt_chainorder_field(out, field, s);
                    testCase.assertTrue(ok, sprintf('chainorder_field(%s,%d): %s', field, s, why));
                    testCase.assertSize(x, [S C 2]);
                    xk = x(:, :, k);
                    mine = localDiag(xk);
                    % What stansummary must report for these draws under
                    % CmdStan 2.38.0's own rules, built from the
                    % posterior-convention values (see the header, CHECK 6).
                    [pred, skip] = localStansummaryPrediction(xk, mine);
                    rd = abs(pred - ref) ./ abs(ref);
                    localRow(name, 'stansummary', ref, [NaN NaN NaN], '');
                    localRow('', 'chainorder', mine, abs(mine - ref) ./ abs(ref), '(posterior conventions)');
                    localRow('', 'predicted', pred, rd, strjoin(skip(~cellfun(@isempty, skip)), '; '));
                    testCase.verifyEmpty(skip{1}, 'R-hat must always be comparable.');
                    labels = {'R-hat', 'bulk ESS', 'tail ESS'};
                    for j = 1:3
                        if isempty(skip{j})
                            testCase.verifyLessThanOrEqual(rd(j), tol, sprintf( ...
                                'Stratum %d %s %s: chain-ordered value differs from stansummary.', ...
                                s, name, labels{j}));
                            nStrict = nStrict + 1;
                        else
                            nSkipped = nSkipped + 1;
                            skipped{end+1} = sprintf('stratum %d %s %s (%s): stansummary %.8g, posterior %.8g', ...
                                s, name, labels{j}, skip{j}, ref(j), mine(j)); %#ok<AGROW>
                        end
                    end

                    % Power: three wrong orders must each move the SAME
                    % estimator's values by far more than the tolerance, so
                    % the comparison above could not have passed with a
                    % wrong order.
                    stored = cell2mat(out.(field){s});
                    wrong = struct();
                    wrong.stored_order = reshape(stored(:, k), S, C);
                    stream = RandStream('mt19937ar', 'Seed', 1000 * s + 10 * Level + k);
                    shuffled = xk;
                    for c = 1:C
                        shuffled(:, c) = xk(randperm(stream, S), c);
                    end
                    wrong.within_chain_shuffle = shuffled;
                    rotated = xk;
                    for t = 1:S
                        rotated(t, :) = xk(t, mod((0:C-1) + t, C) + 1);
                    end
                    wrong.chain_labels_rotated = rotated;
                    for w = fieldnames(wrong)'
                        bad = localDiag(wrong.(w{1}));
                        relw = abs(bad - mine) ./ abs(mine);
                        localRow('', w{1}, bad, relw, '(relative to chainorder)');
                        testCase.verifyGreaterThan(max(relw), TestGammaDifftrtCaptureLive.PowerFactor * tol, sprintf( ...
                            'Stratum %d %s: the %s order is not distinguishable from the correct one.', s, name, w{1}));
                    end
                end
                %joint_log_lik: not monitored, so printed only.
                [xj, ok, why] = psyrat_gamma_difftrt_chainorder_field(out, 'joint_log_lik', s);
                testCase.verifyTrue(ok, why);
                if ok
                    localRow('joint_log_lik', 'chainorder', localDiag(xj), [NaN NaN NaN], '(not monitored)');
                end

                % 7. NUTS diagnostics from the captured arrays -------------------
                nd = psyrat_nuts_diag(sd.energy, sd.treedepth, sd.divergent, a.max_treedepth);
                testCase.verifyTrue(nd.available, sprintf('psyrat_nuts_diag: %s', strjoin(nd.reasons, ';')));
                fprintf('E-BFMI per chain %s (pooled %.3f); divergent %d; at max depth %d; observed max depth %s\n', ...
                    num2str(nd.ebfmi, '%.3f '), nd.ebfmi_pooled, nd.n_divergent_total, ...
                    nd.n_max_depth_total, num2str(nd.treedepth_observed_max));
            end

            % 5. No local paths in any captured text ------------------------------
            values = {};
            for f = TestGammaDifftrtCaptureLive.CaptureFields
                values = [values, localCollectChars(out.(f{1}))]; %#ok<AGROW>
            end
            roots = {strip(tempdir, 'right', filesep), destination, cmdstanDir};
            home = getenv('HOME');
            if numel(home) > 1
                roots{end+1} = home;
            end
            more = cellfun(@(p) ['/private' p], roots(startsWith(roots, '/')), 'UniformOutput', false);
            roots = [roots more];
            for k = 1:numel(values)
                for r = 1:numel(roots)
                    testCase.verifyFalse(contains(values{k}, roots{r}, 'IgnoreCase', true), sprintf( ...
                        'Captured value "%s" contains the local path %s.', values{k}, roots{r}));
                end
            end

            fprintf('\nCheck 6: %d statistics compared with stansummary at %.0e; %d printed only:\n', ...
                nStrict, tol, nSkipped);
            for k = 1:numel(skipped)
                fprintf('  %s\n', skipped{k});
            end
            % Every R-hat (12) is compared, so the check stays decisive even if
            % every ESS were in a differing branch.
            testCase.verifyGreaterThanOrEqual(nStrict, 12);

            % Capture's own run time cannot be timed without editing production.
            % Upper bound on all MATLAB-side work (compilation, extraction,
            % capture, stansummary) instead: wall time minus the slowest chain of
            % each stratum.
            fprintf(['\nWall %.1f s; slowest chain per stratum, summed: %.1f s; everything else ' ...
                '(compile, extraction, capture, stansummary): at most %.1f s\n'], ...
                wall, cmdstanSeconds, wall - cmdstanSeconds);
        end

        function testFailedChainRaisesChainFailedPromptly(testCase)
            % Failure path of psyrat_gamma_difftrt_wait on a REAL StanFit.
            % A three-line model declares int<lower=1> N and is given N = 0.
            % CmdStan validates data before sampling, throws, and main()
            % returns NOT_OK = 1 (CmdStan 2.38.0 src/cmdstan/main.cpp and
            % return_codes.hpp), so every chain process exits with code 1
            % within moments of starting, deterministically, writing nothing
            % but its own scratch folder. MatlabStan then only warns
            % ("Stan seems to have exited badly.") and never marks the chains
            % loaded, the case fit.block() would wait on forever.
            %
            % Not exercised here: stopping a chain that is still running when
            % another one fails. Both chains fail; provoking exactly one failure
            % deterministically would need chain-specific data or a
            % chain-specific kill, which this harness does not have.
            p = PsyRATCmdStanDependencySetup.resolvePaths(testCase.projectRoot());
            work = tempname; mkdir(work);
            testCase.addTeardown(@() rmdir(work, 's'));
            here = pwd;
            testCase.addTeardown(@() cd(here));
            cd(work);   %MatlabStan writes model_code into model_home, which defaults to pwd
            code = {'data { int<lower=1> N; }', 'parameters { real y; }', 'model { y ~ std_normal(); }'};
            fit = stan('model_code', code, 'model_name', 'psyrat_failprobe', ...
                'working_dir', work, 'data', struct('N', 0), 'chains', 2, ...
                'iter', 10, 'warmup', 10, 'seed', 1, 'stan_home', p.cmdstan, ...
                'file_overwrite', true, 'verbose', false);
            testCase.assertTrue(isa(fit, 'StanFit') && ~isempty(fit.processes));

            started = tic;
            err = [];
            try
                psyrat_gamma_difftrt_wait(fit);
            catch err
            end
            elapsed = toc(started);
            testCase.assertNotEmpty(err, 'The wait returned although every chain failed.');
            testCase.verifyEqual(err.identifier, 'psyrat:gammaDiffTrt:chainFailed');
            testCase.verifySubstring(err.message, 'exited with code 1');
            testCase.verifyLessThan(elapsed, 30, ...
                'chainFailed was not raised promptly (chains report their exit about once per second).');
            testCase.verifyFalse(any([fit.processes.running]), 'A chain process is still running.');
            fprintf('chainFailed after %.2f s:\n%s\n', elapsed, err.message);
        end
    end
end

% =========================================================================
% Local helpers
% =========================================================================

function tbl = localTwoStrata()
% Two strata of eight participants, two occasions, two events with unequal
% trial counts (the live smoke test's table). Stratum B is stratum A with
% every score multiplied by 50.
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

function v = localDiag(x)
%[R-hat, bulk ESS, tail ESS] of an iterations-by-chains array.
d = psyrat_mcmc_precision(x, 'tail', 'none');
v = [d.rhat d.ess_bulk d.ess_tail];
end

function [pred, skip] = localStansummaryPrediction(x, mine)
%The [R-hat, bulk ESS, tail ESS] that CmdStan 2.38.0's stansummary reports
%for the iterations-by-chains draws x, built from the posterior-convention
%values MINE (psyrat_mcmc_precision) and the two rules on which the
%implementations differ (see the header, CHECK 6). skip{j} is empty when
%pred(j) is determined, and otherwise names the rule that makes it
%undetermined here; pred(j) is then NaN.
%  R-hat: no differing rule, always pred(1) = mine(1).
%  Bulk ESS: R2 on the rank-normalized split draws -> undetermined.
%  Tail ESS: per indicator (x <= q05, and stansummary's x >= q95):
%    R1, a constant split chain -> stansummary's value is exactly N/2;
%    R2 on the indicator -> undetermined;
%    otherwise posterior's value (ess_at; the ESS of x <= q95 equals that
%    of its complement x > q95, which is stansummary's x >= q95 when no
%    draw equals q95, checked below).
pred = mine;
skip = {'', '', ''};
s = localSplitStan(x);
N = numel(s);
if localGeyerKeepsLastPair(localNormalScores(s))
    pred(2) = NaN;
    skip{2} = 'R2: last autocorrelation pair kept';
end
v = sort(s(:));
q05 = localQuantile7(v, 0.05);
q95 = localQuantile7(v, 0.95);
if any(v == q05) || any(v == q95)
    pred(3) = NaN;
    skip{3} = 'a draw equals the 5% or 95% quantile';
    return;
end
d = psyrat_mcmc_precision(x, 'tail', 'none', 'thresholds', [q05 q95]);
indicators = {double(s <= q05), double(s >= q95)};
tails = {'5%', '95%'};
stan = NaN(1, 2);
for j = 1:2
    I = indicators{j};
    if any(all(I == I(1, :), 1))
        stan(j) = N / 2;                         % R1
    elseif localGeyerKeepsLastPair(I)
        pred(3) = NaN;
        skip{3} = ['R2 on the ' tails{j} ' indicator'];
        return;
    else
        stan(j) = d.ess_at(j);
    end
end
pred(3) = min(stan);
if any(stan == N / 2) && isempty(skip{3})
    %Not a skip: the value is determined, by R1. Recorded for the printout.
    fprintf('  (tail ESS predicted under R1: a split chain never crosses a tail quantile, so stansummary uses N/2 = %g)\n', N / 2);
end
end

function s = localSplitStan(x)
%Split chains as stan::analyze::split_chains (an odd chain drops its middle draw).
n = size(x, 1);
h = floor(n / 2);
s = [x(1:h, :), x(n - h + 1:n, :)];
end

function z = localNormalScores(s)
%Rank normalization as stan::analyze::rank_transform: ranks averaged over
%ties, p = (r - 3/8) / (N + 1/4), z = standard normal quantile of p.
v = s(:);
N = numel(v);
[sv, order] = sort(v);
r = zeros(N, 1);
i = 1;
while i <= N
    j = i;
    while j < N && sv(j + 1) == sv(i)
        j = j + 1;
    end
    r(order(i:j)) = (i + j) / 2;
    i = j + 1;
end
p = (r - 0.375) / (N + 0.25);
z = reshape(-sqrt(2) * erfcinv(2 * p), size(s));
end

function q = localQuantile7(sorted, p)
%Type-7 quantile, the form both stan::math::quantile and the MATLAB kernel use.
n = numel(sorted);
position = 1 + (n - 1) * p;
lo = floor(position);
hi = ceil(position);
w = position - lo;
q = (1 - w) * sorted(lo) + w * sorted(hi);
end

function tf = localGeyerKeepsLastPair(y)
%True when rule R2 applies to the split-chain matrix y (no constant column):
%stan::analyze::ess's pair loop (t = 1; while t < n - 4 and the pair sum is
%positive, evaluate lags t + 1 and t + 2; t += 2) ends with its last
%evaluated pair kept (sum >= 0). Stan then counts that pair's even lag in
%its truncated sum, and posterior does not. Autocorrelations are computed
%as in psyrat_mcmc_precision (biased autocovariance, pooled over chains).
[n, ~] = size(y);
nfft = 2 ^ nextpow2(2 * n);
c = y - mean(y, 1);
sp = fft(c, nfft, 1);
ac = real(ifft(sp .* conj(sp), [], 1));
ac = mean(ac(1:n, :) / n, 2);
within = ac(1) * n / (n - 1);
total = ac(1) + var(mean(y, 1), 0, 2);
rho = 1 - (within - ac) / total;
rho(1) = 1;
t = 1;
re = 1;
ro = rho(2);
ran = false;
while t < n - 4 && (re + ro) > 0
    re = rho(t + 2);       % lag t + 1
    ro = rho(t + 3);       % lag t + 2
    t = t + 2;
    ran = true;
end
tf = ran && (re + ro) >= 0;
end

function localRow(name, source, v, rel, note)
fprintf('%-12s %-22s %-12.8g %-12.8g %-12.8g | %-12.3g %-12.3g %-12.3g %s\n', ...
    name, source, v(1), v(2), v(3), rel(1), rel(2), rel(3), note);
end

function h = localHalfUnit(x, digits)
%Half a unit in the DIGITS-th significant digit of each element of x.
h = zeros(size(x));
nz = x ~= 0;
h(nz) = 0.5 * 10 .^ (floor(log10(abs(x(nz)))) - (digits - 1));
end

function s = localList(c)
if isempty(c)
    s = '(none)';
else
    s = strjoin(c, ', ');
end
end

function c = localCollectChars(v)
%Every char value anywhere inside v, as a cell row.
c = {};
if ischar(v)
    c = {v};
elseif isstruct(v)
    f = fieldnames(v);
    for e = 1:numel(v)
        for k = 1:numel(f)
            c = [c, localCollectChars(v(e).(f{k}))]; %#ok<AGROW>
        end
    end
elseif iscell(v)
    for k = 1:numel(v)
        c = [c, localCollectChars(v{k})]; %#ok<AGROW>
    end
end
end
