classdef TestMcmcPrecision < PsyRATTestBase
    % Numerical checks for the three diagnostic kernels added for the Gamma
    % 15/16 precision gate:
    %
    %   psyrat_mcmc_precision  chain-aware precision of a posterior mean, with
    %                          rank-normalized split R-hat, bulk and tail ESS,
    %                          indicator ESS at caller-supplied thresholds, a
    %                          generalized-Pareto tail shape, the share of the
    %                          positive total held by the top 1% of draws, and
    %                          the longest run of repeated draws
    %   psyrat_pareto_khat     the regularized generalized-Pareto shape estimate
    %   psyrat_nuts_diag       E-BFMI, divergence counts, tree-depth saturation
    %
    % WHERE THE EXPECTED VALUES COME FROM. tests/fixtures/mc_precision/ holds
    % seeded draws and the values R package posterior 1.6.0 returns for them
    % (generator, manifest, and README in that folder). The generator takes
    % no input from the MATLAB code, and the expected values are never
    % adjusted to it.
    % The MATLAB tests read the .bin arrays, which hold the same doubles R
    % used; fixtureCsvMatchesBinary checks that the readable .csv copies agree.
    %
    % WHAT A PASS DOES NOT SHOW. Agreement with a package on fixed arrays shows
    % that the same estimator was implemented. It does not show that a fit is
    % adequate, that a threshold is the right one, or that the caller passed
    % draws in chain order. Those belong to the gate that calls these kernels.
    %
    % TOLERANCES, each stated once here and used by name below.

    properties (Constant)
        % Relative tolerance for every effective sample size, Monte Carlo
        % standard error, and fitted scale compared with posterior 1.6.0 or
        % with psyrat_rank_diagnostics. The implementations are independent:
        % they differ in FFT length, in the inverse normal function, and in
        % summation order, so results differ by floating-point rounding and
        % never by a modeling choice. 1e-10 is the tolerance that
        % TestModernDiagnostics already uses for the same kind of comparison.
        % It leaves room for accumulated rounding and is far below any
        % difference that a wrong lag-truncation rule, a wrong split, or a
        % wrong rank would produce.
        RelTolReference = 1e-10

        % Absolute tolerance for R-hat (values near 1) and for the Pareto shape
        % k. k is compared with 0.25 and 0.5 by the callers, so an absolute
        % tolerance is the meaningful one; a relative tolerance would be
        % needlessly strict for the fixtures whose k is close to zero.
        AbsTolRhatAndK = 1e-10

        % Tolerance for plain sums (mean, standard deviation, top-1% share),
        % where only the order of summation differs. The mean is compared on
        % the scale of the posterior standard deviation because a mean near
        % zero carries the rounding error of the magnitudes that were summed.
        TolPlainSum = 1e-12

        % Minimum iterations per chain that psyrat_mcmc_precision accepts. It
        % is restated here so that a silent change of the production constant
        % fails a test.
        MinIterations = 12
    end

    methods (Test)

        function fixtureCsvMatchesBinary(t)
            % The .csv files are the readable record and the .bin files are
            % what the tests read. They must hold identical doubles; if this
            % fails, the two copies of a fixture have drifted apart or the
            % decimal parser is not correctly rounding, and every other
            % comparison in this class is in doubt.
            [folder, expected] = localReference(t);
            names = localStoredCases(expected);
            for k = 1:numel(names)
                x = localLoadDraws(folder, expected, names(k));
                fromCsv = localReadCsvMatrix( ...
                    fullfile(folder, char(names(k) + ".csv")));
                t.verifyTrue(isequal(x, fromCsv), char(names(k)));
            end
        end

        function agreesWithPosteriorReference(t)
            % Every expected value, for every case the kernel assesses. The
            % stuck-chain case is the one case the kernel refuses by design;
            % it has its own test. The loop asserts that it covered the rest,
            % so a case cannot drop out of the comparison unnoticed.
            [folder, expected] = localReference(t);
            refused = "stuck_chain";
            compared = 0;
            for k = 1:height(expected)
                name = expected.name(k);
                if name == refused
                    continue
                end
                label = char(name);
                x = localLoadDraws(folder, expected, name);
                thresholds = [expected.thr_lo(k), expected.thr_hi(k)];

                d = psyrat_mcmc_precision(x, 'thresholds', thresholds, ...
                    'tail', 'right');

                t.verifyEqual(d.mean, expected.draw_mean(k), ...
                    'AbsTol', t.TolPlainSum * expected.draw_sd(k), label);
                t.verifyEqual(d.sd, expected.draw_sd(k), ...
                    'RelTol', t.TolPlainSum, label);
                t.verifyEqual(d.rhat, expected.rhat(k), ...
                    'AbsTol', t.AbsTolRhatAndK, label);
                t.verifyEqual(d.ess_bulk, expected.ess_bulk(k), ...
                    'RelTol', t.RelTolReference, label);
                t.verifyEqual(d.ess_tail, expected.ess_tail(k), ...
                    'RelTol', t.RelTolReference, label);
                t.verifyEqual(d.ess_mean, expected.ess_mean(k), ...
                    'RelTol', t.RelTolReference, label);
                t.verifyEqual(d.mcse_mean, expected.mcse_mean(k), ...
                    'RelTol', t.RelTolReference, label);
                t.verifyEqual(d.ess_at, ...
                    [expected.ess_ind_lo(k), expected.ess_ind_hi(k)], ...
                    'RelTol', t.RelTolReference, label);
                t.verifyEqual(d.top1_share, expected.top1_share(k), ...
                    'RelTol', t.TolPlainSum, label);
                % An integer count, compared exactly. The tied cases have
                % runs longer than 1 that are no fault of any sampler.
                t.verifyEqual(d.longest_repeat_run, ...
                    expected.longest_repeat_run(k), label);

                if isfinite(expected.khat_right_default(k))
                    % The package default tail length, not a pinned one: the
                    % kernel must derive r_eff = ess_tail / draws itself.
                    t.verifyEqual(d.khat, expected.khat_right_default(k), ...
                        'AbsTol', t.AbsTolRhatAndK, label);
                    t.verifyEqual(d.status, 'assessed', label);
                    t.verifyEmpty(d.reasons, label);
                else
                    % Coarse ties: the package reports Inf for an undefined
                    % profile. PsyRAT reports the estimate as unavailable.
                    t.verifyTrue(isnan(d.khat), label);
                    t.verifyEqual(d.status, 'partial', label);
                    t.verifyTrue(ismember('khat_degenerate_tail_fit', ...
                        d.reasons), label);
                end
                compared = compared + 1;
            end
            t.verifyEqual(compared, height(expected) - 1, ...
                'Every reference row except the refused one must be compared.');
        end

        function tailOptionSelectsTheTailDescriptors(t)
            % 'both' reports the larger of the two tail estimates; 'none'
            % skips both tail descriptors without recording a reason, because
            % a value that was not requested is not a missing diagnostic.
            [folder, expected] = localReference(t);
            for name = ["normal_iid", "bounded01", "ties_fine", "ar1"]
                k = find(expected.name == name);
                x = localLoadDraws(folder, expected, name);

                both = psyrat_mcmc_precision(x, 'tail', 'both');
                t.verifyEqual(both.khat, expected.khat_both_default(k), ...
                    'AbsTol', t.AbsTolRhatAndK, char(name));

                none = psyrat_mcmc_precision(x, 'tail', 'none');
                t.verifyTrue(isnan(none.khat), char(name));
                t.verifyTrue(isnan(none.top1_share), char(name));
                t.verifyEqual(none.status, 'assessed', char(name));
                t.verifyEmpty(none.reasons, char(name));
                t.verifyEmpty(none.ess_at, char(name));
            end
            % The default is the upper tail.
            x = localLoadDraws(folder, expected, "light_positive");
            byDefault = psyrat_mcmc_precision(x);
            explicit = psyrat_mcmc_precision(x, 'tail', 'right');
            t.verifyEqual(byDefault.khat, explicit.khat);
            t.verifyTrue(isfinite(byDefault.khat));
        end

        function tailDrivenMeanIsFlaggedByMeanRuleAndKNotByBulkEssOrRhat(t)
            % The central failure mode. Heavy-tailed positive draws can look
            % unremarkable to rank-based diagnostics, which are invariant to
            % the size of the largest draws, while the arithmetic mean is
            % dominated by those draws. The fixture is 4,000 independent
            % Pareto draws (shape 1.25).
            [folder, expected] = localReference(t);
            x = localLoadDraws(folder, expected, "heavy_positive");
            d = psyrat_mcmc_precision(x, 'tail', 'right');

            % Not flagged by the rank-based sampler diagnostics.
            t.verifyLessThan(d.rhat, 1.01);
            t.verifyGreaterThan(d.ess_bulk, 2000);
            t.verifyGreaterThan(d.ess_tail, 2000);
            % Not flagged by the posterior-SD rule either: the SD is inflated
            % by the same draws that make the mean imprecise.
            t.verifyLessThanOrEqual(d.mcse_mean, 0.05 * d.sd);

            % Flagged by the mean rule, written as a product so that no
            % division by the mean occurs, and by the tail shape.
            t.verifyGreaterThan(d.mcse_mean, 0.05 * abs(d.mean));
            t.verifyGreaterThanOrEqual(d.khat, 0.5);
            % More than a third of the positive total sits in 40 draws.
            t.verifyGreaterThan(d.top1_share, 1 / 3);

            % The contrast case passes both rules, so the two checks above
            % are not satisfied by every positive fixture.
            y = localLoadDraws(folder, expected, "light_positive");
            e = psyrat_mcmc_precision(y, 'tail', 'right');
            t.verifyLessThanOrEqual(e.mcse_mean, 0.05 * abs(e.mean));
            t.verifyLessThan(e.khat, 0.25);
            t.verifyLessThan(e.top1_share, 0.05);
        end

        function reorderingWithinChainsChangesMeanPrecision(t)
            % The Monte Carlo standard error of a mean depends on the order of
            % the draws within each chain. A caller that passes shuffled draws
            % obtains a different, wrong answer; this test would fail if the
            % kernel ignored order (for example by using the pooled SD over
            % the square root of the draw count).
            [folder, expected] = localReference(t);
            x = localLoadDraws(folder, expected, "ar1");
            shuffled = localLoadDraws(folder, expected, "ar1_permuted");
            kOriginal = find(expected.name == "ar1");
            kShuffled = find(expected.name == "ar1_permuted");

            a = psyrat_mcmc_precision(x, 'tail', 'none');
            b = psyrat_mcmc_precision(shuffled, 'tail', 'none');

            % The same values in a different order: the mean and SD agree,
            % and the precision of the mean does not.
            t.verifyEqual(b.mean, a.mean, 'AbsTol', t.TolPlainSum * a.sd);
            t.verifyEqual(b.sd, a.sd, 'RelTol', t.TolPlainSum);
            t.verifyGreaterThan(b.ess_mean, 5 * a.ess_mean);
            t.verifyLessThan(b.mcse_mean, a.mcse_mean / 2);
            % Both orders match their own reference value.
            t.verifyEqual(a.ess_mean, expected.ess_mean(kOriginal), ...
                'RelTol', t.RelTolReference);
            t.verifyEqual(b.ess_mean, expected.ess_mean(kShuffled), ...
                'RelTol', t.RelTolReference);
            t.verifyEqual(b.mcse_mean, expected.mcse_mean(kShuffled), ...
                'RelTol', t.RelTolReference);

            % Swapping whole chains changes nothing beyond summation order
            % (the R generator measured 1.6e-15 relative for this fixture).
            swapped = psyrat_mcmc_precision(x(:, [3 1 4 2]), 'tail', 'none');
            t.verifyEqual(swapped.ess_mean, a.ess_mean, 'RelTol', t.TolPlainSum);
            t.verifyEqual(swapped.mcse_mean, a.mcse_mean, 'RelTol', t.TolPlainSum);
            t.verifyEqual(swapped.ess_bulk, a.ess_bulk, 'RelTol', t.TolPlainSum);
            t.verifyEqual(swapped.ess_tail, a.ess_tail, 'RelTol', t.TolPlainSum);
            t.verifyEqual(swapped.rhat, a.rhat, 'AbsTol', t.TolPlainSum);

            % A tail shape with a pinned tail length uses the sorted draws
            % only, so it is the same for either order.
            kA = psyrat_pareto_khat(x, 'right', 100);
            kB = psyrat_pareto_khat(shuffled, 'right', 100);
            t.verifyEqual(kB, kA);
        end

        function indicatorEssUsesTheSuppliedThreshold(t)
            % The caller passes the printed interval endpoints. The kernel must
            % use exactly those numbers and the convention x <= threshold.
            [folder, expected] = localReference(t);
            names = localStoredCases(expected);
            for j = 1:numel(names)
                name = names(j);
                if name == "stuck_chain"
                    continue
                end
                k = find(expected.name == name);
                label = char(name);
                x = localLoadDraws(folder, expected, name);

                % Second reference: type-7 quantiles, as posterior's
                % ess_quantile computes them. The quantiles are recomputed
                % here so that the threshold is the same double R used.
                q = [localQuantile7(x, 0.025), localQuantile7(x, 0.975)];
                t.verifyEqual(q, [expected.q025(k), expected.q975(k)], ...
                    'RelTol', t.TolPlainSum, 'AbsTol', t.TolPlainSum, label);
                d = psyrat_mcmc_precision(x, 'thresholds', q, 'tail', 'none');
                t.verifyEqual(d.ess_at, ...
                    [expected.ess_q025(k), expected.ess_q975(k)], ...
                    'RelTol', t.RelTolReference, label);

                % Outputs follow the order and shape of the thresholds.
                stated = [expected.thr_hi(k); expected.thr_lo(k)];
                flipped = psyrat_mcmc_precision(x, 'thresholds', stated, ...
                    'tail', 'none');
                t.verifyEqual(flipped.ess_at, ...
                    [expected.ess_ind_hi(k); expected.ess_ind_lo(k)], ...
                    'RelTol', t.RelTolReference, label);
            end

            % Changing the threshold changes the answer. For the heavy-tailed
            % case the stated lower threshold (1.02) and the type-7 quantile
            % (about 1.0185) differ in the third decimal, and the two
            % reference values differ by about 27.
            k = find(expected.name == "heavy_positive");
            x = localLoadDraws(folder, expected, "heavy_positive");
            atStated = psyrat_mcmc_precision(x, 'thresholds', ...
                expected.thr_lo(k), 'tail', 'none');
            atQuantile = psyrat_mcmc_precision(x, 'thresholds', ...
                localQuantile7(x, 0.025), 'tail', 'none');
            t.verifyGreaterThan(abs(atStated.ess_at - atQuantile.ess_at), 10);

            % The convention is x <= threshold. In the tied case the lower
            % threshold is a value on the grid, so x < threshold would count
            % different draws; nudging the threshold just below that value
            % must therefore change the result.
            k = find(expected.name == "ties_fine");
            x = localLoadDraws(folder, expected, "ties_fine");
            onGrid = expected.thr_lo(k);
            t.assertTrue(any(x(:) == onGrid), ...
                'The tied fixture must contain its lower threshold.');
            inclusive = psyrat_mcmc_precision(x, 'thresholds', onGrid, ...
                'tail', 'none');
            exclusive = psyrat_mcmc_precision(x, 'thresholds', ...
                onGrid - 1e-9, 'tail', 'none');
            t.verifyEqual(inclusive.ess_at, expected.ess_ind_lo(k), ...
                'RelTol', t.RelTolReference);
            t.verifyNotEqual(exclusive.ess_at, inclusive.ess_at);

            % A threshold outside the range of the draws gives a constant
            % indicator. Its effective sample size is unavailable; it is not
            % reported as zero or as the draw count.
            outside = psyrat_mcmc_precision(x, 'thresholds', ...
                [max(x(:)) + 1, onGrid], 'tail', 'none');
            t.verifyTrue(isnan(outside.ess_at(1)));
            t.verifyTrue(isfinite(outside.ess_at(2)));
            t.verifyEqual(outside.status, 'partial');
            t.verifyTrue(ismember('ess_at_constant_indicator', outside.reasons));
        end

        function oddIterationCountEssCapAndZeroLagCornerMatchThePackage(t)
            % Three paths of the effective sample size that the other cases
            % do not reach. The values themselves are compared with the
            % package in agreesWithPosteriorReference; the checks here state
            % which path each case is for, so that the case cannot lose its
            % purpose unnoticed.
            [folder, expected] = localReference(t);

            % Odd iteration count: the split leaves out the middle draw of
            % each chain. A split that dropped the first or last draw instead
            % would change every ESS of this case.
            k = find(expected.name == "odd_ar1");
            t.verifyEqual(mod(expected.iterations(k), 2), 1);
            x = localLoadDraws(folder, expected, "odd_ar1");
            d = psyrat_mcmc_precision(x, 'tail', 'none');
            t.verifyEqual(d.ess_mean, expected.ess_mean(k), ...
                'RelTol', t.RelTolReference);
            t.verifyEqual(d.ess_bulk, expected.ess_bulk(k), ...
                'RelTol', t.RelTolReference);
            % The middle draw is left out of the split only. The mean and
            % the SD use every draw, as the reference values do.
            t.verifyEqual(d.mean, expected.draw_mean(k), ...
                'AbsTol', t.TolPlainSum * expected.draw_sd(k));
            t.verifyEqual(d.sd, expected.draw_sd(k), 'RelTol', t.TolPlainSum);

            % Cap: with antithetic draws the autocorrelation sum is far below
            % 1, and the ESS is limited to N * log10(N). Without the cap the
            % ESS, and with it the stated precision, would be too optimistic.
            k = find(expected.name == "antithetic");
            x = localLoadDraws(folder, expected, "antithetic");
            cap = numel(x) * log10(numel(x));
            t.verifyEqual(expected.ess_bulk(k), cap, 'RelTol', t.TolPlainSum);
            d = psyrat_mcmc_precision(x, 'tail', 'none');
            t.verifyEqual(d.ess_bulk, cap, 'RelTol', t.TolPlainSum);
            t.verifyEqual(d.ess_mean, cap, 'RelTol', t.TolPlainSum);
            % The tail ESS of the same case is not at the cap, so the cap is
            % not applied to everything.
            t.verifyLessThan(d.ess_tail, cap / 2);

            % Zero-lag corner: every chain alternates, 1 + (lag-1
            % autocorrelation) is negative (about -1e-4 here, far from
            % rounding), and no further lag pair is examined. The package
            % then returns N / 2, and so does this kernel.
            k = find(expected.name == "alternating");
            x = localLoadDraws(folder, expected, "alternating");
            half = numel(x) / 2;
            t.verifyEqual(expected.ess_mean(k), half);
            d = psyrat_mcmc_precision(x, 'thresholds', expected.thr_lo(k), ...
                'tail', 'none');
            t.verifyEqual(d.ess_mean, half, 'RelTol', t.TolPlainSum);
            % The indicator x <= 5 alternates exactly and takes the same path.
            t.verifyEqual(d.ess_at, half, 'RelTol', t.TolPlainSum);
        end

        function frozenStretchIsReportedByRunLengthAndByNothingElse(t)
            % One chain is held at one value for its last 100 of 500
            % iterations, so 5% of all draws are a single repeated value.
            % Every convergence and precision number stays on the passing
            % side of the usual thresholds. The run length is the one output
            % that reports the stretch, and it reports it exactly.
            [folder, expected] = localReference(t);
            k = find(expected.name == "frozen_tail");
            x = localLoadDraws(folder, expected, "frozen_tail");
            t.assertTrue(all(x(401:500, 3) == x(400, 3)), ...
                'Chain 3 of the frozen fixture must repeat its 400th draw.');

            d = psyrat_mcmc_precision(x, 'thresholds', ...
                [expected.thr_lo(k), expected.thr_hi(k)], 'tail', 'right');

            % The 400th draw and its 100 repeats.
            t.verifyEqual(d.longest_repeat_run, 101);

            % Passing values, written in the positive form a gate must use.
            % Reference values: R-hat 1.0035, bulk ESS 1335, tail ESS 1946,
            % MCSE 2.7% of the SD.
            t.verifyEqual(d.status, 'assessed');
            t.verifyTrue(d.rhat < 1.01);
            t.verifyTrue(d.ess_bulk >= 400);
            t.verifyTrue(d.ess_tail >= 400);
            t.verifyTrue(all(d.ess_at >= 1000));
            t.verifyTrue(d.mcse_mean <= 0.05 * d.sd);
            t.verifyTrue(d.khat < 0.5);
            t.verifyEqual(d.rhat, expected.rhat(k), 'AbsTol', t.AbsTolRhatAndK);
            t.verifyEqual(d.ess_bulk, expected.ess_bulk(k), ...
                'RelTol', t.RelTolReference);

            % Swapping whole chains does not change the run length, and
            % neither does the position of the frozen chain.
            swapped = psyrat_mcmc_precision(x(:, [3 1 4 2]), 'tail', 'none');
            t.verifyEqual(swapped.longest_repeat_run, 101);

            % A run is counted within a chain. Equal values that meet across
            % a chain boundary are not a run: here the last draw of chain 1
            % equals the first draw of chain 2 and nothing else repeats.
            y = localLoadDraws(folder, expected, "normal_iid");
            t.verifyEqual(localRunFromKernel(y), 1);
            y(1, 2) = y(end, 1);
            t.verifyEqual(localRunFromKernel(y), 1);
            % Two separate runs in one chain, of 3 and of 4 draws, and a run
            % of 2 at the very start of another: the longest is reported.
            y(11:12, 4) = y(10, 4);
            y(21:23, 4) = y(20, 4);
            y(2, 3) = y(1, 3);
            t.verifyEqual(localRunFromKernel(y), 4);
            % A run that ends at the last iteration is counted in full.
            y(496:500, 1) = y(495, 1);
            t.verifyEqual(localRunFromKernel(y), 6);
            t.verifyEqual(localLongestRun(y), 6);

            % Legitimate ties: counts and rounded draws repeat without any
            % fault, and the true run length is still what is returned (5
            % for the Poisson case, 2 for draws rounded to one decimal).
            kTies = find(expected.name == "ties_poisson");
            t.verifyEqual(expected.longest_repeat_run(kTies), 5);
            counts = localLoadDraws(folder, expected, "ties_poisson");
            t.verifyEqual(localRunFromKernel(counts), localLongestRun(counts));
            t.verifyEqual(localLongestRun(counts), 5);
        end

        function khatOnEachSideOfOneHalfAndThePositiveFormOfTheRule(t)
            % Two cases drawn from the same distribution (Pareto, shape 2,
            % population k = 0.5) whose reference estimates fall on opposite
            % sides of 0.5: 0.447 and 0.560. The estimate has sampling error
            % of this size, so 0.5 is a soft line; the test only requires the
            % kernel to land on the same side as the package in both cases.
            [folder, expected] = localReference(t);
            kBelow = find(expected.name == "khat_below_half");
            kAbove = find(expected.name == "khat_above_half");
            t.verifyTrue(expected.khat_right_default(kBelow) > 0.4 && ...
                expected.khat_right_default(kBelow) < 0.5);
            t.verifyTrue(expected.khat_right_default(kAbove) > 0.5 && ...
                expected.khat_right_default(kAbove) < 0.6);

            below = psyrat_mcmc_precision( ...
                localLoadDraws(folder, expected, "khat_below_half"));
            above = psyrat_mcmc_precision( ...
                localLoadDraws(folder, expected, "khat_above_half"));
            t.verifyEqual(below.khat, expected.khat_right_default(kBelow), ...
                'AbsTol', t.AbsTolRhatAndK);
            t.verifyEqual(above.khat, expected.khat_right_default(kAbove), ...
                'AbsTol', t.AbsTolRhatAndK);
            t.verifyTrue(below.khat < 0.5);
            t.verifyFalse(above.khat < 0.5);

            % Why the rule must be written in the positive form. For the
            % Poisson case k is unavailable (NaN). Both comparisons below are
            % false, so a gate that failed a quantity only when k >= 0.5
            % would pass it, and a gate that passes only when k < 0.5 does
            % not.
            unavailable = psyrat_mcmc_precision( ...
                localLoadDraws(folder, expected, "ties_poisson"));
            t.verifyTrue(isnan(unavailable.khat));
            t.verifyFalse(unavailable.khat >= 0.5);
            t.verifyFalse(unavailable.khat < 0.5);
            t.verifyNotEqual(unavailable.status, 'assessed');
        end

        function stuckChainIsAFailureNotAnExclusion(t)
            % One chain sits at the pooled median of the others. The reference
            % package returns finite values for this array, and several of
            % them look acceptable. The first three checks pin that fact from
            % the reference file, so the reason for refusing stays testable.
            [folder, expected] = localReference(t);
            k = find(expected.name == "stuck_chain");
            t.verifyGreaterThan(expected.ess_bulk(k), 400);
            t.verifyGreaterThan(expected.ess_tail(k), 400);
            t.verifyLessThanOrEqual(expected.mcse_mean(k), 0.05 * expected.draw_sd(k));

            x = localLoadDraws(folder, expected, "stuck_chain");
            t.assertTrue(max(x(:, 3)) == min(x(:, 3)), ...
                'Chain 3 of the stuck-chain fixture must be constant.');
            d = psyrat_mcmc_precision(x, 'thresholds', [-1.9 1.9], ...
                'tail', 'right');

            t.verifyEqual(d.status, 'unavailable');
            t.verifyTrue(ismember('constant_chain', d.reasons));
            % Nothing a gate could read as a pass.
            t.verifyTrue(isnan(d.rhat));
            t.verifyTrue(isnan(d.ess_bulk));
            t.verifyTrue(isnan(d.ess_tail));
            t.verifyTrue(isnan(d.ess_mean));
            t.verifyTrue(isnan(d.mcse_mean));
            t.verifyTrue(all(isnan(d.ess_at)));
            t.verifyTrue(isnan(d.khat));
            % The estimate itself is retained for inspection.
            t.verifyEqual(d.mean, expected.draw_mean(k), ...
                'AbsTol', t.TolPlainSum * expected.draw_sd(k));
            t.verifyEqual(d.sd, expected.draw_sd(k), 'RelTol', t.TolPlainSum);
            % The run length is reported although nothing else is, and for a
            % chain that never moves it is the number of iterations.
            t.verifyEqual(d.longest_repeat_run, size(x, 1));
            t.verifyEqual(expected.longest_repeat_run(k), size(x, 1));

            % The stuck chain is reported whatever its position or value.
            y = localLoadDraws(folder, expected, "normal_iid");
            y(:, 1) = 25;
            e = psyrat_mcmc_precision(y);
            t.verifyEqual(e.status, 'unavailable');
            t.verifyTrue(ismember('constant_chain', e.reasons));
            t.verifyTrue(isnan(e.rhat));

            % The limit of the explicit check, pinned so that it stays known:
            % a chain that moves once is not constant and is assessed. In
            % this fixture, where the stuck value is the pooled median, R-hat
            % is the only convergence signal and must remain large (posterior
            % 1.6.0 returns 1.5237 for this array, with bulk ESS 2110). A
            % chain stuck away from the center lowers the bulk ESS as well.
            % The run length reports the stuck stretch in either situation.
            nearly = x;
            nearly(1, 3) = nearly(1, 1);
            n = psyrat_mcmc_precision(nearly, 'tail', 'none');
            t.verifyEqual(n.status, 'assessed');
            t.verifyEqual(n.rhat, 1.523718, 'AbsTol', 1e-5);
            t.verifyGreaterThan(n.ess_bulk, 2000);
            t.verifyEqual(n.longest_repeat_run, size(x, 1) - 1);
        end

        function constantDrawsGiveDocumentedOutputs(t)
            % Every draw equal: the mean is that value, the SD is exactly
            % zero, and every diagnostic is NaN with a reason. No output is
            % Inf, which is what a division by zero would leave behind. 0.1
            % is used because it has no exact binary form, so a computed mean
            % of repeated 0.1 can differ from 0.1 in the last place.
            d = psyrat_mcmc_precision(repmat(0.1, 50, 4), ...
                'thresholds', [0 0.1 1], 'tail', 'right');
            t.verifyEqual(d.mean, 0.1);
            t.verifyEqual(d.sd, 0);
            t.verifyEqual(d.status, 'unavailable');
            t.verifyEqual(d.reasons, {'constant_draws'});
            numeric = [d.rhat, d.ess_bulk, d.ess_tail, d.ess_mean, ...
                d.mcse_mean, d.ess_at, d.khat, d.top1_share];
            t.verifyTrue(all(isnan(numeric)));
            t.verifyEqual(d.longest_repeat_run, 50);

            % An exact structural zero is the same situation. The caller
            % decides from the model contract whether it is a permitted
            % constant; the kernel only reports what it saw.
            z = psyrat_mcmc_precision(zeros(50, 4));
            t.verifyEqual(z.mean, 0);
            t.verifyEqual(z.sd, 0);
            t.verifyEqual(z.reasons, {'constant_draws'});
            t.verifyTrue(isnan(z.mcse_mean));
        end

        function badInputReturnsNaNWithAReasonAndDoesNotThrow(t)
            % A batch over a few hundred quantities must not stop at the first
            % unusable one. Each case names the reason it must report.
            good = localSeededNormal(40, 4);
            withNaN = good;   withNaN(7, 2) = NaN;
            withInf = good;   withInf(1, 1) = Inf;
            cases = {
                withNaN,                              'nonfinite_draws'
                withInf,                              'nonfinite_draws'
                good(1:t.MinIterations - 1, :),       'too_few_draws'
                good(:, 1),                           'single_chain'
                zeros(0, 4),                          'invalid_input'
                [],                                   'invalid_input'
                'draws',                              'invalid_input'
                complex(good, 1),                     'invalid_input'
                reshape(good, 20, 4, 2),              'invalid_input'
                };
            for k = 1:size(cases, 1)
                reason = cases{k, 2};
                label = sprintf('case %d (%s)', k, reason);
                d = psyrat_mcmc_precision(cases{k, 1}, ...
                    'thresholds', [-1 1], 'tail', 'right');
                t.verifyEqual(d.status, 'unavailable', label);
                t.verifyTrue(ismember(reason, d.reasons), label);
                numeric = [d.rhat, d.ess_bulk, d.ess_tail, d.ess_mean, ...
                    d.mcse_mean, d.ess_at, d.khat, d.top1_share];
                t.verifyTrue(all(isnan(numeric)), label);
                t.verifySize(d.ess_at, [1 2], label);
            end

            % Nonfinite input reports no mean, SD, or run length at all.
            d = psyrat_mcmc_precision(withInf);
            t.verifyTrue(isnan(d.mean));
            t.verifyTrue(isnan(d.sd));
            t.verifyTrue(isnan(d.longest_repeat_run));
            t.verifyTrue(isnan(localRunFromKernel([])));
            % Too few draws or one chain still report the run length.
            few = psyrat_mcmc_precision(good(1:t.MinIterations - 1, :));
            t.verifyEqual(few.longest_repeat_run, 1);
            one = psyrat_mcmc_precision(good([1 1 1 2:40], 1));
            t.verifyEqual(one.longest_repeat_run, 3);

            % The minimum is a numerical floor, not an adequacy claim: at the
            % minimum the kernel returns finite values.
            atMinimum = psyrat_mcmc_precision(good(1:t.MinIterations, :), ...
                'tail', 'none');
            t.verifyEqual(atMinimum.status, 'assessed');
            t.verifyTrue(isfinite(atMinimum.ess_mean));

            % A wrong argument is a programming error and does throw.
            t.verifyError(@() psyrat_mcmc_precision(good, 'tails', 'right'), ...
                'psyrat_mcmc_precision:invalidOption');
            t.verifyError(@() psyrat_mcmc_precision(good, 'tail', 'upper'), ...
                'psyrat_mcmc_precision:invalidOption');
            t.verifyError(@() psyrat_mcmc_precision(good, 'thresholds'), ...
                'psyrat_mcmc_precision:invalidOption');
        end

        function paretoKhatMatchesThePackage(t)
            % psyrat_pareto_khat on its own, at the package defaults and at
            % pinned arguments, for every case with a defined estimate.
            [folder, expected] = localReference(t);
            names = localStoredCases(expected);
            compared = 0;
            for j = 1:numel(names)
                name = names(j);
                k = find(expected.name == name);
                if name == "stuck_chain" || ~isfinite(expected.khat_right_default(k))
                    continue
                end
                label = char(name);
                x = localLoadDraws(folder, expected, name);
                nPinned = expected.ndraws_tail_pinned(k);

                % Package defaults: no tail length and no r_eff supplied.
                [kDefault, info] = psyrat_pareto_khat(x, 'right');
                t.verifyEqual(kDefault, expected.khat_right_default(k), ...
                    'AbsTol', t.AbsTolRhatAndK, label);
                t.verifyEqual(info.ndraws_tail, expected.ndraws_tail_default(k), label);
                t.verifyEqual(info.r_eff, expected.r_eff_default(k), ...
                    'RelTol', t.RelTolReference, label);
                t.verifyEmpty(info.reason, label);

                kLeft = psyrat_pareto_khat(x, 'left');
                t.verifyEqual(kLeft, expected.khat_left_default(k), ...
                    'AbsTol', t.AbsTolRhatAndK, label);
                [kBoth, infoBoth] = psyrat_pareto_khat(x, 'both');
                t.verifyEqual(kBoth, expected.khat_both_default(k), ...
                    'AbsTol', t.AbsTolRhatAndK, label);
                t.verifyEqual(kBoth, max(infoBoth.k_left, infoBoth.k_right), label);

                % Pinned r_eff = 1: the tail length follows from the rule.
                kReff = psyrat_pareto_khat(x, 'right', [], 1);
                t.verifyEqual(kReff, expected.khat_right_reff1(k), ...
                    'AbsTol', t.AbsTolRhatAndK, label);

                % Pinned tail length. A supplied r_eff is then unused, as in
                % the package, so an absurd value must not change the result.
                [kPinned, infoPinned] = psyrat_pareto_khat(x, 'right', nPinned);
                t.verifyEqual(kPinned, expected.khat_right_pinned(k), ...
                    'AbsTol', t.AbsTolRhatAndK, label);
                t.verifyEqual(infoPinned.ndraws_tail, nPinned, label);
                t.verifyEqual(infoPinned.cutoff, expected.cutoff_right_pinned(k), ...
                    'RelTol', t.TolPlainSum, label);
                t.verifyEqual(infoPinned.sigma, expected.sigma_right_pinned(k), ...
                    'RelTol', t.RelTolReference, label);
                kIgnored = psyrat_pareto_khat(x, 'right', nPinned, 1e-6);
                t.verifyEqual(kIgnored, kPinned, label);

                % The estimate depends on the tail length, so agreement at a
                % pinned length does not imply agreement at the default.
                t.verifyNotEqual(kPinned, kDefault, label);
                compared = compared + 1;
            end
            % All sixteen stored cases except the stuck chain and the coarse
            % ties.
            t.verifyEqual(numel(names), 16);
            t.verifyEqual(compared, 14);

            % The short case takes the branch of the default rule for at most
            % 225 draws: one fifth of the draws.
            k = find(expected.name == "short_exp");
            t.verifyEqual(expected.ndraws_tail_default(k), 40);
        end

        function paretoKhatUnavailableCasesGiveNaNWithAReason(t)
            [folder, expected] = localReference(t);
            x = localLoadDraws(folder, expected, "light_positive");

            % Nonfinite draws.
            bad = x;  bad(3, 3) = NaN;
            [k, info] = psyrat_pareto_khat(bad, 'right', 100);
            t.verifyTrue(isnan(k));
            t.verifyEqual(info.reason, 'nonfinite_draws');

            % Fewer than five tail draws: the fit is not attempted.
            [k, info] = psyrat_pareto_khat(x, 'right', 4);
            t.verifyTrue(isnan(k));
            t.verifyEqual(info.reason, 'too_few_tail_draws');
            t.verifyEqual(info.ndraws_tail, 4);
            % Five is the smallest tail that is fitted.
            [k, info] = psyrat_pareto_khat(x, 'right', 5);
            t.verifyTrue(isfinite(k));
            t.verifyEmpty(info.reason);

            % A tail as long as the sample leaves no draw below it to serve
            % as the cutoff.
            [k, info] = psyrat_pareto_khat(x, 'right', numel(x));
            t.verifyTrue(isnan(k));
            t.verifyEqual(info.reason, 'tail_longer_than_draws');

            % A very small r_eff implies a tail longer than the sample.
            [k, info] = psyrat_pareto_khat(x, 'right', [], 1e-6);
            t.verifyTrue(isnan(k));
            t.verifyEqual(info.reason, 'tail_longer_than_draws');

            % r_eff that is missing or not positive.
            for r = [NaN, 0, -1, Inf]
                [k, info] = psyrat_pareto_khat(x, 'right', [], r);
                t.verifyTrue(isnan(k));
                t.verifyEqual(info.reason, 'r_eff_unavailable');
            end
            % A pooled vector has no chain structure, so the default r_eff
            % cannot be computed; the caller must supply r_eff or a length.
            [k, info] = psyrat_pareto_khat(x(:), 'right');
            t.verifyTrue(isnan(k));
            t.verifyEqual(info.reason, 'r_eff_unavailable');

            % All draws equal, and all tail draws equal.
            [k, info] = psyrat_pareto_khat(ones(50, 4), 'right', 20);
            t.verifyTrue(isnan(k));
            t.verifyEqual(info.reason, 'constant_draws');
            flatTail = [reshape(1:150, 50, 3), repmat(500, 50, 1)];
            [k, info] = psyrat_pareto_khat(flatTail, 'right', 20);
            t.verifyTrue(isnan(k));
            t.verifyEqual(info.reason, 'constant_tail');

            % Coarse ties: more than a quarter of the tail equals the cutoff.
            % The package returns Inf here (pinned in the reference file).
            kRow = find(expected.name == "ties_poisson");
            t.verifyEqual(expected.khat_right_pinned(kRow), Inf);
            counts = localLoadDraws(folder, expected, "ties_poisson");
            [k, info] = psyrat_pareto_khat(counts, 'right', 100);
            t.verifyTrue(isnan(k));
            t.verifyEqual(info.reason, 'degenerate_tail_fit');

            % With both tails requested, one unavailable tail makes the
            % result unavailable. The package would silently report the other
            % tail; a gate must not treat a half-assessed quantity as assessed.
            oneFlatTail = [reshape(1:150, 50, 3), repmat(500, 50, 1)];
            [k, info] = psyrat_pareto_khat(oneFlatTail, 'both', 20);
            t.verifyTrue(isnan(k));
            t.verifyTrue(isfinite(info.k_left));
            t.verifyTrue(isnan(info.k_right));
            t.verifyEqual(info.reason, 'constant_tail');

            % Through the main kernel the reason carries a khat_ prefix, and
            % a tail ESS that is unavailable makes k unavailable as well.
            d = psyrat_mcmc_precision(counts, 'tail', 'right');
            t.verifyTrue(isnan(d.khat));
            t.verifyTrue(ismember('khat_degenerate_tail_fit', d.reasons));
            coarse = repmat([-1; 0; 0; 0; 0; 0; 0; 0; 0; 1], 10, 4);
            coarse(1:7, 2) = coarse(8:14, 2);
            c = psyrat_mcmc_precision(coarse, 'tail', 'right');
            t.verifyTrue(isnan(c.ess_tail));
            t.verifyTrue(isnan(c.khat));
            t.verifyTrue(ismember('ess_tail_constant_indicator', c.reasons));
            t.verifyTrue(ismember('khat_r_eff_unavailable', c.reasons));

            % A wrong tail name is a programming error and does throw.
            t.verifyError(@() psyrat_pareto_khat(x, 'upper'), ...
                'psyrat_pareto_khat:invalidTail');
        end

        function agreesWithRankDiagnosticsOnSharedFixtures(t)
            % The new kernel is an independent implementation (sort-based
            % tie-averaged ranks, no Statistics Toolbox call). On the fixtures
            % that psyrat_rank_diagnostics is already tested on, the two must
            % agree wherever both assess the input.
            %
            % psyrat_rank_diagnostics calls tiedrank (Statistics and Machine
            % Learning Toolbox). Without that toolbox this comparison cannot
            % run and is reported as filtered, not as passed. The new kernel
            % does not need the toolbox and is tested everywhere else.
            t.assumeNotEmpty(which('tiedrank'), ...
                'tiedrank is unavailable, so psyrat_rank_diagnostics cannot run.');
            folder = fullfile(t.projectRoot(), 'tests', 'fixtures', ...
                'rank_diagnostics');
            dims = readtable(fullfile(folder, 'binary_dimensions.csv'), ...
                'TextType', 'string');

            % Assessed by both kernels: numerical agreement is required.
            comparable = ["antithetic", "autocorrelated", "different_means", ...
                "different_scale", "heavy_tail_cauchy", "iid", ...
                "odd_middle_outlier", "ties"];
            % Refused by the new kernel, with the reason it must give. The
            % first four are refused by both kernels. The last two are where
            % the kernels differ by design: the older kernel returns numbers
            % for one chain and for six draws per chain, and the new kernel
            % does not.
            refused = {
                "nonfinite",           'nonfinite_draws'
                "same_constant",       'constant_draws'
                "different_constants", 'constant_chain'
                "mixed_one_constant",  'constant_chain'
                "one_chain",           'single_chain'
                "short_six",           'too_few_draws'
                };
            refusedNames = [refused{:, 1}];
            t.assertTrue(all(ismember(dims.name, [comparable, refusedNames])), ...
                'A shared fixture is in neither list and would go unchecked.');
            t.assertEqual(height(dims), numel(comparable) + numel(refusedNames));

            for k = 1:height(dims)
                name = dims.name(k);
                label = char(name);
                x = localReadBinary(fullfile(folder, [label '.bin']), ...
                    dims.rows(k), dims.columns(k));
                old = psyrat_rank_diagnostics(x);
                new = psyrat_mcmc_precision(x, 'tail', 'none');

                if ismember(name, comparable)
                    t.verifyEqual(new.rhat, old.rhat, ...
                        'AbsTol', t.AbsTolRhatAndK, label);
                    t.verifyEqual(new.ess_bulk, old.ess_bulk, ...
                        'RelTol', t.RelTolReference, label);
                    t.verifyEqual(new.ess_tail, old.ess_tail, ...
                        'RelTol', t.RelTolReference, label);
                    t.verifyEqual(new.mcse_mean, old.mcse_mean, ...
                        'RelTol', t.RelTolReference, label);
                else
                    reason = refused{refusedNames == name, 2};
                    t.verifyEqual(new.status, 'unavailable', label);
                    t.verifyTrue(ismember(reason, new.reasons), label);
                    t.verifyTrue(isnan(new.rhat), label);
                    t.verifyTrue(isnan(new.ess_bulk), label);
                    if ~ismember(name, ["one_chain", "short_six"])
                        % Neither kernel reports these as assessed.
                        t.verifyNotEqual(old.status, 'assessed', label);
                    end
                end
            end
        end

        function nutsDiagMatchesHandComputedValues(t)
            % Chain 1 energies 1 2 4 3 5: successive differences 1 2 -1 2, so
            % the sum of squares is 10; the mean is 3 and the squared
            % deviations 4 1 1 0 4 sum to 10. E-BFMI = 10 / 10 = 1.
            % Chain 2 energies 2 2 3 3 5: differences 0 1 0 2, sum of squares
            % 5; mean 3, squared deviations 1 1 0 0 4 sum to 6. E-BFMI = 5/6.
            energy = [1 2; 2 2; 4 3; 3 3; 5 5];
            % Tree depths with a limit of 10: chain 1 reaches it twice; chain
            % 2 reaches it once and exceeds it once, and both count.
            treedepth = [3 10; 10 4; 9 11; 10 1; 2 1];
            divergent = [0 0; 1 0; 0 0; 0 0; 1 0];

            s = psyrat_nuts_diag(energy, treedepth, divergent, 10);

            t.verifyEqual(s.ebfmi, [1, 5 / 6], 'AbsTol', 1e-15);
            t.verifyEqual(s.ebfmi_min, 5 / 6, 'AbsTol', 1e-15);
            t.verifyEqual(s.n_divergent, [2 0]);
            t.verifyEqual(s.n_divergent_total, 2);
            t.verifyEqual(s.n_max_depth, [2 2]);
            t.verifyEqual(s.n_max_depth_total, 4);
            t.verifyEqual(s.max_depth, 10);
            % The largest depth that occurs in each chain, whatever the limit.
            t.verifyEqual(s.treedepth_observed_max, [10 11]);
            t.verifyTrue(s.available);
            t.verifyEmpty(s.reasons);

            % The pooled value is what CmdStan's diagnose prints: one ratio
            % over the chains laid end to end, including the step from the
            % end of chain 1 (5) to the start of chain 2 (2). Squared steps:
            % 1 4 1 4 9 0 1 0 4, sum 24. Squared deviations about the pooled
            % mean 3: 10 + 6 = 16. Ratio 1.5. The same number comes out of a
            % direct transcription of the loop in src/cmdstan/diagnose.cpp.
            t.verifyEqual(s.ebfmi_pooled, 1.5, 'AbsTol', 1e-15);
            % The running mean in that loop accumulates rounding over nine
            % updates, so this comparison is given 1e-12.
            t.verifyEqual(s.ebfmi_pooled, localCmdstanDiagnoseEbfmi(energy), ...
                'AbsTol', 1e-12);

            % The ratio does not depend on the location or scale of energy.
            shifted = psyrat_nuts_diag(1000 + 7 * energy, treedepth, divergent, 10);
            t.verifyEqual(shifted.ebfmi, s.ebfmi, 'RelTol', 1e-12);

            % Logical divergence flags are accepted.
            asLogical = psyrat_nuts_diag(energy, treedepth, logical(divergent), 10);
            t.verifyEqual(asLogical.n_divergent, [2 0]);

            % A lower limit counts more saturated iterations.
            lowerLimit = psyrat_nuts_diag(energy, treedepth, divergent, 9);
            t.verifyEqual(lowerLimit.n_max_depth, [3 2]);

            % A limit that is too large hides every saturation: the counts
            % are zero and the result is available. The observed maximum is
            % what lets a caller see that the limit it passed (12) was never
            % reached, and check it against the fit's configuration.
            tooLarge = psyrat_nuts_diag(energy, treedepth, divergent, 12);
            t.verifyEqual(tooLarge.n_max_depth_total, 0);
            t.verifyTrue(tooLarge.available);
            t.verifyEqual(tooLarge.treedepth_observed_max, [10 11]);
            t.verifyTrue(all(tooLarge.treedepth_observed_max < tooLarge.max_depth));
        end

        function pooledEbfmiCanBeBelowEveryPerChainValue(t)
            % The pooled value that CmdStan prints is not bounded by the
            % per-chain values. Two chains with the same energy pattern at
            % different levels:
            %   chain 1: 1 2 1 2 1      chain 2: 101 102 101 102 101
            % Each chain: squared steps 1 1 1 1, sum 4; mean 1.4 (or 101.4);
            % squared deviations 0.16 0.36 0.16 0.36 0.16, sum 1.2; E-BFMI
            % 4 / 1.2 = 3.33.
            % Pooled: squared steps 4 + 100^2 + 4 = 10008. The pooled mean is
            % 51.4, and the squared deviations sum to 3 * 50.4^2 + 2 * 49.4^2
            % + 3 * 49.6^2 + 2 * 50.6^2 = 25002.4. Ratio 0.4003.
            % A rule on every chain passes at 0.3 with a wide margin, and the
            % pooled value is close to the line, so neither rule implies the
            % other.
            energy = [1 101; 2 102; 1 101; 2 102; 1 101];
            s = psyrat_nuts_diag(energy, ones(5, 2), zeros(5, 2), 10);
            t.verifyEqual(s.ebfmi, [4 / 1.2, 4 / 1.2], 'RelTol', 1e-12);
            t.verifyEqual(s.ebfmi_pooled, 10008 / 25002.4, 'RelTol', 1e-12);
            t.verifyLessThan(s.ebfmi_pooled, s.ebfmi_min);
            t.verifyEqual(s.ebfmi_pooled, localCmdstanDiagnoseEbfmi(energy), ...
                'RelTol', 1e-12);
        end

        function nutsDiagUnavailableInputsAreNeverReportedAsClean(t)
            energy = [1 2; 2 2; 4 3; 3 3; 5 5];
            treedepth = [3 10; 10 4; 9 11; 10 1; 2 1];
            divergent = [0 0; 1 0; 0 0; 0 0; 1 0];

            % Missing energy: E-BFMI is NaN, the counts are still reported,
            % and the result as a whole is not available.
            s = psyrat_nuts_diag([], treedepth, divergent, 10);
            t.verifyFalse(s.available);
            t.verifyTrue(ismember('energy_empty', s.reasons));
            t.verifyTrue(isnan(s.ebfmi_min));
            t.verifyTrue(isnan(s.ebfmi_pooled));
            t.verifyEqual(s.n_divergent_total, 2);
            t.verifyEqual(s.n_max_depth_total, 4);

            % Nonfinite energy.
            bad = energy;  bad(2, 1) = NaN;
            s = psyrat_nuts_diag(bad, treedepth, divergent, 10);
            t.verifyFalse(s.available);
            t.verifyTrue(ismember('energy_nonfinite', s.reasons));
            t.verifyTrue(all(isnan(s.ebfmi)));
            t.verifyTrue(isnan(s.ebfmi_min));

            % One chain with constant energy: its ratio is 0/0. The minimum
            % is unavailable; it is not taken over the remaining chains.
            flat = energy;  flat(:, 2) = 3;
            s = psyrat_nuts_diag(flat, treedepth, divergent, 10);
            t.verifyFalse(s.available);
            t.verifyTrue(ismember('energy_constant_chain', s.reasons));
            t.verifyEqual(s.ebfmi(1), 1, 'AbsTol', 1e-15);
            t.verifyTrue(isnan(s.ebfmi(2)));
            t.verifyTrue(isnan(s.ebfmi_min));

            % Missing divergence flags: the count is NaN, never zero.
            s = psyrat_nuts_diag(energy, treedepth, [], 10);
            t.verifyFalse(s.available);
            t.verifyTrue(ismember('divergent_empty', s.reasons));
            t.verifyTrue(isnan(s.n_divergent_total));
            t.verifyEqual(s.ebfmi_min, 5 / 6, 'AbsTol', 1e-15);

            % Divergence flags that are not 0 or 1 are not summed.
            odd = divergent;  odd(1, 1) = 2;
            s = psyrat_nuts_diag(energy, treedepth, odd, 10);
            t.verifyFalse(s.available);
            t.verifyTrue(ismember('divergent_not_binary', s.reasons));
            t.verifyTrue(isnan(s.n_divergent_total));

            % Missing tree depth, and a missing or invalid limit.
            s = psyrat_nuts_diag(energy, [], divergent, 10);
            t.verifyFalse(s.available);
            t.verifyTrue(ismember('treedepth_empty', s.reasons));
            t.verifyTrue(isnan(s.n_max_depth_total));
            t.verifyEmpty(s.treedepth_observed_max);
            for limit = {[], NaN, 0, -3, [10 10], 'ten'}
                s = psyrat_nuts_diag(energy, treedepth, divergent, limit{1});
                t.verifyFalse(s.available);
                t.verifyTrue(ismember('max_depth_invalid', s.reasons));
                t.verifyTrue(isnan(s.n_max_depth_total));
                t.verifyEqual(s.n_divergent_total, 2);
                % The observed maximum does not need the limit.
                t.verifyEqual(s.treedepth_observed_max, [10 11]);
            end
            badDepth = treedepth;  badDepth(4, 2) = Inf;
            s = psyrat_nuts_diag(energy, badDepth, divergent, 10);
            t.verifyFalse(s.available);
            t.verifyTrue(ismember('treedepth_nonfinite', s.reasons));
            t.verifyTrue(isnan(s.n_max_depth_total));
            t.verifyTrue(all(isnan(s.treedepth_observed_max)));

            % Arrays of different sizes cannot describe the same draws.
            s = psyrat_nuts_diag(energy, treedepth(1:4, :), divergent, 10);
            t.verifyFalse(s.available);
            t.verifyTrue(ismember('size_mismatch', s.reasons));

            % Nothing supplied at all.
            s = psyrat_nuts_diag([], [], [], []);
            t.verifyFalse(s.available);
            t.verifyTrue(isnan(s.ebfmi_min));
            t.verifyTrue(isnan(s.n_divergent_total));
            t.verifyTrue(isnan(s.n_max_depth_total));
        end

        function productionFilesCallOnlyPermittedFunctions(t)
            % TestBaseMatlabOnly already scans these files, because it walks
            % subroutines/ recursively. Its denylist is short, though, and
            % does not name tiedrank, which psyrat_rank_diagnostics calls.
            % This check applies that denylist and a longer one to the three
            % new files, and also forbids hidden state, random numbers, and
            % calls into any other PsyRAT file or the vendored PSIS code.
            files = {'psyrat_mcmc_precision.m', 'psyrat_pareto_khat.m', ...
                'psyrat_nuts_diag.m'};
            forbiddenCalls = [TestBaseMatlabOnly.Denylist(:, 1); {
                'tiedrank'; 'quantile'; 'norminv'; 'normcdf'; 'normpdf'
                'icdf'; 'cdf'; 'pdf'; 'gpfit'; 'gpinv'; 'gpcdf'; 'gppdf'
                'gplike'; 'autocorr'; 'xcorr'; 'xcov'; 'mad'; 'trimmean'
                'corr'; 'random'; 'rand'; 'randn'; 'randi'; 'randperm'
                'rng'; 'RandStream'; 'eval'; 'evalin'; 'assignin'; 'feval'
                'gpdfitnew'; 'psislw'; 'psisloo'; 'sumlogs'
                'psyrat_rank_diagnostics'}];
            forbiddenKeywords = {'global', 'persistent'};
            permittedPsyrat = {'psyrat_mcmc_precision', 'psyrat_pareto_khat', ...
                'psyrat_nuts_diag'};

            for f = 1:numel(files)
                source = fullfile(t.projectRoot(), 'subroutines', ...
                    'estimation', files{f});
                t.assertTrue(isfile(source), ['Missing production file ' files{f}]);
                code = localCodeWithoutComments(fileread(source));
                t.assertGreaterThan(numel(strtrim(code)), 500, ...
                    ['Comment stripping left almost nothing of ' files{f}]);

                hits = localForbiddenHits(code, forbiddenCalls, forbiddenKeywords);
                t.verifyEmpty(hits, sprintf('%s uses: %s', files{f}, ...
                    strjoin(hits, ', ')));

                named = unique(regexp(code, 'psyrat_\w+', 'match'));
                t.verifyTrue(all(ismember(named, permittedPsyrat)), ...
                    sprintf('%s refers to: %s', files{f}, strjoin(named, ', ')));
            end

            % The scanner must be able to fail. Each line below holds one
            % violation, and the last three hold none.
            badLines = {
                'r = tiedrank(x);'
                'q = quantile (x, 0.5);'
                'persistent cache'
                'u = rand(3, 1);'
                'z = local_tiedrank(x);   % a local function, not the toolbox'
                'y = x;  % tiedrank(x) would be wrong here'
                'w = obj.quantile(x);'
                };
            bad = strjoin(reshape(badLines, 1, []), newline);
            hits = localForbiddenHits(localCodeWithoutComments(bad), ...
                forbiddenCalls, forbiddenKeywords);
            t.verifyEqual(sort(hits), ...
                sort({'tiedrank', 'quantile', 'persistent', 'rand'}));
        end

    end
end

% ---------------------------------------------------------------------------
% Local helpers
% ---------------------------------------------------------------------------

function [folder, expected] = localReference(t)
%LOCALREFERENCE Fixture folder and the table of posterior 1.6.0 values.
folder = fullfile(t.projectRoot(), 'tests', 'fixtures', 'mc_precision');
expected = readtable(fullfile(folder, 'expected.csv'), 'TextType', 'string');
t.assertEqual(height(expected), 17, ...
    'expected.csv does not have the 17 rows the generator writes.');
end

function names = localStoredCases(expected)
%LOCALSTOREDCASES Cases that have their own .bin and .csv files.
%   'ar1_permuted' is derived from 'ar1' and the stored permutation.
names = expected.name(expected.name ~= "ar1_permuted");
names = reshape(names, 1, []);
end

function x = localLoadDraws(folder, expected, name)
%LOCALLOADDRAWS Draws for one reference row, iterations by chains.
if name == "ar1_permuted"
    % Reorder each chain of 'ar1' with the permutation the generator wrote.
    % The permutation is part of the fixture; no random stream is used here.
    base = localLoadDraws(folder, expected, "ar1");
    order = localReadCsvMatrix(fullfile(folder, 'ar1_permutation.csv'));
    assert(isequal(size(order), size(base)), 'Permutation size mismatch.');
    x = zeros(size(base));
    for c = 1:size(base, 2)
        assert(isequal(sort(order(:, c)), (1:size(base, 1)).'), ...
            'Each column of the permutation must reorder one whole chain.');
        x(:, c) = base(order(:, c), c);
    end
    return
end
k = find(expected.name == name);
assert(isscalar(k), 'Reference row not found or not unique: %s', name);
x = localReadBinary(fullfile(folder, char(name + ".bin")), ...
    expected.iterations(k), expected.chains(k));
end

function m = localReadCsvMatrix(file)
%LOCALREADCSVMATRIX A headerless, comma-separated numeric file as a matrix.
%   The options are stated so that no row can be taken for a header.
m = readmatrix(file, 'FileType', 'text', 'Delimiter', ',', ...
    'NumHeaderLines', 0);
end

function x = localReadBinary(file, rows, columns)
%LOCALREADBINARY float64, little endian, column major (see the fixture README).
fid = fopen(file, 'rb', 'ieee-le');
assert(fid > 0, 'Cannot open fixture %s', file);
closer = onCleanup(@() fclose(fid)); %#ok<NASGU>
x = fread(fid, [rows, columns], 'double');
assert(isequal(size(x), [rows, columns]), 'Fixture %s is truncated.', file);
end

function q = localQuantile7(x, p)
%LOCALQUANTILE7 R's default (type 7) sample quantile of the pooled draws.
%   Written independently of the production code. R interpolates only when
%   the two neighboring order statistics differ, so a quantile that falls
%   between tied values is exactly that value.
s = sort(x(:));
n = numel(s);
index = 1 + (n - 1) * p;
lo = floor(index);
hi = ceil(index);
q = s(lo);
if index > lo && s(hi) ~= q
    h = index - lo;
    q = (1 - h) * q + h * s(hi);
end
end

function longest = localRunFromKernel(x)
%LOCALRUNFROMKERNEL The longest_repeat_run field for draws x.
d = psyrat_mcmc_precision(x, 'tail', 'none');
longest = d.longest_repeat_run;
end

function longest = localLongestRun(x)
%LOCALLONGESTRUN Longest run of equal consecutive draws in any chain.
%   A plain loop, written independently of the production code.
longest = 1;
for c = 1:size(x, 2)
    current = 1;
    for i = 2:size(x, 1)
        if x(i, c) == x(i - 1, c)
            current = current + 1;
        else
            current = 1;
        end
        longest = max(longest, current);
    end
end
end

function x = localSeededNormal(rows, columns)
%LOCALSEEDEDNORMAL Standard normal draws from a private, seeded stream.
%   The global stream is not touched.
stream = RandStream('mt19937ar', 'Seed', 20261119);
x = randn(stream, rows, columns);
end

function value = localCmdstanDiagnoseEbfmi(energy)
%LOCALCMDSTANDIAGNOSEEBFMI The E-BFMI loop of CmdStan 2.38.0 diagnose.
%   Follows src/cmdstan/diagnose.cpp, lines 133 to 149: the draws of all
%   chains are laid end to end, a running mean of the squared successive
%   differences is accumulated, and it is divided by the sample variance
%   (divisor N - 1) of the pooled energies.
e = energy(:);
runningMean = 0;
for n = 2:numel(e)
    squaredStep = (e(n) - e(n - 1)) ^ 2;
    runningMean = runningMean + (squaredStep - runningMean) / (n - 1);
end
value = runningMean / var(e);
end

function code = localCodeWithoutComments(text)
%LOCALCODEWITHOUTCOMMENTS Source text with line comments removed.
%   A percent sign starts a comment when an even number of single quotes
%   precedes it on the line, so a percent sign inside a character vector is
%   kept. The production files use no transpose operator and no block
%   comments, which is what makes this rule sufficient for them.
lines = regexp(text, '\r\n|\n|\r', 'split');
for k = 1:numel(lines)
    line = lines{k};
    marks = strfind(line, '%');
    for m = 1:numel(marks)
        if mod(count(line(1:marks(m) - 1), ''''), 2) == 0
            line = line(1:marks(m) - 1);
            break
        end
    end
    lines{k} = line;
end
code = strjoin(lines, newline);
end

function hits = localForbiddenHits(code, calls, keywords)
%LOCALFORBIDDENHITS Names from the lists that the code uses.
%   A call is the name followed by an opening parenthesis and not preceded by
%   a word character or a dot, so local_tiedrank( and obj.quantile( do not
%   match. A keyword is the bare word.
hits = {};
for k = 1:numel(calls)
    pattern = ['(?<![\w.])' calls{k} '\s*\('];
    if ~isempty(regexp(code, pattern, 'once'))
        hits{end + 1} = calls{k}; %#ok<AGROW>
    end
end
for k = 1:numel(keywords)
    pattern = ['(?<![\w.])' keywords{k} '(?!\w)'];
    if ~isempty(regexp(code, pattern, 'once'))
        hits{end + 1} = keywords{k}; %#ok<AGROW>
    end
end
end
