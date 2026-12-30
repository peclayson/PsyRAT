classdef TestGammaDifftrtOccMarginal < PsyRATTestBase
    % Occasion-prior marginals and conditional redraws for the sensitivity rows
    % of Gamma analyses 15/16 (psyrat_gamma_difftrt_occ_marginal and its
    % companion psyrat_gamma_difftrt_occ_prior_set).
    %
    % WHERE THE EXPECTED VALUES COME FROM. Every reference number is read from
    % tests/fixtures/gamma_difftrt_occ_marginal/reference.json. It was computed
    % by two implementations that share no code with the MATLAB file or with
    % each other: a Gauss-Legendre product rule taken straight from the
    % definition (Python) and nested adaptive quadrature with a Bessel closed
    % form for the correlation integral (R). They agree to 5e-14 in log m on
    % the 18 cases both can compute. See the README in that folder. Nothing in
    % this file is tuned to the MATLAB output.
    %
    % WHAT THE TOLERANCES ARE BASED ON. MATLAB was not run when these tests
    % were written. Each tolerance is stated with its justification where it is
    % used; the measurements cited were made with a Python port of the
    % algorithm (prototype_quadrature.py, design_evidence.json in the fixture
    % folder). A failure here therefore means either a defect or a port that
    % differs from the MATLAB file, and both need a look.
    %
    % RUN TIME. Before the tests of the redraw were extended the class took 79
    % seconds in MATLAB R2025b, of which 54 seconds were the Monte Carlo redraw
    % test (60,000 draws under seven priors, about 0.9 ms per draw). That test
    % now evaluates 120,000 draws and the calibration test adds 48,000 draws
    % under one prior each, so expect roughly three minutes. Not timed again.

    properties (Constant)
        % Absolute tolerance on a log marginal. Three orders of magnitude
        % below the 1e-3 the design allows for a log weight, and more than two
        % above the largest error the Python port showed on these cases
        % (2.6e-9). The references themselves are good to better than 1e-9.
        TolLogm = 1e-6

        % Monte Carlo bound in standard errors. A two-sided normal tail beyond
        % 5 has probability 5.7e-7; with 855 comparisons in the Monte Carlo
        % redraw test and about 60 in the importance tests the chance that a
        % correct implementation fails on a fresh set of uniforms is below
        % 6e-4. The uniforms are fixed, so the outcome is deterministic; with
        % the Python port the largest standardized deviation was 2.3
        % (redraws, 0.43 of the bound applied) and 1.5 (importance weighting).
        ZBound = 5

        % A small constant added to the Monte Carlo bound of the redraw test so
        % that a reference probability very close to 0 or 1, whose binomial
        % standard error is nearly zero, does not turn one stray draw or the
        % known interpolation error of the redraw (a few 1e-4 in log SD) into
        % a failure. It does NOT make that test sensitive to the interpolation
        % error: the Monte Carlo term is 0.018 at p = 0.5 with 20,000 draws,
        % forty times larger, so a deterministic shift of that size passes
        % unseen. The deterministic error is tested where it can be seen, in
        % testRedrawMatchesExactQuantilesAtFixedUniforms.
        BiasAllowance = 5e-4

        % Tolerance of the fixed-uniform quantile test, in log SD and in
        % atanh(rho). No Monte Carlo term. With the Python port the largest
        % deviation from the exact quantiles on the inputs of that test (456
        % triples) was 2.6e-4 in log SD, and in atanh(rho) 3.3e-4 except for
        % the case with 1 - r^2 = 2e-4, where it was 7.9e-4. So the margin is
        % a factor of nearly four for the SDs and only 1.27 for atanh(rho) in
        % that one case, where a displacement of delta of a few 1e-5 is
        % amplified by the steepness of the center z0 of the correlation
        % integrand near the ridge (up to 1/(4w) per unit of delta). The
        % margin is thin but the comparison is deterministic. It is BELOW the largest displacement the port showed anywhere
        % against a grid four times finer (1.2e-3 in log SD and 1.5e-3 in
        % atanh(rho) among 63,000 redraws, at extreme quantiles of the second
        % coordinate and for a nearly singular S). The review suggested 2e-3;
        % 1e-3 is used because the uniforms of this test do not reach those
        % extremes, and a tighter bound sees more. For scale: a redrawn variance changes by
        % twice the displacement of the log SD, 0.2% at the tolerance.
        TolQuantile = 1e-3

        % Bound of the calibration test: 432 two-sided sign tests, each
        % asymptotically standard normal under exchangeability (bins of at
        % least 100 draws). A normal tail beyond 4.75 has probability 2.0e-6,
        % so the family error is at most 8.8e-4. With the Python port the
        % largest value was 3.2.
        ZCalibration = 4.75
    end

    methods (Test)

        function testLogMarginalsMatchIndependentReferences(testCase)
            % 24 values of S (diagonals 1e-4 to 1, correlation of S from
            % -0.99 to 0.99, and three nearly singular S down to
            % 1 - r^2 = 1e-12), two and three occasions, the seven priors,
            % plus sets with a stored LKJ shape of 2 and a stored tail scale
            % of 0.75. Every log marginal must match, and both self-checks
            % must be clean.
            ref = localReference(testCase);
            cases = localCases(ref);
            testCase.assertGreaterThanOrEqual(numel(cases), 20, ...
                'The reference file holds fewer cases than this test was written for.');
            nvalues = 0;
            for k = 1:numel(cases)
                c = cases{k};
                priors = localPriorArray(ref.prior_sets.(c.prior_set));
                expected = c.logm(:)';
                label = sprintf('case %s (%s)', c.id, c.source);

                R = psyrat_gamma_difftrt_occ_marginal([c.S11 c.S22 c.S12], c.nocc, priors);
                testCase.verifyEqual(R.quad.reason, 0, label);
                testCase.verifyEqual(R.logm, expected, 'AbsTol', testCase.TolLogm, label);
                testCase.verifyEqual(R.logw, expected(2:end) - expected(1), ...
                    'AbsTol', 2*testCase.TolLogm, label);
                testCase.verifyTrue(all(R.quad.ok), [label ': a self-check flag is set.']);
                testCase.verifyTrue(all(R.quad.ok_weight), [label ': a weight flag is set.']);
                testCase.verifyEmpty(R.theta, 'No uniforms were passed, so nothing may be drawn.');

                % The same with 1 - r^2 supplied as a fourth column.
                R4 = psyrat_gamma_difftrt_occ_marginal([c.S11 c.S22 c.S12 c.one_minus_r2], ...
                    c.nocc, priors);
                testCase.verifyEqual(R4.logm, expected, 'AbsTol', testCase.TolLogm, ...
                    [label ', fourth column']);
                nvalues = nvalues + numel(expected);
            end
            testCase.verifyGreaterThanOrEqual(nvalues, 160);
        end

        function testCorrelationIntegralMatchesBesselClosedForms(testCase)
            % Closed forms used (derived in the header of the function, checked
            % numerically in crosscheck_reference.R to 9e-16):
            %   J(c,z0) = (1/2) int cosh(z0+u/2)^m exp(-c cosh u) du
            %   m = 0:  K_0(c)
            %   m = 1:  cosh(z0) K_{1/2}(c) = cosh(z0) sqrt(pi/(2c)) exp(-c)
            %   m = 2:  (K_0(c) + cosh(2 z0) K_1(c))/2
            % besselk(nu,c,1) is exp(c)*K_nu(c), which keeps large c finite.
            f = @psyrat_gamma_difftrt_occ_marginal;

            % c from 0.05 to 30 covers the cells that carry the mass of the
            % integral. Port: largest error 1e-8 (m = 2, c = 0.05).
            [cg, zg] = ndgrid([0.05 0.7 4 30], [0 0.4 -2.5 6]);
            c = cg(:); z0 = zg(:);
            for m = 0:2
                R = f('corr_integral', c, z0, m);
                testCase.verifyEqual(R.logJ, localClosedLogJ(c, z0, m), 'AbsTol', 1e-7, ...
                    sprintf('m = %d', m));
                testCase.verifyLessThanOrEqual(max(R.end_fraction), 1e-9, ...
                    'The last node of the u grid must carry a negligible share.');
            end

            % Small c (large SDs, or the ridge of a nearly singular S): the
            % integrand is a plateau of half-width about log(60/c) with
            % double-exponential edges, and 17 nodes resolve it less well.
            % Port: errors up to 2e-6 at c = 1e-3 (m <= 2) and up to 3e-5 at
            % c = 1e-6 (m <= 1). The half-resolution change must be the
            % LARGER of the two numbers there, or the self-check would not be
            % conservative where the rule is weakest.
            [cg, zg] = ndgrid([1e-3 1e-6], [0 2.5]);
            c = cg(:); z0 = zg(:);
            tol = 1e-5*(c == 1e-3) + 1e-3*(c == 1e-6);
            for m = 0:1
                R = f('corr_integral', c, z0, m);
                err = abs(R.logJ - localClosedLogJ(c, z0, m));
                testCase.verifyLessThanOrEqual(err, tol, sprintf('small c, m = %d', m));
                testCase.verifyGreaterThanOrEqual(abs(R.logJ_coarse - R.logJ), err, ...
                    sprintf('small c, m = %d: half-resolution change below the actual error', m));
            end
        end

        function testConditionalRedrawsMatchReferenceDistribution(testCase)
            % For six fixed S and each of the seven priors, 20,000 redraws
            % from fixed uniforms are compared with the conditional
            % distribution of (s1, s2, rho) computed by the independent
            % integration: the three marginal distribution functions at four to
            % six points each, E[s1*s2*rho], and two joint probabilities
            % P(s1 <= a, s2 <= b) and P(s2 <= b, rho <= c). The last three see
            % the dependence between the coordinates, which three separate
            % marginal draws would get wrong. The six S: a typical one, one
            % with r = 0.99, one nearly singular (1 - r^2 = 2e-4; reference by
            % adaptive quadrature in R, the others by the product rule), one
            % with S_kk = 1 where half-normal(0.05) is in conflict with the
            % likelihood, one with three occasions, and one under a stored LKJ
            % shape of 2.
            %
            % What this test cannot see: any deterministic error below its
            % Monte Carlo bound (0.018 in distribution-function units at
            % p = 0.5). It is a check of the distribution in the coordinates
            % (s1, s2, rho), independent of how the uniforms are consumed. The
            % small errors are the business of the next test.
            ref = localReference(testCase);
            cases = localCases(ref);
            U = localReadBin(testCase, 'uniforms.bin', 20000, 3);
            N = size(U, 1);
            ids = fieldnames(ref.details);
            testCase.assertNumElements(ids, 6);
            for k = 1:numel(ids)
                c = cases{cellfun(@(z) strcmp(z.id, ids{k}), cases)};
                priors = localPriorArray(ref.prior_sets.(c.prior_set));
                R = psyrat_gamma_difftrt_occ_marginal(repmat([c.S11 c.S22 c.S12], N, 1), ...
                    c.nocc, priors, U);
                th = R.theta;
                testCase.verifyEqual(size(th), [N 3 numel(priors)]);
                testCase.verifyTrue(all(R.quad.reason == 0));
                testCase.verifyTrue(all(isfinite(th(:))), 'Every redraw must be finite.');
                testCase.verifyTrue(all(all(th(:, 1:2, :) > 0, 'all')), 'SDs must be positive.');
                testCase.verifyTrue(all(abs(th(:, 3, :)) < 1, 'all'), 'Correlations must lie inside (-1,1).');

                det = ref.details.(ids{k}).priors;
                worst = 0; where = '';
                ncompared = 0;
                for j = 1:numel(priors)
                    d = det(j);
                    s1 = th(:, 1, j); s2 = th(:, 2, j); rho = th(:, 3, j);
                    % {empirical probability, reference probability, name}
                    items = {};
                    for q = 1:numel(d.s1_points)
                        items(end+1, :) = {mean(s1 <= d.s1_points(q)), d.s1_cdf(q), 'P(s1 <= x)'}; %#ok<AGROW>
                    end
                    for q = 1:numel(d.s2_points)
                        items(end+1, :) = {mean(s2 <= d.s2_points(q)), d.s2_cdf(q), 'P(s2 <= x)'}; %#ok<AGROW>
                    end
                    for q = 1:numel(d.rho_points)
                        items(end+1, :) = {mean(rho <= d.rho_points(q)), d.rho_cdf(q), 'P(rho <= x)'}; %#ok<AGROW>
                    end
                    items(end+1, :) = {mean(s1 <= d.cross_a & s2 <= d.cross_b), ...
                        d.p_s1_le_a_and_s2_le_b, 'P(s1 <= a, s2 <= b)'}; %#ok<AGROW>
                    items(end+1, :) = {mean(s2 <= d.cross_b & rho <= d.cross_c), ...
                        d.p_s2_le_b_and_rho_le_c, 'P(s2 <= b, rho <= c)'}; %#ok<AGROW>
                    for q = 1:size(items, 1)
                        p = items{q, 2};
                        % binomial standard error of an empirical probability
                        bound = testCase.ZBound*sqrt(p*(1 - p)/N) + testCase.BiasAllowance;
                        ratio = abs(items{q, 1} - p)/bound;
                        if ratio > worst
                            worst = ratio;
                            where = sprintf('prior %d, %s, reference %.4f, found %.4f', ...
                                j, items{q, 3}, p, items{q, 1});
                        end
                    end
                    % E[s1*s2*rho]: standard error of a mean of N draws; the
                    % bias allowance is scaled by the size of the quantity
                    h = s1.*s2.*rho;
                    bound = testCase.ZBound*std(h)/sqrt(N) + testCase.BiasAllowance*mean(abs(h));
                    ratio = abs(mean(h) - d.mean_s1_s2_rho)/bound;
                    if ratio > worst
                        worst = ratio;
                        where = sprintf('prior %d, E[s1*s2*rho], reference %.6g, found %.6g', ...
                            j, d.mean_s1_s2_rho, mean(h));
                    end
                    ncompared = ncompared + size(items, 1) + 1;
                end
                testCase.verifyGreaterThanOrEqual(ncompared, 7*15);
                testCase.verifyLessThanOrEqual(worst, 1, sprintf( ...
                    'case %s: largest deviation is %.2f times its bound (%s).', ids{k}, worst, where));
            end
        end

        function testRedrawMatchesExactQuantilesAtFixedUniforms(testCase)
            % Deterministic, no Monte Carlo term. The redraw is a sequential
            % inverse-CDF transform in documented coordinates: u(:,1) is the
            % distribution function of delta = log(t1/t2), u(:,2) that of
            % sigma = (log t1 + log t2)/2 given delta, u(:,3) that of
            % atanh(rho) given both, t_k = sqrt(S_kk)/s_k. For fixed S, prior
            % and uniforms the result is therefore one definite point, and
            % reference.json holds it ("quantile_map"), computed in R by nested
            % adaptive quadrature and root finding with no code or grid in
            % common with the function (conditional_reference.R; the residual
            % of its own equations is below 1e-13).
            %
            % Inputs: 12 uniform triples (the first eight stored rows and four
            % placed at the 1st and 99th percentiles of the first two
            % coordinates) for six S: typical, two nearly singular
            % (1 - r^2 = 2e-4 and 2e-8), S_kk = 1 (conflict for half-normal
            % 0.05, heavy tail for half-t 0.50), three occasions, and LKJ shape
            % 2; all seven priors, three for LKJ shape 2.
            ref = localReference(testCase);
            cases = localCases(ref);
            maps = ref.quantile_map;
            if isstruct(maps), maps = num2cell(maps); end
            testCase.assertNumElements(maps, 6);
            ntriples = 0;
            for k = 1:numel(maps)
                q = maps{k};
                c = cases{cellfun(@(z) strcmp(z.id, q.case_id), cases)};
                pset = ref.prior_sets.(q.prior_set);
                U = q.uniforms;
                testCase.assertEqual(size(U, 2), 3);
                S = repmat([c.S11 c.S22 c.S12], size(U, 1), 1);
                pr = q.priors;
                if isstruct(pr), pr = num2cell(pr); end
                for j = 1:numel(pr)
                    p = pr{j};
                    prior = struct('family', p.family, 'scale', p.scale, ...
                        'tail_scale', pset.tail_scale, 'lkj', pset.lkj);
                    R = psyrat_gamma_difftrt_occ_marginal(S, c.nocc, prior, U);
                    th = R.theta(:, :, 1);
                    label = sprintf('case %s, %s %.2f', q.case_id, p.family, p.scale);
                    testCase.verifyTrue(all(R.quad.reason == 0), label);
                    % atanh(rho) is formed from rho; that is accurate here
                    % because |atanh(rho)| stays below 6 in these references
                    testCase.assertLessThan(max(abs(p.atanh_rho)), 8, label);
                    testCase.verifyEqual(log(th(:, 1)), p.log_s1(:), ...
                        'AbsTol', testCase.TolQuantile, [label ', log s1']);
                    testCase.verifyEqual(log(th(:, 2)), p.log_s2(:), ...
                        'AbsTol', testCase.TolQuantile, [label ', log s2']);
                    testCase.verifyEqual(atanh(th(:, 3)), p.atanh_rho(:), ...
                        'AbsTol', testCase.TolQuantile, [label ', atanh rho']);
                    ntriples = ntriples + size(U, 1);
                end
            end
            testCase.verifyEqual(ntriples, 456);
        end

        function testJointRedrawIsCalibratedOnPriorPredictiveDraws(testCase)
            % Calibration of the JOINT redraw across the range of S a prior
            % generates. Each fixture holds draws of (theta, O) from
            % p(theta) N(O | 0, Sigma(theta)). With theta' redrawn from
            % p(theta | S) at uniforms independent of everything, the pairs
            % (theta, S) and (theta', S) have the same distribution, so within
            % any set of draws selected by S alone, swapping theta and theta'
            % draw by draw changes nothing. Every statistic below is a count of
            % draws on which a function of theta' is smaller than the same
            % function of theta; under exchangeability it is Binomial(n, 1/2)
            % exactly, whatever the function, provided the function treats the
            % two members of a pair alike (the medians used for centering are
            % those of the pooled values, which it does).
            %
            % Coordinates: x1 = log s1, x2 = log s2, z = atanh(rho). Nine
            % counts per bin: location of each coordinate (c' < c), spread of
            % each (|c' - med| < |c - med|), and dependence of each pair
            % ((a' - med_a)(b' - med_b) < (a - med_a)(b - med_b)).
            % Bins, all functions of S only: all draws; quarters of
            % log(S11*S22); and three bins of 1 - r^2, for two occasions
            % [1e-5, 1e-3), [1e-3, 0.1), [0.1, 1], for three occasions
            % [0, 0.1), [0.1, 0.5), [0.5, 1] (with three occasions a nearly
            % singular S is too rare to fill a bin). Two occasions also have
            % about 16 draws below 1e-5; too few for a test, they are counted
            % in the other bins only. Six sets: two and three occasions, three
            % priors each, 8,000 draws each: 6 x 8 x 9 = 432 tests.
            %
            % What it can see: a redraw whose conditional location, spread or
            % dependence is off in some region of S by more than about
            % 2.4/sqrt(n) in the probability of a sign: 0.05 in a quarter of
            % the draws, 0.14 in the lowest bin of 1 - r^2 (about 290 draws in
            % the Python port; the reviewer, reckoning with 150 draws, put it
            % at 0.19). In that lowest bin this is power against GROSS
            % errors only: by the reviewer's estimate a location or spread
            % error of about 0.7 conditional standard deviations. Fine
            % accuracy of the redraw for 1 - r^2 below 1e-3 does not rest on
            % this test. It rests on the fixed-uniform quantile test (S with
            % 1 - r^2 = 2e-4 and 2e-8, tolerance 1e-3, no Monte Carlo term)
            % and on the Monte Carlo detail case at 2e-4 (bound about 0.02).
            % What it cannot see at all: small deterministic errors (previous
            % test) and anything about weights.
            sets = {'synthetic_nocc2',                  2, 'halfnormal', 0.15; ...
                    'calibration_nocc2_halft3_050',     2, 'halft3',     0.50; ...
                    'calibration_nocc2_halfnormal_005', 2, 'halfnormal', 0.05; ...
                    'synthetic_nocc3',                  3, 'halft3',     0.35; ...
                    'calibration_nocc3_halfnormal_015', 3, 'halfnormal', 0.15; ...
                    'calibration_nocc3_halfnormal_005', 3, 'halfnormal', 0.05};
            U = localReadBin(testCase, 'uniforms.bin', 20000, 3);
            U = U(1:8000, :);
            ntests = 0; worst = 0; where = '';
            pairs = [1 2; 1 3; 2 3];
            for k = 1:size(sets, 1)
                nocc = sets{k, 2};
                x = localReadBin(testCase, [sets{k, 1} '.bin'], 8000, 3 + 2*nocc);
                O1 = x(:, 3 + (1:nocc)); O2 = x(:, 3 + nocc + (1:nocc));
                S = [sum(O1.^2, 2), sum(O2.^2, 2), sum(O1.*O2, 2)];
                prior = struct('family', sets{k, 3}, 'scale', sets{k, 4}, 'tail_scale', 1, 'lkj', 1);
                R = psyrat_gamma_difftrt_occ_marginal(S, nocc, prior, U);
                good = R.quad.reason == 0;
                testCase.verifyGreaterThanOrEqual(nnz(good), 7990, sets{k, 1});
                a = localCoordinates(x(good, 1:3));           % generating theta
                b = localCoordinates(R.theta(good, :, 1));    % redrawn theta
                S = S(good, :);
                logsize = log(S(:, 1).*S(:, 2));
                omr2 = (S(:, 1).*S(:, 2) - S(:, 3).^2)./(S(:, 1).*S(:, 2));
                sorted = sort(logsize);
                q = sorted(ceil([0.25 0.5 0.75]*numel(sorted)));
                bins = {true(size(logsize)), logsize < q(1), logsize >= q(1) & logsize < q(2), ...
                    logsize >= q(2) & logsize < q(3), logsize >= q(3)};
                if nocc == 2
                    edges = [1e-5 1e-3 0.1 Inf];
                else
                    edges = [-Inf 0.1 0.5 Inf];
                end
                for e = 1:3
                    bins{end+1} = omr2 >= edges(e) & omr2 < edges(e+1); %#ok<AGROW>
                end
                for bidx = 1:numel(bins)
                    m = bins{bidx};
                    n = nnz(m);
                    testCase.verifyGreaterThanOrEqual(n, 100, sprintf( ...
                        '%s, bin %d has too few draws for a test.', sets{k, 1}, bidx));
                    xa = a(m, :); xb = b(m, :);
                    med = median([xa; xb], 1);
                    da = xa - med; db = xb - med;
                    counts = [sum(xb < xa, 1), sum(abs(db) < abs(da), 1), ...
                        sum(db(:, pairs(:, 1)).*db(:, pairs(:, 2)) < da(:, pairs(:, 1)).*da(:, pairs(:, 2)), 1)];
                    z = (counts - n/2)/sqrt(n/4);
                    ntests = ntests + numel(z);
                    [zmax, idx] = max(abs(z));
                    if zmax > worst
                        worst = zmax;
                        where = sprintf('%s, bin %d (n = %d), statistic %d', sets{k, 1}, bidx, n, idx);
                    end
                end
            end
            testCase.verifyEqual(ntests, 432);
            testCase.verifyLessThanOrEqual(worst, testCase.ZCalibration, sprintf( ...
                'Largest standardized sign count %.2f at %s.', worst, where));
        end

        function testThreeOccasionMarginalMatchesElementaryClosedForm(testCase)
            % With three occasions and LKJ shape 1 the exponent of cosh(z) is
            % m = 1 and the correlation integral is elementary,
            %   J = cosh(z0) K_{1/2}(c) = cosh(z0) sqrt(pi/(2c)) exp(-c),
            %   cosh(z0)^2 = (1 + A/(4c))/2,
            % with A = t1^2 + t2^2 and c = sqrt(A^2 - 4 r^2 t1^2 t2^2)/4. Then
            % m(S) is a double integral of elementary functions over
            % (log s1, log s2), which MATLAB's own adaptive integral2 can do:
            % a check of the whole marginal inside MATLAB that shares nothing
            % with the function's grid. (The formula, written exactly as
            % below, reproduces the three reference values to 1e-15 with a
            % Gauss-Legendre rule in Python.) The integration box ends where
            % the likelihood is below exp(-49) and the quartic factor below
            % exp(-81), as in the reference scripts.
            ref = localReference(testCase);
            cases = localCases(ref);
            c = cases{cellfun(@(z) strcmp(z.id, 'n3_typical'), cases)};
            pset = ref.prior_sets.(c.prior_set);
            testCase.assertEqual([c.nocc pset.lkj], [3 1]);
            priors = localPriorArray(pset);
            R = psyrat_gamma_difftrt_occ_marginal([c.S11 c.S22 c.S12], 3, priors);
            a1 = sqrt(c.S11); a2 = sqrt(c.S22); r = c.S12/(a1*a2);
            tail = pset.tail_scale;
            for j = [1 2 7]
                sc = priors(j).scale;
                if strcmp(priors(j).family, 'halfnormal')
                    lc = @(s) -0.5*(s/sc).^2;
                    up = min(3*tail, 12*sc); upz = min(4*tail, 40*sc);
                else
                    lc = @(s) -2*log1p((s/sc).^2/3);
                    up = 3*tail; upz = 4*tail;
                end
                L = @(x1, x2) localLogIntegrandThreeOccasions(x1, x2, a1, a2, r, lc, tail);
                lo1 = log(a1/14); lo2 = log(a2/14); hi = log(up);
                [g1, g2] = ndgrid(linspace(lo1, hi, 201), linspace(lo2, hi, 201));
                top = max(L(g1, g2), [], 'all');      % scale, so that tolerances are relative
                I = integral2(@(x1, x2) exp(L(x1, x2) - top), lo1, hi, lo2, hi, ...
                    'Method', 'iterated', 'RelTol', 1e-10, 'AbsTol', 1e-14);
                Z = integral(@(s) exp(lc(s) - (s/tail).^4), 0, upz, 'RelTol', 1e-12, 'AbsTol', 1e-15);
                closed = top + log(I) - 2*log(Z) - log(2);    % log(2) = log B(1/2, 1)
                label = sprintf('%s %.2f', priors(j).family, sc);
                testCase.verifyEqual(closed, c.logm(j), 'AbsTol', testCase.TolLogm, ...
                    [label ': integral2 against the reference']);
                testCase.verifyEqual(R.logm(j), closed, 'AbsTol', testCase.TolLogm, ...
                    [label ': function against integral2']);
            end
        end

        function testAlternativeEqualToFittedPriorIsTheIdentity(testCase)
            % A fit stored under half-t(3) with scale 0.35 meets the ruled
            % alternative with the same core. That row must reproduce the
            % fitted row: log weights exactly zero and the same redraws, bit
            % for bit, because the same operations run on the same numbers.
            % (That the fitted prior's own redraws have the right distribution
            % is what the redraw test shows for element 1 of every set.)
            gp = psyrat_default_priors().gamma;
            gp.dynamic_trt_occ_sd_family = 'halft3';
            gp.dynamic_trt_occ_sd_scale = 0.35;
            priors = psyrat_gamma_difftrt_occ_prior_set(gp);
            same = 3;                               % half-t(3, 0.35) among the alternatives
            testCase.assertEqual({priors(same).family, priors(same).scale}, ...
                {priors(1).family, priors(1).scale});

            [S, ~] = localSynthetic(testCase, 3);
            S = S(1:300, :);
            U = localReadBin(testCase, 'uniforms.bin', 20000, 3);
            U = U(1:300, :);
            R = psyrat_gamma_difftrt_occ_marginal(S, 3, priors, U);
            testCase.assertTrue(all(R.quad.reason == 0));
            testCase.verifyEqual(R.logw(:, same - 1), zeros(300, 1), ...
                'The identical alternative must have log weights of exactly zero.');
            testCase.verifyEqual(R.quad.dlogw(:, same - 1), zeros(300, 1));
            testCase.verifyTrue(isequal(R.theta(:, :, same), R.theta(:, :, 1)), ...
                'The identical alternative must reproduce the fitted redraws exactly.');
            testCase.verifyTrue(all(R.quad.ok_weight(:, same - 1) == R.quad.ok(:, 1)));
            % and the other alternatives are not the identity
            testCase.verifyGreaterThan(min(max(abs(R.logw(:, [1 3 4 5 6])), [], 1)), 0.01);
        end

        function testImportanceWeightingRecoversAlternativePriorTwoOccasions(testCase)
            % Self-consistency on a case with a known answer. The fixture holds
            % draws of (theta, O) from p(theta) N(O | 0, Sigma(theta)) with no
            % likelihood, so the "posterior" is the fitted prior and the
            % expectation of any function of theta under an alternative prior
            % is a one-dimensional integral (reference.json, prior_moments).
            %
            % Fitted: the shipped default, half-normal(0, 0.15). Scored
            % alternatives: half-normal 0.10 and 0.05. The other four are not
            % scored HERE. Their cores are heavier than the fitted one. For the
            % three half-t cores the weights have a Pareto-like upper tail of
            % index near 1 (header of the function, "What the caller must
            % screen"): their variance is finite, because the quartic factor
            % ends that tail, but at values of S that 8,000 draws do not
            % reach. For the two wide ones a sample mean of weights or of
            % weighted quantities is then biased low at this size (the Python
            % port: the weights for half-t(3, 0.50) average 0.87 where 1 is
            % expected, with a Kish effective sample size of 9%); for scale
            % 0.10 the effect was small (mean weight 0.996, one heavy-tailed
            % quantity 3.3 standard errors low). For half-normal 0.25 the tail
            % index is about 2.5: finite variance, but standard errors that
            % converge slowly, and it is left out for that reason, not because
            % the port showed a failure. These are properties of the weights
            % when nothing pins the occasion effects, and the reason the
            % caller must screen the overlap; not defects this test could
            % score.
            localImportanceCheck(testCase, 2, [], [6 7], [6 7]);
        end

        function testImportanceWeightingRecoversAlternativePriorThreeOccasions(testCase)
            % The same with three occasions and a STORED CUSTOM fitted prior,
            % half-t(3, 0.35). All six alternatives have bounded prior ratios
            % to it; those with an effective sample size above 15% are scored
            % (half-t 0.50, 0.35, 0.10 and half-normal 0.25, 0.10). For the
            % identical alternative (element 3) the stored theta are valid
            % draws too, so the no-redraw procedure is expected to fail only
            % where the alternative differs materially (elements 4, 5, 6).
            fitted = struct('family', 'halft3', 'scale', 0.35);
            localImportanceCheck(testCase, 3, fitted, [2 3 4 5 6], [4 5 6]);
        end

        function testStoredCustomFittedPriorIsHonored(testCase)
            % Weights are ratios to the STORED fitted prior. With a stored
            % half-t(3, 0.35) every log weight must equal the reference
            % log m(alternative) - log m(half-t 0.35), which differs from the
            % weight under the shipped default by the constant
            % log m(half-normal 0.15) - log m(half-t 0.35).
            ref = localReference(testCase);
            cases = localCases(ref);
            gp = psyrat_default_priors().gamma;
            pdef = psyrat_gamma_difftrt_occ_prior_set(gp);
            gp.dynamic_trt_occ_sd_family = 'halft3';
            gp.dynamic_trt_occ_sd_scale = 0.35;
            pcus = psyrat_gamma_difftrt_occ_prior_set(gp);
            testCase.assertEqual(pcus(1).family, 'halft3');
            testCase.assertEqual(pcus(1).scale, 0.35);
            for id = {'n2_typical', 'n2_large_r0', 'n3_typical', 'n2_near_singular_4'}
                c = cases{cellfun(@(z) strcmp(z.id, id{1}), cases)};
                testCase.assertEqual(c.prior_set, 'default');
                lm = c.logm(:)';                    % order: fitted default, then the six alternatives
                S = [c.S11 c.S22 c.S12];
                Rd = psyrat_gamma_difftrt_occ_marginal(S, c.nocc, pdef);
                Rc = psyrat_gamma_difftrt_occ_marginal(S, c.nocc, pcus);
                testCase.verifyEqual(Rd.logw, lm(2:7) - lm(1), 'AbsTol', 2*testCase.TolLogm, id{1});
                testCase.verifyEqual(Rc.logw, lm(2:7) - lm(3), 'AbsTol', 2*testCase.TolLogm, id{1});
                shift = lm(1) - lm(3);
                testCase.verifyGreaterThan(abs(shift), 0.05, ...
                    'The case must be one where the fitted prior matters.');
                testCase.verifyEqual(Rc.logw - Rd.logw, repmat(shift, 1, 6), ...
                    'AbsTol', 4*testCase.TolLogm, id{1});
            end
        end

        function testSelfCheckFlagsTripOnABrokenGrid(testCase)
            % The flags are returned, never raised. Each block breaks the grid
            % in one named way and states what the Python port returned.
            ref = localReference(testCase);
            cases = localCases(ref);
            c = cases{cellfun(@(z) strcmp(z.id, 'n2_typical'), cases)};
            S = [c.S11 c.S22 c.S12];
            priors = localPriorArray(ref.prior_sets.default);
            f = @psyrat_gamma_difftrt_occ_marginal;

            % Control: the defaults are clean on this input.
            R = f(S, 2, priors);
            testCase.assertTrue(all(R.quad.ok) && all(R.quad.ok_weight));

            % (1) Boundary error in the correlation grid: cut exp(-c*cosh u)
            % at exp(-0.5) of its peak in place of exp(-30). The last u node
            % then carries about 2% of every cell (port: shell 0.022).
            R = f(S, 2, priors, [], struct('L_u', 0.5));
            testCase.verifyTrue(all(isfinite(R.logm)), 'A flag must not blank the value.');
            testCase.verifyGreaterThan(min(R.quad.shell), 1e-3);
            testCase.verifyFalse(any(R.quad.ok));
            testCase.verifyFalse(any(R.quad.ok_weight));

            % (2) Boundary error in the SDs: end the grid where the quartic
            % factor is exp(-0.5), that is at 0.84 tail scales. The half-t
            % cores have mass beyond it (port: shell 5e-3 for half-t 0.50);
            % half-normal 0.05 is far inside and stays clean. The flags are
            % per prior, and a weight is clean only if both of its priors are.
            R = f(S, 2, priors, [], struct('L_prior', 0.5));
            testCase.verifyGreaterThan(R.quad.shell(2), 1e-4);
            testCase.verifyFalse(R.quad.ok(2));
            testCase.verifyTrue(R.quad.ok(1) && R.quad.ok(7));
            testCase.verifyFalse(R.quad.ok_weight(1));          % half-t 0.50 against fitted
            testCase.verifyTrue(R.quad.ok_weight(6));           % half-normal 0.05 against fitted

            % (3) Resolution: 9 x 9 x 5 nodes, so the half-resolution grid has
            % 5 x 5 x 3. Limits unchanged, so the shell stays clean and the
            % resolution flag alone trips (port: changes of 0.14 to 1.2).
            R = f(S, 2, priors, [], struct('n_delta', 9, 'n_sigma', 9, 'n_u', 5));
            testCase.verifyLessThanOrEqual(max(R.quad.shell), 1e-6);
            testCase.verifyGreaterThan(min(abs(R.quad.dlogm)), 1e-2);
            testCase.verifyFalse(any(R.quad.ok));

            % (4) An input that breaks the default grid without any option:
            % S so small that the grid must span about 70 log units in each
            % SD (port: half-resolution change 0.016, true error 3e-5).
            R = f([1e-30 1e-30 0], 2, priors);
            testCase.verifyEqual(R.quad.reason, 0);
            testCase.verifyTrue(all(isfinite(R.logm)));
            testCase.verifyGreaterThan(min(abs(R.quad.dlogm)), 1e-3);
            testCase.verifyFalse(any(R.quad.ok));

            % (5) And one in the other direction: S_kk = 400, far above the
            % tail scale, where the quartic factor fights the likelihood
            % beyond what the conflict allowance covers (port: every prior
            % flagged, shell 2e-3 for the half-t cores).
            R = f([400 400 0], 2, priors);
            testCase.verifyEqual(R.quad.reason, 0);
            testCase.verifyFalse(any(R.quad.ok));
            testCase.verifyGreaterThan(max(R.quad.shell), 1e-6);
        end

        function testDegenerateInputsReturnNaNWithAReason(testCase)
            ref = localReference(testCase);
            priors = localPriorArray(ref.prior_sets.default);
            good = [0.02 0.05 0.3*sqrt(0.02*0.05)];
            S = [NaN  1 0;               % 1 nonfinite
                 Inf  1 0;               % 1
                 0    1 0;               % 2 zero diagonal
                 -1   1 0;               % 2 negative diagonal
                 1    1 1.5;             % 3 not positive semidefinite
                 1    1 1;               % 4 singular (1 - r^2 = 0)
                 1    1 1 - 2e-15;       % 4 below the floor of 1e-14
                 1e8  1e8 0;             % 6 beyond the grid
                 good;                   % 0
                 good;                   % 8 (uniform equal to 0)
                 good;                   % 8 (uniform equal to 1)
                 good;                   % 8 (uniform NaN)
                 good];                  % 0
            u = repmat(0.5, size(S, 1), 3);
            u(10, 1) = 0; u(11, 3) = 1; u(12, 2) = NaN;
            expected = [1 1 2 2 3 4 4 6 0 8 8 8 0]';

            R = psyrat_gamma_difftrt_occ_marginal(S, 2, priors, u);   % must not error
            testCase.verifyEqual(R.quad.reason, expected);
            testCase.verifyEqual(numel(R.quad.reason_legend), 10);
            unusable = expected >= 1 & expected <= 7;
            testCase.verifyTrue(all(isnan(R.logm(unusable, :)), 'all'));
            testCase.verifyTrue(all(isnan(R.logw(unusable, :)), 'all'));
            testCase.verifyFalse(any(R.quad.ok(unusable, :), 'all'));
            testCase.verifyTrue(all(isnan(R.theta(expected ~= 0, :, :)), 'all'));
            % bad uniforms cost the redraw, not the marginal
            testCase.verifyTrue(all(isfinite(R.logm(expected == 8, :)), 'all'));
            % the good draws are what they would be on their own
            alone = psyrat_gamma_difftrt_occ_marginal(good, 2, priors, [0.5 0.5 0.5]);
            for row = [9 13]
                testCase.verifyEqual(R.logm(row, :), alone.logm, 'AbsTol', 1e-12);
                testCase.verifyEqual(squeeze(R.theta(row, :, :)), squeeze(alone.theta), 'AbsTol', 1e-10);
            end
            testCase.verifyEqual(R.logm(10, :), alone.logm, 'AbsTol', 1e-12);

            % A supplied fourth column must be 1 - r^2 of the first three.
            omr2 = 1 - good(3)^2/(good(1)*good(2));
            S4 = [good omr2;                 % 0 correct
                  good 1 - omr2;             % 9 r^2 passed by mistake
                  good omr2*(1 + 1e-4);      % 9 off by more than 1e-6 relative
                  good omr2*(1 + 1e-9);      % 0 within rounding of a correct value
                  NaN 1 0 1];                % 1 keeps its own reason
            R4 = psyrat_gamma_difftrt_occ_marginal(S4, 2, priors, repmat(0.5, 5, 3));
            testCase.verifyEqual(R4.quad.reason, [0 9 9 0 1]');
            testCase.verifyTrue(all(isnan(R4.logm([2 3 5], :)), 'all'));
            testCase.verifyTrue(all(isnan(R4.theta([2 3 5], :, :)), 'all'));
            testCase.verifyEqual(R4.logm(1, :), alone.logm, 'AbsTol', 1e-9);
            testCase.verifyEqual(R4.logm(4, :), alone.logm, 'AbsTol', 1e-7);
            % A centered statistic of two occasions has rank one: it cannot
            % pass, it comes back as singular (the header says why a centered
            % statistic is not supported at all).
            O = [0.11 -0.07; 0.02 0.09];
            Oc = O - mean(O, 1);
            Rc = psyrat_gamma_difftrt_occ_marginal( ...
                [sum(Oc(:, 1).^2), sum(Oc(:, 2).^2), sum(Oc(:, 1).*Oc(:, 2))], 2, priors);
            testCase.verifyEqual(Rc.quad.reason, 4);

            % Fewer than two occasions: every draw is refused, none errors.
            R1 = psyrat_gamma_difftrt_occ_marginal(S, 1, priors, u);
            testCase.verifyEqual(R1.quad.reason, [1 1 2 2 3 4 4 5 5 5 5 5 5]');
            testCase.verifyTrue(all(isnan(R1.logm), 'all'));
            testCase.verifyTrue(all(isnan(R1.theta), 'all'));

            % An empty batch is not an error either.
            R0 = psyrat_gamma_difftrt_occ_marginal(zeros(0, 3), 2, priors, zeros(0, 3));
            testCase.verifyEqual(size(R0.logm), [0 7]);
            testCase.verifyEqual(size(R0.theta), [0 3 7]);
        end

        function testResultsDoNotDependOnChunkSizeOrDrawOrder(testCase)
            % Chunking only groups draws for vectorization. Tolerances are not
            % zero for two reasons: the Newton iteration for the delta nodes
            % stops on the largest step in the chunk, so a draw can get one
            % more step in one grouping than in another, and MATLAB may sum a
            % row of a wide array in a different order than a row of a narrow
            % one. 1e-12 on a log marginal and 1e-10 on a redraw are far below
            % anything that matters and far above rounding.
            [S, ~] = localSynthetic(testCase, 2);
            M = 150;
            S = S(1:M, :);
            S(10, 1) = NaN;                         % an unusable draw in the middle
            U = localReadBin(testCase, 'uniforms.bin', 20000, 3);
            U = U(1:M, :);
            priors = psyrat_gamma_difftrt_occ_prior_set(psyrat_default_priors().gamma);
            f = @psyrat_gamma_difftrt_occ_marginal;

            base = f(S, 2, priors, U);
            testCase.assertEqual(base.quad.reason, double((1:M)' == 10));
            for chunk = [1 7 150]
                R = f(S, 2, priors, U, struct('chunk', chunk));
                label = sprintf('chunk = %d', chunk);
                testCase.verifyEqual(R.quad.reason, base.quad.reason, label);
                testCase.verifyEqual(R.logm, base.logm, 'AbsTol', 1e-12, label);
                testCase.verifyEqual(R.theta, base.theta, 'AbsTol', 1e-10, label);
                testCase.verifyEqual(R.quad.ok, base.quad.ok, label);
            end
            % A fixed permutation of the draws permutes the results.
            perm = mod((0:M-1)*37, M) + 1;          % 37 and 150 are coprime
            testCase.assertEqual(sort(perm), 1:M);
            R = f(S(perm, :), 2, priors, U(perm, :), struct('chunk', 32));
            testCase.verifyEqual(R.quad.reason, base.quad.reason(perm));
            testCase.verifyEqual(R.logm, base.logm(perm, :), 'AbsTol', 1e-12);
            testCase.verifyEqual(R.theta, base.theta(perm, :, :), 'AbsTol', 1e-10);
        end

        function testPriorSetReadsTheStoredPrior(testCase)
            gp = psyrat_default_priors().gamma;
            p = psyrat_gamma_difftrt_occ_prior_set(gp);
            testCase.verifyEqual(size(p), [1 7]);
            testCase.verifyEqual({p.family}, {'halfnormal', 'halft3', 'halft3', 'halft3', ...
                'halfnormal', 'halfnormal', 'halfnormal'});
            testCase.verifyEqual([p.scale], [0.15 0.50 0.35 0.10 0.25 0.10 0.05]);
            testCase.verifyEqual([p.tail_scale], repmat(gp.dynamic_trt_tail_scale, 1, 7));
            testCase.verifyEqual([p.lkj], repmat(gp.lkj, 1, 7));
            testCase.verifyEqual({p.role}, [{'fitted'}, repmat({'alternative'}, 1, 6)]);
            testCase.verifyEqual(p(1).label, 'half-normal(0, 0.15)');
            testCase.verifyEqual(p(2).label, 'half-Student-t(3, 0, 0.5)');

            % A stored prior that differs from the defaults in all four fields.
            gp.dynamic_trt_occ_sd_family = "HalfT3";
            gp.dynamic_trt_occ_sd_scale = 0.2;
            gp.dynamic_trt_tail_scale = 0.75;
            gp.lkj = 2;
            p = psyrat_gamma_difftrt_occ_prior_set(gp);
            testCase.verifyEqual({p(1).family, p(1).scale}, {'halft3', 0.2});
            testCase.verifyEqual([p.tail_scale], repmat(0.75, 1, 7));
            testCase.verifyEqual([p.lkj], repmat(2, 1, 7));
            testCase.verifyEqual([p(2:7).scale], [0.50 0.35 0.10 0.25 0.10 0.05], ...
                'The alternatives are a ruling and do not move with the fitted prior.');
            % ... and the main function accepts the list as built.
            R = psyrat_gamma_difftrt_occ_marginal([0.02 0.05 0.01], 2, p);
            testCase.verifyTrue(all(isfinite(R.logm)));

            % Refusals: unknown family, bad numbers, missing fields.
            base = psyrat_default_priors().gamma;
            bad = base; bad.dynamic_trt_occ_sd_family = 'cauchy';
            testCase.verifyError(@() psyrat_gamma_difftrt_occ_prior_set(bad), 'varargin:gammaDiffTrtPrior');
            for field = {'dynamic_trt_tail_scale', 'lkj', 'dynamic_trt_occ_sd_scale'}
                for value = {0, -1, Inf, NaN, [1 2], 'x'}
                    bad = base; bad.(field{1}) = value{1};
                    testCase.verifyError(@() psyrat_gamma_difftrt_occ_prior_set(bad), ...
                        'varargin:gammaDiffTrtPrior');
                end
                testCase.verifyError(@() psyrat_gamma_difftrt_occ_prior_set(rmfield(base, field{1})), ...
                    'varargin:gammaDiffTrtPrior');
            end
        end

        function testPriorSetHoldsTheFittedPriorAsStanReceivedIt(testCase)
            % Sol u08b-4. The builder writes the core scale
            % (psyrat_gamma_difftrt_occ_prior) and the LKJ shape with '%g',
            % six significant digits, and the tail scale with '%.17g'. A fit
            % stored with half-normal 0.10000004 was sampled at 0.1, so its
            % fitted prior must equal the half-normal 0.10 alternative
            % exactly (the sensitivity record then marks that row identical
            % to the fitted prior and gives it unit weights), and every
            % weight must be a ratio to the density sampled. Before the fix
            % the prior set kept 0.10000004 and 1.0000004.
            gp = psyrat_default_priors().gamma;
            gp.dynamic_trt_occ_sd_family = 'halfnormal';
            gp.dynamic_trt_occ_sd_scale = 0.10000004;
            gp.lkj = 1.0000004;
            gp.dynamic_trt_tail_scale = 1.00000004;
            p = psyrat_gamma_difftrt_occ_prior_set(gp);
            % the emitted text, read back
            testCase.assertEqual(sprintf('%g', gp.dynamic_trt_occ_sd_scale), '0.1', 'Precondition.');
            testCase.verifyEqual(p(1).scale, 0.1);
            testCase.verifyEqual(p(6).family, p(1).family);
            testCase.verifyEqual(p(1).scale, p(6).scale, ...
                'The fitted prior Stan sampled is the half-normal 0.10 alternative.');
            testCase.verifyEqual([p.lkj], ones(1, 7), 'The LKJ shape as emitted, in all seven elements.');
            % the tail scale is written with '%.17g' and must stay exact
            testCase.assertEqual(str2double(sprintf('%.17g', 1.00000004)), 1.00000004, 'Precondition.');
            testCase.verifyEqual([p.tail_scale], repmat(1.00000004, 1, 7));
            % The shipped values and the stored values the tests use
            % round-trip unchanged, so no existing result or fixture changes.
            for v = [0.15 0.35 0.50 0.2 0.25 0.10 0.05 1 2 3 0.75 1.5]
                testCase.verifyEqual(str2double(sprintf('%g', v)), v, sprintf('%g does not round-trip.', v));
            end
            g0 = psyrat_default_priors().gamma;
            d = psyrat_gamma_difftrt_occ_prior_set(g0);
            testCase.verifyEqual(d(1).scale, g0.dynamic_trt_occ_sd_scale);
            testCase.verifyEqual([d.lkj], repmat(g0.lkj, 1, 7));
        end

        function testMalformedCallsRaise(testCase)
            % Programming errors are errors; only degenerate DRAWS are not.
            ref = localReference(testCase);
            priors = localPriorArray(ref.prior_sets.default);
            f = @psyrat_gamma_difftrt_occ_marginal;
            S = [0.02 0.05 0.01];
            testCase.verifyError(@() f([S 1 1], 2, priors), 'psyrat:gammaDiffTrtOccMarginal:input');
            testCase.verifyError(@() f(S, 2.5, priors), 'psyrat:gammaDiffTrtOccMarginal:input');
            testCase.verifyError(@() f(S, NaN, priors), 'psyrat:gammaDiffTrtOccMarginal:input');
            testCase.verifyError(@() f(S, 2, priors, [0.5 0.5]), 'psyrat:gammaDiffTrtOccMarginal:input');
            testCase.verifyError(@() f('no_such_call'), 'psyrat:gammaDiffTrtOccMarginal:input');
            bad = priors; bad(4).family = 'cauchy';
            testCase.verifyError(@() f(S, 2, bad), 'psyrat:gammaDiffTrtOccMarginal:prior');
            bad = priors; bad(2).scale = 0;
            testCase.verifyError(@() f(S, 2, bad), 'psyrat:gammaDiffTrtOccMarginal:prior');
            testCase.verifyError(@() f(S, 2, rmfield(priors, 'lkj')), 'psyrat:gammaDiffTrtOccMarginal:prior');
            testCase.verifyError(@() f(S, 2, priors, [], struct('n_delat', 81)), ...
                'psyrat:gammaDiffTrtOccMarginal:options');
            testCase.verifyError(@() f(S, 2, priors, [], struct('n_delta', 80)), ...
                'psyrat:gammaDiffTrtOccMarginal:options');
            testCase.verifyError(@() f(S, 2, priors, [], struct('tol_logm', -1)), ...
                'psyrat:gammaDiffTrtOccMarginal:options');
            % the documented defaults are what the service call returns
            d = f('defaults');
            testCase.verifyEqual([d.n_delta d.n_sigma d.n_u], [81 49 17]);
            testCase.verifyEqual([d.tol_shell d.tol_logm], [1e-6 1e-3]);
        end

        function testSourceUsesBaseMatlabOnlyAndNoRandomStreamOrHiddenState(testCase)
            % Static scan of the two shipped files, comments stripped, with the
            % matcher of TestBaseMatlabOnly (a name used as a call). Three
            % lists: that test's own denylist; Statistics Toolbox functions a
            % numerical routine of this kind is tempted to use; and every way
            % of drawing random numbers, because the function must take its
            % uniforms from the caller and never touch the global stream.
            root = testCase.projectRoot();
            files = {fullfile(root, 'subroutines', 'calculation', 'psyrat_gamma_difftrt_occ_marginal.m'), ...
                     fullfile(root, 'subroutines', 'calculation', 'psyrat_gamma_difftrt_occ_prior_set.m')};
            forbidden = [TestBaseMatlabOnly.Denylist(:, 1)', ...
                {'tcdf', 'tinv', 'tpdf', 'normcdf', 'norminv', 'normpdf', 'gamcdf', 'gaminv', ...
                 'chi2cdf', 'betacdf', 'betainv', 'mvnrnd', 'mvncdf', 'ksdensity', 'ecdf', ...
                 'quantile', 'wishrnd', 'iwishrnd', 'lhsdesign', 'fitdist', 'makedist', 'pdf', 'cdf', 'icdf'}, ...
                {'rand', 'randn', 'randi', 'randperm', 'rng', 'RandStream', 'randg', 'gamrnd', 'trnd'}];
            testCase.assertGreaterThan(numel(forbidden), 40);
            for k = 1:numel(files)
                testCase.assertTrue(isfile(files{k}), files{k});
                lines = regexp(fileread(files{k}), '\r\n|\n|\r', 'split');
                ncode = 0;
                for ln = 1:numel(lines)
                    code = localStripComment(lines{ln});
                    if isempty(strtrim(code)), continue; end
                    ncode = ncode + 1;
                    for name = forbidden
                        hit = regexp(code, ['(?<![\w.])' name{1} '\s*\('], 'once');
                        testCase.verifyEmpty(hit, sprintf('%s line %d calls %s: %s', ...
                            files{k}, ln, name{1}, strtrim(code)));
                    end
                    testCase.verifyEmpty(regexp(code, '^\s*(global|persistent)\s', 'once'), ...
                        sprintf('%s line %d declares hidden state.', files{k}, ln));
                end
                testCase.verifyGreaterThan(ncode, 20, 'The scan found almost no code; it would pass vacuously.');
            end
            % The matcher does catch a call when there is one.
            testCase.verifyNotEmpty(regexp('x = normcdf (z);', '(?<![\w.])normcdf\s*\(', 'once'));
            testCase.verifyEmpty(regexp('x = local_normcdf(z);', '(?<![\w.])normcdf\s*\(', 'once'));
        end

    end
end

% ---------------------------------------------------------------------------
% Local helpers
% ---------------------------------------------------------------------------

function d = localFixtureDir(testCase)
d = fullfile(testCase.projectRoot(), 'tests', 'fixtures', 'gamma_difftrt_occ_marginal');
end

function ref = localReference(testCase)
%Reference values (see the README of the fixture folder).
file = fullfile(localFixtureDir(testCase), 'reference.json');
testCase.assertTrue(isfile(file), 'reference.json is missing.');
ref = jsondecode(fileread(file));
end

function cases = localCases(ref)
%Cases as a cell array of structs, whatever jsondecode made of the JSON array.
cases = ref.cases;
if isstruct(cases)
    cases = num2cell(cases);
end
cases = cases(:);
end

function priors = localPriorArray(set)
%Struct array for the function under test from one "prior_sets" entry.
family = cellstr(set.family);
priors = struct('family', reshape(family, 1, []), 'scale', num2cell(reshape(set.scale, 1, [])), ...
    'tail_scale', set.tail_scale, 'lkj', set.lkj);
end

function x = localReadBin(testCase, name, rows, cols)
%float32, little endian, column major (draw_fixtures.json records the SHA-256).
file = fullfile(localFixtureDir(testCase), name);
fid = fopen(file, 'r', 'ieee-le');
testCase.assertGreaterThan(fid, 0, ['Cannot open ' file]);
closer = onCleanup(@() fclose(fid));
x = fread(fid, [rows cols], 'single=>double');
testCase.assertEqual(size(x), [rows cols], ['Unexpected size of ' name]);
end

function [S, thetaOld] = localSynthetic(testCase, nocc)
%Draws of (theta, O) without likelihood; S = O'*O in double from the stored O.
x = localReadBin(testCase, sprintf('synthetic_nocc%d.bin', nocc), 8000, 3 + 2*nocc);
thetaOld = x(:, 1:3);
O1 = x(:, 3 + (1:nocc));                 % event 1 at the nocc occasions
O2 = x(:, 3 + nocc + (1:nocc));          % event 2
S = [sum(O1.^2, 2), sum(O2.^2, 2), sum(O1.*O2, 2)];
end

function x = localCoordinates(theta)
%[log s1, log s2, atanh(rho)], with rho kept inside (-1,1) for the atanh.
x = [log(theta(:, 1)), log(theta(:, 2)), atanh(max(min(theta(:, 3), 1 - eps), -(1 - eps)))];
end

function L = localLogIntegrandThreeOccasions(x1, x2, a1, a2, r, lc, tail)
%log integrand of m(S) over (x1, x2) = (log s1, log s2) for three occasions and
%LKJ shape 1, without the normalizers of the prior:
%  core(s1) core(s2) exp(-(s1^4+s2^4)/tail^4) * (s1 s2)^(-2) [from (s1 s2)^(-3) ds1 ds2]
%  * exp(-A/4) * cosh(z0) sqrt(pi/(2c)) exp(-c).
s1 = exp(x1); s2 = exp(x2);
t1 = a1./s1; t2 = a2./s2;
A = t1.^2 + t2.^2;
c = sqrt(A.^2 - 4*r^2*t1.^2.*t2.^2)/4;
L = lc(s1) + lc(s2) - (s1.^4 + s2.^4)/tail^4 - 2*(x1 + x2) - A/4 - c ...
    + 0.5*log((1 + A./(4*c))/2) + 0.5*log(pi./(2*c));
end

function v = localClosedLogJ(c, z0, m)
%log of the correlation integral J(c, z0) for m = 0, 1, 2 (see the test).
K0 = besselk(0, c, 1);                   % exp(c)*K_0(c)
switch m
    case 0
        v = log(K0) - c;
    case 1
        v = log(cosh(z0)) + 0.5*log(pi./(2*c)) - c;
    case 2
        v = log((K0 + cosh(2*z0).*besselk(1, c, 1))/2) - c;
end
end

function localImportanceCheck(testCase, nocc, fitted, scored, mustFail)
%Importance weighting on the synthetic draws of NOCC occasions.
%  fitted    [] for the shipped default, or a struct with family and scale of a
%            stored custom fitted prior
%  scored    elements of the prior list whose weighted expectations must match
%            the alternative prior's expectations (with redraw)
%  mustFail  elements for which the SAME weights applied to the STORED theta,
%            without redraw, must miss by a wide margin
ref = localReference(testCase);
mom = ref.prior_moments.default;
gp = psyrat_default_priors().gamma;
if ~isempty(fitted)
    gp.dynamic_trt_occ_sd_family = fitted.family;
    gp.dynamic_trt_occ_sd_scale = fitted.scale;
end
priors = psyrat_gamma_difftrt_occ_prior_set(gp);
testCase.assertEqual(priors(1).tail_scale, mom.tail_scale);
testCase.assertEqual(priors(1).lkj, mom.lkj);

[S, thetaOld] = localSynthetic(testCase, nocc);
N = size(S, 1);
U = localReadBin(testCase, 'uniforms.bin', 20000, 3);
R = psyrat_gamma_difftrt_occ_marginal(S, nocc, priors, U(1:N, :));
testCase.assertTrue(all(R.quad.reason == 0), 'Every synthetic draw must be usable.');
testCase.verifyTrue(all(R.quad.ok(:, 1)), 'Fitted prior: a self-check flag is set.');

% The five functions of theta, as columns.
quantities = @(t) [t(:, 1).^2, t(:, 2).^2, t(:, 1).*t(:, 2).*t(:, 3), ...
    t(:, 1).^2./(1 + t(:, 1).^2), (t(:, 1).*t(:, 2).*t(:, 3)).^2];
names = {'s1^2', 's2^2', 's1*s2*rho', 's1^2/(1+s1^2)', '(s1*s2*rho)^2'};
cores = cellstr(mom.family);

% Page 1 of theta holds redraws under the FITTED prior. With no likelihood
% they are draws from the fitted prior itself (as the stored theta are), so
% their plain means must match that prior's moments. This is the check a
% caller can make on a real fit by comparing page 1 with the stored sd_occ
% and cor_o draws. (Port: largest standardized deviation 1.1.)
k = find(strcmp(cores, priors(1).family) & mom.scale(:) == priors(1).scale, 1);
testCase.assertNotEmpty(k, 'No reference moments for the fitted prior.');
expected = [mom.mean_s2(k), mom.mean_s2(k), 0, mom.mean_s2_over_1_plus_s2(k), ...
    mom.mean_s2(k)^2*mom.mean_rho2];
h = quantities(R.theta(:, :, 1));
z = (mean(h, 1) - expected)./(std(h, 0, 1)/sqrt(N));
testCase.verifyLessThanOrEqual(abs(z), testCase.ZBound*ones(1, 5), sprintf( ...
    '%d occasions, fitted prior: redraws do not have its moments, standardized deviations %s', ...
    nocc, mat2str(z, 3)));

for j = scored
    k = find(strcmp(cores, priors(j).family) & mom.scale(:) == priors(j).scale, 1);
    testCase.assertNotEmpty(k, 'No reference moments for this alternative.');
    % Under the alternative prior the two SDs and rho are independent, and
    % E[rho] = 0, so the five expectations are:
    expected = [mom.mean_s2(k), mom.mean_s2(k), 0, mom.mean_s2_over_1_plus_s2(k), ...
        mom.mean_s2(k)^2*mom.mean_rho2];
    label = sprintf('%d occasions, alternative %s %.2f', nocc, priors(j).family, priors(j).scale);
    testCase.verifyTrue(all(R.quad.ok(:, j)) && all(R.quad.ok_weight(:, j - 1)), ...
        [label ': a self-check flag is set.']);

    w = exp(R.logw(:, j - 1));
    wn = w/sum(w);
    % Kish effective sample size as a share of N: the standard errors below
    % are only meaningful with enough of it (port: 22% at the least).
    testCase.verifyGreaterThan(1/sum(wn.^2)/N, 0.15, [label ': effective sample size']);
    % Normalized priors: the weights average 1 under the fitted prior.
    if std(w) > 0
        testCase.verifyLessThanOrEqual(abs(mean(w) - 1), testCase.ZBound*std(w)/sqrt(N), ...
            [label ': mean weight']);
    else
        testCase.verifyEqual(mean(w), 1, [label ': mean weight']);
    end

    % Correct procedure: weights with theta REDRAWN under the alternative.
    h = quantities(R.theta(:, :, j));
    est = sum(wn.*h, 1);
    % standard error of a self-normalized importance-sampling estimate
    se = sqrt(sum(wn.^2.*(h - est).^2, 1));
    z = (est - expected)./se;
    testCase.verifyLessThanOrEqual(abs(z), testCase.ZBound*ones(1, 5), sprintf( ...
        '%s: with redraw, standardized deviations %s for %s', label, mat2str(z, 3), strjoin(names, ', ')));

    % Wrong procedure: the same weights on the STORED theta. It must fail the
    % same comparison by a wide margin for the three quantities with a nonzero
    % expectation that involve one SD (port: at least 15 standard errors and
    % at least 28% off). This is the error the owner's instruction names.
    if any(j == mustFail)
        ho = quantities(thetaOld);
        esto = sum(wn.*ho, 1);
        seo = sqrt(sum(wn.^2.*(ho - esto).^2, 1));
        zo = (esto - expected)./seo;
        pick = [1 2 4];
        testCase.verifyGreaterThan(abs(zo(pick)), 10*ones(1, 3), sprintf( ...
            '%s: without redraw the comparison should fail; standardized deviations %s', ...
            label, mat2str(zo(pick), 3)));
        testCase.verifyGreaterThan(abs(esto(pick)./expected(pick) - 1), 0.2*ones(1, 3), ...
            [label ': without redraw the estimates should be far off.']);
    end
end
end

function code = localStripComment(line)
%Drops a trailing MATLAB comment: cut at the first percent sign that has an
%even number of single quotes before it (the rule of TestBaseMatlabOnly).
code = line;
idx = strfind(line, '%');
for k = 1:numel(idx)
    if mod(count(line(1:idx(k)-1), ''''), 2) == 0
        code = line(1:idx(k)-1);
        return
    end
end
end
