classdef TestGamma1516Prior < PsyRATTestBase
    % Tests of PsyRATGamma1516Prior, the sampler and log density of the joint
    % prior of Gamma analyses 15 and 16 (ruling R4, Draft 7, section 3 item 10
    % and section 4, check A4). No CmdStan is needed.
    %
    % What is tested, and against what.
    %   1. Provenance. The shipped constants of the helper equal, line by
    %      line, the plain Stan program that the coordinate stage rewrites,
    %      and that program gives the golden program. They equal the production
    %      defaults (psyrat_default_priors) and the prior of the density
    %      reference of check A1. The plain program with the realistic-region
    %      constants gives the program that production builds from the helper's
    %      prior overrides, and a program built from ten prior fields with
    %      ten different values shows that each field reaches its own
    %      statement. These tests call or read production on purpose: their
    %      subject is the agreement between the helper and production.
    %   2. Marginals. With 100,000 draws, every marginal of the joint prior
    %      is compared with a reference CDF that this file computes from the
    %      density the reference of A1 states (by quadrature for the SDs, in
    %      closed form otherwise), using the Kolmogorov-Smirnov statistic,
    %      and every SD also by the number of draws above the 0.999 quantile
    %      of its prior.
    %   3. Joint structure. No pair of quantities that the prior makes
    %      independent may show a rank correlation (all 820 pairs of the 41
    %      quantities), in the quantities themselves or in their absolute
    %      deviations from the median (a coupling of sizes with independent
    %      signs shows only in the second). Inside the 4 x 4 correlation
    %      matrix, where the correlations are jointly dependent, the
    %      determinant is compared with its
    %      CDF under LKJ(1), the matrices with a brute-force uniform sample
    %      of positive definite correlation matrices, and the mean product
    %      around each triangle of variables with its value under LKJ(1).
    %   4. Deliberately wrong configurations. Each one is pushed through the
    %      same check and must fail it.
    %   5. The log density evaluator against the density reference helper,
    %      on the terms that helper exposes.
    % The draws come from 'mrg32k3a' streams, the generator type that the
    % campaign uses (PsyRATGamma1516Generator.campaignStreams).
    %
    % Kolmogorov-Smirnov comparisons: critical value and resolution. For n
    % independent draws from a distribution with CDF F and empirical CDF Fn,
    % P(sup |Fn - F| > d) <= 2 * exp(-2 * n * d^2) for every n and d (Massart,
    % 1990). The critical value used here is the d at which that bound equals
    % 0.001 / 100: the family level of check A4 (0.001) divided by an upper
    % bound on the number of Kolmogorov-Smirnov comparisons that make up the
    % check of a correct sampler (41 marginals for each of two
    % configurations, 1 determinant, 3 brute-force comparisons, and 8
    % Gamma-sampler comparisons: 94). With n = 100,000 the critical value is
    % 0.00781. A correct sampler exceeds it in any one comparison with
    % probability at most 1e-5.
    %   What the level 0.001 covers. It covers those 94 comparisons. The
    %   tests of deliberately wrong inputs use the same critical value and
    %   also assert that the marginals a defect does not touch still pass:
    %   at most 246 further comparisons (at most 33 in each of six wrong
    %   configurations, 41 in the coupled-copy control, 6 after shuffling,
    %   and 1 in the size-copy control). Over every Kolmogorov-Smirnov
    %   assertion of this class the bound on a failure by chance is
    %   therefore 340 * 1e-5 = 0.0034, not 0.001. The tail counts (at most
    %   126 that must pass, 1e-5 each) and the four families of rank
    %   correlations (0.001 each) come on top.
    %   Guarantee. If the sampler's true CDF G differs from the reference F
    %   by D = sup |G - F|, then sup |Fn - F| >= D - sup |Fn - G|, so the
    %   check fails with probability at least 1 - 1e-5 whenever
    %   D >= 2 * 0.00781 = 0.0156. This is a bound that holds for every G,
    %   not the resolution of the check.
    %   Resolution. The check is finer than the bound. Detection rates by
    %   simulation (reference_constants.R, section 8; the statistical review
    %   of this unit found the same): a normal prior with its scale off by
    %   3% is detected in 88 of 100 runs and by 4% in all; a mean shifted by
    %   0.02 prior SDs in 81 and by 0.025 in 99; a half-t(3) scale off by 2%
    %   in 90; a 2 x 2 correlation drawn with LKJ shape 1.05 in place of 1
    %   in 82 and with 1.10 in all. In round numbers the check resolves 3% in
    %   a normal scale, 2% in a half-t scale, 0.02 SDs in a mean, and 0.06 in
    %   an LKJ shape.
    % The distances of the deliberately wrong configurations are quoted in
    % each test; all exceed 0.0156.
    %
    % Where the Kolmogorov-Smirnov check is blind, and why that is immaterial.
    % The quartic factor exp(-sd^4) changes an SD prior very little when the
    % core already puts almost no mass near 1. Omitting the factor moves the
    % CDF by 0.083 and 0.152 (half-t, scales 0.35 and 0.5), 0.043 and 0.062
    % (0.25 and 0.3), 0.0136 (0.15), 0.0050 (0.10), and 0.0010 (half-normal,
    % 0.15). At 100,000 draws the omission is detected in every simulated
    % run down to scale 0.15, in about 3% of runs at half-t scale 0.10 (the
    % realistic-region trial-by-occasion SD), and in none for the half-normal
    % occasion SD. These distances are also the total variation distances
    % between the prior with and without the factor (reference_constants.R,
    % section 8): in the two blind cases the two priors differ by 0.5% and
    % 0.1% of their mass, so no quantity computed from them can differ by
    % more.
    %
    % Tail counts. For every SD the number of draws above the 0.999 quantile
    % of its stated prior is compared with the Binomial(n, 0.001)
    % distribution (two-sided, 0.5e-5 in each tail; level 0.001 over at most
    % 100 counts, a family of its own beside the Kolmogorov-Smirnov family).
    % Without the quartic factor the mass above that quantile is 3.6 to 83
    % times 0.001 for every half-t scale, the realistic 0.10 included, and
    % the count rejects with probability 1.0000 (section 9 of the script).
    % The count has no power for the half-normal occasion SD (mass 0.00108),
    % which is the immaterial case above.
    %
    % Every number in this file that is said to come from R is printed by
    % tests/fixtures/gamma1516/reference_constants.R (output of 2026-11-19
    % beside it). Seeds are fixed, so a run is deterministic; the
    % probabilities describe how the seeds could have fallen.
    %
    % Reference: Massart, P. (1990). The tight constant in the
    % Dvoretzky-Kiefer-Wolfowitz inequality. The Annals of Probability.
    % doi:10.1214/aop/1176990746 (retrieved 2026-11-19).
    %
    % MATLAB functions used: base MATLAB only (betainc, erfc, erfcinv,
    % gammaln, integral, interp1, fzero, corrcoef, RandStream).

    properties (Constant)
        NDRAWS = 100000;           % draws per marginal, as check A4 specifies (Draft 7, line 306)
        FAMILY_LEVEL = 0.001;      % level over all comparisons (Draft 7, line 308)
        NCOMPARISONS = 100;        % upper bound on the Kolmogorov-Smirnov comparisons made in this class
        TAIL_LEVEL = 0.001 / 100;  % level of one tail count: 0.001 over at most 100 counts
        RANK_LEVEL = 0.001;        % simultaneous level of the rank correlations of one configuration
        RECEIVED = fullfile('tests', 'fixtures', 'gamma_trt', 'dynrel_gamma_ls_diff_trt_onefacet.stan'); % the plain program
        GOLDEN = fullfile('tests', 'golden', 'stan', 'dynrel_gamma_ls_diff_sserr_trt_onefacet.stan');
        GOLDEN_ANALYSIS_15 = fullfile('tests', 'golden', 'stan', 'dynrel_gamma_ls_diff_trt_onefacet.stan');
    end

    methods (Test)

        %==================================================================
        % 1. Provenance of the constants
        %==================================================================
        function testEveryCitedLineStatesThePriorOfTheTable(testCase)
            % The header table of the helper cites a line of the plain program
            % for every prior. Each cited line must hold the statement that the
            % shipped configuration implies, character for character.
            lines = localFileLines(fullfile(testCase.projectRoot(), testCase.RECEIVED));
            rows = PsyRATGamma1516Prior.hyperparameterTable();
            testCase.assertNotEmpty(rows);
            for r = 1:numel(rows)
                testCase.assertEqual(numel(rows(r).lines), numel(rows(r).text));
                for k = 1:numel(rows(r).lines)
                    testCase.verifyEqual(strtrim(lines{rows(r).lines(k)}), rows(r).text{k}, ...
                        sprintf('Line %d does not state the prior of %s.', rows(r).lines(k), rows(r).stan));
                end
            end
        end

        function testTheTableCoversEveryPriorStatementAndEveryHyperparameter(testCase)
            % Completeness in both directions. (a) Every line of the plain
            % program that states a prior on an SD, on a correlation factor,
            % or on a coefficient is cited by the table, so that a prior
            % added to the program cannot go unnoticed. (b) Every SD and
            % every correlation factor that the program declares as a
            % parameter has a row.
            lines = localFileLines(fullfile(testCase.projectRoot(), testCase.RECEIVED));
            stated = find(~cellfun(@isempty, regexp(lines, localPriorStatementPattern(), 'once')));
            rows = PsyRATGamma1516Prior.hyperparameterTable();
            cited = unique([rows.lines]);
            testCase.verifyEqual(reshape(stated, 1, []), reshape(cited, 1, []), ...
                'The program states a prior on a line the table does not cite, or the table cites a line without one.');

            % Declarations such as "vector<lower=0>[4] sd_id;" and
            % "cholesky_factor_corr[4] L_id;".
            tokens = regexp(lines, ...
                '^\s*(?:vector<lower=0>\[\d\]\s+|cholesky_factor_corr\[\d\]\s+)((?:sd|L)_[a-z]+)\s*;', 'tokens', 'once');
            tokens = tokens(~cellfun(@isempty, tokens));
            declared = sort(cellfun(@(c) c{1}, tokens, 'UniformOutput', false));
            expected = sort({'sd_id', 'sd_trl', 'sd_occ', 'sd_tid', 'sd_oid', 'sd_to', ...
                'L_id', 'L_trl', 'L_occ', 'L_tid', 'L_oid', 'L_to'});
            testCase.verifyEqual(reshape(declared, 1, []), expected, ...
                'The hyperparameters declared by the program are not the fourteen SDs and six correlation factors.');
            named = strjoin({rows.stan}, ' ');
            for k = 1:numel(expected)
                testCase.verifyTrue(contains(named, expected{k}), sprintf('The table has no row for %s.', expected{k}));
            end
            % 14 SDs and 11 correlations (Draft 7, line 400).
            isSd = startsWith({rows.stan}, 'sd_'); isCor = startsWith({rows.stan}, 'L_');
            testCase.verifyEqual(sum([rows(isSd).dimension]), 14);
            testCase.verifyEqual(sum([rows(isCor).dimension]), 11);
        end

        function testAnalysisFifteenEmitsTheSameProgram(testCase)
            % The tests below use the analysis-16 golden program. They cover
            % analysis 15 only because the two golden files are identical.
            a = fileread(fullfile(testCase.projectRoot(), testCase.GOLDEN));
            b = fileread(fullfile(testCase.projectRoot(), testCase.GOLDEN_ANALYSIS_15));
            testCase.verifyTrue(strcmp(a, b), 'The golden programs of analyses 15 and 16 differ.');
        end

        function testShippedSpecEqualsTheProductionDefaults(testCase)
            % Calls production (psyrat_default_priors) on purpose: the
            % literals of shippedSpec must be what production ships.
            fromProduction = PsyRATGamma1516Prior.specFromPriors(psyrat_default_priors(), ...
                PsyRATGamma1516Prior.fixedCenters());
            shipped = PsyRATGamma1516Prior.shippedSpec();
            testCase.verifyEqual(rmfield(fromProduction, 'name'), rmfield(shipped, 'name'));
            % The fixed centers are the pre-ruling literals: log(5.5) and
            % log(5.5) + 0.5 * log(2 / 18), to six significant digits.
            centers = PsyRATGamma1516Prior.fixedCenters();
            testCase.verifyEqual(centers(1), str2double(sprintf('%g', log(5.5))));
            testCase.verifyEqual(centers(3), str2double(sprintf('%g', log(5.5) + 0.5 * log(2 / 18))));
            testCase.verifyEqual(centers([2 4]), centers([1 3]));
        end

        function testRealisticSpecEqualsDraftSevenAndItsPriorOverrides(testCase)
            % The realistic-region scales, typed here a second time from
            % Draft 7, lines 347 to 352, and the same scales expressed as
            % overrides of the toolbox's prior fields.
            realistic = PsyRATGamma1516Prior.realisticSpec();
            testCase.verifyEqual(realistic.intercept_sd, [0.25 0.25 0.25 0.25]);
            testCase.verifyEqual(realistic.slope_sd, [0.25 0.25 0.125 0.125]);
            testCase.verifyEqual(realistic.sd.id.scale, [0.25 0.25 0.3 0.3]);
            testCase.verifyEqual(realistic.sd.trl.scale, [0.15 0.15]);
            testCase.verifyEqual(realistic.sd.tid.scale, [0.15 0.15]);
            testCase.verifyEqual(realistic.sd.oid.scale, [0.15 0.15]);
            testCase.verifyEqual(realistic.sd.to.scale, [0.10 0.10]);
            % "Occasion SDs, correlation priors, and the tail constant are as shipped."
            shipped = PsyRATGamma1516Prior.shippedSpec();
            testCase.verifyEqual(realistic.sd.occ, shipped.sd.occ);
            testCase.verifyEqual(realistic.lkj, shipped.lkj);
            testCase.verifyEqual(realistic.tail, shipped.tail);
            testCase.verifyEqual(realistic.center, shipped.center);
            for block = {'id', 'trl', 'tid', 'oid', 'to'}
                testCase.verifyEqual(realistic.sd.(block{1}).family, 'halft3');
            end
            % Production defaults with the overrides applied give the same
            % configuration (calls psyrat_default_priors for the comparison).
            priors = psyrat_default_priors();
            overrides = PsyRATGamma1516Prior.realisticPriorOverrides();
            for field = fieldnames(overrides.gamma)'
                testCase.assertTrue(isfield(priors.gamma, field{1}), sprintf('priors.gamma.%s does not exist.', field{1}));
                priors.gamma.(field{1}) = overrides.gamma.(field{1});
            end
            fromOverrides = PsyRATGamma1516Prior.specFromPriors(priors, PsyRATGamma1516Prior.fixedCenters());
            testCase.verifyEqual(rmfield(fromOverrides, 'name'), rmfield(realistic, 'name'));
        end

        function testShippedSpecEqualsThePriorOfTheDensityReference(testCase)
            % The dense reference of check A1 states the prior constants
            % independently of the builder. Same constants, third statement.
            reference = PsyRATGammaDifftrtDensityReference.defaultPrior();
            shipped = PsyRATGamma1516Prior.shippedSpec();
            testCase.verifyEqual(shipped.intercept_sd, reference.intercept_sd .* ones(1, 4));
            testCase.verifyEqual(shipped.slope_sd, reference.slope_sd);
            testCase.verifyEqual(shipped.lkj, reference.lkj);
            testCase.verifyEqual(shipped.tail, reference.tail);
            testCase.verifyEqual(shipped.sd, reference.sd);
            stageFive = PsyRATGammaDifftrtDensityReference.stageFivePrior();
            testCase.verifyEqual(PsyRATGamma1516Prior.fixedCenters(), stageFive.center);
        end

        function testRealisticSpecIsThePriorOfTheProgramBuiltFromItsOverrides(testCase)
            % Arms S2, S3, and S4 and stage D1 draw their parameters from
            % realisticSpec() and are fitted with the program that production
            % builds from realisticPriorOverrides(). If the two stated
            % different priors, a correct program would fail calibration in
            % four of five stages. This test builds that program through the
            % toolbox and compares it with the program expected from the table.
            %
            % The fitted program states the priors of the coefficients in its
            % own coordinates, so they do not stand on lines that could be
            % compared one by one. The expected program is made here instead:
            % the statements of the table go into the plain program, and the
            % coordinate stage rewrites the result.
            %
            % It calls production on purpose (psyrat_computevarcomp, through
            % PsyRATGammaDifftrtDensityReference.emit). The program text is
            % captured as tests/TestStanModelSnapshots.m captures it: the
            % PSYRAT_EMIT_MODEL_FILE hook writes the generated program and
            % stops the run before any compilation, so no CmdStan is needed.
            root = testCase.projectRoot();
            golden = fileread(fullfile(root, testCase.GOLDEN));
            received = localFileLines(fullfile(root, testCase.RECEIVED));
            overrides = PsyRATGamma1516Prior.realisticPriorOverrides();

            % Control: the shipped configuration changes no line of the plain
            % program, which gives the golden program, and so does the capture
            % with no override. A difference below is due to the overrides.
            [expected, changed] = localExpectedProgram(testCase, received, PsyRATGamma1516Prior.shippedSpec());
            testCase.assertEmpty(changed);
            testCase.assertEqual(expected, golden, 'The plain program does not give the golden program.');
            table1 = PsyRATGammaDifftrtDensityReference.designTable('two_missing', 1);
            control = PsyRATGammaDifftrtDensityReference.emit(table1, 2);
            testCase.assertEqual(control, golden, 'The capture does not reproduce the golden program for the shipped priors.');

            % The overrides change every prior line whose number differs between
            % the two configurations.
            [expected, changed] = localExpectedProgram(testCase, received, PsyRATGamma1516Prior.realisticSpec());
            testCase.assertEqual(changed, [99:104 106 110 112 114 116 117], ...
                'The statements that differ from the shipped program are not the expected ones.');

            % Both analyses, each with one and with two moderators (the
            % program text does not depend on the data). The first column is
            % the argument sserrvar of the emit helper: 1 gives analysis 15
            % and 2 gives analysis 16.
            table2 = PsyRATGammaDifftrtDensityReference.designTable('two_complete', 2);
            cases = {1, table1; 2, table1; 1, table2; 2, table2};
            for c = 1:size(cases, 1)
                code = PsyRATGammaDifftrtDensityReference.emit(cases{c, 2}, cases{c, 1}, {'priors', overrides});
                testCase.verifyEqual(code, expected, ...
                    'The program built from the overrides is not the program with the realistic-region prior.');
            end
        end

        function testEveryPriorFieldReachesItsOwnStatementOfTheProgram(testCase)
            % The test above cannot fail if two prior fields that hold equal
            % values are exchanged, in the builder or in specFromPriors: the
            % trial, person-by-trial, and person-by-occasion scales are all
            % 0.15 in the realistic-region configuration and all 0.35 as
            % shipped, and the two intercept SDs are both 0.25 and both 0.5.
            % Here each of the ten scale fields gets a value of its own, so
            % that every statement of the program can have come from one
            % field only. The program that production builds from those
            % fields is compared with the program expected from the statements
            % that specFromPriors and hyperparameterTable print from the same
            % struct.
            %
            % Calls production on purpose (psyrat_default_priors and, through
            % PsyRATGammaDifftrtDensityReference.emit, psyrat_computevarcomp);
            % no CmdStan is needed.
            received = localFileLines(fullfile(testCase.projectRoot(), testCase.RECEIVED));

            % Ten fields, ten different values. None is a shipped or a
            % realistic-region value; each has two digits, so that it passes
            % unchanged through the six-digit format in which the builder
            % prints some of them before reading them back.
            scales = struct('mu_sd', 0.21, 'sigma_sd', 0.23, 'b', 0.27, 'b_sigma', 0.29, 'sig_u', 0.31, 'sig_sd', 0.33, ...
                'sig_trl', 0.11, 'sig_trlxid', 0.12, 'sig_occxid', 0.13, 'sig_trlxocc', 0.14);
            fieldList = fieldnames(scales)';
            testCase.assertEqual(numel(unique(cellfun(@(f) scales.(f), fieldList))), 10, 'The ten values must all differ.');
            realistic = PsyRATGamma1516Prior.realisticPriorOverrides();
            testCase.assertEqual(sort(fieldList), sort(fieldnames(realistic.gamma))', ...
                'The fields varied here are not the fields of the realistic-region overrides.');
            priors = psyrat_default_priors();
            for f = fieldList
                testCase.assertTrue(isfield(priors.gamma, f{1}), sprintf('priors.gamma.%s does not exist.', f{1}));
                testCase.assertNotEqual(priors.gamma.(f{1}), scales.(f{1}));
                priors.gamma.(f{1}) = scales.(f{1});
            end
            centers = PsyRATGamma1516Prior.fixedCenters();
            spec = PsyRATGamma1516Prior.specFromPriors(priors, centers);
            [expected, changed] = localExpectedProgram(testCase, received, spec);
            testCase.assertEqual(changed, [99:104 106 110 112 114 116 117], ...
                'The statements that differ from the shipped program are not the expected ones.');
            statements = localExpectedStatements(spec, numel(received));
            testCase.verifyEqual(statements([99 100]), {'b ~ normal(mu_prior_center, 0.21);', ...
                'b_sigma ~ normal(log_sigma_prior_center, 0.23);'}, 'The expected intercept lines do not hold the two typed values.');

            % Analysis 16 with one moderator and analysis 15 with two.
            cases = {2, PsyRATGammaDifftrtDensityReference.designTable('two_missing', 1); ...
                     1, PsyRATGammaDifftrtDensityReference.designTable('two_complete', 2)};
            for c = 1:size(cases, 1)
                code = PsyRATGammaDifftrtDensityReference.emit(cases{c, 2}, cases{c, 1}, {'priors', struct('gamma', scales)});
                testCase.verifyEqual(code, expected, ...
                    'The program does not state the values of the fields that the helper maps to its statements.');
            end

            % The comparison must be able to fail. If the helper read one field
            % where the builder reads another, the program expected from the
            % exchanged struct would be compared with the one above. Each
            % exchange gives another program.
            exchanges = {'sig_trl', 'sig_trlxid'; 'sig_trl', 'sig_occxid'; 'sig_trlxid', 'sig_occxid'; ...
                'sig_trlxocc', 'sig_trl'; 'sig_trlxocc', 'sig_occxid'; 'mu_sd', 'sigma_sd'; 'sig_u', 'sig_sd'; 'b', 'b_sigma'; 'mu_sd', 'b'};
            for x = 1:size(exchanges, 1)
                exchanged = priors;
                exchanged.gamma.(exchanges{x, 1}) = priors.gamma.(exchanges{x, 2});
                exchanged.gamma.(exchanges{x, 2}) = priors.gamma.(exchanges{x, 1});
                other = localExpectedProgram(testCase, received, PsyRATGamma1516Prior.specFromPriors(exchanged, centers));
                testCase.verifyFalse(strcmp(other, expected), ...
                    sprintf('Exchanging %s and %s would not be seen.', exchanges{x, 1}, exchanges{x, 2}));
            end
        end

        %==================================================================
        % 2. Known-good marginals
        %==================================================================
        function testGammaSamplerHasTheGammaDistribution(testCase)
            % The Gamma sampler feeds the correlation matrices here and the
            % scores in the data generator. Shapes below 1 use a different
            % branch (the boost), so both sides of 1 are tested, with shapes
            % from 0.05 to 5,000 and one run with a different shape for every
            % draw (probability-integral transform against the uniform).
            % gammainc(x, a) is the Gamma(a, 1) CDF in base MATLAB.
            stream = localStream(151601);
            n = testCase.NDRAWS;
            critical = testCase.criticalValue(n);
            for shape = [0.05 0.6 1 1.5 9 150 5000]
                g = PsyRATGamma1516Prior.gammaUnit(stream, shape * ones(n, 1));
                testCase.verifyTrue(all(isfinite(g) & g >= 0));
                ks = localKs(g, @(x) gammainc(x, shape));
                testCase.verifyLessThan(ks, critical, sprintf('Gamma draws with shape %g do not follow the Gamma CDF.', shape));
            end
            shapes = exp(log(0.2) + (log(200) - log(0.2)) * rand(stream, n, 1));
            g = PsyRATGamma1516Prior.gammaUnit(stream, shapes);
            testCase.verifyLessThan(localKs(gammainc(g, shapes), @(x) x), critical, ...
                'Gamma draws with mixed shapes do not have a uniform probability-integral transform.');
            % The result keeps the shape of its input.
            testCase.verifySize(PsyRATGamma1516Prior.gammaUnit(stream, 2 * ones(3, 4)), [3 4]);
        end

        function testEveryMarginalOfTheShippedPriorMatchesItsReference(testCase)
            spec = PsyRATGamma1516Prior.shippedSpec();
            H = PsyRATGamma1516Prior.drawMany(spec, localStream(151602), testCase.NDRAWS, 2);
            testCase.verifyAllMarginalsPass(H, spec);
        end

        function testEveryMarginalOfTheRealisticPriorMatchesItsReference(testCase)
            spec = PsyRATGamma1516Prior.realisticSpec();
            H = PsyRATGamma1516Prior.drawMany(spec, localStream(151603), testCase.NDRAWS, 2);
            testCase.verifyAllMarginalsPass(H, spec);
        end

        function testDrawsHaveTheDocumentedLayout(testCase)
            % Sizes, supports, and the structure of the correlation output,
            % for one and for two moderators.
            spec = PsyRATGamma1516Prior.shippedSpec();
            for nmod = [1 2]
                H = PsyRATGamma1516Prior.drawMany(spec, localStream(151604), 500, nmod);
                kdim = 2 * (1 + 2 * (nmod == 2));
                testCase.verifyEqual(H.kdim, kdim);
                testCase.verifySize(H.b, [500 2]); testCase.verifySize(H.b_sigma, [500 2]);
                testCase.verifySize(H.b_dim, [500 kdim]); testCase.verifySize(H.b_sigma_dim, [500 kdim]);
                blocks = {'id', 'trl', 'occ', 'tid', 'oid', 'to'}; dims = [4 2 2 2 2 2];
                for b = 1:6
                    sd = H.(['sd_' blocks{b}]); R = H.(['cor_' blocks{b}]); L = H.(['L_' blocks{b}]);
                    testCase.verifySize(sd, [500 dims(b)]);
                    testCase.verifyTrue(all(sd(:) > 0 & isfinite(sd(:))));
                    testCase.verifySize(R, [dims(b) dims(b) 500]);
                    worst = 0; smallest = Inf; unitDiagonal = true; symmetric = true; lowerTriangular = true;
                    for i = 1:500
                        worst = max(worst, max(max(abs(L(:, :, i) * L(:, :, i)' - R(:, :, i)))));
                        unitDiagonal = unitDiagonal && isequal(diag(R(:, :, i)), ones(dims(b), 1));
                        symmetric = symmetric && isequal(R(:, :, i), R(:, :, i)');
                        lowerTriangular = lowerTriangular && isequal(triu(L(:, :, i), 1), zeros(dims(b)));
                        smallest = min(smallest, min(eig(R(:, :, i))));
                    end
                    testCase.verifyTrue(unitDiagonal, 'A correlation matrix does not have an exact unit diagonal.');
                    testCase.verifyTrue(symmetric, 'A correlation matrix is not exactly symmetric.');
                    testCase.verifyTrue(lowerTriangular, 'A Cholesky factor is not lower triangular.');
                    testCase.verifyLessThan(worst, 1e-14, 'A Cholesky factor does not reproduce its correlation matrix.');
                    testCase.verifyGreaterThan(smallest, 0, 'A correlation matrix is not positive definite.');
                end
                % One set from a batch, and a single draw, have the form the generator takes.
                h = PsyRATGamma1516Prior.pick(H, 7);
                testCase.verifyEqual(h.sd_id, H.sd_id(7, :));
                testCase.verifyEqual(h.cor_id, H.cor_id(:, :, 7));
                testCase.verifyEqual(h.b_dim, H.b_dim(7, :));
            end
        end

        %==================================================================
        % 3. Joint structure of the 4 x 4 correlation matrix
        %==================================================================
        function testPersonCorrelationDeterminantFollowsItsDistribution(testCase)
            % Check A4 covers each marginal and says that the joint structure
            % within a correlation matrix is not covered (Draft 7, lines 309
            % to 311). The determinant depends on all six correlations
            % jointly, so its distribution closes part of that gap.
            spec = PsyRATGamma1516Prior.shippedSpec();
            H = PsyRATGamma1516Prior.drawMany(spec, localStream(151605), testCase.NDRAWS, 1);
            ks = localKs(localDeterminant4(H.cor_id), localDeterminantCdfTable());
            testCase.verifyLessThan(ks, testCase.criticalValue(testCase.NDRAWS), ...
                'The determinant of the person correlation matrix does not follow its LKJ(1) distribution.');
            % Its mean under LKJ(1) is (2 / 2.5) * (1.5 / 2.5) * (1 / 2.5) = 0.192
            % (product of the means of the three Beta factors in localDeterminantCdf).
            % SD of the determinant is below 0.2, so 6 standard errors are below 0.004.
            testCase.verifyEqual(mean(localDeterminant4(H.cor_id)), 0.192, 'AbsTol', 0.004);
        end

        function testPersonCorrelationMatricesMatchABruteForceUniformSample(testCase)
            % LKJ(1) is the uniform distribution over positive definite
            % correlation matrices. That statement needs no theory of vines:
            % draw the six correlations uniformly on (-1, 1) and keep the
            % positive definite matrices. The sampler's matrices must have
            % the same distribution of two functions of all six correlations:
            % the determinant and the sum of squared correlations.
            %
            % Two-sample Kolmogorov-Smirnov statistic; critical value from
            % the limiting distribution, sqrt(log(2 / a) / 2 * (n + m) / (n * m)).
            % Expected in R with the same construction: statistics near 0.003
            % for LKJ(1), and 0.36 and 0.30 for LKJ(2), against 0.011.
            spec = PsyRATGamma1516Prior.shippedSpec();
            n = testCase.NDRAWS;
            H = PsyRATGamma1516Prior.drawMany(spec, localStream(151606), n, 1);
            [bruteDet, bruteSquares, fraction, candidates] = localBruteForceUniform(localStream(151607), 600000);
            m = numel(bruteDet);
            % The kept fraction estimates the volume of the set of 4 x 4
            % correlation matrices over the volume of the cube, 2^6. The
            % helper's normalizer states that volume as 32 * pi^2 / 27.
            volume = exp(PsyRATGamma1516Prior.lkjLogNormalizer(4, 1));
            expectedFraction = volume / 64;
            testCase.verifyEqual(fraction, expectedFraction, 'AbsTol', 5 * sqrt(expectedFraction * (1 - expectedFraction) / candidates), ...
                'The share of uniform candidates that are positive definite does not match the stated volume.');
            critical = sqrt(log(2 / (testCase.FAMILY_LEVEL / testCase.NCOMPARISONS)) / 2 * (n + m) / (n * m));
            squares = localSumOfSquares4(H.cor_id);
            testCase.verifyLessThan(localKsTwoSample(localDeterminant4(H.cor_id), bruteDet), critical, ...
                'Determinants differ from those of uniform positive definite correlation matrices.');
            testCase.verifyLessThan(localKsTwoSample(squares, bruteSquares), critical, ...
                'Sums of squared correlations differ from those of uniform positive definite correlation matrices.');
            % The brute-force sample itself follows the determinant CDF used
            % above, which ties the closed form to the plain definition.
            testCase.verifyLessThan(localKs(bruteDet, localDeterminantCdfTable()), testCase.criticalValue(m));
        end

        function testQuantitiesThatThePriorMakesIndependentHaveNoRankCorrelation(testCase)
            % Check A4 looks at one quantity at a time. A sampler that coupled
            % two quantities (random numbers used twice, an index slip in a
            % vectorized draw) would pass every marginal check. Under the
            % prior all 41 quantities (4 intercepts, 12 moderator
            % coefficients, 14 SDs, 11 correlations; two moderators) are
            % pairwise independent, so every one of the 41 * 40 / 2 = 820
            % Spearman rank correlations must be near zero.
            %
            % Pairs inside the 4 x 4 correlation matrix are included. Two
            % correlations of one LKJ matrix are independent as a pair: in
            % the partial-correlation coordinates rooted at a common variable
            % both are independent coordinates, and a pair without a common
            % variable, say r12 and r34, is independent because r34 is a
            % function of five coordinates that do not include r12
            % (Lewandowski, Kurowicka, & Joe, 2009; confirmed by brute force
            % in reference_constants.R, section 10). The dependence inside
            % the matrix is of third order and is tested by the determinant,
            % the brute-force comparison, and the triangle statistic below.
            %
            % Critical value. Under independence a Spearman correlation of n
            % draws has mean 0 and SD 1 / sqrt(n - 1) and is close to normal.
            % Simultaneous level 0.001 over the 820 pairs of one
            % configuration: |rho| < 4.84 / sqrt(n - 1) = 0.0153 at n =
            % 100,000. A dependence with |rho| = 0.019 is detected with
            % probability 0.9; reusing a random number gives |rho| near 1.
            n = testCase.NDRAWS;
            specs = {PsyRATGamma1516Prior.shippedSpec(), PsyRATGamma1516Prior.realisticSpec()};
            for c = 1:numel(specs)
                H = PsyRATGamma1516Prior.drawMany(specs{c}, localStream(151650 + c), n, 2);
                [X, label] = localQuantityMatrix(H);
                testCase.assertEqual(size(X), [n 41]);
                [worst, pair, npairs] = localRankCorrelations(X, label);
                testCase.assertEqual(npairs, 820);
                critical = localNormalCritical(testCase.RANK_LEVEL / npairs) / sqrt(n - 1);
                testCase.verifyEqual(critical, 0.015345, 'AbsTol', 1e-6);    % the value quoted above (R: 0.0153448)
                testCase.verifyLessThan(worst, critical, ...
                    sprintf('%s are rank-correlated at %.4f (%s configuration).', pair, worst, specs{c}.name));
            end

            % The check must be able to fail where the marginal checks cannot.
            % Coupled copy: the first moderator coefficient is rebuilt from
            % the draws of the first intercept, rescaled to its own prior. Its
            % marginal distribution is exactly right; its rank correlation
            % with the intercept is 1.
            spec = specs{1};
            base = PsyRATGamma1516Prior.drawMany(spec, localStream(151653), n, 2);
            coupled = base;
            coupled.b_dim(:, 1) = (base.b(:, 1) - spec.center(1)) * (spec.slope_sd(1) / spec.intercept_sd(1));
            testCase.verifyAllMarginalsPass(coupled, spec);
            [X, label] = localQuantityMatrix(coupled);
            [worst, pair, npairs] = localRankCorrelations(X, label);
            testCase.verifyGreaterThan(worst, localNormalCritical(testCase.RANK_LEVEL / npairs) / sqrt(n - 1));
            testCase.verifyEqual(pair, 'b[1] and b_dim[1]');
            % A weak coupling: an occasion SD multiplied by exp(0.05 * z),
            % with z the standardized log of a trial SD. Its marginal is
            % nearly unchanged (distance about 0.002 in R), and its rank
            % correlation with the trial SD is 0.043 to 0.058 in 40 R runs,
            % about three times the critical value.
            weak = base;
            logTrial = log(base.sd_trl(:, 1));
            weak.sd_occ(:, 1) = base.sd_occ(:, 1) .* exp(0.05 * (logTrial - mean(logTrial)) / std(logTrial));
            [X, label] = localQuantityMatrix(weak);
            [~, ~, npairs, C] = localRankCorrelations(X, label);
            at = @(name) find(strcmp(label, name));
            testCase.verifyGreaterThan(abs(C(at('sd_occ[1]'), at('sd_trl[1]'))), ...
                localNormalCritical(testCase.RANK_LEVEL / npairs) / sqrt(n - 1), ...
                'A weak dependence between two SDs was not detected.');
        end

        function testSizesOfIndependentQuantitiesHaveNoRankCorrelation(testCase)
            % The rank correlation of two quantities sees a dependence in
            % which one tends to rise with the other. It is blind to a
            % coupling that is symmetric in sign: if the size of one quantity
            % follows the size of another while the signs are independent,
            % the rank correlation of the two is zero. A sampler can produce
            % such a coupling by reusing a draw as a scale, or by squaring.
            % The rank correlation of the ABSOLUTE DEVIATIONS from the
            % median, |x - median(x)|, sees it, and is computed here for the
            % same 820 pairs.
            %
            % Why the reference value is zero for every pair. The 41
            % quantities are pairwise independent, the pairs inside the
            % 4 x 4 correlation matrix included (previous test), and
            % functions of independent quantities are independent.
            %
            % Critical value of this check. For two independent columns the
            % absolute deviations are two independent columns whose values
            % can each be permuted without changing their distribution, so
            % their Spearman correlation has the permutation distribution,
            % as the plain one has: mean 0 and SD 1 / sqrt(n - 1), close to
            % normal (the sample median in place of the true one does not
            % change this; simulated in reference_constants.R, section 15,
            % with 40,000 replicates: SD 1.002 in those units, standard error
            % 0.0035, and 0.27% of values beyond 3, as for a normal). The 820
            % comparisons of one configuration are a family of their own at
            % level 0.001, beside the 820 of the previous test: |rho| below
            % 4.85 / sqrt(n - 1) = 0.015345 at n = 100,000, the same number
            % as there because the null distribution and the count are the
            % same. A coupling with |rho| = 0.019 between two sizes is
            % detected with probability 0.9. The draws are new ones, not
            % those of the previous test.
            n = testCase.NDRAWS;
            specs = {PsyRATGamma1516Prior.shippedSpec(), PsyRATGamma1516Prior.realisticSpec()};
            for c = 1:numel(specs)
                H = PsyRATGamma1516Prior.drawMany(specs{c}, localStream(151660 + c), n, 2);
                [X, label] = localQuantityMatrix(H);
                testCase.assertEqual(size(X), [n 41]);
                [worst, pair, npairs] = localRankCorrelations(localAbsoluteDeviations(X), label);
                testCase.assertEqual(npairs, 820);
                critical = localNormalCritical(testCase.RANK_LEVEL / npairs) / sqrt(n - 1);
                testCase.verifyEqual(critical, 0.015345, 'AbsTol', 1e-6);    % R, section 15: 0.015345
                testCase.verifyLessThan(worst, critical, ...
                    sprintf('The sizes of %s are rank-correlated at %.4f (%s configuration).', pair, worst, specs{c}.name));
            end

            % The check must be able to fail where the marginal checks and the
            % plain rank correlation cannot. Size copy: the first moderator
            % coefficient keeps its own sign and takes its size from the
            % first intercept, rescaled to its own prior. Its marginal
            % distribution is exactly right (a half-normal size with an
            % independent sign is normal). Its plain rank correlation with
            % the intercept has mean 0 and SD sqrt(1.8 / n) = 0.0042 (R,
            % section 15), so the plain check, whose critical value is 3.6
            % of those SDs, passes this input for all but about 3 seeds in
            % 10,000; the assertion below uses 0.03 (7 SDs) so that it does
            % not depend on the seed. The rank correlation of the absolute
            % deviations is above 0.999.
            spec = specs{1};
            critical = localNormalCritical(testCase.RANK_LEVEL / 820) / sqrt(n - 1);
            base = PsyRATGamma1516Prior.drawMany(spec, localStream(151663), n, 2);
            copied = base;
            copied.b_dim(:, 1) = sign(base.b_dim(:, 1)) .* abs(base.b(:, 1) - spec.center(1)) * (spec.slope_sd(1) / spec.intercept_sd(1));
            % Its marginal against its own prior, normal(0, slope SD): one
            % more comparison at the critical value of the class. The other
            % 40 columns are the unchanged draws.
            testCase.verifyLessThan(localKs(copied.b_dim(:, 1), @(x) localNormalCdf(x, 0, spec.slope_sd(1))), ...
                testCase.criticalValue(n), 'The size copy was built with the wrong marginal distribution.');
            [X, label] = localQuantityMatrix(copied);
            at = @(name) find(strcmp(label, name));
            [~, ~, ~, plain] = localRankCorrelations(X, label);
            testCase.verifyLessThan(abs(plain(at('b[1]'), at('b_dim[1]'))), 0.03, ...
                'The size copy was expected to leave the plain rank correlation near zero.');
            [worst, pair] = localRankCorrelations(localAbsoluteDeviations(X), label);
            testCase.verifyGreaterThan(worst, 0.99, 'A copied size was not detected.');
            testCase.verifyEqual(pair, 'b[1] and b_dim[1]');
            % A weak coupling of sizes: the first moderator coefficient is
            % multiplied by exp(0.05 * z), with z the standardized log size
            % of the first intercept's deviation from its center. Its
            % marginal is nearly unchanged (distance 0.002 to 0.005 in R,
            % section 15), its plain rank correlation with the intercept
            % stays within 0.007 of zero in 30 R runs, and the rank
            % correlation of the absolute deviations is 0.041 to 0.054,
            % about three times the critical value.
            weak = base;
            logSize = log(abs(base.b(:, 1) - spec.center(1)));
            weak.b_dim(:, 1) = base.b_dim(:, 1) .* exp(0.05 * (logSize - mean(logSize)) / std(logSize));
            [X, label] = localQuantityMatrix(weak);
            [~, ~, ~, plain] = localRankCorrelations(X, label);
            [~, ~, ~, sizes] = localRankCorrelations(localAbsoluteDeviations(X), label);
            testCase.verifyLessThan(abs(plain(at('b[1]'), at('b_dim[1]'))), critical, ...
                'The weak coupling of sizes was expected to pass the plain rank correlation.');
            testCase.verifyGreaterThan(abs(sizes(at('b[1]'), at('b_dim[1]'))), critical, ...
                'A weak coupling of two sizes was not detected.');
        end

        function testPersonCorrelationsHaveTheThirdOrderDependenceOfLkj(testCase)
            % Inside the 4 x 4 correlation matrix the correlations are
            % pairwise independent and jointly dependent. The simplest
            % quantity that shows the dependence is the product around a
            % triangle of variables, r_ij * r_ik * r_jk. With i as the root,
            % r_jk = r_ij * r_ik + rho * sqrt((1 - r_ij^2) * (1 - r_ik^2)),
            % where rho (the partial correlation of j and k given i) has mean
            % zero and is independent of r_ij and r_ik. Hence
            % E[r_ij * r_ik * r_jk] = E[r_ij^2] * E[r_ik^2] = (1/5)^2 = 0.04
            % under LKJ(1) in dimension 4, where each correlation has
            % variance 1 / 5 (reference_constants.R, section 10: brute force
            % 0.0400 with standard error 0.0001). Independent correlations
            % with the same marginals would give 0.
            %
            % Four triangles, two-sided normal test at level 0.001 in all
            % (|z| < 3.66). One product has SD 0.095, so the standard error
            % of the mean of 100,000 is 0.0003: a mean of 0 is 130 standard
            % errors away, and 90% power is reached at a difference of 0.0015.
            n = testCase.NDRAWS;
            H = PsyRATGamma1516Prior.drawMany(PsyRATGamma1516Prior.shippedSpec(), localStream(151655), n, 1);
            limit = localNormalCritical(0.001 / 4);
            [z, means] = localTriangleStatistics(H.cor_id, 0.04);
            testCase.verifyLessThan(max(abs(z)), limit, ...
                sprintf('Triangle products have means %s, not 0.04.', mat2str(means, 4)));

            % Deliberately wrong joint structure with exactly right marginals:
            % every correlation keeps its own draws, in an order shuffled
            % independently of the other five. Every marginal check passes;
            % the triangle statistic does not.
            shuffled = H;
            stream = localStream(151656);
            for i = 1:3
                for j = i + 1:4
                    order = randperm(stream, n);
                    shuffled.cor_id(i, j, :) = H.cor_id(i, j, order);
                    shuffled.cor_id(j, i, :) = H.cor_id(i, j, order);
                end
            end
            report = localMarginalReport(shuffled, PsyRATGamma1516Prior.shippedSpec());
            isPerson = startsWith(report.label, 'cor_id');
            testCase.assertEqual(nnz(isPerson), 6);
            testCase.verifyLessThan(max(report.ks(isPerson)), testCase.criticalValue(n), ...
                'Shuffling must leave the marginals of the correlations unchanged.');
            z = localTriangleStatistics(shuffled.cor_id, 0.04);
            testCase.verifyGreaterThan(min(abs(z)), 10 * limit, ...
                'Correlations with the right marginals and no joint dependence were not detected.');
        end

        function testReferenceTablesReproduceIndependentValues(testCase)
            % The reference CDFs of this file are themselves code. Spot
            % values computed in R on 2026-11-19 guard them: integrate() with
            % relative tolerance 1e-13 for the SD priors, and for the
            % determinant a two-dimensional midpoint rule over the Beta
            % factors (1,500 by 1,500 nodes), which does not use the closed
            % form of localDeterminantCdf.
            cdfAtScale = { ...
                'halft3', 0.35, 0.6790520267; 'halft3', 0.5, 0.7483994826; 'halfnormal', 0.15, 0.6836619092; ...
                'halft3', 0.25, 0.6427992780; 'halft3', 0.30, 0.6596022952; 'halft3', 0.15, 0.6189270002; ...
                'halft3', 0.10, 0.6124637944};
            for k = 1:size(cdfAtScale, 1)
                cdf = localSdCdfTable(cdfAtScale{k, 1}, cdfAtScale{k, 2}, 1);
                testCase.verifyEqual(cdf(cdfAtScale{k, 2}), cdfAtScale{k, 3}, 'AbsTol', 1e-9, ...
                    sprintf('SD reference CDF, %s with scale %g.', cdfAtScale{k, 1}, cdfAtScale{k, 2}));
            end
            testCase.verifyEqual(localDeterminantCdf([0.05 0.1 0.2 0.3 0.5]), ...
                [0.232927 0.396344 0.623657 0.770584 0.928014], 'AbsTol', 5e-6);
            % The 0.999 quantiles that the tail counts use (R: uniroot on
            % integrate, section 9 of the script).
            quantile999 = { ...
                'halft3', 0.35, 1.208987; 'halft3', 0.5, 1.281229; 'halfnormal', 0.15, 0.490209; ...
                'halft3', 0.25, 1.127518; 'halft3', 0.30, 1.173282; 'halft3', 0.15, 0.977932; ...
                'halft3', 0.10, 0.835851};
            for k = 1:size(quantile999, 1)
                cdf = localSdCdfTable(quantile999{k, 1}, quantile999{k, 2}, 1);
                testCase.verifyEqual(localSdQuantile(cdf, 0.999, 1), quantile999{k, 3}, 'AbsTol', 2e-6, ...
                    sprintf('0.999 quantile, %s with scale %g.', quantile999{k, 1}, quantile999{k, 2}));
            end
            % Binomial tail probabilities against values that can be written
            % down, for n = 3 and p = 0.5: P(X <= 1) = 0.5 and P(X >= 1) =
            % 0.875; P(X >= 3) = 0.125; P(X <= 0) = 0.125.
            [pLow, pHigh] = localBinomialTails(1, 3, 0.5);
            testCase.verifyEqual([pLow, pHigh], [0.5, 0.875], 'AbsTol', 1e-12);
            [pLow, pHigh] = localBinomialTails(3, 3, 0.5);
            testCase.verifyEqual([pLow, pHigh], [1, 0.125], 'AbsTol', 1e-12);
            [pLow, pHigh] = localBinomialTails(0, 3, 0.5);
            testCase.verifyEqual([pLow, pHigh], [0.125, 1], 'AbsTol', 1e-12);
            % Closed forms that need no outside value.
            testCase.verifyEqual(localNormalCdf(2, 1.70475, 0.5), 0.7225722571, 'AbsTol', 1e-9);
            % CDF of Beta(2, 2) is 3 * u^2 - 2 * u^3.
            testCase.verifyEqual(localSymmetricBetaCdf(0.25, 2), 3 * 0.25 ^ 2 - 2 * 0.25 ^ 3, 'AbsTol', 1e-12);
        end

        %==================================================================
        % 4. Deliberately wrong configurations (each must fail the check)
        %==================================================================
        function testOccasionSdScaleOfOneQuarterIsDetected(testCase)
            % Scale 0.25 in place of 0.15 on the occasion SDs (the strongest
            % alternative considered for ruling R1). Distance between the
            % two CDFs: 0.237.
            right = PsyRATGamma1516Prior.shippedSpec();
            wrong = right; wrong.sd.occ.scale = [0.25 0.25];
            H = PsyRATGamma1516Prior.drawMany(wrong, localStream(151611), testCase.NDRAWS, 1);
            % Tail counts: mass above the 0.999 quantile 0.044 in place of 0.001.
            testCase.verifyOnlyTheseFail(H, right, localExpect({'sd_occ[1]', 'sd_occ[2]'}, {'sd_occ[1]', 'sd_occ[2]'}));
        end

        function testOmittedQuarticFactorIsDetected(testCase)
            % The sampler without the factor exp(-(sd / c)^4), under the
            % shipped scales. Distances between the plain core and the stated
            % prior: 0.083 for the half-t(3) SDs of scale 0.35 and 0.152 for
            % those of scale 0.5. Tail counts: about 4,080 and 8,300 draws
            % above the 0.999 quantile where 100 are expected.
            %
            % The occasion SDs (half-normal, scale 0.15) must pass both
            % checks: the factor changes their prior by 0.1% of its mass (see
            % the class header), which is the one case where neither check
            % can see the factor and where it does not matter.
            right = PsyRATGamma1516Prior.shippedSpec();
            wrong = right; wrong.tail = Inf;
            H = PsyRATGamma1516Prior.drawMany(wrong, localStream(151612), testCase.NDRAWS, 1);
            halfT = {'sd_id[1]', 'sd_id[2]', 'sd_id[3]', 'sd_id[4]', ...
                'sd_trl[1]', 'sd_trl[2]', 'sd_tid[1]', 'sd_tid[2]', 'sd_oid[1]', 'sd_oid[2]', 'sd_to[1]', 'sd_to[2]'};
            testCase.verifyOnlyTheseFail(H, right, localExpect(halfT, halfT));
        end

        function testOmittedQuarticFactorIsDetectedAtTheRealisticScales(testCase)
            % The same under the realistic-region scales, where the factor
            % matters less. Kolmogorov-Smirnov distances: 0.043 and 0.062 for
            % the person SDs (scales 0.25 and 0.3; must fail), 0.0136 for
            % scale 0.15 (detected in every simulated run, but within four
            % standard deviations of the critical value, so not asserted
            % here), and 0.0050 for the trial-by-occasion SD at scale 0.10
            % (not detectable). The tail count detects the omission on all
            % twelve half-t SDs: 2,040, 2,970, 733, and 359 draws above the
            % 0.999 quantile where 100 are expected, the last being the
            % trial-by-occasion SD that the Kolmogorov-Smirnov check misses.
            right = PsyRATGamma1516Prior.realisticSpec();
            wrong = right; wrong.tail = Inf;
            H = PsyRATGamma1516Prior.drawMany(wrong, localStream(151616), testCase.NDRAWS, 1);
            person = {'sd_id[1]', 'sd_id[2]', 'sd_id[3]', 'sd_id[4]'};
            other = {'sd_trl[1]', 'sd_trl[2]', 'sd_tid[1]', 'sd_tid[2]', 'sd_oid[1]', 'sd_oid[2]', 'sd_to[1]', 'sd_to[2]'};
            testCase.verifyOnlyTheseFail(H, right, localExpect(person, [person other], other, {}));
        end

        function testLkjShapeTwoIsDetected(testCase)
            % LKJ(2) in place of LKJ(1). Distances: 0.096 for the single
            % correlation of a 2 x 2 block (Beta(2, 2) against uniform),
            % 0.054 for a correlation of the 4 x 4 block (Beta(3, 3) against
            % Beta(2, 2)), and 0.36 for the determinant.
            right = PsyRATGamma1516Prior.shippedSpec();
            wrong = right; wrong.lkj = 2;
            H = PsyRATGamma1516Prior.drawMany(wrong, localStream(151613), testCase.NDRAWS, 1);
            correlations = {'cor_id[1,2]', 'cor_id[1,3]', 'cor_id[1,4]', 'cor_id[2,3]', 'cor_id[2,4]', 'cor_id[3,4]', ...
                'cor_trl[1,2]', 'cor_occ[1,2]', 'cor_tid[1,2]', 'cor_oid[1,2]', 'cor_to[1,2]'};
            testCase.verifyOnlyTheseFail(H, right, localExpect(correlations, {}));
            ks = localKs(localDeterminant4(H.cor_id), localDeterminantCdfTable());
            testCase.verifyGreaterThan(ks, testCase.criticalValue(testCase.NDRAWS), ...
                'The determinant check did not detect LKJ(2).');
            % The mean product around a triangle of variables is 1/49 under
            % LKJ(2) and 1/25 under LKJ(1): about 70 standard errors apart.
            z = localTriangleStatistics(H.cor_id, 0.04);
            testCase.verifyGreaterThan(min(abs(z)), localNormalCritical(0.001 / 4), ...
                'The triangle statistic did not detect LKJ(2).');
        end

        function testSwappedSdCoreIsDetected(testCase)
            % A half-t(3) core replaced by a half-normal core of the same
            % scale (trial SDs, scale 0.35; distance 0.039), and the reverse
            % on the occasion SDs (distance 0.087). The quartic factor is
            % kept in both.
            right = PsyRATGamma1516Prior.shippedSpec();
            wrong = right; wrong.sd.trl.family = 'halfnormal'; wrong.sd.occ.family = 'halft3';
            H = PsyRATGamma1516Prior.drawMany(wrong, localStream(151614), testCase.NDRAWS, 1);
            % Tail counts: about 4 draws above the 0.999 quantile for the
            % trial SDs and about 3,400 for the occasion SDs, where 100 are
            % expected.
            swapped = {'sd_trl[1]', 'sd_trl[2]', 'sd_occ[1]', 'sd_occ[2]'};
            testCase.verifyOnlyTheseFail(H, right, localExpect(swapped, swapped));
        end

        function testSwappedPersonScalesAndCoefficientScalesAreDetected(testCase)
            % Wiring errors that a marginal check must also see: the person
            % log-mean and log-SD scales exchanged (0.35 and 0.5; distance
            % 0.10), and the moderator coefficient SDs of the two submodels
            % exchanged (0.5 and 0.25; distance 0.16).
            right = PsyRATGamma1516Prior.shippedSpec();
            wrong = right; wrong.sd.id.scale = [0.5 0.5 0.35 0.35]; wrong.slope_sd = [0.25 0.25 0.5 0.5];
            H = PsyRATGamma1516Prior.drawMany(wrong, localStream(151615), testCase.NDRAWS, 1);
            % Tail counts: about 229 draws above the 0.999 quantile for the
            % SDs drawn with the larger scale (must fail). For the SDs drawn
            % with the smaller scale about 43 are expected, which the count
            % rejects with probability 0.99; that outcome is not asserted.
            testCase.verifyOnlyTheseFail(H, right, localExpect( ...
                {'sd_id[1]', 'sd_id[2]', 'sd_id[3]', 'sd_id[4]', 'b_dim[1]', 'b_dim[2]', 'b_sigma_dim[1]', 'b_sigma_dim[2]'}, ...
                {'sd_id[1]', 'sd_id[2]'}, {}, {'sd_id[3]', 'sd_id[4]'}));
        end

        %==================================================================
        % 5. Log density
        %==================================================================
        function testSdLogDensityIsNormalizedAndHasTheStatedKernel(testCase)
            for spec = {PsyRATGamma1516Prior.shippedSpec(), PsyRATGamma1516Prior.realisticSpec()}
                blocks = fieldnames(spec{1}.sd);
                for b = 1:numel(blocks)
                    one = spec{1}.sd.(blocks{b});
                    for k = 1:numel(one.scale)
                        density = @(s) exp(PsyRATGamma1516Prior.sdLogDensity(s, one.family, one.scale(k), spec{1}.tail));
                        mass = integral(density, 0, 5.3 * spec{1}.tail, 'Waypoints', one.scale(k) * [0.5 1 2 4], ...
                            'RelTol', 1e-11, 'AbsTol', 0);
                        testCase.verifyEqual(mass, 1, 'AbsTol', 1e-9, sprintf('SD prior of block %s does not integrate to 1.', blocks{b}));
                        % Same kernel as the reference states, up to a constant.
                        s = one.scale(k) * [0.1 0.5 1 2 3]';
                        gap = PsyRATGamma1516Prior.sdLogDensity(s, one.family, one.scale(k), spec{1}.tail) ...
                            - log(localSdKernel(s, one.family, one.scale(k), spec{1}.tail));
                        testCase.verifyLessThan(max(gap) - min(gap), 1e-12);
                    end
                end
            end
            % Without the factor the normalizers are closed forms.
            testCase.verifyEqual(PsyRATGamma1516Prior.sdLogDensity(0.2, 'halfnormal', 0.15, Inf), ...
                log(2) - 0.5 * log(2 * pi) - log(0.15) - 0.2 ^ 2 / (2 * 0.15 ^ 2), 'AbsTol', 1e-12);
            % Density of |t| with 3 degrees of freedom and scale a, from the
            % Student t density: 2 * gamma(2) / (gamma(1.5) * sqrt(3 * pi) * a)
            % * (1 + (s / a)^2 / 3)^(-2); at s = a the last factor is (4 / 3)^(-2).
            testCase.verifyEqual(PsyRATGamma1516Prior.sdLogDensity(0.35, 'halft3', 0.35, Inf), ...
                log(2) + gammaln(2) - gammaln(1.5) - 0.5 * log(3 * pi) - log(0.35) - 2 * log(4 / 3), 'AbsTol', 1e-12);
            testCase.verifyEqual(PsyRATGamma1516Prior.sdLogDensity(-0.1, 'halft3', 0.35, 1), -Inf);
        end

        function testLkjNormalizerEqualsKnownVolumes(testCase)
            % Volume of the set of correlation matrices: 2 (one correlation
            % on (-1, 1)), pi^2 / 2 for 3 x 3, and 32 * pi^2 / 27 for 4 x 4
            % (the last is also confirmed by the brute-force acceptance rate
            % above). With shape 2 and K = 2 the integral of 1 - r^2 is 4 / 3.
            testCase.verifyEqual(PsyRATGamma1516Prior.lkjLogNormalizer(2, 1), log(2), 'AbsTol', 1e-12);
            testCase.verifyEqual(PsyRATGamma1516Prior.lkjLogNormalizer(3, 1), log(pi ^ 2 / 2), 'AbsTol', 1e-12);
            testCase.verifyEqual(PsyRATGamma1516Prior.lkjLogNormalizer(4, 1), log(32 * pi ^ 2 / 27), 'AbsTol', 1e-12);
            testCase.verifyEqual(PsyRATGamma1516Prior.lkjLogNormalizer(2, 2), log(4 / 3), 'AbsTol', 1e-12);
        end

        function testLogDensityAtThePriorCenterEqualsAHandComputation(testCase)
            % At the median set every coefficient sits at its prior mean and
            % every correlation matrix is the identity, so two of the three
            % parts have values that can be written down.
            spec = PsyRATGamma1516Prior.shippedSpec();
            h = PsyRATGamma1516Prior.medianSet(spec, 1);
            out = PsyRATGamma1516Prior.logDensity(h, spec);
            % Eight normal densities at their means: six with SD 0.5, two with SD 0.25.
            testCase.verifyEqual(out.coefficients, -6 * log(0.5) - 2 * log(0.25) - 8 * 0.5 * log(2 * pi), 'AbsTol', 1e-12);
            % Uniform densities over the correlation matrices: one 4 x 4 block and five 2 x 2 blocks.
            testCase.verifyEqual(out.lkj, -log(32 * pi ^ 2 / 27) - 5 * log(2), 'AbsTol', 1e-12);
            testCase.verifyEqual(out.total, out.coefficients + out.sd + out.lkj, 'AbsTol', 1e-12);
            testCase.verifyEqual(out.sd, sum(out.sdByBlock, 2), 'AbsTol', 1e-12);
        end

        function testLogDensityAgreesWithTheDensityReferenceOnSharedTerms(testCase)
            % The density reference helper evaluates the hyperprior kernel
            % inside compare (its local function localHyper). It does not
            % return the kernel, but it returns, for every draw, the given
            % log density minus the sum of all its terms. Calling it twice
            % on the same draws with two prior structs that differ only in
            % the hyperprior isolates the difference of the two kernels:
            %   SD part    reference prior against a flat one (half-normal
            %              cores of infinite scale and an infinite tail
            %              constant, whose kernel is exactly 0);
            %   LKJ part   shape 1 against shape 3, whose kernels differ by
            %              -2 * log det R per block.
            % The helper's log density must reproduce both, draw by draw, up
            % to an additive constant (the reference omits normalizers).
            % The comparison calls PsyRATGammaDifftrtDensityReference on
            % purpose; that helper calls no production function in compare.
            for spec = {PsyRATGamma1516Prior.shippedSpec(), PsyRATGamma1516Prior.realisticSpec()}
                [d, names, x, H, rows] = localReferenceInput(spec{1}, 151621);
                reference = localReferencePrior(spec{1});
                flat = reference; flat.tail = Inf;
                for block = fieldnames(flat.sd)'
                    flat.sd.(block{1}) = struct('family', 'halfnormal', 'scale', Inf(size(reference.sd.(block{1}).scale)));
                end
                otherShape = reference; otherShape.lkj = 3;
                lp = zeros(size(x, 1), 1);
                base = PsyRATGammaDifftrtDensityReference.compare(d, names, x, lp, reference);
                testCase.assertEqual(base.rows, rows, 'The reference did not evaluate the rows that hold the draws.');
                noSd = PsyRATGammaDifftrtDensityReference.compare(d, names, x, lp, flat);
                shape3 = PsyRATGammaDifftrtDensityReference.compare(d, names, x, lp, otherShape);
                testCase.assertTrue(all(isfinite(base.differences)) && all(isfinite(noSd.differences)) && all(isfinite(shape3.differences)));
                referenceSdKernel = noSd.differences - base.differences;          % SD kernel of the reference prior
                referenceLkjChange = shape3.differences - base.differences;       % LKJ kernel, shape 1 minus shape 3

                mine = PsyRATGamma1516Prior.logDensity(H, spec{1});
                spec3 = spec{1}; spec3.lkj = 3;
                mine3 = PsyRATGamma1516Prior.logDensity(H, spec3);
                centered = @(v) v - v(1);
                testCase.verifyEqual(centered(mine.sd), centered(referenceSdKernel), 'AbsTol', 1e-8, ...
                    'The SD part of the log density differs from the kernel of the density reference.');
                testCase.verifyEqual(centered(mine.lkj - mine3.lkj), centered(referenceLkjChange), 'AbsTol', 1e-8, ...
                    'The LKJ part of the log density does not change with the shape as the density reference does.');
                % The kernels vary across the draws, so agreement is not trivial.
                testCase.verifyGreaterThan(max(referenceSdKernel) - min(referenceSdKernel), 1);
                testCase.verifyGreaterThan(max(referenceLkjChange) - min(referenceLkjChange), 1);

                % The comparison must be able to fail: an evaluator with the
                % occasion scale 0.25, or without the quartic factor,
                % disagrees with the reference.
                wrongScale = spec{1}; wrongScale.sd.occ.scale = [0.25 0.25];
                wrongTail = spec{1}; wrongTail.tail = Inf;
                for wrong = {wrongScale, wrongTail}
                    other = PsyRATGamma1516Prior.logDensity(H, wrong{1});
                    testCase.verifyGreaterThan(max(abs(centered(other.sd) - centered(referenceSdKernel))), 1e-3, ...
                        'A wrong evaluator was not distinguished from the reference.');
                end
            end
        end

        %==================================================================
        % 6. Medians, determinism, and refused inputs
        %==================================================================
        function testMedianSetHoldsThePriorMedians(testCase)
            % SD medians computed in R on 2026-11-19 (uniroot on integrate(),
            % tolerance 1e-13). The half-normal(0, 0.15) value also appears
            % as 0.101 in Table 10 of EVIDENCE_MEMO_R1_R3.md.
            shipped = PsyRATGamma1516Prior.medianSet(PsyRATGamma1516Prior.shippedSpec(), 2);
            testCase.verifyEqual(shipped.sd_id, [0.2334990070 0.2334990070 0.2951084320 0.2951084320], 'AbsTol', 1e-8);
            testCase.verifyEqual(shipped.sd_occ, [0.1009981166 0.1009981166], 'AbsTol', 1e-8);
            testCase.verifyEqual(shipped.sd_to, [0.2334990070 0.2334990070], 'AbsTol', 1e-8);
            realistic = PsyRATGamma1516Prior.medianSet(PsyRATGamma1516Prior.realisticSpec(), 1);
            testCase.verifyEqual(realistic.sd_id, [0.1786228735 0.1786228735 0.2075369066 0.2075369066], 'AbsTol', 1e-8);
            testCase.verifyEqual(realistic.sd_trl, [0.1124043109 0.1124043109], 'AbsTol', 1e-8);
            testCase.verifyEqual(realistic.sd_to, [0.0759398497 0.0759398497], 'AbsTol', 1e-8);
            testCase.verifyEqual(realistic.sd_occ, [0.1009981166 0.1009981166], 'AbsTol', 1e-8);
            testCase.verifyEqual(realistic.b, [1.70475 1.70475]);
            testCase.verifyEqual(realistic.b_sigma, [0.606136 0.606136]);
            testCase.verifyEqual(realistic.b_dim, [0 0]);
            testCase.verifyEqual(shipped.b_sigma_dim, zeros(1, 6));
            testCase.verifyEqual(realistic.cor_id, eye(4));
            testCase.verifyEqual(realistic.cor_to, eye(2));
        end

        function testDrawsAreDeterministicAndLeaveTheGlobalStreamAlone(testCase)
            spec = PsyRATGamma1516Prior.realisticSpec();
            globalStream = RandStream.getGlobalStream();
            before = globalStream.State;
            first = PsyRATGamma1516Prior.drawMany(spec, localStream(151631), 200, 2);
            second = PsyRATGamma1516Prior.drawMany(spec, localStream(151631), 200, 2);
            other = PsyRATGamma1516Prior.drawMany(spec, localStream(151632), 200, 2);
            single = PsyRATGamma1516Prior.draw(spec, localStream(151631), 2);
            again = PsyRATGamma1516Prior.draw(spec, localStream(151631), 2);
            PsyRATGamma1516Prior.medianSet(spec, 1);
            PsyRATGamma1516Prior.logDensity(first, spec);
            testCase.verifyEqual(globalStream.State, before, 'The global random stream was used.');
            testCase.verifyTrue(isequal(first, second), 'The same seed gave different draws.');
            testCase.verifyFalse(isequal(first.sd_id, other.sd_id), 'Different seeds gave the same draws.');
            testCase.verifyTrue(isequal(single, again));
            % One moderator fewer changes only the moderator coefficients:
            % the intercepts are drawn first and do not depend on it.
            fewer = PsyRATGamma1516Prior.drawMany(spec, localStream(151631), 200, 1);
            testCase.verifyEqual(fewer.b, first.b);
            testCase.verifyEqual(fewer.b_sigma, first.b_sigma);
        end

        function testInvalidInputsAreRefused(testCase)
            good = PsyRATGamma1516Prior.shippedSpec();
            stream = localStream(151641);
            bad = good; bad.sd.trl.family = 'cauchy';
            testCase.verifyError(@() PsyRATGamma1516Prior.drawMany(bad, stream, 10, 1), 'PsyRATGamma1516Prior:spec');
            bad = good; bad.sd.occ.scale = [0.15 -0.15];
            testCase.verifyError(@() PsyRATGamma1516Prior.drawMany(bad, stream, 10, 1), 'PsyRATGamma1516Prior:spec');
            bad = good; bad.sd.id.scale = [0.35 0.35];
            testCase.verifyError(@() PsyRATGamma1516Prior.drawMany(bad, stream, 10, 1), 'PsyRATGamma1516Prior:spec');
            bad = good; bad.lkj = 0;
            testCase.verifyError(@() PsyRATGamma1516Prior.drawMany(bad, stream, 10, 1), 'PsyRATGamma1516Prior:spec');
            bad = good; bad.tail = 0;
            testCase.verifyError(@() PsyRATGamma1516Prior.drawMany(bad, stream, 10, 1), 'PsyRATGamma1516Prior:spec');
            bad = rmfield(good, 'slope_sd');
            testCase.verifyError(@() PsyRATGamma1516Prior.logDensity(PsyRATGamma1516Prior.medianSet(good, 1), bad), 'PsyRATGamma1516Prior:spec');
            % No stream object, a wrong number of moderators, a wrong count.
            testCase.verifyError(@() PsyRATGamma1516Prior.drawMany(good, 12345, 10, 1), 'PsyRATGamma1516Prior:stream');
            testCase.verifyError(@() PsyRATGamma1516Prior.drawMany(good, stream, 10, 3), 'PsyRATGamma1516Prior:moderators');
            testCase.verifyError(@() PsyRATGamma1516Prior.drawMany(good, stream, 0, 1), 'PsyRATGamma1516Prior:count');
            testCase.verifyError(@() PsyRATGamma1516Prior.gammaUnit(stream, [1 0 2]), 'PsyRATGamma1516Prior:shape');
            testCase.verifyError(@() PsyRATGamma1516Prior.gammaUnit(12345, 1), 'PsyRATGamma1516Prior:stream');
            % A priors struct without the fields of analyses 15 and 16, and bad centers.
            testCase.verifyError(@() PsyRATGamma1516Prior.specFromPriors(struct('gamma', struct('mu_sd', 0.5)), [1 1 0 0]), ...
                'PsyRATGamma1516Prior:priors');
            % (psyrat_default_priors only supplies a complete priors struct
            % here; this line is not a comparison with production.)
            testCase.verifyError(@() PsyRATGamma1516Prior.specFromPriors(psyrat_default_priors(), [1 1 0]), ...
                'PsyRATGamma1516Prior:centers');
            % A correlation matrix that is not positive definite has no density.
            h = PsyRATGamma1516Prior.medianSet(good, 1); h.cor_trl = [1 1.2; 1.2 1];
            spec2 = good; spec2.lkj = 2;
            testCase.verifyError(@() PsyRATGamma1516Prior.logDensity(h, spec2), 'PsyRATGamma1516Prior:correlation');
        end
    end

    methods
        function critical = criticalValue(testCase, n)
            % Kolmogorov-Smirnov critical value for n draws at the level of
            % one comparison (see the class header).
            critical = sqrt(log(2 / (testCase.FAMILY_LEVEL / testCase.NCOMPARISONS)) / (2 * n));
        end

        function verifyAllMarginalsPass(testCase, H, spec)
            % The check of A4: every marginal against its reference CDF, and
            % for every SD the number of draws above the 0.999 quantile of
            % its prior.
            report = localMarginalReport(H, spec);
            testCase.assertEqual(numel(report.label), 25 + 4 + 2 * H.kdim, 'The report does not cover every hyperparameter.');
            testCase.assertEqual(nnz(~isnan(report.tailCount)), 14, 'The report does not count the tail of every SD.');
            critical = testCase.criticalValue(H.n);
            for k = 1:numel(report.label)
                testCase.verifyLessThan(report.ks(k), critical, ...
                    sprintf('%s does not follow its prior (%s configuration).', report.label{k}, spec.name));
                if ~isnan(report.tailCount(k))
                    testCase.verifyGreaterThanOrEqual(report.tailP(k), testCase.TAIL_LEVEL / 2, ...
                        sprintf('%s has %d draws above the 0.999 quantile of its prior, where about %d are expected (%s configuration).', ...
                        report.label{k}, report.tailCount(k), round(0.001 * H.n), spec.name));
                end
            end
        end

        function verifyOnlyTheseFail(testCase, H, rightSpec, expected)
            % The same check, applied to draws from a deliberately wrong
            % configuration. EXPECTED comes from localExpect: the marginals
            % that must fail the Kolmogorov-Smirnov comparison, those that
            % must fail the tail count, and for each of the two the marginals
            % whose outcome is not asserted (the wrong configuration moves
            % them by an amount near the limit of the check). Every other
            % marginal must still pass, so that a failure points at the
            % defect and not at the check.
            report = localMarginalReport(H, rightSpec);
            critical = testCase.criticalValue(H.n);
            named = [expected.ks, expected.tail, expected.ksEither, expected.tailEither];
            for k = 1:numel(named)
                testCase.assertTrue(any(strcmp(report.label, named{k})), ...
                    sprintf('The report has no marginal named %s.', named{k}));
            end
            for k = 1:numel(report.label)
                name = report.label{k};
                if any(strcmp(name, expected.ks))
                    testCase.verifyGreaterThan(report.ks(k), critical, ...
                        sprintf('The wrong configuration was not detected in %s (Kolmogorov-Smirnov).', name));
                elseif ~any(strcmp(name, expected.ksEither))
                    testCase.verifyLessThan(report.ks(k), critical, ...
                        sprintf('%s failed although the wrong configuration does not touch it (Kolmogorov-Smirnov).', name));
                end
                if isnan(report.tailCount(k)), continue; end
                if any(strcmp(name, expected.tail))
                    testCase.verifyLessThan(report.tailP(k), testCase.TAIL_LEVEL / 2, ...
                        sprintf('The wrong configuration was not detected in %s (tail count %d).', name, report.tailCount(k)));
                elseif ~any(strcmp(name, expected.tailEither))
                    testCase.verifyGreaterThanOrEqual(report.tailP(k), testCase.TAIL_LEVEL / 2, ...
                        sprintf('%s failed although the wrong configuration does not touch it (tail count %d).', name, report.tailCount(k)));
                end
            end
        end
    end
end

%==========================================================================
% local functions: streams, files, and expectations
%==========================================================================
function stream = localStream(seed)
% A stream of the generator type that the campaign uses ('mrg32k3a'), for one
% seed. It is the stream that PsyRATGamma1516Generator.makeStream gives the
% role 'hyperparameters' (member 2 of a family of 4), written out here so
% that this class does not depend on the generator helper.
stream = RandStream.create('mrg32k3a', 'NumStreams', 4, 'StreamIndices', 2, 'Seed', seed);
end

function lines = localFileLines(file)
% The lines of a text file, without line terminators.
lines = regexp(fileread(file), '\r?\n', 'split');
end

function pattern = localPriorStatementPattern()
% Regular expression that finds, in the text of the plain program, every line
% that states a prior on an SD, on a correlation factor, or on a coefficient.
pattern = ['^\s*(sd_[a-z]+(\[[0-9]+\])?|L_[a-z]+|b|b_sigma|b_dim|b_sigma_dim)\s*~' ... % sd_x ~ ..., L_x ~ ..., b ~ ...
    '|^\s*target \+= -dot_self\(square\(sd_'];                                         % quartic tail factor
end

function expected = localExpectedStatements(spec, nlines)
% The statement that the hyperparameter table of the helper expects on each
% prior line of the program under the configuration SPEC: a 1 x NLINES cell,
% empty on every other line. A line cited by two rows of the table carries
% the same statement in both.
rows = PsyRATGamma1516Prior.hyperparameterTable(spec);
expected = cell(1, nlines);
for r = 1:numel(rows)
    for k = 1:numel(rows(r).lines)
        expected{rows(r).lines(k)} = rows(r).text{k};
    end
end
end

function [text, changed] = localExpectedProgram(testCase, received, spec)
% The program that is fitted under the configuration SPEC: the statements of
% the hyperparameter table go into RECEIVED, the lines of the plain program,
% and the coordinate stage rewrites the result. CHANGED holds the numbers of
% the lines that differ from RECEIVED.
statements = localExpectedStatements(spec, numel(received));
cited = find(~cellfun(@isempty, statements));
testCase.assertEqual(cited, find(~cellfun(@isempty, regexp(received, localPriorStatementPattern(), 'once'))), ...
    'The table does not cover the prior lines of the program.');
lines = received;
lines(cited) = statements(cited);
changed = find(~strcmp(lines, received));
if isempty(lines{end}), lines(end) = []; end % the text after the last line break
text = [strjoin(psyrat_gamma_trt_cellcoord(lines(:)), newline) newline];
end

function expected = localExpect(ks, tail, ksEither, tailEither)
% What a deliberately wrong configuration must do to the marginal checks:
%   ks, tail              marginals that must fail the Kolmogorov-Smirnov
%                         comparison and the tail count
%   ksEither, tailEither  marginals whose outcome in that check is not
%                         asserted (default: none)
if nargin < 3, ksEither = {}; end
if nargin < 4, tailEither = {}; end
expected = struct();
expected.ks = ks;
expected.tail = tail;
expected.ksEither = ksEither;
expected.tailEither = tailEither;
end

function limit = localNormalCritical(level)
% Two-sided critical value of a standard normal statistic:
% P(|Z| > limit) = erfc(limit / sqrt(2)) = level.
limit = sqrt(2) * erfcinv(level);
end

%==========================================================================
% local functions: Kolmogorov-Smirnov statistics
%==========================================================================
function d = localKs(x, cdf)
% One-sample Kolmogorov-Smirnov statistic: largest distance between the
% empirical CDF of X and the CDF given as a function handle.
x = sort(x(:));
n = numel(x);
F = cdf(x);
d = max(max(F - (0:n - 1)' / n), max((1:n)' / n - F));
end

function d = localKsTwoSample(x, y)
% Two-sample Kolmogorov-Smirnov statistic: largest distance between the two
% empirical CDFs, evaluated at every observation of the pooled sample.
n = numel(x); m = numel(y);
[~, order] = sort([x(:); y(:)]);
fromX = [true(n, 1); false(m, 1)];
fromX = fromX(order);
d = max(abs(cumsum(fromX) / n - cumsum(~fromX) / m));
end

%==========================================================================
% local functions: reference CDFs, written from the densities that the
% reference of check A1 states (PsyRATGammaDifftrtDensityReference,
% localHyper, lines 687 to 711), not from the helper under test
%==========================================================================
function F = localNormalCdf(x, mu, sd)
F = 0.5 * erfc(-(x - mu) ./ (sd * sqrt(2)));
end

function F = localSymmetricBetaCdf(u, a)
% CDF of Beta(a, a) at u in [0, 1]; betainc is the regularized incomplete
% beta function of base MATLAB.
F = betainc(min(max(u, 0), 1), a, a);
end

function k = localSdKernel(s, family, scale, tail)
% Unnormalized SD prior density: the core times the quartic tail factor.
%   half-t(3):   exp(-2 * log(1 + (s / scale)^2 / 3))    (reference line 702)
%   half-normal: exp(-s^2 / (2 * scale^2))               (reference line 703)
%   factor:      exp(-(s / tail)^4)                      (reference line 706)
switch family
    case 'halft3',     k = exp(-2 * log1p((s ./ scale) .^ 2 / 3));
    case 'halfnormal', k = exp(-s .^ 2 ./ (2 * scale ^ 2));
    otherwise, error('TestGamma1516Prior:family', 'Unknown family %s.', family);
end
k = k .* exp(-(s ./ tail) .^ 4);
end

function cdf = localSdCdfTable(family, scale, tail)
% CDF of the SD prior as a function handle, by quadrature.
%
% Composite Simpson rule on a uniform grid from 0 to 5.3 * tail, beyond which
% the factor exp(-(s / tail)^4) is below the smallest positive double. The
% step is scale / 800, so that the fourth-order error of the rule is far
% below 1e-10 (the result was compared with R's adaptive integrate at four
% points per configuration; largest difference 5e-11). The running integral
% is kept at every second node and interpolated with a shape-preserving
% cubic. A finite tail constant is required.
assert(isfinite(tail), 'TestGamma1516Prior:tail', 'The reference CDF needs a finite tail constant.');
upper = 5.3 * tail;
panels = ceil(upper / (scale / 400));          % each panel spans two steps
h = upper / (2 * panels);
grid = (0:2 * panels)' * h;
f = localSdKernel(grid, family, scale, tail);
increments = h / 3 * (f(1:2:end - 2) + 4 * f(2:2:end - 1) + f(3:2:end));
running = [0; cumsum(increments)];
nodes = grid(1:2:end);
values = running / running(end);
cdf = @(x) localInterpolateCdf(nodes, values, x, upper);
end

function F = localInterpolateCdf(nodes, values, x, upper)
F = interp1(nodes, values, min(max(x, 0), upper), 'pchip');
F(x >= upper) = 1;
end

%==========================================================================
% local functions: the 4 x 4 correlation matrix
%==========================================================================
function [r12, r13, r14, r23, r24, r34] = localCorrelations4(R)
% The six correlations of each 4 x 4 page of R, as column vectors.
pick = @(a, b) reshape(R(a, b, :), [], 1);
r12 = pick(1, 2); r13 = pick(1, 3); r14 = pick(1, 4);
r23 = pick(2, 3); r24 = pick(2, 4); r34 = pick(3, 4);
end

function [value, positive] = localDeterminantFromCorrelations(r12, r13, r14, r23, r24, r34)
% Determinant of a 4 x 4 correlation matrix from its six correlations, by
% the Cholesky recursion written out: the determinant is the product of the
% three conditional variances d2, d3, d4, and the matrix is positive
% definite exactly when all three are positive.
d2 = 1 - r12 .^ 2;
l32 = (r23 - r13 .* r12) ./ sqrt(d2);
d3 = 1 - r13 .^ 2 - l32 .^ 2;
l42 = (r24 - r14 .* r12) ./ sqrt(d2);
l43 = (r34 - r14 .* r13 - l42 .* l32) ./ sqrt(max(d3, realmin));
d4 = 1 - r14 .^ 2 - l42 .^ 2 - l43 .^ 2;
positive = d2 > 0 & d3 > 0 & d4 > 0;
value = d2 .* d3 .* d4;
end

function value = localDeterminant4(R)
% Determinants of the pages of R, computed from the correlations and not
% from the Cholesky factors the sampler returns.
[r12, r13, r14, r23, r24, r34] = localCorrelations4(R);
[value, positive] = localDeterminantFromCorrelations(r12, r13, r14, r23, r24, r34);
assert(all(positive), 'TestGamma1516Prior:correlation', 'A sampled correlation matrix is not positive definite.');
end

function value = localSumOfSquares4(R)
[r12, r13, r14, r23, r24, r34] = localCorrelations4(R);
value = r12 .^ 2 + r13 .^ 2 + r14 .^ 2 + r23 .^ 2 + r24 .^ 2 + r34 .^ 2;
end

function [determinant, squares, fraction, candidates] = localBruteForceUniform(stream, candidates)
% Uniform draws over positive definite 4 x 4 correlation matrices by
% rejection from the cube (-1, 1)^6: no vine, no Beta, no Gamma.
r = 2 * rand(stream, candidates, 6) - 1;
[value, positive] = localDeterminantFromCorrelations(r(:, 1), r(:, 2), r(:, 3), r(:, 4), r(:, 5), r(:, 6));
determinant = value(positive);
squares = sum(r(positive, :) .^ 2, 2);
fraction = mean(positive);
end

function F = localDeterminantCdf(x)
% P(det R <= x) for R uniform over 4 x 4 correlation matrices (LKJ(1)).
%
% Derivation. With the partial correlations z(j, i) of Lewandowski,
% Kurowicka, and Joe (2009), det R is the product of 1 - z(j, i)^2 over the
% six pairs, the z are independent, and under LKJ(1) with K = 4 the factor
% 1 - z(j, i)^2 has a Beta(beta_j, 1/2) distribution with beta = 2, 1.5, 1
% for j = 1, 2, 3. Grouping the factors by the second index i and using
% Beta(a, b) * Beta(a + b, c) = Beta(a, b + c) for independent factors gives
%   det R = A * B * C,  A ~ Beta(1, 1.5),  B ~ Beta(1.5, 1),  C ~ Beta(2, 0.5),
% independent. P(A > t) = (1 - t)^1.5 and B = W^(2/3) with W uniform, so
%   J(k) = P(A * B > k) = integral over w in (0, 1) of (1 - min(1, k * w^(-2/3)))^1.5
%        = (1 - k)^1.5 - 3 * k * sqrt(1 - k) + 3 * k^1.5 * atan(sqrt((1 - k) / k)),  0 < k < 1,
% and J(k) = 0 for k >= 1. C has density 0.75 * c / sqrt(1 - c); with
% c = 1 - s^2 that is 1.5 * (1 - s^2) ds on (0, 1). Therefore
%   P(det R <= x) = integral over s in (0, 1) of (1 - J(x / (1 - s^2))) * 1.5 * (1 - s^2).
% The integrand has a kink where x = 1 - s^2, given to the integrator as a
% waypoint. Checked in R against a two-dimensional midpoint rule that does
% not use J, against four million simulated products, and against the
% brute-force uniform sample (agreement to 1e-6, 2.5e-4, and 0.003).
F = zeros(size(x));
for k = 1:numel(x)
    if x(k) <= 0
        F(k) = 0;
    elseif x(k) >= 1
        F(k) = 1;
    else
        integrand = @(s) (1 - localProductTail(x(k) ./ (1 - s .^ 2))) .* 1.5 .* (1 - s .^ 2);
        F(k) = integral(integrand, 0, 1, 'Waypoints', sqrt(1 - x(k)), 'RelTol', 1e-10, 'AbsTol', 1e-12);
    end
end
end

function J = localProductTail(k)
% J(k) = P(A * B > k) of localDeterminantCdf, elementwise.
J = zeros(size(k));
inside = k < 1;
kk = k(inside);
J(inside) = (1 - kk) .^ 1.5 - 3 * kk .* sqrt(1 - kk) + 3 * kk .^ 1.5 .* atan(sqrt((1 - kk) ./ kk));
end

function cdf = localDeterminantCdfTable()
% The determinant CDF as a function handle: evaluated on 401 nodes and
% interpolated with a shape-preserving cubic. The nodes are the squares of an
% even grid, so that they are dense near 0, where the CDF rises fastest
% (spacing 6e-6 at 0 and 0.005 at 1).
nodes = linspace(0, 1, 401)' .^ 2;
values = localDeterminantCdf(nodes);
cdf = @(x) interp1(nodes, values, min(max(x, 0), 1), 'pchip');
end

%==========================================================================
% local functions: the marginal report (check A4)
%==========================================================================
function report = localMarginalReport(H, spec)
% For every marginal of the batch H: the Kolmogorov-Smirnov statistic against
% the reference CDF that SPEC implies and, for the SDs, the number of draws
% above the 0.999 quantile of that reference with the smaller of its two
% binomial tail probabilities (NaN for the other quantities). Labels use
% Stan's names and indices.
label = {}; ks = []; tailCount = []; tailP = [];
center = reshape(spec.center, 1, 4); interceptSd = reshape(spec.intercept_sd, 1, 4); slopeSd = reshape(spec.slope_sd, 1, 4);
for e = 1:2
    label{end + 1} = sprintf('b[%d]', e); %#ok<AGROW>
    ks(end + 1) = localKs(H.b(:, e), @(x) localNormalCdf(x, center(e), interceptSd(e))); %#ok<AGROW>
    label{end + 1} = sprintf('b_sigma[%d]', e); %#ok<AGROW>
    ks(end + 1) = localKs(H.b_sigma(:, e), @(x) localNormalCdf(x, center(e + 2), interceptSd(e + 2))); %#ok<AGROW>
end
for k = 1:H.kdim
    e = 1 + mod(k - 1, 2);                 % Stan interleaves the events: element 2 * j - 2 + e
    label{end + 1} = sprintf('b_dim[%d]', k); %#ok<AGROW>
    ks(end + 1) = localKs(H.b_dim(:, k), @(x) localNormalCdf(x, 0, slopeSd(e))); %#ok<AGROW>
    label{end + 1} = sprintf('b_sigma_dim[%d]', k); %#ok<AGROW>
    ks(end + 1) = localKs(H.b_sigma_dim(:, k), @(x) localNormalCdf(x, 0, slopeSd(e + 2))); %#ok<AGROW>
end
tailCount = NaN(size(ks)); tailP = NaN(size(ks));
blocks = {'id', 'trl', 'occ', 'tid', 'oid', 'to'}; dims = [4 2 2 2 2 2];
for b = 1:numel(blocks)
    one = spec.sd.(blocks{b});
    sd = H.(['sd_' blocks{b}]);
    for k = 1:dims(b)
        cdf = localSdCdfTable(one.family, one.scale(k), spec.tail);
        label{end + 1} = sprintf('sd_%s[%d]', blocks{b}, k); %#ok<AGROW>
        ks(end + 1) = localKs(sd(:, k), cdf); %#ok<AGROW>
        % Tail count: draws above the point where the stated prior has 0.001 of its mass.
        threshold = localSdQuantile(cdf, 0.999, spec.tail);
        count = sum(sd(:, k) > threshold);
        [pLow, pHigh] = localBinomialTails(count, numel(sd(:, k)), 0.001);
        tailCount(end + 1) = count; %#ok<AGROW>
        tailP(end + 1) = min(pLow, pHigh); %#ok<AGROW>
    end
    % Under LKJ(eta) in dimension K every correlation r has (r + 1) / 2
    % distributed Beta(eta - 1 + K / 2, eta - 1 + K / 2).
    R = H.(['cor_' blocks{b}]);
    a = spec.lkj - 1 + dims(b) / 2;
    for i = 1:dims(b) - 1
        for j = i + 1:dims(b)
            label{end + 1} = sprintf('cor_%s[%d,%d]', blocks{b}, i, j); %#ok<AGROW>
            r = reshape(R(i, j, :), [], 1);
            ks(end + 1) = localKs((r + 1) / 2, @(u) localSymmetricBetaCdf(u, a)); %#ok<AGROW>
            tailCount(end + 1) = NaN; tailP(end + 1) = NaN; %#ok<AGROW>
        end
    end
end
report = struct('label', {label}, 'ks', ks, 'tailCount', tailCount, 'tailP', tailP);
end

function x = localSdQuantile(cdf, p, tail)
% The point at which the reference CDF of an SD prior equals P. The CDF is 0
% at 0 and 1 at 5.3 * tail, so the bracket holds exactly one root.
x = fzero(@(s) cdf(s) - p, [0, 5.3 * tail]);
end

function [pLow, pHigh] = localBinomialTails(count, n, p)
% P(X <= count) and P(X >= count) for X ~ Binomial(n, p), through the
% regularized incomplete beta function of base MATLAB:
% P(X >= c) = I_p(c, n - c + 1) for c >= 1.
if count <= 0
    pHigh = 1;
else
    pHigh = betainc(p, count, n - count + 1);
end
if count >= n
    pLow = 1;
else
    pLow = betainc(p, count + 1, n - count, 'upper');
end
end

%==========================================================================
% local functions: joint structure across quantities
%==========================================================================
function [X, label] = localQuantityMatrix(H)
% Every scalar quantity of the batch H as one column: 4 intercepts, 2 * kdim
% moderator coefficients, 14 SDs, and 11 correlations (41 columns with two
% moderators), with Stan's names.
X = [H.b, H.b_sigma, H.b_dim, H.b_sigma_dim];
label = [arrayfun(@(e) sprintf('b[%d]', e), 1:2, 'UniformOutput', false), ...
    arrayfun(@(e) sprintf('b_sigma[%d]', e), 1:2, 'UniformOutput', false), ...
    arrayfun(@(k) sprintf('b_dim[%d]', k), 1:H.kdim, 'UniformOutput', false), ...
    arrayfun(@(k) sprintf('b_sigma_dim[%d]', k), 1:H.kdim, 'UniformOutput', false)];
blocks = {'id', 'trl', 'occ', 'tid', 'oid', 'to'}; dims = [4 2 2 2 2 2];
for b = 1:numel(blocks)
    X = [X, H.(['sd_' blocks{b}])]; %#ok<AGROW>
    label = [label, arrayfun(@(k) sprintf('sd_%s[%d]', blocks{b}, k), 1:dims(b), 'UniformOutput', false)]; %#ok<AGROW>
end
for b = 1:numel(blocks)
    R = H.(['cor_' blocks{b}]);
    for i = 1:dims(b) - 1
        for j = i + 1:dims(b)
            X = [X, reshape(R(i, j, :), [], 1)]; %#ok<AGROW>
            label{end + 1} = sprintf('cor_%s[%d,%d]', blocks{b}, i, j); %#ok<AGROW>
        end
    end
end
end

function [worst, pair, npairs, C] = localRankCorrelations(X, label)
% Spearman rank correlation of every pair of columns of X: the largest
% absolute value, the names of the pair that has it, the number of pairs, and
% the whole matrix. Ranks come from sorting (the draws are continuous, so
% there are no ties).
[n, k] = size(X);
ranks = zeros(n, k);
for j = 1:k
    [~, order] = sort(X(:, j));
    ranks(order, j) = (1:n)';
end
C = corrcoef(ranks);
above = triu(true(k), 1);                 % each pair once
values = abs(C(above));
[worst, at] = max(values);
[rowIndex, columnIndex] = find(above);
pair = sprintf('%s and %s', label{rowIndex(at)}, label{columnIndex(at)});
npairs = nnz(above);
end

function D = localAbsoluteDeviations(X)
% Absolute deviation of every value from the median of its column: the "size"
% of a quantity about its center, whatever its distribution.
D = abs(X - median(X, 1));
end

function [z, means] = localTriangleStatistics(R, reference)
% For each of the four triangles of variables (i, j, k) of a 4 x 4 correlation
% matrix: the mean over draws of r_ij * r_ik * r_jk, and its distance from
% REFERENCE in standard errors of that mean.
[r12, r13, r14, r23, r24, r34] = localCorrelations4(R);
products = [r12 .* r13 .* r23, r12 .* r14 .* r24, r13 .* r14 .* r34, r23 .* r24 .* r34];
n = size(products, 1);
means = mean(products, 1);
z = (means - reference) ./ (std(products, 0, 1) / sqrt(n));
end

%==========================================================================
% local functions: input for the density reference helper
%==========================================================================
function reference = localReferencePrior(spec)
% A prior struct in the form PsyRATGammaDifftrtDensityReference.compare
% reads, in cell-coordinate mode, with the constants of SPEC. The field
% information is a constant of the program's parameterization (11 per
% observation), not of the prior.
reference = struct('center', spec.center, 'intercept_sd', spec.intercept_sd, 'slope_sd', spec.slope_sd, ...
    'lkj', spec.lkj, 'tail', spec.tail, 'information', 11, 'sd', spec.sd, ...
    'coordinates', 'cell', 'cell_origin', 'centers');
end

function [d, names, x, H, rows] = localReferenceInput(spec, seed)
% A small design and a matrix of "draws" for the density reference helper:
% 6 participants, 2 occasions, 2 trials per cell in event 1 and 3 in event 2,
% one moderator. Rows 21 to 80 of X hold 60 hyperparameter sets from the
% sampler under test (the helper evaluates 60 rows from row 21 on), together
% with small arbitrary values for the sampled effect coordinates, which
% cancel in the comparison. Scores are all 1 for the same reason.
nsub = 6; nocc = 2; ntrl = 3;
p = []; o = []; e = []; t = [];
for ip = 1:nsub
    for io = 1:nocc
        for ie = 1:2
            count = 1 + ie;
            p = [p; ip * ones(count, 1)]; o = [o; io * ones(count, 1)]; %#ok<AGROW>
            e = [e; ie * ones(count, 1)]; t = [t; (1:count)']; %#ok<AGROW>
        end
    end
end
n = numel(p);
d = struct('nobs', n, 'kdim', 2, 'nsub', nsub, 'ntrl', ntrl, 'nocc', nocc, 'ntid', nsub * ntrl, ...
    'noid', nsub * nocc, 'nto', ntrl * nocc, 'meas', ones(n, 1), 'p', p, 'o', o, 't', t, ...
    'tid', (p - 1) * ntrl + t, 'oid', (p - 1) * nocc + o, 'to', (o - 1) * ntrl + t, 'e', e, ...
    'ncoef', 2, 'center', [], 'xp', [ones(nsub, 1), linspace(-1, 1, nsub)']);

ndraws = 60; first = 21; nrows = first + ndraws - 1;
rows = (first:nrows)';
stream = localStream(seed);
H = PsyRATGamma1516Prior.drawMany(spec, stream, ndraws, 1);
names = {}; x = zeros(nrows, 0);
blocks = {'id', 'trl', 'occ', 'tid', 'oid', 'to'}; dims = [4 2 2 2 2 2];
for b = 1:numel(blocks)
    sd = H.(['sd_' blocks{b}]); R = H.(['cor_' blocks{b}]);
    for k = 1:dims(b)
        names{end + 1} = sprintf('sd_%s.%d', blocks{b}, k); %#ok<AGROW>
        x(:, end + 1) = localPad(sd(:, k), first); %#ok<AGROW>
    end
    % Cholesky factors recomputed here from the correlation matrices, so
    % that the comparison covers the matrices the sampler reports.
    L = zeros(size(R));
    for i = 1:ndraws
        L(:, :, i) = chol(R(:, :, i), 'lower');
    end
    for i = 1:dims(b)
        for j = 1:dims(b)
            names{end + 1} = sprintf('L_%s.%d.%d', blocks{b}, i, j); %#ok<AGROW>
            x(:, end + 1) = localPad(reshape(L(i, j, :), [], 1), first); %#ok<AGROW>
        end
    end
end
% Sampled effect coordinates of the program that the reference reads
% (tests/fixtures/gamma_difftrt/cell_program.stan), by name and size.
coordinates = {'u_po1', nsub, nocc; 'u_po2', nsub, nocc; 'S_dev', nsub, 2; 'w_trl', ntrl - 1, 2; ...
    'w_tid', nsub * ntrl - 1, 2; 'w_to', (ntrl - 1) * (nocc - 1), 2};
for c = 1:size(coordinates, 1)
    for i = 1:coordinates{c, 2}
        for j = 1:coordinates{c, 3}
            names{end + 1} = sprintf('%s.%d.%d', coordinates{c, 1}, i, j); %#ok<AGROW>
            x(:, end + 1) = 0.01 * randn(stream, nrows, 1); %#ok<AGROW>
        end
    end
end
end

function column = localPad(values, first)
% Place VALUES in rows FIRST onward; the rows before them repeat the first
% value (the helper does not evaluate those rows, but they must be valid).
column = [repmat(values(1), first - 1, 1); values(:)];
end
