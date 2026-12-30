classdef TestGamma1516Generator < PsyRATTestBase
    % Tests of PsyRATGamma1516Generator, the data generator for the validation
    % of Gamma analyses 15 and 16 (ruling R4, Draft 7, section 3 item 10 and
    % section 4, check A5). No CmdStan is needed.
    %
    % How the generator is checked.
    %   1. Against the table and the truth it returns. localRecompute derives
    %      indices from the labels and row positions of the table, as
    %      production derives them; means and SDs from the hyperparameters
    %      and realized effects, in a plain loop over rows; the Gamma log
    %      density and the probability-integral transform (PIT) from base
    %      MATLAB's gammaln and gammainc.
    %   2. Against anchors that do not share the generator's reading of how
    %      effects map to rows (the recomputation of point 1 was written by
    %      the same reader as the generator, so agreement between the two
    %      does not test that reading):
    %        - a twelve-row design whose log means, log SDs, Gamma
    %          parameters, and log densities are written into the test as
    %          numbers, each log mean and log SD worked out term by term
    %          from the statements of the Stan program;
    %        - production's own indices for a generated table (captured
    %          through the emit hook, without CmdStan) and the predictor and
    %          Gamma likelihood of the density reference of check A1, from
    %          which the Gamma shape and rate of every row are recovered.
    %   3. The random effects exactly: with the same stream, the effects must
    %      equal a transformation of the normal draws written out by hand,
    %      block by block. This needs no sampling power. Covariances are
    %      also tested statistically, with 20,000 or more levels per block.
    %   4. The campaign's streams. One design per arm or cell, shared by its
    %      datasets, as the specification states (R4_SPEC_CONSOLIDATED.md,
    %      lines 1011 to 1018): two datasets of one arm must have the
    %      identical design and different parameters and scores; the map
    %      from designs and dataset roles to stream indices must be one to
    %      one; a design of another master seed or phase must be refused.
    %      The design and the hyperparameters are also recomputed from
    %      streams that the test creates itself from typed indices. The
    %      same dataset generated twice in one session, with other datasets
    %      and another arm in between, must be equal field by field and in
    %      its table hash; a set of streams that has been used must be
    %      refused.
    %
    % Tolerances of the statistical checks.
    %   PIT uniformity (check A5 of Draft 7, lines 312 to 317). Pooled within
    %     event, Kolmogorov-Smirnov statistic against the uniform CDF. The
    %     critical value for n scores at level a is
    %     sqrt(log(2 / a) / (2 * n)), the point at which the bound of Massart
    %     (1990), P(sup |Fn - F| > d) <= 2 * exp(-2 * n * d^2), equals a.
    %     Single datasets: 0.001 over six tests (three parameter sets by two
    %     events). Twenty pooled datasets: 0.001 over four tests.
    %   Standardized residuals. For z = (score - mu) / sigma under the model,
    %     sum(z) / sqrt(n) and sum(z^2 - 1) / sqrt(sum(2 + 6 / shape)) are
    %     approximately standard normal (a Gamma variate has excess kurtosis
    %     6 / shape, so z^2 has variance 2 + 6 / shape). Two-sided level
    %     0.001 over the statistics of a test.
    % The PIT is uniform given ANY truth, so the scores of several datasets,
    % each with its own parameters, can be pooled into one test. It checks
    % the Gamma draws and the mapping of effects to shape and rate, not the
    % distribution of the effects (point 3 does).
    %
    % What these checks can and cannot see (R port of the generator,
    % tests/fixtures/gamma1516/reference_constants.R, sections 6 and 11;
    % medians of the realistic-region priors, arm S3 with about 2,150 scores
    % in event 1 and 6,450 in event 2). "PIT ratio" is the PIT statistic over
    % its critical value, so that a value above 1 is a detection.
    %   One dataset (check A5 as drafted):
    %     observation variance doubled in one event   PIT ratio 3.8 to 4.7
    %     variance 25% too large                      PIT ratio 1.0 to 1.9 (not
    %                                                 reliable); variance
    %                                                 statistic 9.2 to 14.6
    %     variance 10% too large                      PIT ratio 0.5 to 0.8 (not
    %                                                 detected); variance
    %                                                 statistic 2.1 to 7.5
    %     lognormal scores, same mean and SD          PIT ratio 0.8 to 1.5 (not
    %                                                 reliable); 2.1 to 2.8
    %                                                 with 53,000 scores
    %   Twenty pooled datasets (about 43,000 and 129,000 scores per event):
    %     variance 10% too large in event 2           PIT ratio 2.3 to 2.9;
    %                                                 variance statistic 19 to 23
    %     variance 5% too large in event 2            PIT ratio 1.0 to 1.7 (at
    %                                                 the limit); variance
    %                                                 statistic 7.7 to 12.1
    %     mean 1% too large in event 1                mean statistic 5.0 to 7.9
    %     90% power of the variance statistic         variance error of 2.2%
    %                                                 (event 2) and 3.9% (event 1)
    %     90% power of the mean statistic             mean error of 0.46% and
    %                                                 0.79% of the mean
    % The deliberately wrong inputs below are sized so that detection does
    % not depend on how the seeds fall. Seeds are fixed.
    %
    % False failures of the pooled checks. Under a correct generator the PIT
    % values are independent and uniform whatever the parameters are, so a
    % pooled PIT statistic exceeds its critical value with probability
    % 2.5e-4 (Kolmogorov's distribution; 0.001 over the four PIT tests), and
    % a moment statistic exceeds its limit with the same probability (0.001
    % over the four). In the R port, one of the 30 PIT statistics that
    % section 11 computes with the correct generator reached 1.02 times its
    % critical value, an event of probability 0.0075. Section 14 therefore
    % runs the correct generator 200 more times: 0 of 400 PIT statistics
    % and 0 of 800 moment statistics are beyond their limits (largest PIT
    % ratio 0.85, largest moment statistic 3.09 against 3.66), and the
    % p-values of the PIT statistics agree with the uniform distribution
    % over their whole range (19 below 0.05 where 20 are expected, 6 below
    % 0.01 where 4 are; Kolmogorov-Smirnov p = 0.10). Two hundred replicates
    % bound the rate of a false failure per PIT test below 0.75% (one-sided
    % 95%) and cannot confirm 2.5e-4; that number rests on the distribution
    % theory, which the replicates do not contradict. The critical values
    % are unchanged.
    %
    % Run time. Not measured by the author (the tests are run by the
    % maintainer). The costly tests are the pooled ones (80 datasets of the
    % S3 size), the comparison with the density reference (about 120 calls
    % of its compare method on a 59-row design), and the two tests on the
    % base cell (62,000 scores each); the estimate for the class is 30 to 60
    % seconds. The tests of the campaign's streams add little (a few
    % designs and three datasets of the S3 size); what creating a stream of
    % the campaign's family costs is printed by
    % testCreationTimeOfCampaignStreamsIsReported.
    %
    % MATLAB functions used: base MATLAB only (gammainc, gammaln, erfcinv,
    % ismember, sortrows, chol, java.security.MessageDigest). The bundled
    % data writer mstan.rdump, production's emit hook, and the density
    % reference helper are called in the tests that say so, on purpose.

    properties (Constant)
        FAMILY_LEVEL = 0.001;      % level of check A5 over its tests (Draft 7, line 316)
        RECOVERY_HELPER = fullfile('tests', 'helpers', 'PsyRATGammaDynamicTwoFacetRecovery.m');
        % SHA-256 of the existing helper after Unit 7, revision 3 (helper
        % moved to the adopted precision policy; samplingDecision seam;
        % 93,586 bytes), computed with shasum -a 256 on 2026-11-19. The value
        % before Unit 7,
        % bcb71625130d6f920e23a3baa1cea7682f1c60c0a97bb9e382fd7d380fa3bcc4,
        % was the file as committed at e958601 (68,465 bytes; also at
        % ca1eb77 of feature/gamma1516-qualification and at 16c766d); Unit 7
        % revision 2 was e117ec85b65e2e62362f786a9d8ccda762c8861ea1bfeeb1bdc106a8c26dc024.
        % The five function-block hashes below are unchanged (rechecked on
        % 2026-11-19 for revision 3), because Unit 7 did not touch the
        % generator functions; only code outside them changed.
        % Sol round of 2026-11-20 (finding u07-2): localQuantityReports no
        % longer raises for an all-zero positive-scale target (its support
        % assertion keeps only "no negative draw"), and its two legacy
        % precision columns are false for a mean that is not positive.
        % 94,129 bytes, computed with shasum -a 256 on 2026-11-20; the
        % revision-3 value was
        % 829754ccf360e390a273bb1b2086965a130b82495cc32bbb21565b9822dafc99.
        % localQuantityReports is none of the five hashed functions, and
        % their hashes were rechecked unchanged on 2026-11-20.
        RECOVERY_FILE_SHA256 = '843fb450da8fb9159071a862b4e3cbd396f851d177c1aa5c1383a5e0211203b8';
        % SHA-256 of the text of each function that determines a dataset of
        % the existing generator, from its "function" line through the line
        % before the next "function" line, lines joined by a line feed.
        RECOVERY_FUNCTION_SHA256 = { ...
            'function [data, truth] = simulate(c)',                  '69e9b5305cb68757fc6e86adc9e0f40c06a7079aae251092ec74e4e2476b8da9'; ...
            'function [data, truth] = retainCells(data,truth,mask)', 'ae7a1e546b88c224f28f7bfe0c44e1c48624b7b87fbdb58acd9a41a6432cac00'; ...
            'function counts = cellTrialCounts(c)',                  '576bbc264d8c9fa4609c16de70063bc126505b8e70af4cefd0e36c8da331fe41'; ...
            'function design = designTruth(data,c)',                 '1f83c44561d438073d22bc67daf5a6627aa9dac6bfe34ea631d2e12b747fa414'; ...
            'function value=localPredict(intercept,slopes,zterms)',  '5199ee84a6074fba8340aa4c3257363db000d6d80b207af6a86de74a507d9250'};
    end

    methods (Test)

        %==================================================================
        % Designs
        %==================================================================
        function testCalibrationArmsCarryTheNumbersOfDraftSeven(testCase)
            % Draft 7, table at lines 340 to 345. Scores per dataset are the
            % numbers the draft's own cost calculation uses
            % (r4/operating_characteristics_10.py, lines 115 to 117).
            s1 = PsyRATGamma1516Generator.armS1(101);
            testCase.verifyEqual([s1.nsub s1.nocc s1.nmod s1.kdim], [24 2 1 2]);
            testCase.verifyTrue(all(s1.present(:)));
            testCase.verifyTrue(all(s1.counts(:) == 50));
            testCase.verifyEqual(s1.nobs, 24 * 2 * (50 + 50));

            s2 = PsyRATGamma1516Generator.armS2(102);
            testCase.verifyEqual([s2.nsub s2.nocc s2.nmod s2.nterm s2.kdim], [24 3 2 3 6]);
            expected = true(24, 3); expected(20:24, 3) = false;      % the last five miss one occasion (default: the last)
            testCase.verifyEqual(s2.present, expected);
            testCase.verifyEqual(s2.nobs, (24 * 3 - 5) * (50 + 50));
            testCase.verifyEqual(s2.terms(:, 3), s2.z(:, 1) .* s2.z(:, 2), 'The third term must be the product of the two moderators.');
            cycled = PsyRATGamma1516Generator.armS2(102, 'cycle');
            expected = true(24, 3);
            expected(sub2ind([24 3], 20:24, [1 2 3 1 2])) = false;
            testCase.verifyEqual(cycled.present, expected);
            testCase.verifyEqual(cycled.z, s2.z, 'The absence pattern must not change the moderators.');

            s3 = PsyRATGamma1516Generator.armS3(103);
            testCase.verifyEqual([s3.nsub s3.nocc s3.nmod], [24 2 1]);
            expected = true(24, 2); expected(20:24, 2) = false;      % the last five miss the second occasion
            testCase.verifyEqual(s3.present, expected);
            first = s3.counts(:, :, 1); second = s3.counts(:, :, 2);
            testCase.verifyTrue(all(first(expected) >= 25 & first(expected) <= 75 & first(expected) == fix(first(expected))));
            testCase.verifyTrue(all(second(expected) >= 100 & second(expected) <= 200 & second(expected) == fix(second(expected))));
            testCase.verifyTrue(all(first(~expected) == 0) && all(second(~expected) == 0), 'An absent cell must have no trials.');
            testCase.verifyGreaterThan(numel(unique(first(expected))), 10, 'Trial counts of arm S3 must be unequal.');
            testCase.verifyEqual(s3.nobs, sum(s3.counts(:)));
            % The same design seed gives the same design; another seed another one.
            testCase.verifyTrue(isequal(s3, PsyRATGamma1516Generator.armS3(103)));
            other = PsyRATGamma1516Generator.armS3(104);
            testCase.verifyFalse(isequal(s3.z, other.z));
            testCase.verifyFalse(isequal(s3.counts, other.counts));
        end

        function testRealisticCellsCarryTheNumbersOfDraftSeven(testCase)
            % Draft 7, table at lines 482 to 491, and stage D1, lines 548 to 549.
            %           name              participants occasions moderators absent
            expected = {'base',           80,  2, 1, 0; ...
                        'small',          40,  2, 1, 0; ...
                        'large',          120, 2, 1, 0; ...
                        'missing',        80,  2, 1, 16; ...
                        'two_moderators', 80,  2, 2, 0; ...
                        'balanced',       80,  2, 1, 0; ...
                        'three',          80,  3, 1, 0; ...
                        'three_missing',  60,  3, 1, 12};
            testCase.verifyEqual(PsyRATGamma1516Generator.realisticCellNames(), expected(:, 1)');
            for k = 1:size(expected, 1)
                d = PsyRATGamma1516Generator.realisticCell(expected{k, 1}, 200 + k);
                testCase.verifyEqual([d.nsub d.nocc d.nmod], [expected{k, 2:4}], sprintf('Cell %s.', expected{k, 1}));
                absent = ~d.present;
                testCase.verifyEqual(nnz(absent), expected{k, 5}, sprintf('Cell %s: absent cells.', expected{k, 1}));
                % Each absent participant misses exactly one occasion, and they are the last participants.
                testCase.verifyTrue(all(sum(absent, 2) <= 1));
                testCase.verifyEqual(find(any(absent, 2))', (d.nsub - expected{k, 5} + 1):d.nsub);
            end
            missing = PsyRATGamma1516Generator.realisticCell('missing', 204);
            testCase.verifyTrue(all(~missing.present(65:80, 2)) && all(missing.present(:, 1)), '20% of 80 participants miss the second occasion.');
            balanced = PsyRATGamma1516Generator.realisticCell('balanced', 206);
            testCase.verifyTrue(all(balanced.counts(:) == 50));
            testCase.verifyEqual(balanced.nobs, 16000);
            threeMissing = PsyRATGamma1516Generator.realisticCell('three_missing', 208);
            present = threeMissing.present;
            first = threeMissing.counts(:, :, 1); second = threeMissing.counts(:, :, 2);
            testCase.verifyTrue(all(first(present) == 50) && all(second(present) == 100));
            testCase.verifyEqual(threeMissing.nobs, (60 * 3 - 12) * (50 + 100));
            % Stage D1: 151 participants, two occasions, about 118,000 scores.
            % Under the readings documented in the generator the expected
            % number is 117,800 with an SD of 1,900 (simulated in R with the
            % same count rule); the bounds are four SDs away. This is a
            % plausibility range for one design of 151 participants. It
            % cannot tell the readings of the count rule apart (a mean-one
            % occasion factor gives 115,500, a log SD of 0.4 gives 125,100);
            % testReferenceCountsFollowTheQuantileFunctionAndTheOccasionFactor
            % does that, with 200,000 participants.
            reference = PsyRATGamma1516Generator.referenceSize(209);
            testCase.verifyEqual([reference.nsub reference.nocc reference.nmod], [151 2 1]);
            testCase.verifyGreaterThan(reference.nobs, 110200);
            testCase.verifyLessThan(reference.nobs, 125400);
        end

        function testReferenceCountQuantileReproducesTheQuotedPercentiles(testCase)
            % The seven points of each event (aggregates.txt, lines 5 and 10),
            % typed here a second time, and the statements of Draft 7 that
            % rest on them.
            probability = [0 0.10 0.25 0.50 0.75 0.90 1];
            rarer = [6 21 31 49 71 88 133];           % event with a median of 49 trials (fla_err)
            other = [155 266 306 341 368 384 404];    % event with a median of 341 trials (fla_cor)
            testCase.verifyEqual(PsyRATGamma1516Generator.referenceCountQuantile(1, probability), rarer, 'AbsTol', 1e-12);
            testCase.verifyEqual(PsyRATGamma1516Generator.referenceCountQuantile(2, probability), other, 'AbsTol', 1e-12);
            % "a median of 49 trials in the rarer event (a tenth of participants
            % below 21, the smallest 6) and a median of 341 in the other (155
            % to 404)" (Draft 7, lines 494 to 495).
            testCase.verifyEqual(PsyRATGamma1516Generator.referenceCountQuantile(1, 0.5), 49, 'AbsTol', 1e-12);
            testCase.verifyEqual(PsyRATGamma1516Generator.referenceCountQuantile(1, 0.1), 21, 'AbsTol', 1e-12);
            testCase.verifyEqual(PsyRATGamma1516Generator.referenceCountQuantile(1, 0), 6);
            testCase.verifyEqual(PsyRATGamma1516Generator.referenceCountQuantile(2, 0.5), 341, 'AbsTol', 1e-12);
            testCase.verifyEqual(PsyRATGamma1516Generator.referenceCountQuantile(2, [0 1]), [155 404]);
            % Straight lines between the points: halfway between two
            % probabilities the count is halfway between the two counts.
            testCase.verifyEqual(PsyRATGamma1516Generator.referenceCountQuantile(1, 0.05), (6 + 21) / 2, 'AbsTol', 1e-12);
            testCase.verifyEqual(PsyRATGamma1516Generator.referenceCountQuantile(1, 0.625), (49 + 71) / 2, 'AbsTol', 1e-12);
            testCase.verifyEqual(PsyRATGamma1516Generator.referenceCountQuantile(2, 0.95), (384 + 404) / 2, 'AbsTol', 1e-12);
            % Increasing, and the shape of the input is kept.
            u = linspace(0, 1, 1001);
            testCase.verifyTrue(all(diff(PsyRATGamma1516Generator.referenceCountQuantile(1, u)) > 0));
            testCase.verifyTrue(all(diff(PsyRATGamma1516Generator.referenceCountQuantile(2, u)) > 0));
            testCase.verifySize(PsyRATGamma1516Generator.referenceCountQuantile(1, rand(RandStream('mt19937ar', 'Seed', 1), 4, 3)), [4 3]);
            points = PsyRATGamma1516Generator.referenceCountPercentiles();
            testCase.verifyEqual(points.probability, probability);
            testCase.verifyEqual(points.count, [rarer; other]);
            testCase.verifyEqual(PsyRATGamma1516Generator.referenceOccasionLogSd(), 0.2);   % Draft 7, lines 498 to 499
        end

        function testReferenceCountsFollowTheQuantileFunctionAndTheOccasionFactor(testCase)
            % The count rule on its output, with a design large enough to
            % tell the generator's reading from the readings it was chosen
            % over: 200,000 participants, two occasions, reference counts
            % (design only; no scores). Expected values are exact
            % expectations under the rule (reference_constants.R, section
            % 12, by numerical integration), and every tolerance is five
            % standard errors.
            %
            %                                generator   mean-one   log SD
            %                                (median 1)  factor     0.4
            %   P(count <= 49), event 1      0.5082      0.5206     0.5186
            %   P(count <= 341), event 2     0.5485      0.5806     0.5394
            %   P(count <= 20), event 1      0.1129      0.1177     0.1403
            %   mean count, event 1          54.30       53.23      57.66
            %   mean count, event 2          335.90      329.25     356.67
            %   SD of log(count ratio of
            %     two occasions), event 2    0.2828      0.2828     0.5657
            % With a standard error of 0.0011 for a proportion, 0.07 and
            % 0.20 for the two means, and 0.0004 for the SD of the log
            % ratio, each alternative reading is at least eight standard
            % errors from the generator's in a proportion or a mean.
            n = 200000;
            d = PsyRATGamma1516Generator.build(struct('name', 'check', 'nsub', n, 'nocc', 2, 'nmod', 1, ...
                'counts', struct('rule', 'reference'), 'seed', 301));
            counts = d.counts;
            testCase.verifyTrue(all(counts(:) >= 1 & counts(:) == fix(counts(:))));
            proportionTolerance = 5 * sqrt(0.25 / n);                 % 0.0056
            testCase.verifyEqual(mean(counts(:, 1, 1) <= 49), 0.5082, 'AbsTol', proportionTolerance);
            testCase.verifyEqual(mean(counts(:, 1, 2) <= 341), 0.5485, 'AbsTol', proportionTolerance);
            testCase.verifyEqual(mean(counts(:, 1, 1) <= 20), 0.1129, 'AbsTol', proportionTolerance);
            % Means: SD of one count 31.3 (event 1) and 87.3 (event 2).
            testCase.verifyEqual(mean(counts(:, 1, 1)), 54.30, 'AbsTol', 5 * 31.3 / sqrt(n) + 0.005);
            testCase.verifyEqual(mean(counts(:, 1, 2)), 335.90, 'AbsTol', 5 * 87.3 / sqrt(n) + 0.005);
            % Between two occasions the log counts of a participant differ by
            % 0.2 * (z1 - z2), SD 0.2 * sqrt(2) = 0.2828. Rounding adds little
            % in the frequent event (counts near 341). The SD of n
            % differences has a standard error of 0.2828 / sqrt(2 * n).
            change = log(counts(:, 1, 2)) - log(counts(:, 2, 2));
            testCase.verifyEqual(std(change), 0.2 * sqrt(2), 'AbsTol', 5 * 0.2828 / sqrt(2 * n));
            testCase.verifyEqual(mean(change), 0, 'AbsTol', 5 * 0.2828 / sqrt(n));
            % The two events are drawn independently: a correlation estimated
            % from n pairs has a standard error of 1 / sqrt(n).
            r = corrcoef(counts(:, 1, 1), counts(:, 1, 2));
            testCase.verifyLessThan(abs(r(1, 2)), 5 / sqrt(n));
            % The two occasions of a participant share the base count, so
            % their counts are strongly correlated (a rule that drew the
            % occasions independently would give 0).
            r = corrcoef(counts(:, 1, 2), counts(:, 2, 2));
            testCase.verifyGreaterThan(r(1, 2), 0.3);
        end

        function testModeratorsAreStandardizedWithinTheDesign(testCase)
            for d = {PsyRATGamma1516Generator.armS1(311), PsyRATGamma1516Generator.armS2(312), ...
                    PsyRATGamma1516Generator.realisticCell('two_moderators', 313)}
                z = d{1}.z;
                testCase.verifyEqual(mean(z, 1), zeros(1, d{1}.nmod), 'AbsTol', 1e-12);
                testCase.verifyEqual(std(z, 0, 1), ones(1, d{1}.nmod), 'AbsTol', 1e-12);   % sample SD, divisor n - 1
                testCase.verifyGreaterThan(numel(unique(z(:, 1))), d{1}.nsub - 1, 'Moderator values must be distinct draws.');
            end
            % The first moderator does not depend on whether a second is drawn.
            one = PsyRATGamma1516Generator.build(struct('name', 'a', 'nsub', 30, 'nocc', 2, 'nmod', 1, ...
                'counts', struct('rule', 'fixed', 'value', [5 5]), 'seed', 314));
            two = PsyRATGamma1516Generator.build(struct('name', 'a', 'nsub', 30, 'nocc', 2, 'nmod', 2, ...
                'counts', struct('rule', 'fixed', 'value', [5 5]), 'seed', 314));
            testCase.verifyEqual(two.z(:, 1), one.z, 'AbsTol', 1e-12);
        end

        %==================================================================
        % Table and indices
        %==================================================================
        function testTableFollowsTheInputContractAndTheDesign(testCase)
            % Index integrity (the generator's side of check 3 of Draft 7,
            % lines 232 to 236): one row per single-trial score; the row
            % count equals the sum of the cell counts; participant, occasion,
            % event, and trial indices derived from the table as production
            % derives them equal the generator's; absent cells have no rows.
            designs = {PsyRATGamma1516Generator.armS3(321), PsyRATGamma1516Generator.armS2(322), ...
                PsyRATGamma1516Generator.realisticCell('three_missing', 323, 'cycle')};
            for k = 1:numel(designs)
                d = designs{k};
                hyper = localDistinctHyper(d.nmod);
                [data, truth] = PsyRATGamma1516Generator.generate(d, hyper, ...
                    PsyRATGamma1516Generator.makeStream('effects', 330 + k), PsyRATGamma1516Generator.makeStream('data', 340 + k));
                names = {'id', 'meas', 'event', 'time', 'dim1'};
                if d.nmod == 2, names{end + 1} = 'dim2'; end %#ok<AGROW>
                testCase.verifyEqual(data.Properties.VariableNames, names);
                testCase.verifyEqual(height(data), sum(d.counts(:)), 'Row count must equal the sum of the cell counts.');
                testCase.verifyTrue(iscellstr(data.id) && iscellstr(data.event) && iscellstr(data.time)); %#ok<ISCLSTR>
                testCase.verifyTrue(isa(data.meas, 'double') && all(isfinite(data.meas) & data.meas > 0));
                testCase.verifyFalse(truth.refused);

                out = localRecompute(data, truth);
                testCase.verifyEqual(out.p, truth.index.p, 'Participant index.');
                testCase.verifyEqual(out.o, truth.index.o, 'Occasion index.');
                testCase.verifyEqual(out.e, truth.index.e, 'Event index.');
                testCase.verifyEqual(out.t, truth.index.t, 'Trial index.');
                % Cell counts from the table equal the design; absent cells
                % therefore have no rows, and no row lies outside the design.
                testCase.verifyEqual(accumarray([out.p out.o out.e], 1, [d.nsub d.nocc 2]), d.counts);
                testCase.verifyEqual(numel(unique(data.id)), d.nsub);
                testCase.verifyEqual(numel(unique(data.time)), d.nocc);
                testCase.verifyEqual(sort(unique(data.event))', {'E1', 'E2'});
                % Within a cell the trial index runs from 1 to the cell count
                % (no gap, no repeat), and the number of trial levels in the
                % table is the largest cell count.
                testCase.verifyEqual(max(out.t), max(d.counts(:)));
                testCase.verifyEqual(accumarray([out.p out.o out.e], out.t, [d.nsub d.nocc 2]), d.counts .* (d.counts + 1) / 2);
                % Production sorts by participant, occasion, and event before
                % it numbers trials by position. The generated order must
                % already be that order, so that the stable sort moves no row.
                [~, order] = sortrows(data(:, {'id', 'time', 'event'}));
                testCase.verifyEqual(order, (1:height(data))', 'The table is not in the order production sorts into.');
                % Production numbers occasions in order of first appearance.
                testCase.verifyEqual(unique(data.time, 'stable')', arrayfun(@(o) sprintf('O%02d', o), 1:d.nocc, 'UniformOutput', false));
                % Moderator columns: constant within a participant and equal
                % to the design's standardized values.
                testCase.verifyEqual(data.dim1, d.z(out.p, 1));
                if d.nmod == 2, testCase.verifyEqual(data.dim2, d.z(out.p, 2)); end
                % Effects have the documented sizes.
                testCase.verifySize(truth.effects.person, [d.nsub 4]);
                testCase.verifySize(truth.effects.occasion, [d.nocc 2]);
                testCase.verifySize(truth.effects.trial, [d.ntrl 2]);
                testCase.verifySize(truth.effects.personOccasion, [d.nsub d.nocc 2]);
                testCase.verifySize(truth.effects.personTrial, [d.nsub d.ntrl 2]);
                testCase.verifySize(truth.effects.trialOccasion, [d.ntrl d.nocc 2]);
                % What the generator reports about its rows agrees with the recomputation.
                testCase.verifyEqual(truth.rowLogMean, log(out.mu), 'AbsTol', 1e-12);
                testCase.verifyEqual(truth.rowLogSigma, log(out.sigma), 'AbsTol', 1e-12);
            end
            % Arm S3 explicitly: the last five participants have no row at the second occasion.
            [data, ~] = PsyRATGamma1516Generator.generate(designs{1}, localDistinctHyper(1), ...
                PsyRATGamma1516Generator.makeStream('effects', 331), PsyRATGamma1516Generator.makeStream('data', 341));
            late = ismember(data.id, {'P020', 'P021', 'P022', 'P023', 'P024'});
            testCase.verifyTrue(any(late) && all(strcmp(data.time(late), 'O01')));
        end

        function testLogLikelihoodEqualsAnIndependentRecomputation(testCase)
            % The log likelihood the generator returns, in total and per
            % event, against the Gamma log density recomputed in this file
            % from the table and the truth.
            designs = {PsyRATGamma1516Generator.armS3(351), PsyRATGamma1516Generator.armS2(352, 'cycle')};
            for k = 1:numel(designs)
                d = designs{k};
                [data, truth, loglik] = PsyRATGamma1516Generator.generate(d, localDistinctHyper(d.nmod), ...
                    PsyRATGamma1516Generator.makeStream('effects', 353), PsyRATGamma1516Generator.makeStream('data', 354));
                out = localRecompute(data, truth);
                testCase.verifyEqual(loglik.total, sum(out.rowLogLik), 'RelTol', 1e-10);
                testCase.verifyEqual(loglik.event(1), sum(out.rowLogLik(out.e == 1)), 'RelTol', 1e-10);
                testCase.verifyEqual(loglik.event(2), sum(out.rowLogLik(out.e == 2)), 'RelTol', 1e-10);
                testCase.verifyEqual(sum(loglik.event), loglik.total, 'RelTol', 1e-12);
                testCase.verifyTrue(isfinite(loglik.total));
            end
        end

        function testRowQuantitiesEqualValuesWorkedByHandFromTheStanProgram(testCase)
            % Independent anchor for the mapping of effects to rows. Twelve
            % rows, every input typed below, every expected value a number.
            % The log mean and log SD of each row are the sums that the model
            % block of the Stan program states (cell_program.stan, lines 426 to 449):
            %   log mu    = b[e] + b_dim[e] * z[p] + person[p, e] + occasion[o, e]
            %             + trial[t, e] + personOccasion[p, o, e]
            %             + personTrial[p, t, e] + trialOccasion[t, o, e]
            %   log sigma = b_sigma[e] + b_sigma_dim[e] * z[p] + person[p, e + 2]
            % and the score has shape exp(2 * (log mu - log sigma)) and rate
            % exp(log mu - 2 * log sigma) (lines 449 and 490). The terms of
            % each sum are listed in that order:
            %
            % row cell          log mu                                                          log sigma
            %  1  p1 o1 e1 t1   1.6 - 0.300 + 0.110 + 0.010 + 0.050 + 0.011 + 0.031 + 0.052 = 1.564     0.5 - 0.10 + 0.13 = 0.53
            %  2  p1 o1 e1 t2   1.6 - 0.300 + 0.110 + 0.010 - 0.070 + 0.011 + 0.045 + 0.063 = 1.469     0.5 - 0.10 + 0.13 = 0.53
            %  3  p1 o1 e2 t1   1.2 + 0.200 + 0.120 + 0.020 + 0.060 + 0.026 + 0.048 + 0.067 = 1.741     0.2 - 0.05 + 0.14 = 0.29
            %  4  p1 o2 e1 t1   1.6 - 0.300 + 0.110 - 0.030 + 0.050 + 0.017 + 0.031 + 0.069 = 1.547     0.5 - 0.10 + 0.13 = 0.53
            %  5  p1 o2 e2 t1   1.2 + 0.200 + 0.120 - 0.040 + 0.060 + 0.021 + 0.048 + 0.054 = 1.663     0.2 - 0.05 + 0.14 = 0.29
            %  6  p1 o2 e2 t2   1.2 + 0.200 + 0.120 - 0.040 - 0.080 + 0.021 + 0.033 + 0.061 = 1.515     0.2 - 0.05 + 0.14 = 0.29
            %  7  p2 o1 e1 t1   1.6 + 0.300 - 0.210 + 0.010 + 0.050 + 0.024 + 0.038 + 0.052 = 1.864     0.5 + 0.10 - 0.23 = 0.37
            %  8  p2 o1 e2 t1   1.2 - 0.200 - 0.220 + 0.020 + 0.060 + 0.013 + 0.041 + 0.067 = 0.981     0.2 + 0.05 - 0.24 = 0.01
            %  9  p2 o1 e2 t2   1.2 - 0.200 - 0.220 + 0.020 - 0.080 + 0.013 + 0.049 + 0.058 = 0.840     0.2 + 0.05 - 0.24 = 0.01
            % 10  p2 o2 e1 t1   1.6 + 0.300 - 0.210 - 0.030 + 0.050 + 0.012 + 0.038 + 0.069 = 1.829     0.5 + 0.10 - 0.23 = 0.37
            % 11  p2 o2 e1 t2   1.6 + 0.300 - 0.210 - 0.030 - 0.070 + 0.012 + 0.036 + 0.055 = 1.693     0.5 + 0.10 - 0.23 = 0.37
            % 12  p2 o2 e2 t1   1.2 - 0.200 - 0.220 - 0.040 + 0.060 + 0.029 + 0.041 + 0.054 = 0.924     0.2 + 0.05 - 0.24 = 0.01
            %
            % The values of the three grids are irregular on purpose. With
            % values that rise evenly along both indices, exchanging two grids
            % or two indices can leave every row sum unchanged; with these,
            % each of the fifteen exchanges asserted at the end of this test
            % (each grid read the other way round, each pair of grids
            % exchanged, trial and occasion effects exchanged, the two events
            % exchanged within each of five blocks, the columns of the person
            % block exchanged within the log means and within the log SDs,
            % and the moderator coefficients of the two events exchanged)
            % moves at least one row by 0.006 or more; the R script prints
            % the largest change for each. The sums were added twice, apart
            % from MATLAB (once by the R script reference_constants.R,
            % section 7, once by a second script while this test was
            % written). Shapes, rates, and log densities are from that R
            % script; the log density is R's own dgamma, not the formula of
            % the generator.
            counts = zeros(2, 2, 2);
            counts(:, :, 1) = [2 1; 1 2];           % event 1: trials of participant (row) at occasion (column)
            counts(:, :, 2) = [1 2; 2 1];           % event 2
            design = PsyRATGamma1516Generator.build(struct('name', 'anchor', 'nsub', 2, 'nocc', 2, 'nmod', 1, ...
                'counts', struct('rule', 'explicit', 'value', counts), 'seed', 1));
            design.z = [-1; 1];                     % moderator values typed by hand (the row arithmetic
            design.terms = design.z;                % does not need them standardized)
            hyper = localDistinctHyper(1);          % SDs and correlations are not used; the coefficients are typed:
            hyper.b = [1.6 1.2]; hyper.b_sigma = [0.5 0.2];
            hyper.b_dim = [0.3 -0.2]; hyper.b_sigma_dim = [0.1 0.05];
            effects = struct();
            effects.person = [0.11 0.12 0.13 0.14; -0.21 -0.22 -0.23 -0.24];      % participant by column
            effects.occasion = [0.01 0.02; -0.03 -0.04];                           % occasion by event
            effects.trial = [0.05 0.06; -0.07 -0.08];                              % trial by event
            effects.personOccasion = cat(3, [0.011 0.017; 0.024 0.012], [0.026 0.021; 0.013 0.029]);   % participant by occasion, by event
            effects.personTrial = cat(3, [0.031 0.045; 0.038 0.036], [0.048 0.033; 0.041 0.049]);      % participant by trial, by event
            effects.trialOccasion = cat(3, [0.052 0.069; 0.063 0.055], [0.067 0.054; 0.058 0.061]);    % trial by occasion, by event
            scores = [4.5; 5.25; 3.75; 6.5; 2.5; 3.25; 2.75; 1.5; 2.25; 3.5; 4.25; 1.75];

            %           p  o  e  t  log mu  log sigma  shape             rate             log density
            expected = [1  1  1  1  1.564   0.53       7.908989310699    1.655329363157   -1.413466926214
                        1  1  1  2  1.469   0.53       6.540410950743    1.505311720486   -1.775744243204
                        1  1  2  1  1.741   0.29       18.210530032717   3.193124804891   -2.192616373244
                        1  2  1  1  1.547   0.53       7.644603698204    1.627426609379   -2.235320798109
                        1  2  2  1  1.663   0.29       15.580186331018   2.953526854038   -3.905077541766
                        1  2  2  2  1.515   0.29       11.588346719223   2.547213457739   -1.467562418652
                        2  1  1  1  1.864   0.37       19.845950871446   3.077138171664   -5.973587629448
                        2  1  2  1  0.981   0.01       6.972682399363    2.614309476180   -1.327150722954
                        2  1  2  2  0.840   0.01       5.259310844447    2.270499837532   -0.917895581052
                        2  2  1  1  1.829   0.37       18.504241942693   2.971301285132   -3.275346538106
                        2  2  1  2  1.693   0.37       14.097535572278   2.593478435632   -1.442651395648
                        2  2  2  1  0.924   0.01       6.221431344673    2.469461226688   -0.945054589595];

            [rows, loglik] = PsyRATGamma1516Generator.evaluate(design, hyper, effects, scores);
            testCase.verifyEqual([rows.index.p rows.index.o rows.index.e rows.index.t], expected(:, 1:4), 'Row order.');
            testCase.verifyEqual(rows.logMean, expected(:, 5), 'AbsTol', 1e-12, 'Log mean of a row.');
            testCase.verifyEqual(rows.logSigma, expected(:, 6), 'AbsTol', 1e-12, 'Log SD of a row.');
            testCase.verifyEqual(rows.shape, expected(:, 7), 'RelTol', 1e-11, 'Gamma shape of a row.');
            testCase.verifyEqual(rows.rate, expected(:, 8), 'RelTol', 1e-11, 'Gamma rate of a row.');
            testCase.verifyEqual(rows.logDensity, expected(:, 9), 'AbsTol', 1e-10, 'Log density of a row.');
            testCase.verifyEqual(loglik.total, -26.871474757994, 'AbsTol', 1e-10);
            testCase.verifyEqual(loglik.event, [-16.116117530731 -10.755357227264], 'AbsTol', 1e-10);

            % generate uses the same row quantities: with these hyperparameters
            % and any effects it draws, its rows equal rowQuantities at those
            % effects, and its log likelihood equals evaluate at its scores.
            [data, truth, drawn] = PsyRATGamma1516Generator.generate(design, hyper, ...
                PsyRATGamma1516Generator.makeStream('effects', 356), PsyRATGamma1516Generator.makeStream('data', 357));
            [again, same] = PsyRATGamma1516Generator.evaluate(design, hyper, truth.effects, data.meas);
            testCase.verifyEqual(truth.rowLogMean, again.logMean);
            testCase.verifyEqual(truth.rowLogSigma, again.logSigma);
            testCase.verifyEqual(drawn.total, same.total);
            testCase.verifyEqual(drawn.event, same.event);

            % The anchor must be able to fail: each of these fifteen single
            % changes to the typed inputs moves at least one row away from
            % its expected value by 0.005 or more. The number after each is
            % the largest change of a row as R computes it (section 7 of the
            % script); the log SD is compared for the fourteenth and the log
            % mean for the others.
            moved = @(e, h) max(abs(getfield(PsyRATGamma1516Generator.rowQuantities(design, h, e), 'logMean') - expected(:, 5))); %#ok<GFLD>
            fx = effects;
            % Each grid read the other way round.
            changed = fx; changed.personOccasion = permute(fx.personOccasion, [2 1 3]);                 %  1  participant and occasion      0.008
            testCase.verifyGreaterThan(moved(changed, hyper), 0.005);
            changed = fx; changed.personTrial = permute(fx.personTrial, [2 1 3]);                       %  2  participant and trial         0.008
            testCase.verifyGreaterThan(moved(changed, hyper), 0.005);
            changed = fx; changed.trialOccasion = permute(fx.trialOccasion, [2 1 3]);                   %  3  trial and occasion            0.006
            testCase.verifyGreaterThan(moved(changed, hyper), 0.005);
            % Each pair of grids exchanged.
            changed = fx; changed.personOccasion = fx.personTrial; changed.personTrial = fx.personOccasion;       %  4              0.010
            testCase.verifyGreaterThan(moved(changed, hyper), 0.005);
            changed = fx; changed.personOccasion = fx.trialOccasion; changed.trialOccasion = fx.personOccasion;   %  5              0.009
            testCase.verifyGreaterThan(moved(changed, hyper), 0.005);
            changed = fx; changed.personTrial = fx.trialOccasion; changed.trialOccasion = fx.personTrial;         %  6              0.009
            testCase.verifyGreaterThan(moved(changed, hyper), 0.005);
            % Trial and occasion effects exchanged.
            changed = fx; changed.trial = fx.occasion; changed.occasion = fx.trial;                     %  7                                0.080
            testCase.verifyGreaterThan(moved(changed, hyper), 0.005);
            % The two events exchanged within one block.
            changed = fx; changed.personOccasion = fx.personOccasion(:, :, [2 1]);                      %  8                                0.017
            testCase.verifyGreaterThan(moved(changed, hyper), 0.005);
            changed = fx; changed.personTrial = fx.personTrial(:, :, [2 1]);                            %  9                                0.017
            testCase.verifyGreaterThan(moved(changed, hyper), 0.005);
            changed = fx; changed.trialOccasion = fx.trialOccasion(:, :, [2 1]);                        % 10                                0.015
            testCase.verifyGreaterThan(moved(changed, hyper), 0.005);
            changed = fx; changed.trial = fx.trial(:, [2 1]);                                           % 11                                0.010
            testCase.verifyGreaterThan(moved(changed, hyper), 0.005);
            changed = fx; changed.occasion = fx.occasion(:, [2 1]);                                     % 12                                0.010
            testCase.verifyGreaterThan(moved(changed, hyper), 0.005);
            % The columns of the person block exchanged: the two log-mean
            % columns, then the two log-SD columns.
            changed = fx; changed.person = fx.person(:, [2 1 3 4]);                                     % 13                                0.010
            testCase.verifyGreaterThan(moved(changed, hyper), 0.005);
            changed = fx; changed.person = fx.person(:, [1 2 4 3]);                                     % 14  (log SD)                      0.010
            other = PsyRATGamma1516Generator.rowQuantities(design, hyper, changed);
            testCase.verifyGreaterThan(max(abs(other.logSigma - expected(:, 6))), 0.005);
            testCase.verifyEqual(other.logMean, expected(:, 5), 'AbsTol', 1e-12, 'The log-SD columns of the person block entered a log mean.');
            % The moderator coefficients of the two events exchanged.
            swappedHyper = hyper; swappedHyper.b_dim = hyper.b_dim([2 1]);                              % 15                                0.500
            testCase.verifyGreaterThan(moved(fx, swappedHyper), 0.1);
        end

        function testRowsAgreeWithProductionIndicesAndTheDensityReference(testCase)
            % Second independent anchor, on a generated dataset. It joins
            % three things that the generator's author did not write:
            %   (a) production's Stan data for the generated table, captured
            %       by the emit hook (no CmdStan): the indices ID, OCC, TRL,
            %       TID, OID, and TO, the event indicators, and the moderator
            %       design, exactly as a fit would receive them;
            %   (b) the bundled data writer and the reader of the density
            %       reference, which give the design "as CmdStan sees it";
            %   (c) the predictor and the Gamma likelihood of the density
            %       reference of check A1 (PsyRATGammaDifftrtDensityReference.
            %       compare, plain layout).
            % These calls to production and to the reference are the purpose
            % of the test. The inputs are assembled by localReferenceCase.
            %
            % How the reference is made to give the Gamma parameters of every
            % row. compare returns, for a row of "draws", the supplied log
            % density minus the reference's log density, whose only term that
            % depends on the scores is the Gamma log likelihood at the
            % reference's own predictor. Calling it with the same draws and
            % two score vectors therefore gives a difference of log
            % likelihoods. With all scores 1, and then with the score of one
            % row set to c, the difference is
            %   (shape - 1) * log(c) - rate * (c - 1)
            % for that row. Two values of c (e and e^2) give two linear
            % equations in the row's shape and rate. The "draws" hold the
            % generating values: the person totals and the effects of every
            % level, numbered as production numbers the levels.
            ref = localReferenceCase(testCase.projectRoot());
            data = ref.data; truth = ref.truth; loglik = ref.loglik; design = ref.design; hyper = ref.hyper;
            stan = ref.stan; d = ref.d;
            n = height(data);
            index = truth.index;

            % ---- (a) production's Stan data against the generator's indices ----
            column = @(v) double(v(:));
            testCase.assertEqual(double(stan.NOBS), n, 'Production kept another number of rows.');
            testCase.verifyEqual(column(stan.meas), data.meas, 'Production changed or reordered the scores.');
            testCase.verifyEqual(column(stan.ID), index.p, 'Participant index.');
            testCase.verifyEqual(column(stan.OCC), index.o, 'Occasion index.');
            testCase.verifyEqual(column(stan.TRL), index.t, 'Trial index.');
            testCase.verifyEqual(column(stan.meas1), double(index.e == 1), 'Indicator of event 1.');
            testCase.verifyEqual(column(stan.meas2), double(index.e == 2), 'Indicator of event 2.');
            testCase.verifyEqual(double([stan.NSUB stan.NOCC stan.NTRL]), [design.nsub design.nocc design.ntrl]);
            % Interaction indices: one production level for every combination
            % the generator uses, and the reverse.
            testCase.verifyTrue(localOneToOne(column(stan.TID), [index.p index.t]), 'Person-by-trial index.');
            testCase.verifyTrue(localOneToOne(column(stan.OID), [index.p index.o]), 'Person-by-occasion index.');
            testCase.verifyTrue(localOneToOne(column(stan.TO), [index.t index.o]), 'Trial-by-occasion index.');
            testCase.verifyEqual(double(stan.NOID), nnz(design.present));
            testCase.verifyEqual(double(stan.NTID), size(unique([index.p index.t], 'rows'), 1));
            testCase.verifyEqual(double(stan.NTO), size(unique([index.t index.o], 'rows'), 1));
            % Moderator design: column 1 holds the moderator on the rows of
            % event 1, column 2 on the rows of event 2 (the order in which the
            % generator stores b_dim). Production standardizes again, which
            % changes the values in the last bits only.
            xdim = reshape(column(stan.Xdim_vec), n, 2);
            testCase.verifyEqual(xdim, [(index.e == 1) .* data.dim1, (index.e == 2) .* data.dim1], 'AbsTol', 1e-12);

            % ---- (b) the design as CmdStan reads it -----------------------------
            testCase.verifyEqual(d.meas, data.meas, 'The scores of the table are not what the writer transmits.');
            testCase.verifyEqual([d.p d.o d.t d.e], [index.p index.o index.t index.e]);

            % ---- (c) shape and rate of every row from the reference -------------
            x = repmat(ref.values, 21, 1);         % compare evaluates row 21 when there are 21 rows
            referenceTerm = @(scores) localReferenceDifference(d, ref.names, x, ref.prior, scores);
            baseline = referenceTerm(ones(n, 1));
            shape = zeros(n, 1); rate = zeros(n, 1);
            for r = 1:n
                scores = ones(n, 1); scores(r) = exp(1);
                a1 = baseline - referenceTerm(scores);       % (shape - 1) * 1 - rate * (e - 1)
                scores(r) = exp(2);
                a2 = baseline - referenceTerm(scores);       % (shape - 1) * 2 - rate * (e^2 - 1)
                rate(r) = (2 * a1 - a2) / (exp(1) - 1) ^ 2;
                shape(r) = 1 + a1 + rate(r) * (exp(1) - 1);
            end
            generatorShape = exp(2 * (truth.rowLogMean - truth.rowLogSigma));
            generatorRate = exp(truth.rowLogMean - 2 * truth.rowLogSigma);
            testCase.verifyEqual(shape, generatorShape, 'RelTol', 1e-7, ...
                'The Gamma shape of a row differs from the density reference at production''s indices.');
            testCase.verifyEqual(rate, generatorRate, 'RelTol', 1e-7, ...
                'The Gamma rate of a row differs from the density reference at production''s indices.');

            % ---- log likelihood, in total and per event --------------------------
            % Reference value: its likelihood difference between the scores
            % and the all-ones vector, plus the log likelihood of the all-ones
            % vector at the reference's own shapes and rates.
            atOnes = shape .* log(rate) - gammaln(shape) - rate;
            first = index.e == 1;
            onlyFirst = ones(n, 1); onlyFirst(first) = data.meas(first);
            onlySecond = ones(n, 1); onlySecond(~first) = data.meas(~first);
            referenceTotal = baseline - referenceTerm(data.meas) + sum(atOnes);
            referenceEvent = [baseline - referenceTerm(onlyFirst) + sum(atOnes(first)), ...
                baseline - referenceTerm(onlySecond) + sum(atOnes(~first))];
            testCase.verifyEqual(loglik.total, referenceTotal, 'AbsTol', 1e-6, 'Total log likelihood against the density reference.');
            testCase.verifyEqual(loglik.event, referenceEvent, 'AbsTol', 1e-6, 'Log likelihood per event against the density reference.');

            % ---- the comparison must be able to fail ------------------------------
            % A generator that read a grid the other way round, or attached the
            % log-SD effects to the wrong event, would produce these rows.
            fx = truth.effects;
            wrong = fx; wrong.personOccasion = fx.personOccasion(:, [2 1], :);
            other = PsyRATGamma1516Generator.rowQuantities(design, hyper, wrong);
            testCase.verifyGreaterThan(max(abs(other.shape ./ shape - 1)), 1e-3);
            wrong = fx; wrong.person = fx.person(:, [1 2 4 3]);
            other = PsyRATGamma1516Generator.rowQuantities(design, hyper, wrong);
            testCase.verifyGreaterThan(max(abs(other.rate ./ rate - 1)), 1e-3);

            % ---- why the comparison above goes through differences ----------------
            % A direct comparison of the generator's log likelihood with the
            % reference's Gamma likelihood, without a free constant, would use
            % the joint comparison of PsyRATGammaDifftrtDensityReference.
            % compare: given the columns joint_log_lik, joint_log_lik_event.1,
            % and joint_log_lik_event.2 it returns report.has_joint,
            % report.joint, and report.joint_reference (total, event 1,
            % event 2). The density reference exposes that comparison for its
            % cell-coordinate layout only, whose sampled coordinates cannot be
            % formed from generating values without the helper's internal
            % maps; for the plain layout used here it does not. No test is
            % written against the plain layout for that reason, and the block
            % "log likelihood, in total and per event" above makes the same
            % comparison through differences of the reference's log density.
        end

        function testModeratorRoundingByTheDataWriterIsImmaterial(testCase)
            % The moderator columns reach CmdStan with seven significant
            % digits; the truth uses them unrounded (class header of the
            % generator). Size of the effect on one dataset of arm S2 (two
            % moderators and their product; about 6,700 scores): each
            % moderator value moves by at most 5e-7 of itself, and the log
            % likelihood by an amount on the order of 1e-5.
            d = PsyRATGamma1516Generator.armS2(521);
            [data, truth, loglik] = PsyRATGamma1516Generator.generate(d, localDistinctHyper(2), ...
                PsyRATGamma1516Generator.makeStream('effects', 522), PsyRATGamma1516Generator.makeStream('data', 523));
            rounded = data;
            rounded.dim1 = PsyRATGamma1516Generator.asTransmitted(data.dim1);
            rounded.dim2 = PsyRATGamma1516Generator.asTransmitted(data.dim2);
            testCase.verifyLessThanOrEqual(max(abs(rounded.dim1 - data.dim1) ./ abs(data.dim1)), 5.0000001e-7);
            testCase.verifyGreaterThan(mean(rounded.dim1 ~= data.dim1), 0.9, 'Rounding should change nearly every moderator value.');
            out = localRecompute(rounded, truth);
            change = abs(sum(out.rowLogLik) - loglik.total);
            testCase.verifyLessThan(change, 1e-3, 'Rounding the moderators moved the log likelihood by more than documented.');
            testCase.verifyLessThan(change, 1e-6 * abs(loglik.total));
        end

        function testScoresAreRoundedAsTheDataWriterTransmitsThem(testCase)
            % The scores in the table, and in the log likelihood, are the
            % values CmdStan receives: seven significant digits.
            d = PsyRATGamma1516Generator.armS1(361);
            [data, truth, loglik] = PsyRATGamma1516Generator.generate(d, localDistinctHyper(1), ...
                PsyRATGamma1516Generator.makeStream('effects', 362), PsyRATGamma1516Generator.makeStream('data', 363));
            raw = truth.unrounded;
            % Rounding moved nearly every score, by at most half a unit of the seventh digit.
            testCase.verifyGreaterThan(mean(data.meas ~= raw), 0.99);
            testCase.verifyLessThanOrEqual(max(abs(data.meas - raw) ./ raw), 5.0000001e-7);
            % Element by element, the value is what '%d' prints (production's
            % own idiom in psyrat_gamma_difftrt_centers, local_as_written).
            for k = 1:200
                testCase.assertEqual(data.meas(k), str2double(sprintf('%d', raw(k))));
            end
            % Against the bundled writer itself (called on purpose): write the
            % unrounded scores as production's data path does and read the
            % file back.
            addpath(fullfile(testCase.projectRoot(), 'bundled_dependents', 'MatlabStan-2.15.1.0'));
            file = [tempname '.R']; cleanup = onCleanup(@() localDelete(file)); %#ok<NASGU>
            mstan.rdump(file, struct('meas', raw));
            token = regexp(fileread(file), '(?m)^meas <- c\(([^)]*)\)$', 'tokens', 'once');
            testCase.assertNotEmpty(token, 'The dump has no vector meas.');
            back = sscanf(strrep(token{1}, ',', ' '), '%f');
            testCase.verifyEqual(back, data.meas, 'The table does not hold the scores the data writer transmits.');
            % The log likelihood is that of the rounded scores: recomputed
            % from the table it agrees, recomputed from the unrounded scores
            % it does not.
            % Rounding changes the total by a few parts in a billion (the
            % sum of 4,800 terms of random sign, each a few parts in ten
            % million), so the comparison is made at one part in a trillion,
            % which the two computations of the same sum reach easily.
            out = localRecompute(data, truth);
            testCase.verifyEqual(loglik.total, sum(out.rowLogLik), 'RelTol', 1e-12);
            unroundedData = data; unroundedData.meas = raw;
            other = localRecompute(unroundedData, truth);
            testCase.verifyGreaterThan(abs(sum(other.rowLogLik) - loglik.total), 1e-12 * abs(loglik.total), ...
                'The log likelihood equals that of the unrounded scores.');
            % The two branches of the writer's rule, on values chosen by hand.
            testCase.verifyEqual(PsyRATGamma1516Generator.asTransmitted([3; 2.5; 123456789; 0.123456789]), ...
                [3; 2.5; 123456789; 0.1234568]);
            testCase.verifyEqual(PsyRATGamma1516Generator.asTransmitted([0.123456789; 3e9]), [0.123457; 3e9]);
            testCase.verifyEqual(PsyRATGamma1516Generator.asTransmitted(1234567.891), 1234568);
        end

        %==================================================================
        % Distribution of the scores and of the effects
        %==================================================================
        function testScoresHaveUniformProbabilityIntegralTransforms(testCase)
            % Check A5 of Draft 7 (lines 312 to 317): on the design of S3, at
            % the medians of the realistic-region priors and at two draws
            % from them, the PIT of the scores given the realized effects is
            % uniform within each event. Six tests at level 0.001 in all.
            d = PsyRATGamma1516Generator.armS3(371);
            spec = PsyRATGamma1516Prior.realisticSpec();
            sets = {PsyRATGamma1516Prior.medianSet(spec, 1), ...
                PsyRATGamma1516Prior.draw(spec, PsyRATGamma1516Generator.makeStream('hyperparameters', 372), 1), ...
                PsyRATGamma1516Prior.draw(spec, PsyRATGamma1516Generator.makeStream('hyperparameters', 373), 1)};
            for k = 1:numel(sets)
                [data, truth] = PsyRATGamma1516Generator.generate(d, sets{k}, ...
                    PsyRATGamma1516Generator.makeStream('effects', 374 + k), PsyRATGamma1516Generator.makeStream('data', 384 + k));
                testCase.assertFalse(truth.refused);
                out = localRecompute(data, truth);
                for e = 1:2
                    pit = out.pit(out.e == e);
                    testCase.verifyLessThan(localKsUniform(pit), testCase.pitCritical(numel(pit), 6), ...
                        sprintf('Parameter set %d, event %d: the PIT is not uniform.', k, e));
                end
            end
        end

        function testStandardizedResidualsHaveMeanZeroAndVarianceOne(testCase)
            % The moment check described in the class header, at the medians
            % of the realistic-region priors (shape near 9), on arm S3 and
            % on arms S1 and S2 for both events: twelve statistics.
            designs = {PsyRATGamma1516Generator.armS3(391), PsyRATGamma1516Generator.armS1(392), PsyRATGamma1516Generator.armS2(393)};
            spec = PsyRATGamma1516Prior.realisticSpec();
            limit = localNormalCritical(testCase.FAMILY_LEVEL / 12);
            for k = 1:numel(designs)
                d = designs{k};
                [data, truth] = PsyRATGamma1516Generator.generate(d, PsyRATGamma1516Prior.medianSet(spec, d.nmod), ...
                    PsyRATGamma1516Generator.makeStream('effects', 394 + k), PsyRATGamma1516Generator.makeStream('data', 397 + k));
                out = localRecompute(data, truth);
                for e = 1:2
                    [meanStatistic, varianceStatistic] = localGammaMoments(out, e);
                    testCase.verifyLessThan(abs(meanStatistic), limit, sprintf('Design %s, event %d: mean of the standardized residuals.', d.name, e));
                    testCase.verifyLessThan(abs(varianceStatistic), limit, sprintf('Design %s, event %d: variance of the standardized residuals.', d.name, e));
                end
            end
        end

        function testPooledScoresOfTwentyDatasetsAreUniformAndHaveUnitMoments(testCase)
            % The PIT of a score given the realized effects is uniform for any
            % truth, so the scores of many datasets can be pooled into one
            % test, each dataset with its own design draw, parameters, and
            % effects. Twenty datasets of the S3 size give about 43,000 scores
            % in event 1 and 129,000 in event 2, against 2,150 and 6,450 in
            % one dataset; what the pooled checks detect is listed in the
            % class header (a variance 10% too large in every simulated run).
            %
            % Two groups of twenty datasets:
            %   A  parameters drawn from the realistic-region prior, a new
            %      draw for every dataset: PIT only (the moment statistics
            %      rely on a normal approximation that a draw with a very
            %      small Gamma shape would strain);
            %   B  the medians of the realistic-region priors (shape near 9):
            %      PIT, and mean and variance of the standardized residuals.
            % Four PIT tests at level 0.001 in all, and four moment statistics
            % at level 0.001 in all (|z| < 3.66).
            spec = PsyRATGamma1516Prior.realisticSpec();
            ndatasets = 20;
            poolA = localPool(); poolB = localPool();
            contributedA = 0;
            for k = 1:ndatasets
                design = PsyRATGamma1516Generator.armS3(600 + k);
                hyper = PsyRATGamma1516Prior.draw(spec, PsyRATGamma1516Generator.makeStream('hyperparameters', 620 + k), 1);
                [data, truth] = PsyRATGamma1516Generator.generate(design, hyper, ...
                    PsyRATGamma1516Generator.makeStream('effects', 620 + k), PsyRATGamma1516Generator.makeStream('data', 640 + k));
                if ~truth.refused       % a refused dataset is not scored (refusal depends on the scores only)
                    poolA = localAddToPool(poolA, localRecompute(data, truth));
                    contributedA = contributedA + 1;
                end
                [data, truth] = PsyRATGamma1516Generator.generate(design, PsyRATGamma1516Prior.medianSet(spec, 1), ...
                    PsyRATGamma1516Generator.makeStream('effects', 660 + k), PsyRATGamma1516Generator.makeStream('data', 680 + k));
                testCase.assertFalse(truth.refused);
                poolB = localAddToPool(poolB, localRecompute(data, truth));
            end
            testCase.verifyGreaterThanOrEqual(contributedA, ndatasets - 2, 'More than two of twenty datasets were refused.');
            limit = localNormalCritical(testCase.FAMILY_LEVEL / 4);
            groups = {'prior draws', poolA; 'prior medians', poolB};
            for g = 1:2
                pool = groups{g, 2};
                for e = 1:2
                    pit = pool.pit{e};
                    testCase.verifyLessThan(localKsUniform(pit), testCase.pitCritical(numel(pit), 4), ...
                        sprintf('Pooled PIT of %d scores is not uniform (%s, event %d).', numel(pit), groups{g, 1}, e));
                end
            end
            for e = 1:2
                [meanStatistic, varianceStatistic] = localPooledMoments(poolB, e);
                testCase.verifyLessThan(abs(meanStatistic), limit, sprintf('Pooled mean of the standardized residuals, event %d.', e));
                testCase.verifyLessThan(abs(varianceStatistic), limit, sprintf('Pooled variance of the standardized residuals, event %d.', e));
            end
            % The pools have the sizes the power statements assume.
            testCase.verifyGreaterThan(numel(poolB.pit{1}), 38000);
            testCase.verifyGreaterThan(numel(poolB.pit{2}), 115000);
        end

        function testPooledChecksDetectATenPercentVarianceErrorAndASmallMeanError(testCase)
            % The errors that one dataset cannot show (class header): scores
            % of event 2 generated with a variance 10% too large, and scores
            % of event 1 with a mean 1.5% too large, in each of twenty
            % datasets at the medians of the realistic-region priors, checked
            % against the truth without the two changes. In the R port the
            % pooled PIT statistic of event 2 is 2.3 to 2.9 times its critical
            % value and the variance statistic 19 to 23 (limit 3.66); a mean
            % 1% too large gives a mean statistic of 5.0 to 7.9, so 1.5% gives
            % about 9.
            spec = PsyRATGamma1516Prior.realisticSpec();
            hyper = PsyRATGamma1516Prior.medianSet(spec, 1);
            wrongHyper = hyper;
            wrongHyper.b_sigma(2) = hyper.b_sigma(2) + 0.5 * log(1.10);    % variance of event 2 times 1.10
            wrongHyper.b(1) = hyper.b(1) + log(1.015);                     % mean of event 1 times 1.015
            % A larger mean with the same log SD intercept keeps the SD of
            % event 1, so only its mean is wrong.
            pool = localPool();
            for k = 1:20
                design = PsyRATGamma1516Generator.armS3(700 + k);
                make = @(h) PsyRATGamma1516Generator.generate(design, h, ...
                    PsyRATGamma1516Generator.makeStream('effects', 720 + k), PsyRATGamma1516Generator.makeStream('data', 740 + k));
                [~, truth] = make(hyper);
                [wrongData, wrongTruth] = make(wrongHyper);
                testCase.assertTrue(isequal(wrongTruth.effects, truth.effects), 'The two datasets must share their effects.');
                pool = localAddToPool(pool, localRecompute(wrongData, truth));
            end
            limit = localNormalCritical(testCase.FAMILY_LEVEL / 4);
            pit2 = pool.pit{2};
            testCase.verifyGreaterThan(localKsUniform(pit2), testCase.pitCritical(numel(pit2), 4), ...
                'A variance 10% too large in event 2 was not detected by the pooled PIT.');
            [~, varianceStatistic2] = localPooledMoments(pool, 2);
            testCase.verifyGreaterThan(varianceStatistic2, limit, ...
                'A variance 10% too large in event 2 was not detected by the pooled variance statistic.');
            meanStatistic1 = localPooledMoments(pool, 1);
            testCase.verifyGreaterThan(meanStatistic1, limit, ...
                'A mean 1.5% too large in event 1 was not detected by the pooled mean statistic.');
        end

        function testDrawEffectsIsTheStatedTransformationOfItsNormalDraws(testCase)
            % An exact check, which needs no sampling power. With the same
            % stream started again, the test draws the standard normal
            % variates in the documented order (person, occasion, trial,
            % person-by-occasion, person-by-trial, trial-by-occasion) and
            % applies the transformation written out by hand:
            %   two-column blocks   effect 1 = sd1 * z1
            %                       effect 2 = sd2 * (r * z1 + sqrt(1 - r^2) * z2)
            %                       (the Cholesky factor of a 2 x 2 correlation
            %                       matrix, written out)
            %   person block        z times the upper Cholesky factor of the
            %                       covariance matrix diag(sd) * R * diag(sd)
            %                       (the generator factors the correlation
            %                       matrix and scales it; the two routes give
            %                       the same factor)
            %   grids               level (row, column) takes the variates of
            %                       row (column - 1) * rows + row
            % drawEffects must return these values. Because every block uses
            % its own, non-overlapping stretch of the stream, the blocks are
            % independent of one another by the independence of the draws; a
            % block that reused another block's variates could not satisfy
            % this identity.
            d = PsyRATGamma1516Generator.build(struct('name', 'exact', 'nsub', 5, 'nocc', 3, 'nmod', 1, ...
                'counts', struct('rule', 'fixed', 'value', [4 3]), 'seed', 401));
            h = localDistinctHyper(1);
            effects = PsyRATGamma1516Generator.drawEffects(d, h, PsyRATGamma1516Generator.makeStream('effects', 402));

            nsub = d.nsub; nocc = d.nocc; ntrl = d.ntrl;
            testCase.assertEqual([nsub nocc ntrl], [5 3 4]);
            stream = PsyRATGamma1516Generator.makeStream('effects', 402);     % the same stream, from its start
            zPerson = randn(stream, nsub, 4);
            zOccasion = randn(stream, nocc, 2);
            zTrial = randn(stream, ntrl, 2);
            zPersonOccasion = randn(stream, nsub * nocc, 2);
            zPersonTrial = randn(stream, nsub * ntrl, 2);
            zTrialOccasion = randn(stream, ntrl * nocc, 2);
            pair = @(z, sd, r) [sd(1) * z(:, 1), sd(2) * (r * z(:, 1) + sqrt(1 - r ^ 2) * z(:, 2))];

            tolerance = 1e-13;
            covariance = diag(h.sd_id) * h.cor_id * diag(h.sd_id);
            testCase.verifyEqual(effects.person, zPerson * chol(covariance), 'AbsTol', tolerance, 'Person effects.');
            testCase.verifyEqual(effects.occasion, pair(zOccasion, h.sd_occ, h.cor_occ(1, 2)), 'AbsTol', tolerance, 'Occasion effects.');
            testCase.verifyEqual(effects.trial, pair(zTrial, h.sd_trl, h.cor_trl(1, 2)), 'AbsTol', tolerance, 'Trial effects.');
            flat = pair(zPersonOccasion, h.sd_oid, h.cor_oid(1, 2));
            expected = zeros(nsub, nocc, 2);
            for p = 1:nsub
                for o = 1:nocc
                    expected(p, o, :) = flat((o - 1) * nsub + p, :);
                end
            end
            testCase.verifyEqual(effects.personOccasion, expected, 'AbsTol', tolerance, 'Person-by-occasion effects.');
            flat = pair(zPersonTrial, h.sd_tid, h.cor_tid(1, 2));
            expected = zeros(nsub, ntrl, 2);
            for p = 1:nsub
                for t = 1:ntrl
                    expected(p, t, :) = flat((t - 1) * nsub + p, :);
                end
            end
            testCase.verifyEqual(effects.personTrial, expected, 'AbsTol', tolerance, 'Person-by-trial effects.');
            flat = pair(zTrialOccasion, h.sd_to, h.cor_to(1, 2));
            expected = zeros(ntrl, nocc, 2);
            for t = 1:ntrl
                for o = 1:nocc
                    expected(t, o, :) = flat((o - 1) * ntrl + t, :);
                end
            end
            testCase.verifyEqual(effects.trialOccasion, expected, 'AbsTol', tolerance, 'Trial-by-occasion effects.');
            % The stream is now where drawEffects left its own: nothing more
            % and nothing less was drawn.
            used = PsyRATGamma1516Generator.makeStream('effects', 402);
            PsyRATGamma1516Generator.drawEffects(d, h, used);
            testCase.verifyEqual(rand(used, 1, 3), rand(stream, 1, 3), 'drawEffects consumed another number of draws than documented.');
            % The identity distinguishes the blocks: the person-by-trial
            % values are not what the person-by-occasion SDs would give.
            testCase.verifyGreaterThan(max(max(abs(effects.personTrial(:, :, 1) - ...
                reshape(h.sd_oid(1) * zPersonTrial(:, 1), nsub, ntrl)))), 1e-3);
        end

        function testRandomEffectsHaveTheStatedCovariances(testCase)
            % A statistical check of the same thing from the other side: the
            % sample covariance of every block against
            % diag(sd) * correlation * diag(sd), with planted values that
            % differ between blocks. The designs of R4 have too few occasions
            % (2 or 3) and participants (24 to 151) for such a test, so three
            % designs are built for it alone, each with 20,000 levels of one
            % facet (no scores are generated):
            %   A  20,000 participants, 2 occasions, 2 trial levels
            %   B  3 participants, 20,000 occasions, 2 trial levels
            %   C  3 participants, 2 occasions, 20,000 trial levels
            % Each block is tested where it has the most levels: person in A
            % (20,000), occasion in B (20,000), trial in C (20,000),
            % person-by-occasion in B (60,000), person-by-trial in C (60,000),
            % trial-by-occasion in B (40,000).
            %
            % For n levels of a multivariate normal block, the sample
            % covariance entry (i, j) has standard error
            % sqrt((s_ii * s_jj + s_ij^2) / (n - 1)) and a sample mean has
            % standard error sqrt(s_ii / n). 39 statistics (14 for the person
            % block, 5 for each of the others) at level 0.001 in all:
            % |z| < 4.21. Power 0.9 (reference_constants.R, section 10):
            %   20,000 levels   5.5% in a variance (2.7% in an SD), 0.041 in a correlation
            %   40,000 levels   3.9% in a variance (1.9% in an SD), 0.029 in a correlation
            %   60,000 levels   3.2% in a variance (1.6% in an SD), 0.023 in a correlation
            % (With the 300 to 1,200 levels of an earlier version of this
            % test the figures were 22% to 45% in a variance.)
            h = localDistinctHyper(1);
            make = @(name, nsub, nocc, ntrl, seed) PsyRATGamma1516Generator.drawEffects( ...
                PsyRATGamma1516Generator.build(struct('name', name, 'nsub', nsub, 'nocc', nocc, 'nmod', 1, ...
                'counts', struct('rule', 'fixed', 'value', [ntrl ntrl]), 'seed', seed)), ...
                h, PsyRATGamma1516Generator.makeStream('effects', seed + 10));
            A = make('participants', 20000, 2, 2, 411);
            B = make('occasions', 3, 20000, 2, 412);
            C = make('trials', 3, 2, 20000, 413);
            testCase.verifySize(B.occasion, [20000 2]);
            testCase.verifySize(C.personTrial, [3 20000 2]);
            blocks = { ...
                'person',         A.person,                             h.sd_id,  h.cor_id; ...
                'occasion',       B.occasion,                           h.sd_occ, h.cor_occ; ...
                'trial',          C.trial,                              h.sd_trl, h.cor_trl; ...
                'personOccasion', reshape(B.personOccasion, [], 2),     h.sd_oid, h.cor_oid; ...
                'personTrial',    reshape(C.personTrial, [], 2),        h.sd_tid, h.cor_tid; ...
                'trialOccasion',  reshape(B.trialOccasion, [], 2),      h.sd_to,  h.cor_to};
            limit = localNormalCritical(testCase.FAMILY_LEVEL / 39);
            for b = 1:size(blocks, 1)
                target = diag(blocks{b, 3}) * blocks{b, 4} * diag(blocks{b, 3});
                [zMean, zCov] = localCovarianceStatistics(blocks{b, 2}, target);
                testCase.verifyLessThan(zMean, limit, sprintf('Block %s: effects do not have mean zero.', blocks{b, 1}));
                testCase.verifyLessThan(zCov, limit, sprintf('Block %s: effects do not have the stated covariance.', blocks{b, 1}));
            end
            % The check must be able to fail. Gross: against the covariance of
            % another block. Subtle: occasion effects with SDs 5% too large
            % (variances 10% too large, twice the size detected with power 0.9).
            [~, zCov] = localCovarianceStatistics(reshape(C.personTrial, [], 2), diag(h.sd_oid) * h.cor_oid * diag(h.sd_oid));
            testCase.verifyGreaterThan(zCov, 10 * limit);
            [~, zCov] = localCovarianceStatistics(1.05 * B.occasion, diag(h.sd_occ) * h.cor_occ * diag(h.sd_occ));
            testCase.verifyGreaterThan(zCov, limit, 'Occasion SDs 5% too large were not detected.');
            % A correlation off by 0.1 in the occasion block.
            wrongCorrelation = h.cor_occ; wrongCorrelation(1, 2) = h.cor_occ(1, 2) + 0.1; wrongCorrelation(2, 1) = wrongCorrelation(1, 2);
            [~, zCov] = localCovarianceStatistics(B.occasion, diag(h.sd_occ) * wrongCorrelation * diag(h.sd_occ));
            testCase.verifyGreaterThan(zCov, limit, 'A correlation of the occasion effects off by 0.1 was not detected.');
        end

        function testLognormalOptionMatchesTheGammaMeanAndCoefficientOfVariation(testCase)
            % Stage P6 (Draft 7, lines 542 to 544): lognormal scores "of the
            % same conditional means and SDs". The standardized residuals
            % must have mean 0 and variance 1; their third moment must be
            % that of a lognormal, not that of a Gamma. For a lognormal with
            % w = 1 + (sigma / mu)^2 the skewness is (w + 2) * sqrt(w - 1)
            % and the kurtosis is w^4 + 2 * w^3 + 3 * w^2 - 3; a Gamma has
            % skewness 2 * sigma / mu.
            d = PsyRATGamma1516Generator.realisticCell('base', 411);
            hyper = PsyRATGamma1516Prior.medianSet(PsyRATGamma1516Prior.realisticSpec(), 1);
            [data, truth, loglik] = PsyRATGamma1516Generator.generate(d, hyper, ...
                PsyRATGamma1516Generator.makeStream('effects', 412), PsyRATGamma1516Generator.makeStream('data', 413), ...
                struct('family', 'lognormal'));
            testCase.verifyEqual(truth.family, 'lognormal');
            out = localRecompute(data, truth);
            limit = localNormalCritical(testCase.FAMILY_LEVEL / 4);
            for e = 1:2
                rows = out.e == e;
                z = (data.meas(rows) - out.mu(rows)) ./ out.sigma(rows);
                w = 1 + (out.sigma(rows) ./ out.mu(rows)) .^ 2;
                kurtosisLognormal = w .^ 4 + 2 * w .^ 3 + 3 * w .^ 2 - 3;
                testCase.verifyLessThan(abs(sum(z) / sqrt(numel(z))), limit, sprintf('Event %d: mean.', e));
                testCase.verifyLessThan(abs(sum(z .^ 2 - 1) / sqrt(sum(kurtosisLognormal - 1))), limit, sprintf('Event %d: variance.', e));
            end
            % Third moment, in the event with about 53,000 scores. At a
            % coefficient of variation of 1/3 the two skewness values are
            % 1.04 and 0.67, and the mean of z^3 over 53,000 lognormal scores
            % has a standard error near 0.04 (simulated in R), so the mean
            % lies on the lognormal side of the midpoint by about five
            % standard errors.
            rows = out.e == 2;
            z = (data.meas(rows) - out.mu(rows)) ./ out.sigma(rows);
            w = 1 + (out.sigma(rows) ./ out.mu(rows)) .^ 2;
            skewLognormal = mean((w + 2) .* sqrt(w - 1));
            skewGamma = mean(2 * out.sigma(rows) ./ out.mu(rows));
            testCase.verifyLessThan(abs(mean(z .^ 3) - skewLognormal), abs(mean(z .^ 3) - skewGamma), ...
                'The third moment of the lognormal scores is closer to that of a Gamma.');
            % The reported log likelihood is still the Gamma log density of
            % the transmitted scores.
            testCase.verifyEqual(loglik.total, sum(out.rowLogLik), 'RelTol', 1e-10);
            % The family changes the scores only: effects come from the effects stream.
            [~, gammaTruth] = PsyRATGamma1516Generator.generate(d, hyper, ...
                PsyRATGamma1516Generator.makeStream('effects', 412), PsyRATGamma1516Generator.makeStream('data', 413));
            testCase.verifyTrue(isequal(gammaTruth.effects, truth.effects));
            testCase.verifyEqual(gammaTruth.family, 'gamma');
        end

        %==================================================================
        % Determinism and streams
        %==================================================================
        function testGenerationIsDeterministicAndRolesUseDistinctStreams(testCase)
            % Determinism under repeated seeds, and separation of the roles:
            % changing the seed of one role changes that role's draws and no
            % other. That the roles are INDEPENDENT is not something a test
            % of a few numbers can show; it rests on MATLAB's documented
            % guarantee for streams of one family (class header of the
            % generator). What is tested here is that the roles are distinct
            % members of such a family.
            globalStream = RandStream.getGlobalStream();
            before = globalStream.State;
            spec = PsyRATGamma1516Prior.realisticSpec();
            design = PsyRATGamma1516Generator.armS3(421);
            [data, truth, loglik] = PsyRATGamma1516Generator.simulate(design, spec, 422, 423);
            [data2, truth2, loglik2] = PsyRATGamma1516Generator.simulate(PsyRATGamma1516Generator.armS3(421), spec, 422, 423);
            testCase.verifyTrue(isequal(data, data2) && isequal(truth, truth2) && isequal(loglik, loglik2), ...
                'The same three seeds gave different datasets.');
            testCase.verifyEqual(truth.seeds, struct('design', 421, 'parameters', 422, 'data', 423));
            % What a design built from a seed records of its stream:
            % identifiers only, and no NaN (NaN is not equal to NaN, so a NaN
            % placeholder would make the comparison above fail although every
            % number agrees; that happened once, with the design index).
            testCase.verifyEqual(design.stream, struct('generator', 'mrg32k3a', 'seed', 421, 'numStreams', 4, 'streamIndex', 1, ...
                'campaign', false, 'phase', '', 'designIndex', 0, 'designName', ''));
            testCase.verifyEqual(truth.designStream, design.stream);

            % Another data seed: same hyperparameters and effects, other scores.
            [dataB, truthB] = PsyRATGamma1516Generator.simulate(design, spec, 422, 424);
            testCase.verifyTrue(isequal(truthB.hyper, truth.hyper) && isequal(truthB.effects, truth.effects));
            testCase.verifyFalse(isequal(dataB.meas, data.meas));
            % Another parameter seed: other hyperparameters and effects.
            [~, truthC] = PsyRATGamma1516Generator.simulate(design, spec, 425, 423);
            testCase.verifyFalse(isequal(truthC.hyper.sd_id, truth.hyper.sd_id));
            testCase.verifyFalse(isequal(truthC.effects.person, truth.effects.person));
            % Another design seed: other moderators and counts, same hyperparameters.
            designD = PsyRATGamma1516Generator.armS3(426);
            [~, truthD] = PsyRATGamma1516Generator.simulate(designD, spec, 422, 423);
            testCase.verifyFalse(isequal(designD.z, design.z));
            testCase.verifyTrue(isequal(truthD.hyper, truth.hyper));
            % The effects do not depend on the prior sampler's rejections:
            % they come from their own stream of the parameter seed.
            direct = PsyRATGamma1516Generator.drawEffects(design, truth.hyper, PsyRATGamma1516Generator.makeStream('effects', 422));
            testCase.verifyTrue(isequal(direct, truth.effects));
            % The four roles of one seed are the four members of one family
            % (same generator, same seed, same number of streams, indices 1
            % to 4), give different numbers, and each is reproducible.
            roles = PsyRATGamma1516Generator.streamRoles();
            testCase.verifyEqual(roles, {'design', 'hyperparameters', 'effects', 'data'});
            draws = zeros(4, 5);
            for k = 1:4
                stream = PsyRATGamma1516Generator.makeStream(roles{k}, 427);
                testCase.verifyEqual(stream.Type, 'mrg32k3a');
                testCase.verifyEqual(double([stream.Seed stream.NumStreams stream.StreamIndex]), [427 4 k]);
                draws(k, :) = rand(stream, 1, 5);
                testCase.verifyEqual(rand(PsyRATGamma1516Generator.makeStream(roles{k}, 427), 1, 5), draws(k, :));
            end
            testCase.verifyEqual(size(unique(draws, 'rows'), 1), 4, 'Two roles of one seed share a stream.');
            % Nothing above touched the global stream.
            testCase.verifyEqual(globalStream.State, before, 'The global random stream was used.');
        end

        function testCampaignStreamsOfAPhaseNeverShareAStreamIndex(testCase)
            % The campaign's entry points give every design and every dataset
            % role of every phase its own member of ONE stream family (one
            % master seed, one fixed number of streams), so that the
            % independence of all streams rests on MATLAB's documented
            % guarantee and not on distinct seeds.
            layout = PsyRATGamma1516Generator.campaignLayout();
            testCase.verifyEqual(layout.generator, 'mrg32k3a');
            testCase.verifyEqual(layout.phases, {'pilot', 'scored', 'restart', 'development'});
            testCase.verifyEqual(layout.roles, {'design', 'hyperparameters', 'effects', 'data'});
            testCase.verifyEqual(layout.datasetsPerPhase, 100000);
            testCase.verifyEqual(layout.designsPerPhase, 100000);
            testCase.verifyEqual(layout.numStreams, 4 * 100000 * 4);
            % The named designs and their design indices 1 to 12: the arms,
            % the eight cells in the order of the table of section 6, and
            % the design of stage D1.
            names = {'S1', 'S2', 'S3', 'base', 'small', 'large', 'missing', 'two_moderators', 'balanced', 'three', ...
                'three_missing', 'reference_size'};
            testCase.verifyEqual(layout.designNames, names);
            for k = 1:numel(names)
                testCase.verifyEqual(PsyRATGamma1516Generator.campaignDesignIndex(names{k}), k);
            end
            testCase.verifyEqual(PsyRATGamma1516Generator.campaignDesignIndex(13), 13);

            % The index map is one to one. Checked on the positions 1 to 500
            % and the last 3 of every phase (R4 uses fewer than 600 datasets
            % and 12 named designs per phase), all four roles; for the role
            % 'design' the position is a design index, for the other roles a
            % dataset index. 8,048 indices: all different, all within 1 to
            % the number of streams, and each returned to its phase, role,
            % and position by the inverse map.
            positions = [1:500, layout.datasetsPerPhase - 2:layout.datasetsPerPhase];
            index = zeros(numel(layout.phases), numel(positions), numel(layout.roles));
            inverseHolds = true;
            for a = 1:numel(layout.phases)
                for b = 1:numel(positions)
                    for c = 1:numel(layout.roles)
                        index(a, b, c) = PsyRATGamma1516Generator.campaignStreamIndex(layout.phases{a}, positions(b), layout.roles{c});
                        address = PsyRATGamma1516Generator.campaignStreamAddress(index(a, b, c));
                        inverseHolds = inverseHolds && strcmp(address.phase, layout.phases{a}) && ...
                            strcmp(address.role, layout.roles{c}) && address.position == positions(b);
                    end
                end
            end
            testCase.verifyEqual(numel(unique(index(:))), numel(index), 'Two designs, datasets, phases, or roles share a stream index.');
            testCase.verifyTrue(all(index(:) >= 1 & index(:) <= layout.numStreams & index(:) == fix(index(:))));
            testCase.verifyTrue(inverseHolds, 'campaignStreamAddress is not the inverse of campaignStreamIndex.');
            % Design streams are the indices 1, 5, 9, ... of a phase; no
            % dataset stream is one of them.
            designIndices = index(:, :, 1); datasetIndices = index(:, :, 2:4);
            testCase.verifyTrue(all(mod(designIndices(:), 4) == 1) && all(mod(datasetIndices(:), 4) ~= 1));
            % The formula, with numbers typed here: the whole range is used
            % exactly once (the first address has index 1, the last has the
            % number of streams, and the map is the mixed radix number of
            % phase, position, and role).
            testCase.verifyEqual(PsyRATGamma1516Generator.campaignStreamIndex('pilot', 1, 'design'), 1);
            testCase.verifyEqual(PsyRATGamma1516Generator.campaignStreamIndex('development', 100000, 'data'), 1600000);
            testCase.verifyEqual(PsyRATGamma1516Generator.campaignStreamIndex('scored', 17, 'effects'), (100000 + 16) * 4 + 3);
            testCase.verifyEqual(PsyRATGamma1516Generator.campaignStreamIndex('scored', 3, 'design'), (100000 + 2) * 4 + 1);
            testCase.verifyEqual(PsyRATGamma1516Generator.campaignStreamIndex('restart', 3, 'hyperparameters'), (200000 + 2) * 4 + 2);
            testCase.verifyEqual(PsyRATGamma1516Generator.campaignStreamAddress(400067), ...
                struct('phase', 'scored', 'role', 'effects', 'position', 17));

            % The dataset streams that are returned are those members of the
            % family. A dataset has three streams; the design is not among
            % them.
            master = 20261119;
            streams = PsyRATGamma1516Generator.campaignStreams(master, 'scored', 17);
            testCase.verifyEqual(sort(fieldnames(streams))', {'data', 'effects', 'hyperparameters', 'record'});
            for c = 2:numel(layout.roles)
                stream = streams.(layout.roles{c});
                expectedIndex = (100000 + 16) * 4 + c;
                testCase.verifyEqual(stream.Type, 'mrg32k3a');
                testCase.verifyEqual(double([stream.Seed stream.NumStreams stream.StreamIndex]), [master 1600000 expectedIndex]);
                testCase.verifyEqual(streams.record.index.(layout.roles{c}), expectedIndex);
            end
            testCase.verifyEqual(streams.record, struct('generator', 'mrg32k3a', 'masterSeed', master, 'numStreams', 1600000, ...
                'phase', 'scored', 'dataset', 17, 'index', struct('hyperparameters', 400066, 'effects', 400067, 'data', 400068)));
            % Reproducible, and different between roles, datasets, and phases.
            first = rand(streams.data, 1, 4);
            again = PsyRATGamma1516Generator.campaignStreams(master, 'scored', 17);
            testCase.verifyEqual(rand(again.data, 1, 4), first);
            neighbor = PsyRATGamma1516Generator.campaignStreams(master, 'scored', 18);
            pilot = PsyRATGamma1516Generator.campaignStreams(master, 'pilot', 17);
            numbers = [first; rand(again.effects, 1, 4); rand(neighbor.data, 1, 4); rand(pilot.data, 1, 4)];
            testCase.verifyEqual(size(unique(numbers, 'rows'), 1), 4);

            % Inputs outside the layout are refused.
            testCase.verifyError(@() PsyRATGamma1516Generator.campaignStreams(master, 'final', 1), 'PsyRATGamma1516Generator:phase');
            testCase.verifyError(@() PsyRATGamma1516Generator.campaignStreams(master, 'scored', 0), 'PsyRATGamma1516Generator:dataset');
            testCase.verifyError(@() PsyRATGamma1516Generator.campaignStreams(master, 'scored', layout.datasetsPerPhase + 1), ...
                'PsyRATGamma1516Generator:dataset');
            testCase.verifyError(@() PsyRATGamma1516Generator.campaignStreams(2 ^ 32, 'scored', 1), 'PsyRATGamma1516Generator:seed');
            testCase.verifyError(@() PsyRATGamma1516Generator.campaignStreamIndex('scored', 1, 'scores'), 'PsyRATGamma1516Generator:role');
            testCase.verifyError(@() PsyRATGamma1516Generator.campaignStreamIndex('scored', 0, 'design'), 'PsyRATGamma1516Generator:designIndex');
            testCase.verifyError(@() PsyRATGamma1516Generator.campaignStreamIndex('scored', 1.5, 'data'), 'PsyRATGamma1516Generator:dataset');
            testCase.verifyError(@() PsyRATGamma1516Generator.campaignStreamAddress(0), 'PsyRATGamma1516Generator:stream');
            testCase.verifyError(@() PsyRATGamma1516Generator.campaignStreamAddress(1600001), 'PsyRATGamma1516Generator:stream');
            testCase.verifyError(@() PsyRATGamma1516Generator.campaignStreamAddress(2.5), 'PsyRATGamma1516Generator:stream');
            testCase.verifyError(@() PsyRATGamma1516Generator.campaignDesignIndex('S9'), 'PsyRATGamma1516Generator:designIndex');
            testCase.verifyError(@() PsyRATGamma1516Generator.campaignDesignIndex(0), 'PsyRATGamma1516Generator:designIndex');
        end

        function testDatasetsOfOneArmShareOneDesignAndDifferInParametersAndData(testCase)
            % The specification draws a design once and gives it to every
            % dataset of its arm or cell (R4_SPEC_CONSOLIDATED.md, lines 1011
            % to 1018: "Moderator values are drawn once per design"; S3:
            % "trials per cell drawn once with the design"; S4: "the eight
            % designs of section 6, three datasets each"). Here two datasets
            % of arm S3 are generated as the campaign generates them. They
            % must have the identical design (moderator values, trial counts,
            % absences) and different hyperparameters, effects, and scores.
            master = 20261119; phase = 'development';
            spec = PsyRATGamma1516Prior.realisticSpec();
            design = PsyRATGamma1516Generator.campaignDesign(master, phase, 'S3');

            % The design names its stream: phase 4 ('development'), design 3
            % ('S3'), role 1 ('design').
            designStreamIndex = (3 * 100000 + (3 - 1)) * 4 + 1;
            testCase.verifyEqual(design.stream, struct('generator', 'mrg32k3a', 'seed', master, 'numStreams', 1600000, ...
                'streamIndex', designStreamIndex, 'campaign', true, 'phase', phase, 'designIndex', 3, 'designName', 'S3'));
            % The design is what that stream gives from its start. Recomputed
            % with a stream created here, apart from the helper: moderator
            % values first, then the counts of event 1, then those of event 2
            % (25 to 75 and 100 to 200; the last five participants miss the
            % second occasion).
            own = RandStream.create('mrg32k3a', 'NumStreams', 1600000, 'StreamIndices', designStreamIndex, 'Seed', master);
            z = randn(own, 24, 1);
            z = (z - mean(z)) / std(z);
            counts = cat(3, randi(own, [25 75], 24, 2), randi(own, [100 200], 24, 2));
            counts(20:24, 2, :) = 0;
            testCase.verifyEqual(design.z, z, 'The moderator values are not the first draws of the design stream.');
            testCase.verifyEqual(design.counts, counts, 'The trial counts are not the next draws of the design stream.');
            % Building the design again gives the identical design, so it
            % does not matter whether the campaign keeps it or rebuilds it.
            testCase.verifyTrue(isequal(PsyRATGamma1516Generator.campaignDesign(master, phase, 'S3'), design), ...
                'Two calls for the same design gave different designs.');

            % Two datasets of the arm, numbers 5 and 6 of the phase.
            [dataA, truthA] = PsyRATGamma1516Generator.simulateFromStreams(design, spec, ...
                PsyRATGamma1516Generator.campaignStreams(master, phase, 5));
            [dataB, truthB] = PsyRATGamma1516Generator.simulateFromStreams(design, spec, ...
                PsyRATGamma1516Generator.campaignStreams(master, phase, 6));
            % Identical design: the struct, and what the table shows of it.
            testCase.verifyTrue(isequal(truthA.design, design) && isequal(truthB.design, design), 'A dataset changed its design.');
            testCase.verifyEqual(truthA.designStream, design.stream);
            testCase.verifyEqual(truthB.designStream, design.stream);
            testCase.verifyEqual(dataA.id, dataB.id);
            testCase.verifyEqual(dataA.event, dataB.event);
            testCase.verifyEqual(dataA.time, dataB.time);
            testCase.verifyEqual(dataA.dim1, dataB.dim1, 'Two datasets of one arm have different moderator values.');
            testCase.verifyEqual(height(dataA), design.nobs);
            % Different parameters and different scores.
            testCase.verifyFalse(any(truthA.hyper.b == truthB.hyper.b), 'Two datasets share an intercept.');
            testCase.verifyFalse(any(truthA.hyper.sd_id == truthB.hyper.sd_id), 'Two datasets share a person SD.');
            testCase.verifyFalse(any(truthA.effects.person(:) == truthB.effects.person(:)), 'Two datasets share a person effect.');
            testCase.verifyFalse(any(dataA.meas == dataB.meas), 'Two datasets share a score.');
            % What each dataset records: its own three stream indices
            % (phase 4, datasets 5 and 6) and the design it used.
            expectedA = struct('generator', 'mrg32k3a', 'masterSeed', master, 'numStreams', 1600000, 'phase', phase, 'dataset', 5, ...
                'index', struct('hyperparameters', (300000 + 4) * 4 + 2, 'effects', (300000 + 4) * 4 + 3, 'data', (300000 + 4) * 4 + 4, ...
                'design', designStreamIndex), 'designIndex', 3, 'designName', 'S3');
            testCase.verifyEqual(truthA.streams, expectedA);
            testCase.verifyEqual(truthB.streams.dataset, 6);
            testCase.verifyEqual(truthB.streams.index.data, (300000 + 5) * 4 + 4);
            testCase.verifyEqual(truthB.streams.index.design, designStreamIndex);
            % The hyperparameters of dataset 5 are the draw from its own
            % hyperparameter stream, created here from the typed index.
            own = RandStream.create('mrg32k3a', 'NumStreams', 1600000, 'StreamIndices', (300000 + 4) * 4 + 2, 'Seed', master);
            testCase.verifyTrue(isequal(PsyRATGamma1516Prior.draw(spec, own, 1), truthA.hyper), ...
                'The hyperparameters of a dataset are not the draw from its hyperparameter stream.');
            % The same master seed, phase, design, and dataset give the same
            % dataset again.
            [dataAgain, truthAgain] = PsyRATGamma1516Generator.simulateFromStreams( ...
                PsyRATGamma1516Generator.campaignDesign(master, phase, 'S3'), spec, ...
                PsyRATGamma1516Generator.campaignStreams(master, phase, 5));
            testCase.verifyTrue(isequal(dataAgain, dataA) && isequal(truthAgain, truthA), ...
                'The same master seed, phase, design, and dataset gave another dataset.');
        end

        function testDesignsOfDifferentArmsAndPhasesUseDifferentStreams(testCase)
            % Every named design of a phase has its own design stream, the
            % same design in another phase has another, and no design stream
            % is the stream of a dataset.
            master = 20261119;
            layout = PsyRATGamma1516Generator.campaignLayout();
            names = layout.designNames;
            designs = cell(1, numel(names));
            indices = zeros(1, numel(names));
            for k = 1:numel(names)
                designs{k} = PsyRATGamma1516Generator.campaignDesign(master, 'scored', names{k});
                indices(k) = designs{k}.stream.streamIndex;
                testCase.verifyEqual(indices(k), (100000 + (k - 1)) * 4 + 1, sprintf('Stream index of design %s.', names{k}));   % phase 2
                testCase.verifyEqual(designs{k}.stream.designIndex, k);
                testCase.verifyEqual(designs{k}.stream.designName, names{k});
                testCase.verifyEqual(designs{k}.name, names{k});
                testCase.verifyEqual(PsyRATGamma1516Generator.campaignStreamAddress(indices(k)), ...
                    struct('phase', 'scored', 'role', 'design', 'position', k));
            end
            testCase.verifyEqual(numel(unique(indices)), numel(names), 'Two designs share a design stream.');
            % Designs of the same size have different moderator values: the
            % five cells with 80 participants, and the arms S1 and S3.
            sameSize = find(cellfun(@(d) d.nsub == 80, designs));
            testCase.assertEqual(names(sameSize), {'base', 'missing', 'two_moderators', 'balanced', 'three'});
            firstModerator = cell2mat(cellfun(@(d) d.z(:, 1), designs(sameSize), 'UniformOutput', false));     % 80 x 5
            testCase.verifyEqual(size(unique(firstModerator', 'rows'), 1), 5, 'Two cells have the same moderator values.');
            testCase.verifyFalse(isequal(designs{1}.z, designs{3}.z), 'Arms S1 and S3 have the same moderator values.');
            % The same arm in another phase is another draw of the design.
            for phase = {'pilot', 'restart', 'development'}
                other = PsyRATGamma1516Generator.campaignDesign(master, phase{1}, 'S1');
                testCase.verifyEqual(other.stream.phase, phase{1});
                testCase.verifyNotEqual(other.stream.streamIndex, indices(1));
                testCase.verifyFalse(isequal(other.z, designs{1}.z), sprintf('Arm S1 has the same moderator values in the phases scored and %s.', phase{1}));
            end
            % No dataset of the phase uses a design stream (datasets 1 to 12
            % lie in the same blocks of four indices as the twelve designs).
            for dataset = 1:12
                ofDataset = PsyRATGamma1516Generator.campaignStreams(master, 'scored', dataset);
                own = [ofDataset.record.index.hyperparameters ofDataset.record.index.effects ofDataset.record.index.data];
                testCase.verifyFalse(any(ismember(own, indices)), 'A dataset stream is a design stream.');
            end
            % A named design is its constructor applied to that stream: here
            % the cell 'small', with a stream created apart from the helper.
            own = RandStream.create('mrg32k3a', 'NumStreams', 1600000, 'StreamIndices', (100000 + 4) * 4 + 1, 'Seed', master);
            byConstructor = PsyRATGamma1516Generator.realisticCell('small', own);
            testCase.verifyTrue(isequal(rmfield(byConstructor, 'stream'), rmfield(designs{5}, 'stream')));
            testCase.verifyFalse(byConstructor.stream.campaign, 'A design built outside campaignDesign is marked as a design of the campaign.');

            % A design that is not in the catalogue takes a design index above
            % 12 and its configuration.
            config = struct('name', 'custom', 'nsub', 6, 'nocc', 2, 'nmod', 1, 'counts', struct('rule', 'fixed', 'value', [3 4]));
            custom = PsyRATGamma1516Generator.campaignDesign(master, 'development', 13, config);
            testCase.verifyEqual(custom.stream, struct('generator', 'mrg32k3a', 'seed', master, 'numStreams', 1600000, ...
                'streamIndex', (300000 + 12) * 4 + 1, 'campaign', true, 'phase', 'development', 'designIndex', 13, 'designName', 'custom'));
            % Refused: an index of the catalogue with a configuration, a name
            % with a configuration, an index without one, a configuration
            % that brings its own seed, an unknown name or phase, and a seed
            % outside the range.
            withSeed = config; withSeed.seed = 1;
            testCase.verifyError(@() PsyRATGamma1516Generator.campaignDesign(master, 'development', 12, config), 'PsyRATGamma1516Generator:designIndex');
            testCase.verifyError(@() PsyRATGamma1516Generator.campaignDesign(master, 'development', 'S1', config), 'PsyRATGamma1516Generator:design');
            testCase.verifyError(@() PsyRATGamma1516Generator.campaignDesign(master, 'development', 13), 'PsyRATGamma1516Generator:design');
            testCase.verifyError(@() PsyRATGamma1516Generator.campaignDesign(master, 'development', 13, withSeed), 'PsyRATGamma1516Generator:design');
            testCase.verifyError(@() PsyRATGamma1516Generator.campaignDesign(master, 'development', 'S9'), 'PsyRATGamma1516Generator:designIndex');
            testCase.verifyError(@() PsyRATGamma1516Generator.campaignDesign(master, 'final', 'S1'), 'PsyRATGamma1516Generator:phase');
            testCase.verifyError(@() PsyRATGamma1516Generator.campaignDesign(2 ^ 32, 'scored', 'S1'), 'PsyRATGamma1516Generator:seed');
        end

        function testDesignOfAnotherMasterSeedOrPhaseIsRefused(testCase)
            % simulateFromStreams takes a design only if it is a design of
            % the same campaign (generator, master seed, number of streams)
            % and the same phase as the dataset, built by campaignDesign.
            master = 20261119; phase = 'development';
            spec = PsyRATGamma1516Prior.realisticSpec();
            design = PsyRATGamma1516Generator.campaignDesign(master, phase, 'S1');
            streams = @() PsyRATGamma1516Generator.campaignStreams(master, phase, 7);     % new stream objects at every call
            % The right design is accepted.
            [data, truth] = PsyRATGamma1516Generator.simulateFromStreams(design, spec, streams());
            testCase.verifyEqual(height(data), design.nobs);
            testCase.verifyEqual(truth.streams.designName, 'S1');

            id = 'PsyRATGamma1516Generator:stream';
            refuses = @(d) testCase.verifyError(@() PsyRATGamma1516Generator.simulateFromStreams(d, spec, streams()), id);
            % Another master seed, and another phase.
            refuses(PsyRATGamma1516Generator.campaignDesign(master + 1, phase, 'S1'));
            refuses(PsyRATGamma1516Generator.campaignDesign(master, 'pilot', 'S1'));
            refuses(PsyRATGamma1516Generator.campaignDesign(master, 'scored', 'S1'));
            % A design from a plain seed.
            refuses(PsyRATGamma1516Generator.armS1(5));
            % The constructor applied to the right stream, but not through
            % campaignDesign: the same moderator values, and still refused,
            % because nothing shows that the stream was at its start.
            own = RandStream.create('mrg32k3a', 'NumStreams', 1600000, 'StreamIndices', design.stream.streamIndex, 'Seed', master);
            byHand = PsyRATGamma1516Generator.armS1(own);
            testCase.verifyEqual(byHand.z, design.z);
            refuses(byHand);
            % Records changed by hand: a pilot design relabeled as a design
            % of this phase, another design index, another number of streams,
            % and no record at all.
            relabeled = PsyRATGamma1516Generator.campaignDesign(master, 'pilot', 'S1');
            relabeled.stream.phase = phase;
            refuses(relabeled);
            changed = design; changed.stream.designIndex = 2;
            refuses(changed);
            changed = design; changed.stream.numStreams = 4;
            refuses(changed);
            changed = design; changed.stream.campaign = false;
            refuses(changed);
            refuses(rmfield(design, 'stream'));
            % Streams that did not come from campaignStreams (no record).
            loose = struct('hyperparameters', PsyRATGamma1516Generator.makeStream('hyperparameters', 1), ...
                'effects', PsyRATGamma1516Generator.makeStream('effects', 1), 'data', PsyRATGamma1516Generator.makeStream('data', 1));
            testCase.verifyError(@() PsyRATGamma1516Generator.simulateFromStreams(design, spec, loose), id);
        end

        function testSameCampaignDatasetTwiceInterleavedWithOthersIsIdentical(testCase)
            % A preregistered campaign needs every dataset to be a function
            % of its identifiers alone: master seed, phase, design, dataset
            % index, and prior. Here one dataset is generated, then another
            % dataset of the same arm, then a dataset of another arm, then
            % the first one again, in one session and through the campaign's
            % entry points. The first and the last must be equal in every
            % field of the truth, in every column of the table, in the log
            % likelihood, and in the table hash.
            %
            % The comparison goes field by field and names the fields that
            % differ, and it says when two fields hold the same content and
            % differ only because NaN is not equal to NaN. An earlier version
            % of the generator wrote NaN for "no design index" into the
            % stream record of a design built from a seed. Every number of
            % two such designs agreed, and isequal called them different; two
            % tests of this class failed without naming the field. This test
            % names it.
            master = 20261119; phase = 'development';
            spec = PsyRATGamma1516Prior.realisticSpec();
            globalStream = RandStream.getGlobalStream();
            before = globalStream.State;

            [dataFirst, truthFirst, loglikFirst] = PsyRATGamma1516Generator.campaignDataset(master, phase, 'S3', 21, spec);
            [dataOther, truthOther] = PsyRATGamma1516Generator.campaignDataset(master, phase, 'S3', 22, spec);   % same arm, next dataset
            [dataArm, truthArm] = PsyRATGamma1516Generator.campaignDataset(master, phase, 'S2', 23, spec);       % another arm
            [dataAgain, truthAgain, loglikAgain] = PsyRATGamma1516Generator.campaignDataset(master, phase, 'S3', 21, spec);

            % ---- the first and the last are the same dataset --------------------
            differing = [localDifferingFields(truthFirst, truthAgain, 'truth'), localDifferingFields(loglikFirst, loglikAgain, 'loglik')];
            testCase.verifyEmpty(differing, sprintf('The same dataset, generated twice, differs in: %s', strjoin(differing, '; ')));
            testCase.verifyEqual(dataAgain.Properties.VariableNames, dataFirst.Properties.VariableNames);
            for column = dataFirst.Properties.VariableNames
                testCase.verifyEqual(dataAgain.(column{1}), dataFirst.(column{1}), sprintf('Column %s of the table differs.', column{1}));
            end
            testCase.verifyNotEmpty(regexp(truthFirst.tableSha256, '^[0-9a-f]{64}$', 'once'), 'The truth holds no table hash.');
            testCase.verifyEqual(truthAgain.tableSha256, truthFirst.tableSha256, 'The table hash differs.');
            testCase.verifyEqual(PsyRATGamma1516Generator.tableHash(dataAgain), truthFirst.tableSha256, ...
                'The hash of the second table is not the hash recorded for the first.');
            % The plain comparison of whole results, as the other tests make it.
            testCase.verifyTrue(isequal(dataFirst, dataAgain) && isequal(truthFirst, truthAgain) && isequal(loglikFirst, loglikAgain), ...
                'The same master seed, phase, design, and dataset gave another result.');
            % No field of the result holds NaN, and none holds anything but
            % numbers, text, and logical values (in particular no stream
            % object, whose state would change with use).
            holdsNan = @(v) isnumeric(v) && any(isnan(v(:)));
            notPlain = @(v) ~(isnumeric(v) || ischar(v) || islogical(v));
            withNan = [localFieldsWhere(truthFirst, 'truth', holdsNan), localFieldsWhere(loglikFirst, 'loglik', holdsNan)];
            testCase.verifyEmpty(withNan, sprintf('Fields that hold NaN: %s', strjoin(withNan, '; ')));
            objects = localFieldsWhere(truthFirst, 'truth', notPlain);
            testCase.verifyEmpty(objects, sprintf('Fields that hold something other than numbers, text, or logical values: %s', strjoin(objects, '; ')));

            % ---- the datasets in between are other datasets ----------------------
            testCase.verifyEqual(truthOther.streams.dataset, 22);
            testCase.verifyEqual(truthOther.streams.designName, 'S3');
            testCase.verifyTrue(isequal(truthOther.design, truthFirst.design), 'Two datasets of one arm have different designs.');
            testCase.verifyLessThan(mean(dataOther.meas == dataFirst.meas), 0.01, 'Datasets 21 and 22 share their scores.');
            testCase.verifyNotEqual(truthOther.tableSha256, truthFirst.tableSha256);
            testCase.verifyEqual(truthArm.streams.designName, 'S2');
            testCase.verifyEqual([truthArm.design.nocc truthArm.design.nmod], [3 2]);
            testCase.verifyNotEqual(height(dataArm), height(dataFirst));

            % ---- the three separate steps give the same dataset -----------------
            % The design is built once and serves another dataset first. A
            % design is a plain struct and is not consumed by use.
            design = PsyRATGamma1516Generator.campaignDesign(master, phase, 'S3');
            PsyRATGamma1516Generator.simulateFromStreams(design, spec, PsyRATGamma1516Generator.campaignStreams(master, phase, 24));
            [dataSteps, truthSteps, loglikSteps] = PsyRATGamma1516Generator.simulateFromStreams(design, spec, ...
                PsyRATGamma1516Generator.campaignStreams(master, phase, 21));
            differing = [localDifferingFields(truthFirst, truthSteps, 'truth'), localDifferingFields(loglikFirst, loglikSteps, 'loglik')];
            testCase.verifyEmpty(differing, sprintf('The one-call form and the three steps differ in: %s', strjoin(differing, '; ')));
            testCase.verifyTrue(isequal(dataSteps, dataFirst));
            testCase.verifyEqual(truthSteps.tableSha256, truthFirst.tableSha256);

            % ---- the form with three seeds, the same way -------------------------
            [dataSeed, truthSeed, loglikSeed] = PsyRATGamma1516Generator.simulate(PsyRATGamma1516Generator.armS3(421), spec, 422, 423);
            PsyRATGamma1516Generator.simulate(PsyRATGamma1516Generator.armS1(424), spec, 425, 426);
            [dataSeedAgain, truthSeedAgain, loglikSeedAgain] = PsyRATGamma1516Generator.simulate(PsyRATGamma1516Generator.armS3(421), spec, 422, 423);
            differing = [localDifferingFields(truthSeed, truthSeedAgain, 'truth'), localDifferingFields(loglikSeed, loglikSeedAgain, 'loglik')];
            testCase.verifyEmpty(differing, sprintf('The same three seeds, used twice, differ in: %s', strjoin(differing, '; ')));
            testCase.verifyTrue(isequal(dataSeed, dataSeedAgain));
            testCase.verifyEqual(truthSeedAgain.tableSha256, truthSeed.tableSha256);
            withNan = localFieldsWhere(truthSeed, 'truth', holdsNan);
            testCase.verifyEmpty(withNan, sprintf('Fields that hold NaN: %s', strjoin(withNan, '; ')));
            % Two designs from one seed, field by field (the comparison that
            % failed when the design index of such a design was NaN).
            differing = localDifferingFields(PsyRATGamma1516Generator.armS3(103), PsyRATGamma1516Generator.armS3(103), 'design');
            testCase.verifyEmpty(differing, sprintf('Two designs from one seed differ in: %s', strjoin(differing, '; ')));

            % ---- the comparison itself can fail, and says where -------------------
            changed = truthFirst; changed.effects.person(3, 2) = changed.effects.person(3, 2) + 1e-12;
            testCase.verifyEqual(localDifferingFields(truthFirst, changed, 'truth'), {'truth.effects.person'});
            changed = truthFirst; changed.design.stream.designIndex = NaN;
            testCase.verifyEqual(localDifferingFields(changed, changed, 'truth'), ...
                {'truth.design.stream.designIndex (same content; differs only because NaN is not equal to NaN)'});
            testCase.verifyEqual(localFieldsWhere(changed, 'truth', holdsNan), {'truth.design.stream.designIndex'});
            % Nothing above touched the global stream.
            testCase.verifyEqual(globalStream.State, before, 'The global random stream was used.');
        end

        function testStreamsThatHaveBeenUsedAreRefused(testCase)
            % A RandStream object is advanced by every draw. If a set of
            % streams that one call has used were accepted by another, the
            % second call would give other numbers under the same record,
            % and the result would depend on what happened earlier in the
            % session. simulateFromStreams therefore takes the three streams
            % only if they are the ones their record names and each is at
            % its start.
            master = 20261119; phase = 'development';
            spec = PsyRATGamma1516Prior.realisticSpec();
            design = PsyRATGamma1516Generator.campaignDesign(master, phase, 'S1');
            id = 'PsyRATGamma1516Generator:stream';
            streams = PsyRATGamma1516Generator.campaignStreams(master, phase, 31);
            [data, truth] = PsyRATGamma1516Generator.simulateFromStreams(design, spec, streams);
            % The same objects again: they have been used.
            testCase.verifyError(@() PsyRATGamma1516Generator.simulateFromStreams(design, spec, streams), id);
            % One number taken from one of the three streams.
            for role = {'hyperparameters', 'effects', 'data'}
                used = PsyRATGamma1516Generator.campaignStreams(master, phase, 31);
                rand(used.(role{1}));
                testCase.verifyError(@() PsyRATGamma1516Generator.simulateFromStreams(design, spec, used), id, ...
                    sprintf('A %s stream that had been used was accepted.', role{1}));
            end
            % A stream of another dataset under the record of this one, and a
            % record that names another dataset than the streams belong to.
            mixed = PsyRATGamma1516Generator.campaignStreams(master, phase, 31);
            other = PsyRATGamma1516Generator.campaignStreams(master, phase, 32);
            mixed.data = other.data;
            testCase.verifyError(@() PsyRATGamma1516Generator.simulateFromStreams(design, spec, mixed), id);
            edited = PsyRATGamma1516Generator.campaignStreams(master, phase, 31);
            edited.record.dataset = 32;
            testCase.verifyError(@() PsyRATGamma1516Generator.simulateFromStreams(design, spec, edited), id);
            edited = PsyRATGamma1516Generator.campaignStreams(master, phase, 31);
            edited.record = rmfield(edited.record, 'index');
            testCase.verifyError(@() PsyRATGamma1516Generator.simulateFromStreams(design, spec, edited), id);
            % A new set gives the dataset again, and so does the one-call
            % form; the design, a plain struct, served every call above.
            [dataAgain, truthAgain] = PsyRATGamma1516Generator.simulateFromStreams(design, spec, ...
                PsyRATGamma1516Generator.campaignStreams(master, phase, 31));
            testCase.verifyTrue(isequal(dataAgain, data) && isequal(truthAgain, truth), 'A new set of streams gave another dataset.');
            [dataOneCall, truthOneCall] = PsyRATGamma1516Generator.campaignDataset(master, phase, 'S1', 31, spec);
            testCase.verifyTrue(isequal(dataOneCall, data) && isequal(truthOneCall, truth), 'campaignDataset gave another dataset.');
            % campaignDataset also takes a design that campaignDesign returned.
            [dataGiven, truthGiven] = PsyRATGamma1516Generator.campaignDataset(master, phase, design, 31, spec);
            testCase.verifyTrue(isequal(dataGiven, data) && isequal(truthGiven, truth));
        end

        function testCreationTimeOfCampaignStreamsIsReported(testCase)
            % The campaign's family has 1,600,000 streams. MATLAB accepts
            % that number and any index up to it; what creating a stream
            % with a large index costs is not documented. This test creates
            % the streams of one dataset and one design at the first and at
            % the last index of the family, checks that they are the members
            % asked for, and PRINTS the wall time of each step, so that the
            % log of every run records the cost. The times are not compared
            % with a tight limit; one minute per step is refused, because a
            % campaign of several hundred datasets could not use such
            % streams.
            master = 20261119;
            layout = PsyRATGamma1516Generator.campaignLayout();
            last = layout.datasetsPerPhase;
            config = struct('name', 'timing', 'nsub', 6, 'nocc', 2, 'nmod', 1, 'counts', struct('rule', 'fixed', 'value', [3 4]));
            seconds = zeros(1, 5);
            started = tic; PsyRATGamma1516Generator.campaignStreams(master, 'pilot', 1); seconds(1) = toc(started);
            started = tic; streams = PsyRATGamma1516Generator.campaignStreams(master, 'development', last); seconds(2) = toc(started);
            started = tic; again = PsyRATGamma1516Generator.campaignStreams(master, 'development', last); seconds(3) = toc(started);
            started = tic; PsyRATGamma1516Generator.campaignDesign(master, 'pilot', 'S1'); seconds(4) = toc(started);
            started = tic; design = PsyRATGamma1516Generator.campaignDesign(master, 'development', last, config); seconds(5) = toc(started);
            fprintf(['\n[TestGamma1516Generator] Wall time of creating campaign streams (NumStreams = %d), in seconds:\n' ...
                '  three streams of dataset 1 of the first phase (first call of the session):  %.4f\n' ...
                '  three streams of dataset %d of the last phase (stream indices up to %d): %.4f\n' ...
                '  the same three streams again:                                               %.4f\n' ...
                '  design S1 of the first phase (stream index 1, design built):                %.4f\n' ...
                '  a six-participant design at design index %d of the last phase:          %.4f\n'], ...
                layout.numStreams, seconds(1), last, layout.numStreams, seconds(2), seconds(3), seconds(4), last, seconds(5));
            % The streams at the end of the family are the members asked for
            % and are reproducible.
            testCase.verifyEqual(double([streams.data.Seed streams.data.NumStreams streams.data.StreamIndex]), [master 1600000 1600000]);
            testCase.verifyEqual(design.stream.streamIndex, 1600000 - 3);
            numbers = rand(streams.data, 1, 4);
            testCase.verifyEqual(rand(again.data, 1, 4), numbers);
            testCase.verifyFalse(isequal(rand(again.effects, 1, 4), numbers));
            testCase.verifyTrue(all(isfinite(seconds) & seconds >= 0));
            testCase.verifyLessThan(max(seconds), 60, 'Creating the streams of one dataset or design took more than a minute.');
        end

        %==================================================================
        % Deliberately wrong inputs (each must be detected)
        %==================================================================
        function testInflatedObservationVarianceInOneEventIsDetected(testCase)
            % Scores of event 2 are generated with a larger observation
            % variance than the truth states: the log residual-SD intercept
            % of that event is raised by log(f) / 2, which multiplies the
            % variance by f, while the checks use the truth without the
            % change. Same seeds, so the realized effects are the same.
            d = PsyRATGamma1516Generator.armS3(431);
            hyper = PsyRATGamma1516Prior.medianSet(PsyRATGamma1516Prior.realisticSpec(), 1);
            make = @(h) PsyRATGamma1516Generator.generate(d, h, ...
                PsyRATGamma1516Generator.makeStream('effects', 432), PsyRATGamma1516Generator.makeStream('data', 433));
            [~, truth] = make(hyper);
            limit = localNormalCritical(testCase.FAMILY_LEVEL / 12);

            % Variance doubled: the PIT check fails in event 2 and only there.
            doubled = hyper; doubled.b_sigma(2) = doubled.b_sigma(2) + 0.5 * log(2);
            [wrongData, wrongTruth] = make(doubled);
            testCase.assertTrue(isequal(wrongTruth.effects, truth.effects), 'The two datasets must share their effects.');
            out = localRecompute(wrongData, truth);
            pit1 = out.pit(out.e == 1); pit2 = out.pit(out.e == 2);
            testCase.verifyGreaterThan(localKsUniform(pit2), testCase.pitCritical(numel(pit2), 6), ...
                'A doubled observation variance in event 2 was not detected by the PIT check.');
            testCase.verifyLessThan(localKsUniform(pit1), testCase.pitCritical(numel(pit1), 6), ...
                'Event 1 failed although only event 2 was changed.');
            [~, varianceStatistic2] = localGammaMoments(out, 2);
            testCase.verifyGreaterThan(varianceStatistic2, limit);

            % Variance 25% too large: the PIT check is not reliable at this
            % size (see the class header); the variance statistic is.
            larger = hyper; larger.b_sigma(2) = larger.b_sigma(2) + 0.5 * log(1.25);
            wrongData = make(larger);
            out = localRecompute(wrongData, truth);
            [meanStatistic1, varianceStatistic1] = localGammaMoments(out, 1);
            [~, varianceStatistic2] = localGammaMoments(out, 2);
            testCase.verifyGreaterThan(varianceStatistic2, limit, ...
                'An observation variance 25% too large in event 2 was not detected by the variance statistic.');
            testCase.verifyLessThan(abs(varianceStatistic1), limit, 'Event 1 failed although only event 2 was changed.');
            testCase.verifyLessThan(abs(meanStatistic1), limit);
        end

        function testIndexPermutationBetweenTruthAndTableIsDetected(testCase)
            d = PsyRATGamma1516Generator.armS3(441);
            [data, truth, loglik] = PsyRATGamma1516Generator.generate(d, localDistinctHyper(1), ...
                PsyRATGamma1516Generator.makeStream('effects', 442), PsyRATGamma1516Generator.makeStream('data', 443));
            good = localRecompute(data, truth);
            testCase.assertEqual(loglik.total, sum(good.rowLogLik), 'RelTol', 1e-10);
            different = @(value) abs(value - loglik.total) > 1e-9 * abs(loglik.total);   % ten times the tolerance above

            % (a) Two participants exchange their labels in the table. The
            % index comparison sees it, and so does the log likelihood.
            swapped = data;
            first = strcmp(data.id, 'P001'); second = strcmp(data.id, 'P002');
            swapped.id(first) = {'P002'}; swapped.id(second) = {'P001'};
            out = localRecompute(swapped, truth);
            testCase.verifyFalse(isequal(out.p, truth.index.p), 'Exchanged participant labels were not seen in the index.');
            testCase.verifyTrue(different(sum(out.rowLogLik)), 'Exchanged participant labels were not seen in the log likelihood.');

            % (b) The scores of every cell are put in reverse trial order.
            % Trials carry no label, so the indices derived from the table
            % are unchanged; this is the reason the log likelihood identity
            % is needed. It sees the change.
            reversed = data;
            [~, ~, cellNumber] = unique([good.p good.o good.e], 'rows', 'stable');
            for c = 1:max(cellNumber)
                rows = find(cellNumber == c);
                reversed.meas(rows) = data.meas(flipud(rows));
            end
            out = localRecompute(reversed, truth);
            testCase.verifyTrue(isequal(out.t, truth.index.t), 'Reversing scores within cells should leave the derived indices unchanged.');
            testCase.verifyTrue(different(sum(out.rowLogLik)), 'Reversed trial order was not seen in the log likelihood.');

            % (c) The truth is permuted instead: two participants exchange
            % their effects, and two trial levels exchange theirs.
            permuted = truth;
            permuted.effects.person([1 2], :) = truth.effects.person([2 1], :);
            out = localRecompute(data, permuted);
            testCase.verifyTrue(different(sum(out.rowLogLik)), 'Exchanged person effects were not seen in the log likelihood.');
            permuted = truth;
            permuted.effects.trial([1 2], :) = truth.effects.trial([2 1], :);
            out = localRecompute(data, permuted);
            testCase.verifyTrue(different(sum(out.rowLogLik)), 'Exchanged trial effects were not seen in the log likelihood.');
            % (d) The two events exchange their observation SD intercepts.
            permuted = truth;
            permuted.hyper.b_sigma = truth.hyper.b_sigma([2 1]);
            out = localRecompute(data, permuted);
            testCase.verifyTrue(different(sum(out.rowLogLik)), 'Exchanged residual-SD intercepts were not seen in the log likelihood.');
        end

        function testLognormalScoresThroughTheGammaTransformAreDetected(testCase)
            % Lognormal scores with the Gamma model's means and SDs, pushed
            % through the Gamma PIT. On the base cell (80 participants, two
            % occasions, reference counts) the frequent event has about
            % 53,000 scores; at a coefficient of variation near 1/3 the two
            % distribution functions differ by about 0.023, which is 2.1 to
            % 2.8 times the critical value in the R port. Gamma scores on the
            % same design and effects pass, so the failure is due to the
            % family and not to the design.
            d = PsyRATGamma1516Generator.realisticCell('base', 451);
            hyper = PsyRATGamma1516Prior.medianSet(PsyRATGamma1516Prior.realisticSpec(), 1);
            families = {'gamma', 'lognormal'};
            statistic = zeros(2, 2); critical = zeros(2, 2);
            for f = 1:2
                [data, truth] = PsyRATGamma1516Generator.generate(d, hyper, ...
                    PsyRATGamma1516Generator.makeStream('effects', 452), PsyRATGamma1516Generator.makeStream('data', 453), ...
                    struct('family', families{f}));
                out = localRecompute(data, truth);
                for e = 1:2
                    pit = out.pit(out.e == e);
                    statistic(f, e) = localKsUniform(pit);
                    critical(f, e) = testCase.pitCritical(numel(pit), 6);
                end
            end
            testCase.verifyLessThan(statistic(1, 1), critical(1, 1), 'Gamma scores, event 1.');
            testCase.verifyLessThan(statistic(1, 2), critical(1, 2), 'Gamma scores, event 2.');
            testCase.verifyGreaterThan(statistic(2, 2), critical(2, 2), ...
                'Lognormal scores were not detected by the Gamma PIT in the frequent event.');
        end

        %==================================================================
        % Refusal and invalid inputs
        %==================================================================
        function testDatasetWithANonPositiveScoreIsMarkedRefused(testCase)
            % A residual SD about 400 times the mean gives a Gamma shape near
            % 6e-6, for which most draws underflow to zero. Such a dataset is
            % returned and marked, not silently repaired, so that the
            % campaign can count it (Draft 7, lines 383 to 384).
            d = PsyRATGamma1516Generator.armS1(461);
            hyper = PsyRATGamma1516Prior.medianSet(PsyRATGamma1516Prior.realisticSpec(), 1);
            hyper.b_sigma = hyper.b + 6;
            [data, truth, loglik] = PsyRATGamma1516Generator.generate(d, hyper, ...
                PsyRATGamma1516Generator.makeStream('effects', 462), PsyRATGamma1516Generator.makeStream('data', 463));
            testCase.verifyTrue(truth.refused);
            testCase.verifyNotEmpty(truth.refusalReason);
            testCase.verifyTrue(any(data.meas <= 0));
            testCase.verifyTrue(isnan(loglik.total) && all(isnan(loglik.event)));
            testCase.verifyEqual(height(data), d.nobs);
            % The summaries a pilot needs to report such draws.
            testCase.verifyTrue(truth.summary.anyZeroScore);
            testCase.verifyFalse(truth.summary.anyNonFiniteScore);
            testCase.verifyEqual(truth.summary.smallestScore, 0);
            % With a shape this small a few draws can also land on a positive
            % score below realmin, which is refused too (ruling of
            % 2026-11-27, item 3); such rows are counted in both fields.
            belowNormal = nnz(data.meas > 0 & data.meas < realmin);
            testCase.verifyEqual(truth.summary.nBelowSmallestNormalRows, belowNormal);
            testCase.verifyEqual(truth.summary.anyBelowSmallestNormalScore, belowNormal > 0);
            testCase.verifyEqual(truth.summary.nRefusedRows, nnz(data.meas <= 0) + belowNormal);
            testCase.verifyEqual(sum(truth.summary.nRefusedRowsByEvent), truth.summary.nRefusedRows);
            testCase.verifyLessThan(truth.summary.shapeRange(2), 1e-3, 'The summary must show the very small Gamma shapes.');
            testCase.verifyEqual(truth.summary.nRowsWithoutGammaParameters, 0);
        end

        function testNonFiniteGammaParametersGiveARefusalAndNoError(testCase)
            % Log means near 800 are beyond the range of a double after
            % exponentiation, so the Gamma shape and rate are infinite. Not
            % reachable under either prior; a campaign loop must still not
            % stop on it. The scores of such rows are NaN, and the dataset is
            % refused by the rule that looks at the scores.
            d = PsyRATGamma1516Generator.armS1(465);
            hyper = PsyRATGamma1516Prior.medianSet(PsyRATGamma1516Prior.realisticSpec(), 1);
            hyper.b = hyper.b + 800;
            for family = {'gamma', 'lognormal'}
                [data, truth, loglik] = PsyRATGamma1516Generator.generate(d, hyper, ...
                    PsyRATGamma1516Generator.makeStream('effects', 466), PsyRATGamma1516Generator.makeStream('data', 467), ...
                    struct('family', family{1}));
                testCase.verifyTrue(truth.refused, family{1});
                testCase.verifyTrue(contains(truth.refusalReason, 'shape or rate'), 'The reason must name the cause.');
                testCase.verifyTrue(all(isnan(data.meas)));
                testCase.verifyTrue(truth.summary.anyNonFiniteScore);
                testCase.verifyEqual(truth.summary.nRowsWithoutGammaParameters, d.nobs);
                testCase.verifyEqual(truth.summary.nRefusedRows, d.nobs);
                testCase.verifyTrue(isnan(truth.summary.smallestScore));
                testCase.verifyTrue(isnan(loglik.total));
            end
        end

        function testRefusalDependsOnTheScoresOnlyAndSummariesDescribeTheDataset(testCase)
            % For simulation-based calibration to stay valid on the datasets
            % that are kept, the refusal mark must be a function of the data.
            % Here it is recomputed from the table alone for kept and refused
            % datasets. For a kept dataset the summaries are checked against
            % the table and against the recomputed Gamma shapes.
            spec = PsyRATGamma1516Prior.realisticSpec();
            d = PsyRATGamma1516Generator.armS3(471);
            normal = PsyRATGamma1516Prior.medianSet(spec, 1);
            extreme = normal; extreme.b_sigma = normal.b + 6;
            cases = {normal, extreme};
            for c = 1:2
                [data, truth] = PsyRATGamma1516Generator.generate(d, cases{c}, ...
                    PsyRATGamma1516Generator.makeStream('effects', 472), PsyRATGamma1516Generator.makeStream('data', 473));
                % The three cases of the rule, written out here from the
                % table: not finite, not positive, or positive and below
                % realmin (ruling of 2026-11-27, item 3).
                offending = ~isfinite(data.meas) | ~(data.meas > 0) | (data.meas > 0 & data.meas < realmin);
                fromScores = any(offending);
                testCase.verifyEqual(truth.refused, fromScores, 'The refusal mark is not a function of the scores.');
                testCase.verifyEqual(truth.summary.nRefusedRows, nnz(offending));
                testCase.verifyEqual(truth.summary.nBelowSmallestNormalRows, nnz(data.meas > 0 & data.meas < realmin));
                % The driver's recomputable record reaches the same decision.
                testCase.verifyEqual(~isempty(PsyRATGamma1516Driver.refusalRecord(data.meas)), truth.refused, ...
                    'The generator and the driver''s refusal record disagree.');
                testCase.verifyEqual(truth.summary.nRows, height(data));
            end
            [data, truth] = PsyRATGamma1516Generator.generate(d, normal, ...
                PsyRATGamma1516Generator.makeStream('effects', 472), PsyRATGamma1516Generator.makeStream('data', 473));
            out = localRecompute(data, truth);
            summary = truth.summary;
            testCase.verifyFalse(truth.refused);
            testCase.verifyEqual([summary.smallestScore summary.largestScore], [min(data.meas) max(data.meas)]);
            testCase.verifyFalse(summary.anyZeroScore || summary.anyNonFiniteScore);
            testCase.verifyFalse(summary.anyBelowSmallestNormalScore);
            testCase.verifyEqual(summary.nBelowSmallestNormalRows, 0);
            testCase.verifyEqual(summary.nRefusedRowsByEvent, [0 0]);
            testCase.verifyEqual(summary.shapeRange, [min(out.shape) max(out.shape)], 'RelTol', 1e-12);
            for e = 1:2
                testCase.verifyEqual(summary.shapeRangeByEvent(e, :), [min(out.shape(out.e == e)) max(out.shape(out.e == e))], 'RelTol', 1e-12);
            end
        end

        function testAPositiveScoreBelowRealminIsRefusedAsTransmitted(testCase)
            % Owner's ruling of 2026-11-27, item 3: a transmitted score that
            % is positive but below realmin is refused, because CmdStan's
            % data reader rejects it ("data meas value 8.794368e-322 beyond
            % numeric range") and every chain stops. No generated dataset
            % can be made to hold such a score on demand without searching
            % seeds, so the rule is reached through refusalOfScores, the
            % step generate applies to its transmitted scores. No stream is
            % drawn from. Without the ruling's change, row 2 below is kept
            % and this test fails.
            %
            % The scores are first put through asTransmitted, so that the
            % boundary is tested on what CmdStan receives and not on a guess
            % about seven-digit rounding. Rows: an ordinary score; the
            % subnormal of the failed run; realmin; a raw score just below
            % realmin that prints as 2.225074e-308 (above realmin); a raw
            % score that prints as 2.225073e-308 (below realmin).
            raw = [1.5; 8.794368e-322; realmin; 2.2250738e-308; 2.2250734e-308];
            meas = PsyRATGamma1516Generator.asTransmitted(raw);
            % What the seven-digit text does at the boundary.
            testCase.verifyTrue(meas(2) > 0 && meas(2) < realmin, 'The subnormal must reach CmdStan as a positive subnormal.');
            testCase.verifyGreaterThanOrEqual(meas(3), realmin, 'realmin is printed as 2.225074e-308, above realmin.');
            testCase.verifyLessThan(raw(4), realmin);
            testCase.verifyGreaterThanOrEqual(meas(4), realmin, 'A raw subnormal that rounds up to a normal value is kept.');
            testCase.verifyTrue(meas(5) > 0 && meas(5) < realmin, '2.225073e-308 is below realmin.');

            [rows, reason, below] = PsyRATGamma1516Generator.refusalOfScores(meas);
            testCase.verifyEqual(rows, [false; true; false; false; true]);
            testCase.verifyEqual(below, [false; true; false; false; true]);
            testCase.verifySubstring(reason, 'below the smallest normal double');
            testCase.verifyFalse(contains(reason, 'not finite or not positive'), 'Only the case that occurred is named.');
            % The driver's recomputable record agrees: the new rule, both rows.
            rec = PsyRATGamma1516Driver.refusalRecord(meas);
            testCase.verifyEqual(rec.rule, 'score_below_smallest_normal_double');
            testCase.verifyEqual(rec.n_offending, nnz(rows));
            testCase.verifyEqual(rec.first_offending_row, 2);
            % realmin itself is accepted, typed directly (no seven-digit
            % text can read back as exactly realmin).
            [rows, reason, below] = PsyRATGamma1516Generator.refusalOfScores([1; realmin]);
            testCase.verifyFalse(any(rows) || any(below));
            testCase.verifyEmpty(reason);
            testCase.verifyEmpty(PsyRATGamma1516Driver.refusalRecord([1; realmin]));
            % The reason of the two older cases is the text it was before
            % the ruling, so that a recorded reason does not change.
            [~, reason] = PsyRATGamma1516Generator.refusalOfScores([1; 0]);
            testCase.verifyEqual(reason, 'a transmitted score is not finite or not positive');
            [~, reason] = PsyRATGamma1516Generator.refusalOfScores([NaN; 8.794368e-322]);
            testCase.verifySubstring(reason, 'not finite or not positive');
            testCase.verifySubstring(reason, 'below the smallest normal double');
            % Generator and record agree on whether to refuse, case by case.
            vectors = {[1; 2; 3], [1; 0; 3], [1; NaN; 3], [1; -Inf], [0; 8.794368e-322], ...
                [2; 8.794368e-322], [2; realmin], [2; 1e-300], [-0; 1], [2; realmin / 2]};
            for k = 1:numel(vectors)
                rows = PsyRATGamma1516Generator.refusalOfScores(vectors{k});
                testCase.verifyEqual(any(rows), ~isempty(PsyRATGamma1516Driver.refusalRecord(vectors{k})), ...
                    sprintf('Generator and record disagree on vector %d.', k));
            end
        end

        function testTruthRecordsTheReleaseAndAHashOfTheTable(testCase)
            % Determinism holds within one MATLAB release; across releases a
            % last-bit difference in exp or gammaln can change a rounded
            % digit. The truth therefore records the release and a hash of
            % the table, so that a regenerated table can be compared with the
            % one that was fitted.
            d = PsyRATGamma1516Generator.armS1(481);
            [data, truth] = PsyRATGamma1516Generator.generate(d, localDistinctHyper(1), ...
                PsyRATGamma1516Generator.makeStream('effects', 482), PsyRATGamma1516Generator.makeStream('data', 483));
            testCase.verifyEqual(truth.environment.matlabRelease, version('-release'));
            testCase.verifyEqual(truth.environment.matlabVersion, version);
            testCase.verifyEqual(truth.environment.computer, computer('arch'));
            % The hash needs the Java runtime. Without it this test fails; it is
            % not filtered, because a hash that was never computed must not be
            % reported as a hash that was checked (the last test of this class
            % needs Java for the same digest).
            testCase.assertTrue(usejava('jvm'), 'The table hash needs the Java runtime; start MATLAB with Java.');
            testCase.verifyEqual(truth.tableSha256, PsyRATGamma1516Generator.tableHash(data));
            testCase.verifyNotEmpty(regexp(truth.tableSha256, '^[0-9a-f]{64}$', 'once'), 'The hash is not 64 hexadecimal digits.');
            % One score changed in its last bit, one label, or one moderator
            % value changes the hash.
            changed = data; changed.meas(7) = data.meas(7) * (1 + eps);
            testCase.verifyNotEqual(PsyRATGamma1516Generator.tableHash(changed), truth.tableSha256);
            changed = data; changed.event{3} = 'E2';
            testCase.verifyNotEqual(PsyRATGamma1516Generator.tableHash(changed), truth.tableSha256);
            changed = data; changed.dim1(end) = data.dim1(end) * (1 + eps);
            testCase.verifyNotEqual(PsyRATGamma1516Generator.tableHash(changed), truth.tableSha256);
            % Known answer: a two-row table typed here, hashed apart from
            % MATLAB with the documented serialization
            % (tests/fixtures/gamma1516/table_hash_reference.py).
            id = {'P001'; 'P002'}; meas = [1.5; 2.25]; event = {'E1'; 'E2'}; time = {'O01'; 'O01'}; dim1 = [-0.5; 0.5];
            testCase.verifyEqual(PsyRATGamma1516Generator.tableHash(table(id, meas, event, time, dim1)), ...
                '2059cf4a6823e1c7bc7141f4eb7ebfa6561ad77e3818a9281c48d1e6238530b6');
            testCase.verifyError(@() PsyRATGamma1516Generator.tableHash(meas), 'PsyRATGamma1516Generator:table');
        end

        function testInvalidInputsAreRefused(testCase)
            d = PsyRATGamma1516Generator.armS1(471);
            hyper = localDistinctHyper(1);
            effects = @() PsyRATGamma1516Generator.makeStream('effects', 472);
            scores = @() PsyRATGamma1516Generator.makeStream('data', 473);
            attempt = @(design, h, varargin) PsyRATGamma1516Generator.generate(design, h, effects(), scores(), varargin{:});
            % Hyperparameter sets that do not fit the design or the model.
            testCase.verifyError(@() attempt(d, localDistinctHyper(2)), 'PsyRATGamma1516Generator:hyper');
            bad = hyper; bad.sd_trl = [0.1 -0.1];
            testCase.verifyError(@() attempt(d, bad), 'PsyRATGamma1516Generator:hyper');
            bad = hyper; bad.cor_oid = [1 1.1; 1.1 1];
            testCase.verifyError(@() attempt(d, bad), 'PsyRATGamma1516Generator:hyper');
            bad = hyper; bad.cor_id(1, 1) = 0.9;
            testCase.verifyError(@() attempt(d, bad), 'PsyRATGamma1516Generator:hyper');
            bad = rmfield(hyper, 'sd_to');
            testCase.verifyError(@() attempt(d, bad), 'PsyRATGamma1516Generator:hyper');
            bad = hyper; bad.b(1) = NaN;
            testCase.verifyError(@() attempt(d, bad), 'PsyRATGamma1516Generator:hyper');
            % Unknown family, and a seed in place of a stream object.
            testCase.verifyError(@() attempt(d, hyper, struct('family', 'weibull')), 'PsyRATGamma1516Generator:family');
            testCase.verifyError(@() PsyRATGamma1516Generator.generate(d, hyper, 472, 473), 'PsyRATGamma1516Generator:stream');
            % Designs the model or production's input rules do not admit.
            base = struct('name', 'bad', 'nsub', 6, 'nocc', 2, 'nmod', 1, 'counts', struct('rule', 'fixed', 'value', [4 4]), 'seed', 474);
            bad = base; bad.nmod = 3;
            testCase.verifyError(@() PsyRATGamma1516Generator.build(bad), 'PsyRATGamma1516Generator:design');
            bad = base; bad.counts = struct('rule', 'poisson');
            testCase.verifyError(@() PsyRATGamma1516Generator.build(bad), 'PsyRATGamma1516Generator:design');
            bad = base; bad.nocc = 1;
            testCase.verifyError(@() PsyRATGamma1516Generator.build(bad), 'PsyRATGamma1516Generator:design');
            bad = base; bad.nAbsent = 6;
            testCase.verifyError(@() PsyRATGamma1516Generator.build(bad), 'PsyRATGamma1516Generator:design');
            % A cell observed in one event only (production requires both
            % events at the same occasions for every participant).
            counts = 4 * ones(6, 2, 2); counts(3, 2, 1) = 0;
            bad = base; bad.counts = struct('rule', 'explicit', 'value', counts);
            testCase.verifyError(@() PsyRATGamma1516Generator.build(bad), 'PsyRATGamma1516Generator:design');
            % A non-integer count, and a first participant who misses an occasion.
            counts = 4 * ones(6, 2, 2); counts(2, 1, :) = 2.5;
            bad = base; bad.counts = struct('rule', 'explicit', 'value', counts);
            testCase.verifyError(@() PsyRATGamma1516Generator.build(bad), 'PsyRATGamma1516Generator:design');
            counts = 4 * ones(6, 2, 2); counts(1, 2, :) = 0;
            bad = base; bad.counts = struct('rule', 'explicit', 'value', counts);
            testCase.verifyError(@() PsyRATGamma1516Generator.build(bad), 'PsyRATGamma1516Generator:design');
            % A design altered after it was built is checked again by generate.
            broken = d; broken.counts(5, 1, 2) = 0;
            testCase.verifyError(@() attempt(broken, hyper), 'PsyRATGamma1516Generator:design');
            % Given effects of the wrong size, and scores of the wrong number.
            good = PsyRATGamma1516Generator.drawEffects(d, hyper, effects());
            bad = good; bad.personTrial = permute(good.personTrial, [2 1 3]);
            testCase.verifyError(@() PsyRATGamma1516Generator.rowQuantities(d, hyper, bad), 'PsyRATGamma1516Generator:effects');
            bad = rmfield(good, 'trial');
            testCase.verifyError(@() PsyRATGamma1516Generator.rowQuantities(d, hyper, bad), 'PsyRATGamma1516Generator:effects');
            testCase.verifyError(@() PsyRATGamma1516Generator.evaluate(d, hyper, good, ones(d.nobs - 1, 1)), 'PsyRATGamma1516Generator:scores');
            % Streams, cells, and the quantile function.
            testCase.verifyError(@() PsyRATGamma1516Generator.makeStream('scores', 1), 'PsyRATGamma1516Generator:role');
            testCase.verifyError(@() PsyRATGamma1516Generator.makeStream('data', -1), 'PsyRATGamma1516Generator:seed');
            testCase.verifyError(@() PsyRATGamma1516Generator.makeStream('data', 2 ^ 32), 'PsyRATGamma1516Generator:seed');
            testCase.verifyError(@() PsyRATGamma1516Generator.makeStream('data', 1.5), 'PsyRATGamma1516Generator:seed');
            testCase.verifyError(@() PsyRATGamma1516Generator.realisticCell('huge', 1), 'PsyRATGamma1516Generator:cell');
            testCase.verifyError(@() PsyRATGamma1516Generator.referenceCountQuantile(3, 0.5), 'PsyRATGamma1516Generator:event');
            testCase.verifyError(@() PsyRATGamma1516Generator.referenceCountQuantile(1, 1.2), 'PsyRATGamma1516Generator:probability');
        end

        %==================================================================
        % Independence from production, and the existing generator
        %==================================================================
        function testHelpersCallNoProductionFunction(testCase)
            % The prior sampler and the generator must not call a psyrat_*
            % function, so that validation with them is not circular. Their
            % comments name production functions; their code must not. A
            % line counts as code unless its first non-blank character is %.
            for file = {'PsyRATGamma1516Prior.m', 'PsyRATGamma1516Generator.m'}
                lines = regexp(fileread(fullfile(testCase.projectRoot(), 'tests', 'helpers', file{1})), '\r?\n', 'split');
                isComment = ~cellfun(@isempty, regexp(lines, '^\s*%', 'once'));
                offending = find(~isComment & contains(lines, 'psyrat_'));
                testCase.verifyEmpty(offending, sprintf('%s names a production function in code on line %s.', ...
                    file{1}, mat2str(offending)));
                testCase.verifyGreaterThan(nnz(~isComment), 100, 'The scan read implausibly few code lines.');
            end
        end

        function testExistingRecoveryGeneratorIsUntouched(testCase)
            % Historical datasets come from
            % PsyRATGammaDynamicTwoFacetRecovery.simulate and the functions it
            % calls. Their text must be byte for byte what was committed at
            % e958601. Two checks:
            %   1. each of those functions, hashed on its own. A failure here
            %      means a historical dataset may no longer be reproducible.
            %   2. the whole file. A failure here with check 1 passing means
            %      the file was edited elsewhere (it also holds the recovery
            %      audit); update RECOVERY_FILE_SHA256 in the same commit and
            %      say so.
            file = fullfile(testCase.projectRoot(), testCase.RECOVERY_HELPER);
            fid = fopen(file, 'r');
            testCase.assertGreaterThan(fid, 2, 'The existing recovery helper cannot be opened.');
            closer = onCleanup(@() fclose(fid)); %#ok<NASGU>
            bytes = fread(fid, Inf, '*uint8');
            lines = regexp(char(bytes'), '\n', 'split');
            blocks = testCase.RECOVERY_FUNCTION_SHA256;
            for k = 1:size(blocks, 1)
                start = find(strcmp(strtrim(lines), blocks{k, 1}));
                testCase.assertEqual(numel(start), 1, sprintf('Expected exactly one line "%s".', blocks{k, 1}));
                stop = start + 1;
                while stop <= numel(lines) && ~startsWith(strtrim(lines{stop}), 'function ')
                    stop = stop + 1;
                end
                text = strjoin(lines(start:stop - 1), newline);
                testCase.verifyEqual(localSha256(uint8(text)), blocks{k, 2}, ...
                    sprintf('The text of "%s" changed; historical datasets may not be reproducible.', blocks{k, 1}));
            end
            testCase.verifyEqual(localSha256(bytes), testCase.RECOVERY_FILE_SHA256, ...
                ['The existing recovery helper changed. If the function hashes above still pass, the generator ' ...
                 'was not touched: update RECOVERY_FILE_SHA256 in the same commit and say so.']);
        end
    end

    methods
        function critical = pitCritical(testCase, n, ntests)
            % Kolmogorov-Smirnov critical value for n scores when the family
            % level is shared by NTESTS tests (see the class header).
            critical = sqrt(log(2 / (testCase.FAMILY_LEVEL / ntests)) / (2 * n));
        end
    end
end

%==========================================================================
% local functions
%==========================================================================
function h = localDistinctHyper(nmod)
% A hyperparameter set with a different magnitude in every block and nonzero
% correlations everywhere, so that an exchange of two blocks, two events, or
% two columns changes the result. The numbers are the planted values of the
% stage-5 recovery configuration (PsyRATGammaDynamicTwoFacetRecovery.
% configuration, lines 13 to 20 and 28 to 29), reused here as plain test
% values; they are not design numbers of ruling R4.
h = struct();
h.b = log([8 6]);
h.b_sigma = log([1.8 1.4]);
if nmod == 1
    h.b_dim = [0.18 -0.10];
    h.b_sigma_dim = [-0.12 0.16];
else
    h.b_dim = [0.18 -0.10 0.07 0.09 0.04 -0.03];
    h.b_sigma_dim = [-0.12 0.16 0.06 -0.05 -0.02 0.04];
end
h.sd_id = [0.18 0.24 0.22 0.30];
h.sd_occ = [0.10 0.14];
h.sd_trl = [0.16 0.12];
h.sd_oid = [0.12 0.18];
h.sd_tid = [0.21 0.15];
h.sd_to = [0.07 0.10];
h.cor_id = [1 0.35 -0.20 0.10; 0.35 1 0.05 -0.15; -0.20 0.05 1 0.25; 0.10 -0.15 0.25 1];
pair = @(r) [1 r; r 1];
h.cor_occ = pair(-0.25);
h.cor_trl = pair(0.30);
h.cor_oid = pair(0.40);
h.cor_tid = pair(-0.20);
h.cor_to = pair(0.35);
end

function out = localRecompute(data, truth)
% Everything the checks need, recomputed from the table and the truth.
%
%   p, o, e   from the labels of the table ('P001', 'O01', 'E1')
%   t         position of the row among the rows of its participant, occasion,
%             and event, in table order: production's rule for the trial index
%   mu, sigma conditional mean and SD of every row, from the hyperparameters
%             and realized effects, in a plain loop
%   rowLogLik Gamma log density of the table's scores, all constants included
%   pit       Gamma CDF at the scores (gammainc is the regularized lower
%             incomplete gamma function of base MATLAB)
n = height(data);
fx = truth.effects;
h = truth.hyper;
nsub = size(fx.person, 1);
nocc = size(fx.occasion, 1);
idLabels = arrayfun(@(k) sprintf('P%03d', k), 1:nsub, 'UniformOutput', false);
timeLabels = arrayfun(@(k) sprintf('O%02d', k), 1:nocc, 'UniformOutput', false);
[knownP, p] = ismember(data.id, idLabels);
[knownO, o] = ismember(data.time, timeLabels);
[knownE, e] = ismember(data.event, {'E1', 'E2'});
assert(all(knownP & knownO & knownE), 'TestGamma1516Generator:labels', 'The table has a label outside the design.');
p = p(:); o = o(:); e = e(:);

nterm = numel(h.b_dim) / 2;
terms = data.dim1;
if nterm == 3, terms = [data.dim1, data.dim2, data.dim1 .* data.dim2]; end

% Plain arrays for the loop below (same contents as the truth's fields).
intercept = h.b; interceptSigma = h.b_sigma; slope = h.b_dim; slopeSigma = h.b_sigma_dim;
person = fx.person; occasion = fx.occasion; trial = fx.trial;
personOccasion = fx.personOccasion; personTrial = fx.personTrial; trialOccasion = fx.trialOccasion;

t = zeros(n, 1);
seen = zeros(nsub, nocc, 2);              % rows met so far in each cell
logMean = zeros(n, 1);
logSigma = zeros(n, 1);
for r = 1:n
    ip = p(r); io = o(r); ie = e(r);
    seen(ip, io, ie) = seen(ip, io, ie) + 1;
    it = seen(ip, io, ie);
    t(r) = it;
    eta = intercept(ie);
    spread = interceptSigma(ie);
    for j = 1:nterm
        % Stan's order: element 2 * j - 2 + e is moderator term j of event e.
        eta = eta + slope(2 * j - 2 + ie) * terms(r, j);
        spread = spread + slopeSigma(2 * j - 2 + ie) * terms(r, j);
    end
    logMean(r) = eta + person(ip, ie) + occasion(io, ie) + trial(it, ie) ...
        + personOccasion(ip, io, ie) + personTrial(ip, it, ie) + trialOccasion(it, io, ie);
    logSigma(r) = spread + person(ip, ie + 2);
end
mu = exp(logMean);
sigma = exp(logSigma);
shape = (mu ./ sigma) .^ 2;               % mean mu and SD sigma: shape (mu / sigma)^2 ...
rate = mu ./ sigma .^ 2;                  % ... and rate mu / sigma^2
y = data.meas;
rowLogLik = shape .* log(rate) - gammaln(shape) + (shape - 1) .* log(y) - rate .* y;
pit = gammainc(rate .* y, shape);
out = struct('p', p, 'o', o, 'e', e, 't', t, 'mu', mu, 'sigma', sigma, 'shape', shape, 'rate', rate, ...
    'rowLogLik', rowLogLik, 'pit', pit, 'meas', y);
end

function d = localKsUniform(u)
% Kolmogorov-Smirnov statistic of U against the uniform distribution on (0, 1).
u = sort(u(:));
n = numel(u);
d = max(max(u - (0:n - 1)' / n), max((1:n)' / n - u));
end

function limit = localNormalCritical(level)
% Two-sided critical value of a standard normal statistic:
% P(|Z| > limit) = erfc(limit / sqrt(2)) = level.
limit = sqrt(2) * erfcinv(level);
end

function [meanStatistic, varianceStatistic] = localGammaMoments(out, event)
% Standardized-residual statistics of one event under the Gamma model (see
% the class header): both are approximately standard normal when the scores
% follow the stated Gamma distributions.
rows = out.e == event;
z = (out.meas(rows) - out.mu(rows)) ./ out.sigma(rows);
meanStatistic = sum(z) / sqrt(numel(z));
varianceStatistic = sum(z .^ 2 - 1) / sqrt(sum(2 + 6 ./ out.shape(rows)));
end

function design = localSmallUnbalancedDesign()
% A small design for the comparison with production and the density
% reference: 6 participants, 2 occasions, 2 or 3 trials per cell in event 1
% and 2 to 4 in event 2, unequal between cells, and participant 5 absent at
% the second occasion. (The size of the designs that the density reference's
% own integration tests use; production's input guards need crossed
% replication of participants, occasions, and trials within both events.)
nsub = 6; nocc = 2;
counts = zeros(nsub, nocc, 2);
for p = 1:nsub
    for o = 1:nocc
        counts(p, o, 1) = 2 + mod(p + o, 2);
        counts(p, o, 2) = 2 + mod(p, 2) + (o == 2);
    end
end
counts(5, 2, :) = 0;
design = PsyRATGamma1516Generator.build(struct('name', 'small_unbalanced', 'nsub', nsub, 'nocc', nocc, 'nmod', 1, ...
    'counts', struct('rule', 'explicit', 'value', counts), 'seed', 355));
end

function ref = localReferenceCase(root)
% Inputs for the comparisons with production and the density reference: a
% small generated dataset, production's Stan data for it, the design as the
% reference reads it from the data writer's output, and one row of "draws"
% in the plain layout of the reference that holds the generating values.
addpath(fullfile(root, 'bundled_dependents', 'MatlabStan-2.15.1.0'));
design = localSmallUnbalancedDesign();
hyper = localDistinctHyper(1);
[data, truth, loglik] = PsyRATGamma1516Generator.generate(design, hyper, ...
    PsyRATGamma1516Generator.makeStream('effects', 358), PsyRATGamma1516Generator.makeStream('data', 359));
index = truth.index;

% Production's Stan data for the table (emit hook; the run stops before any
% compilation), written by the bundled writer and read back by the reference.
[~, stan] = PsyRATGammaDifftrtDensityReference.emit(data, 2);
file = [tempname '.R']; cleanup = onCleanup(@() localDelete(file)); %#ok<NASGU>
mstan.rdump(file, stan);
d = PsyRATGammaDifftrtDensityReference.readDesign(file);

% Effects by production's level numbers. The recorded program of 15 and 16, which
% the reference reads, keeps zero-sum effects and moves the level means of the
% five blocks into the person totals of the log mean; the person totals of the log SD are the fixed part plus the
% person effect.
fx = truth.effects;
trial = fx.trial(1:d.ntrl, :);
occasion = fx.occasion(1:d.nocc, :);
personTrial = localLevelValues(d.tid, @(r, e) fx.personTrial(index.p(r), index.t(r), e));
personOccasion = localLevelValues(d.oid, @(r, e) fx.personOccasion(index.p(r), index.o(r), e));
trialOccasion = localLevelValues(d.to, @(r, e) fx.trialOccasion(index.t(r), index.o(r), e));
total = [truth.fixedLogMean + fx.person(:, 1:2) + mean(trial, 1) + mean(occasion, 1) ...
    + mean(personTrial, 1) + mean(personOccasion, 1) + mean(trialOccasion, 1), ...
    truth.fixedLogSigma + fx.person(:, 3:4)];
centered = @(v) v - mean(v, 1);
names = {}; values = [];
blocks = {'id', 'trl', 'occ', 'tid', 'oid', 'to'};
for b = 1:numel(blocks)
    [names, values] = localAppend(names, values, ['sd_' blocks{b}], reshape(hyper.(['sd_' blocks{b}]), [], 1));
    [names, values] = localAppend(names, values, ['L_' blocks{b}], chol(hyper.(['cor_' blocks{b}]), 'lower'));
end
coefficients = [hyper.b hyper.b_sigma; hyper.b_dim hyper.b_sigma_dim];       % rows: intercept, moderator
parts = {'total_person', total; 'B', coefficients; 'r_id', fx.person; ...
    'd_trl', centered(trial); 'd_occ', centered(occasion); 'd_tid', centered(personTrial); ...
    'd_oid', centered(personOccasion); 'd_to', centered(trialOccasion); ...
    'r_trl', trial; 'r_occ', occasion; 'r_tid', personTrial; 'r_oid', personOccasion; 'r_to', trialOccasion; ...
    'coefficient_conditional_mean', zeros(8, 1); 'coefficient_conditional_covariance', zeros(8)};
for k = 1:size(parts, 1)
    [names, values] = localAppend(names, values, parts{k, 1}, parts{k, 2});
end
ref = struct('design', design, 'hyper', hyper, 'data', {data}, 'truth', truth, 'loglik', loglik, ...
    'stan', stan, 'd', d, 'names', {names}, 'values', values, ...
    'prior', PsyRATGammaDifftrtDensityReference.defaultPrior());
end

function yes = localOneToOne(level, combination)
% True if the level numbers and the rows of COMBINATION determine each other:
% every level number goes with one combination, and every combination with
% one level number.
[~, ~, group] = unique(combination, 'rows');
pairs = unique([level(:) group], 'rows');
yes = size(pairs, 1) == numel(unique(level)) && size(pairs, 1) == numel(unique(group));
end

function values = localLevelValues(level, pick)
% Effect values by production's level numbers: row L holds, for the two
% events, the value PICK(r, e) at a row r of the table that has level L.
nlevels = max(level);
values = zeros(nlevels, 2);
for k = 1:nlevels
    r = find(level == k, 1);
    assert(~isempty(r), 'TestGamma1516Generator:levels', 'Level %d has no row.', k);
    values(k, :) = [pick(r, 1), pick(r, 2)];
end
end

function [names, values] = localAppend(names, values, name, array)
% Append the entries of ARRAY to a row of "draws" with the column names of a
% CmdStan output: name.i for a column vector, name.i.j for a matrix.
if size(array, 2) == 1
    for i = 1:size(array, 1)
        names{end + 1} = sprintf('%s.%d', name, i); %#ok<AGROW>
        values(end + 1) = array(i); %#ok<AGROW>
    end
else
    for i = 1:size(array, 1)
        for j = 1:size(array, 2)
            names{end + 1} = sprintf('%s.%d.%d', name, i, j); %#ok<AGROW>
            values(end + 1) = array(i, j); %#ok<AGROW>
        end
    end
end
end

function value = localReferenceDifference(d, names, x, prior, scores)
% The density reference's "supplied log density minus reference log density"
% for the design D with its scores replaced by SCORES, at the one row of X
% that the reference evaluates, with a supplied log density of zero. Only the
% Gamma log likelihood of the reference depends on the scores, so the
% difference of two such values is a difference of log likelihoods.
d.meas = scores;
report = PsyRATGammaDifftrtDensityReference.compare(d, names, x, zeros(size(x, 1), 1), prior);
assert(isscalar(report.differences) && isfinite(report.differences), 'TestGamma1516Generator:reference', ...
    'The density reference did not return one finite value.');
value = report.differences;
end

function pool = localPool()
% An empty pool of scores from several datasets: PIT values by event, and
% the sums that the moment statistics need.
pool = struct('pit', {{zeros(0, 1), zeros(0, 1)}}, 'n', [0 0], 'sumZ', [0 0], 'sumSquares', [0 0], 'sumVariance', [0 0]);
end

function pool = localAddToPool(pool, out)
% Add the rows of one recomputed dataset to the pool.
for e = 1:2
    rows = out.e == e;
    z = (out.meas(rows) - out.mu(rows)) ./ out.sigma(rows);
    pool.pit{e} = [pool.pit{e}; out.pit(rows)];
    pool.n(e) = pool.n(e) + nnz(rows);
    pool.sumZ(e) = pool.sumZ(e) + sum(z);
    pool.sumSquares(e) = pool.sumSquares(e) + sum(z .^ 2 - 1);
    pool.sumVariance(e) = pool.sumVariance(e) + sum(2 + 6 ./ out.shape(rows));
end
end

function [meanStatistic, varianceStatistic] = localPooledMoments(pool, event)
% The standardized-residual statistics of localGammaMoments for a pool.
meanStatistic = pool.sumZ(event) / sqrt(pool.n(event));
varianceStatistic = pool.sumSquares(event) / sqrt(pool.sumVariance(event));
end

function [zMean, zCov] = localCovarianceStatistics(x, target)
% Largest absolute standardized distance of the sample means of the columns
% of X from zero, and of the entries of their sample covariance from TARGET,
% for a multivariate normal sample.
n = size(x, 1);
variance = diag(target);
zMean = max(abs(mean(x, 1)' ./ sqrt(variance / n)));
z = (cov(x) - target) ./ sqrt((variance * variance' + target .^ 2) / (n - 1));
zCov = max(abs(z(:)));
end

function hash = localSha256(bytes)
% SHA-256 of a byte vector as lower-case hexadecimal text (the idiom of the
% existing helpers).
digest = java.security.MessageDigest.getInstance('SHA-256');
digest.update(typecast(uint8(bytes(:)), 'int8'));
hash = lower(sprintf('%02x', typecast(digest.digest(), 'uint8')));
end

function localDelete(file)
if isfile(file), delete(file); end
end

function paths = localDifferingFields(a, b, name)
% The fields in which two results differ, as a list of paths such as
% 'truth.effects.person'. Structs are compared field by field, down to the
% values; values are compared with isequal. A value that is equal in content
% and unequal only because it holds NaN (NaN is not equal to NaN) is listed
% with a note that says so, so that a failure tells a placeholder from a
% number that changed.
paths = {};
if isstruct(a) && isstruct(b)
    if ~isequal(size(a), size(b)) || ~isequal(sort(fieldnames(a)), sort(fieldnames(b)))
        paths = {[name ' (the structs differ in size or in their field names)']};
        return;
    end
    names = fieldnames(a);
    for k = 1:numel(a)
        for f = 1:numel(names)
            if isscalar(a)
                child = [name '.' names{f}];
            else
                child = sprintf('%s(%d).%s', name, k, names{f});
            end
            paths = [paths, localDifferingFields(a(k).(names{f}), b(k).(names{f}), child)]; %#ok<AGROW>
        end
    end
elseif ~isequal(a, b)
    if isequaln(a, b)
        paths = {[name ' (same content; differs only because NaN is not equal to NaN)']};
    else
        paths = {name};
    end
end
end

function paths = localFieldsWhere(a, name, predicate)
% The paths of the values inside a struct for which PREDICATE is true.
% Structs and cells are walked down to their values.
paths = {};
if isstruct(a)
    names = fieldnames(a);
    for k = 1:numel(a)
        for f = 1:numel(names)
            if isscalar(a)
                child = [name '.' names{f}];
            else
                child = sprintf('%s(%d).%s', name, k, names{f});
            end
            paths = [paths, localFieldsWhere(a(k).(names{f}), child, predicate)]; %#ok<AGROW>
        end
    end
elseif iscell(a)
    for k = 1:numel(a)
        paths = [paths, localFieldsWhere(a{k}, sprintf('%s{%d}', name, k), predicate)]; %#ok<AGROW>
    end
elseif predicate(a)
    paths = {name};
end
end
