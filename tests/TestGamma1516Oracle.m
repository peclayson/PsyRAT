classdef TestGamma1516Oracle < PsyRATTestBase
    % TestGamma1516Oracle  Validation of the independent oracle for Gamma
    % analyses 15 and 16 (tests/helpers/PsyRATGamma1516Oracle.m) and of the
    % Monte Carlo definition checks (tests/helpers/PsyRATGamma1516Definitions.m).
    % No CmdStan. The last block is the A2 comparison with the production
    % calculators; it is not part of the validation of the oracle.
    %
    % SCOPE: WHAT A PASS OF THIS CLASS ESTABLISHES, AND WHAT IT CANNOT
    %   Establishes: that the oracle evaluates the derivation document
    %   (documentation/gamma_dynamic_twofacet_derivation.md, sections 1 to 5)
    %   correctly in double precision; that its allocation of components to
    %   universe score, relative error, and absolute error and its projection
    %   to a D-study follow from the stated probability model and measurement
    %   procedure (exact enumeration of cell pairs in the stored references;
    %   simulation in block 5, at its resolution); and, in block 7, that the
    %   production calculators return the same numbers, that is, that
    %   production implements this derivation.
    %   Cannot establish: that the derivation's definitional choices are
    %   right. The oracle, the definitions class, the reference generator, the
    %   existing helper, and production share them through one document:
    %      1. which facet is fixed for CE, CS, and CES;
    %      2. the conditional-mean surface plus E[sigma^2] as the target;
    %      3. the residual slot E = R + Q and independent observation errors;
    %      4. the three observation-variance targets;
    %      5. trial levels shared across events by ordinal position, overlap
    %         min(n_1, n_2) (the paper's Table 6 uses the harmonic mean);
    %      6. trial effects shared across occasions;
    %      7. the trial-count rules and the effective-count projection;
    %      8. one projected n_o for both events;
    %      9. single-observation ICCs with every count at 1;
    %     10. population-level parameters as inputs;
    %     11. the uncentered product z1*z2;
    %     12. evaluation per posterior draw, then mean and quantiles.
    %   The independent evidence each would need is listed in the header of
    %   PsyRATGamma1516Oracle.m.
    %
    % KIND NAMES AND THE PAPER'S LABELS
    %   consistency = CE (coefficient of equivalence; occasions fixed),
    %   stability = CS (trials fixed), combined = CES (neither fixed).
    %   Diagnostics print both.
    %
    % WHAT IS TESTED, AND AGAINST WHAT
    %   1. Extended-precision references. The oracle against 30-digit values
    %      computed in Python decimal arithmetic by different algebraic routes
    %      (tests/fixtures/gamma1516_oracle/), including three cases with all
    %      cross-event correlations at 1 - 1e-6, 1 - 1e-9, and 1 - 1e-12, four
    %      more at 1 - 1e-9 that add a log-scale SD above 1, unequal trial
    %      counts, one block correlated 0.3, or an SD of exactly zero, and
    %      one with exactly coincident events. Eight participant references
    %      have a fractional median trial count and are FORMULA-ONLY: they
    %      check arithmetic against the same formula, not the definition.
    %   2. Internal identities. Sums against totals obtained by numerical
    %      integration, symmetry under exchange of facets and of events, unit
    %      rescaling, the relation between the two surface targets, the
    %      trial-count rules.
    %   3. Third point. The components and coefficients methods of the
    %      existing test helper PsyRATGammaDynamicTwoFacetRecovery. That
    %      helper has its own history, has been compared with production,
    %      and uses production's route; agreement with it corroborates
    %      arithmetic only.
    %   4. Gaussian limit. For small log-scale SDs the model approaches a
    %      linear Gaussian model whose components are stated from first
    %      principles; the oracle approaches them at the predicted rate.
    %   5. Definitions (R4 check A3). The oracle against Monte Carlo
    %      estimates obtained by simulating the measurement procedure, with
    %      three outcomes (agree, disagree, not evaluable), and deliberately
    %      wrong oracles.
    %   6. Independence. The oracle and the definitions file call no toolbox
    %      function.
    %   7. A2 comparison (tagged A2Comparison). The production calculators,
    %      called through their public interface only, against the oracle,
    %      and against the stored 30-digit values where a contrast is
    %      ill-conditioned. The tag selects or excludes that block, for
    %      example with matlab.unittest.selectors.HasTag('A2Comparison').
    %
    % THE ORACLE'S ACCURACY, AND THE TOLERANCES OF BLOCK 1
    %   A contrast K_1 + K_2 - 2*C formed as written (the plain route) has a
    %   relative error of about eps times its condition number; with the
    %   events correlated 1 - 1e-12 that is 1e-4. The oracle therefore also
    %   computes each contrast by a paired route and keeps, per component,
    %   the route whose reported ratio (sum of term magnitudes over the
    %   result) is smaller. Tolerance against the references: 1e-12 times
    %   that reported ratio, and the ratio must not exceed 1e3 in any
    %   reference case (it is at most 5.6 in a Python-double evaluation). No
    %   tolerance grows with the condition number of the plain expression.
    %   A separate test bounds the plain route by 16*eps times its stored
    %   condition number, which is all double precision can deliver there.
    %
    % DELIBERATELY WRONG ORACLES: WHICH CHECK COVERS WHICH DEFECT
    %   Shifts and block counts are for scenario A (one moderator, counts 4
    %   and 6, two occasions), from the numpy dry run recorded in
    %   tests/fixtures/gamma1516_oracle/size_gamma1516_definitions_mc.output.txt.
    %   "MC blocks for 0.99" is the total number of simulated blocks at which
    %   the Monte Carlo check rejects with probability 0.99 (t with 39 degrees
    %   of freedom, critical value 5.1992); the unit runs use 400,000.
    %     defect                               shift     covered here by      MC blocks for 0.99
    %     allocation swap CE <-> CS            12 to 35% MC (unit)            about 23,000
    %     mean for median trial count          6 to 8%   MC (unit)            about 33,000
    %     trial covariance dropped             4.1%      MC (unit), refs      about 36,000
    %     person-by-trial covariance dropped   6.0%      MC (unit), refs      about 41,000
    %     scale SD omitted from Q              3.6%      MC (unit)            about 110,000
    %     occasion divisor applied twice       10%       MC (unit), refs      about 20,000
    %     error variance off by 1%             1.0%      MC (unit, own run)   about 660,000 (1.6 million used)
    %     harmonic-mean overlap multiplier     1.0-1.5%  references           650,000 (CE), 1.03 million (CES)
    %     remainder omitted from the residual  1.6-2.2%  references           540,000 (CE), 420,000 (CS)
    %     trial-by-occasion covariance dropped 0.87%     references           780,000
    %     highest-order covariance dropped     0.03%     references ONLY      1.75 billion: not detectable by simulation
    %   "references" means testRealisticDefectsAreCaughtByTheEnumerationReferences:
    %   the wrong value disagrees with the stored enumeration reference in
    %   every reference case in which the defect changes the value at all.
    %   The Monte Carlo check of the four defects in the last rows is in
    %   tests/integration/TestGamma1516DefinitionsCampaign.m, which the
    %   default unit run does not execute (1.6 million blocks per kind; the
    %   highest-order covariance is beyond any practical size).
    %
    % SIMULTANEOUS CRITICAL VALUE OF THE MONTE CARLO COMPARISONS
    %   Each comparison is (oracle - mean of 40 replicate means)/SE, referred
    %   to a t distribution with 39 degrees of freedom. The family is every
    %   comparison of a CORRECT quantity with a Monte Carlo estimate in this
    %   file: 129 comparisons (three scenarios with 9 coefficient targets and
    %   30 component targets each, 3 for the participant, 3 for the typical
    %   person, 3 for the pure-noise check, 3 for the high-precision run).
    %   The critical value is computed for 150 comparisons at family level
    %   0.001 (Bonferroni: two-sided level 0.001/150 each), which gives
    %   5.1992 standard errors. R4 uses 5.0712 for 100 comparisons; the same
    %   function reproduces that value in a test below. The seeds are fixed,
    %   so a given MATLAB release either passes or fails every time; 0.001
    %   bounds the probability that these fixed seeds are an unlucky draw
    %   for a correct oracle. That bound needs near-normal replicate means.
    %   Every comparison therefore goes through
    %   PsyRATGamma1516Definitions.compare, which returns "not evaluable"
    %   (a failure here, never a pass) when the skewness of the grand mean
    %   or the influence of the largest block exceeds its limit. For
    %   replicate means with a Gamma shape whose TRUE skewness of the grand
    %   mean is at the limit of 0.02, the level is inflated by about a
    %   fifth (simulation in the fixtures folder), which would put the
    %   family level near 0.0012. That figure is qualified twice. The limits
    %   are applied to the SAMPLE skewness, which is too small when the
    %   tail is heavy, so a run can pass with a true skewness above the
    %   limit. And replicate means with heavier tails than a Gamma shape
    %   were not simulated at that level (0.001/150); the block-level
    %   simulation with lognormal blocks was run at a level of 0.001 only.
    %   The stated family level is therefore an estimate for well-behaved
    %   runs, not a bound.
    %
    % TRIAL-COUNT RULES: WHAT IS AND IS NOT REACHED
    %   The group rule's last step (rounding the stored per-event count,
    %   halves away from zero) is exercised through the summary function in
    %   block 7 with stored counts that end in one half. A stored count
    %   below 1, which data cannot produce, is outside the domain of the
    %   rule: the summary refuses it (dynrel:badPerEventCounts) and so does
    %   the oracle (resolved 2026-11-19 by reading the interface's
    %   validation; no ruling needed). The per-participant median rule lives
    %   inside the estimation function, as a local function that no
    %   calculator interface reaches. testTrialCountRules checks the oracle
    %   against the ruling, not production. Production's rule is compared
    %   in behavior by testA2ParticipantMedianRuleOfTheEstimationCode, which
    %   extracts that local function's text into a temporary file and calls
    %   it on the oracle's cell-count cases; live fits compared with the
    %   existing recovery helper cover it end to end. The other A2 tests
    %   supply the oracle's medians to production.
    %
    % INDEPENDENCE OF THIS TEST FILE
    %   Written without opening the production calculators. The production
    %   call signatures used in the A2 block were taken from how
    %   tests/helpers/PsyRATGammaDynamicTwoFacetRecovery.m and
    %   tests/TestGammaDynamicTwoFacetSummary.m call them. The list of files
    %   consulted and not consulted is in the header of
    %   PsyRATGamma1516Oracle.m.
    %
    % RUN TIME
    %   Measured on the maintainer's machine (R2025b, run u12o-det-b of
    %   2026-11-19): this class took 57 seconds, and this class together
    %   with TestBaseMatlabOnly and the opt-in campaign class
    %   (tests/integration/TestGamma1516DefinitionsCampaign.m) about two
    %   minutes. The Monte Carlo comparisons account for about 25 seconds of
    %   the class. Reference cases and A2 comparisons added after that run
    %   are not in these figures.

    properties (Constant)
        FamilyLevel = 0.001
        DeclaredComparisons = 150
        Replicates = 40
        KindNames = {'consistency', 'stability', 'combined'}
        KindKeys = {'CE', 'CS', 'CES'}      % the paper's labels; also the keys of the reference file
        ConditionCap = 1e3                  % largest reported contrast ratio a reference test accepts
        IllConditionedCases = {'coincident_rho_1m1e6', 'coincident_rho_1m1e9', 'coincident_rho_1m1e12', ...
            'coincident_sd_above_one', 'coincident_unequal_counts', 'coincident_mixed_correlations', ...
            'coincident_zero_sd_block'}
    end

    % =====================================================================
    % 1. Extended-precision references
    % =====================================================================
    methods (Test)

        function testReferenceFileIsCompleteAndRecordsItsBackend(testCase)
            doc = localReference();
            testCase.assertGreaterThanOrEqual(localCaseCount(doc), 20, ...
                'At least 20 parameter sets are required.');
            testCase.verifyEqual(doc.meta.stored_significant_digits, 30);
            testCase.verifyGreaterThanOrEqual(doc.meta.working_digits, 50);
            % The backend is recorded so that a reader can see whether mpmath
            % or the standard-library decimal module produced the numbers.
            testCase.verifyTrue(any(strcmp(doc.meta.backend, {'mpmath', 'python-decimal'})));
            % The ill-conditioned regime is represented, and flagged by the
            % generator's rule (stored condition number above 1e4).
            flagged = {};
            for k = 1:localCaseCount(doc)
                c = localCase(doc, k);
                if c.ill_conditioned
                    flagged{end + 1} = c.name; %#ok<AGROW>
                    testCase.verifyGreaterThan(str2double(c.reference.contrast_condition_number), 1e4, c.name);
                end
            end
            testCase.verifyEqual(sort(flagged), sort(testCase.IllConditionedCases));
        end

        function testParticipantReferencesWithFractionalMediansAreFormulaOnly(testCase)
            % A participant whose median trial count is fractional has no
            % finite measurement procedure to enumerate. The generator marks
            % those participant blocks (enumerated = false): they compare
            % MATLAB arithmetic with decimal arithmetic of the SAME section 5
            % formula and are no check against the definition. No check of
            % the effective-count projection against a definition exists
            % anywhere in this package.
            doc = localReference();
            formulaOnly = {};
            for k = 1:localCaseCount(doc)
                c = localCase(doc, k);
                fractional = any(mod(reshape(c.reference.participant.ntrials, 1, []), 1) ~= 0);
                testCase.verifyEqual(~c.reference.participant.enumerated, fractional, ...
                    ['case ' c.name ': the formula-only mark does not match the median counts.']);
                % Group blocks always have whole counts and are enumerated.
                testCase.verifyTrue(c.reference.population_marginal.enumerated, c.name);
                if fractional
                    formulaOnly{end + 1} = c.name; %#ok<AGROW>
                end
            end
            testCase.verifyEqual(numel(formulaOnly), 8, ...
                'The number of formula-only participant references changed; update the header.');
            testCase.verifyEqual(sort(formulaOnly(:)), sort(doc.meta.participant_formula_only_cases(:)));
        end

        function testOracleComponentsMatchExtendedPrecision(testCase)
            % Tolerances. A Python-double evaluation of the oracle's formulas
            % lies within 3.1e-15 (relative) of the references for event
            % variances and covariances and within 1.8e-15 for the contrasts
            % by the route the oracle keeps (meta field double_mirror_worst;
            % the larger figures come from the cases with intercepts near
            % 15, where exp carries more rounding). 1e-12, or 1e-12 times the
            % oracle's reported contrast ratio (at most ConditionCap), leaves
            % about three orders of magnitude for differences between
            % MATLAB's and Python's exp and expm1 and stays four orders below
            % the 1e-8 of check A2.
            doc = localReference();
            for k = 1:localCaseCount(doc)
                c = localCase(doc, k);
                p = localParams(c.params);
                ref = c.reference;
                comp = PsyRATGamma1516Oracle.components(p, reshape(c.z, 1, []));
                floorAbs = 1e-14 * max(comp.totalVariance);
                tag = ['case ' c.name ': '];
                ratio = max(comp.contrastConditionNumber);
                testCase.verifyLessThanOrEqual(ratio, testCase.ConditionCap, ...
                    [tag 'the oracle reports a contrast it cannot deliver to the tolerance of this test.']);
                localClose(testCase, comp.alpha, localNum(ref.alpha), 1e-13, 1e-13, [tag 'alpha']);
                localClose(testCase, comp.logSigma, localNum(ref.log_sigma), 1e-13, 1e-13, [tag 'log sigma']);
                localClose(testCase, comp.mean, localNum(ref.mean), 1e-13, 0, [tag 'mean']);
                expected = transpose(reshape(localNum(ref.event_variance), 7, 2));
                localClose(testCase, comp.eventVariance, expected, 1e-12, floorAbs, [tag 'event variances']);
                localClose(testCase, comp.covariance, localNum(ref.covariance), 1e-12, floorAbs, [tag 'covariances']);
                localClose(testCase, comp.contrastVariance, localNum(ref.contrast_variance), ...
                    1e-12 * ratio, 0, [tag 'contrast variances (kept route)']);
                localClose(testCase, comp.totalVariance, localNum(ref.total_variance), 1e-12, 0, [tag 'total variance']);
                localClose(testCase, comp.totalCovariance, localNum(ref.total_covariance), 1e-12, floorAbs, [tag 'total covariance']);
                localClose(testCase, comp.observationVariancePopulation, ...
                    localNum(ref.population_marginal.observation_variance), 1e-12, 0, [tag 'Q population']);
                localClose(testCase, comp.observationVarianceTypical, ...
                    localNum(ref.typical_person.observation_variance), 1e-12, 0, [tag 'Q typical']);
            end
        end

        function testContrastRoutesAndTheirAccuracy(testCase)
            % What double precision delivers for a contrast, per route.
            %   plain   K_1 + K_2 - 2*C: error at most 16*eps times the STORED
            %           condition number of that expression (measured in
            %           Python doubles: at most 7.9e-16 times it), plus 1e-13.
            %           At 1 - 1e-12 this bound is 6e-3: the plain route is
            %           not usable there, and this test says so instead of
            %           hiding it in a tolerance.
            %   paired  where it is the kept route, error at most 1e-12
            %           times its own reported ratio.
            % In the three ill-conditioned cases the paired route must be
            % the one kept for every component, with a reported ratio below
            % 10, and the total of the contrast (a plain expression) is
            % checked only to the plain bound.
            doc = localReference();
            for k = 1:localCaseCount(doc)
                c = localCase(doc, k);
                p = localParams(c.params);
                ref = c.reference;
                comp = PsyRATGamma1516Oracle.components(p, reshape(c.z, 1, []));
                exact = localNum(ref.contrast_variance);
                stored = localNum(ref.contrast_condition_numbers);
                tag = ['case ' c.name ': '];
                for j = 1:7
                    bound = (1e-13 + 16 * eps * stored(j)) * abs(exact(j));
                    testCase.verifyLessThanOrEqual(abs(comp.contrastVariancePlain(j) - exact(j)), bound, ...
                        sprintf('%splain contrast %s outside 16*eps times its condition number %.3g.', ...
                        tag, comp.componentNames{j}, stored(j)));
                    if strcmp(comp.contrastRoute{j}, 'paired')
                        bound = 1e-12 * comp.contrastConditionNumberPaired(j) * abs(exact(j));
                        testCase.verifyLessThanOrEqual(abs(comp.contrastVariancePaired(j) - exact(j)), bound, ...
                            sprintf('%spaired contrast %s outside its tolerance.', tag, comp.componentNames{j}));
                    end
                end
                totalBound = (1e-13 + 16 * eps * max(stored)) * abs(localNum(ref.total_contrast_variance)) ...
                    + 1e-14 * max(comp.totalVariance);
                testCase.verifyLessThanOrEqual( ...
                    abs(comp.totalContrastVariance - localNum(ref.total_contrast_variance)), totalBound, ...
                    [tag 'total contrast variance (plain expression)']);
                if c.ill_conditioned
                    testCase.verifyTrue(all(strcmp(comp.contrastRoute, 'paired')), ...
                        [tag 'the paired route was not kept for every component.']);
                    testCase.verifyLessThan(max(comp.contrastConditionNumber), 10, tag);
                    testCase.verifyGreaterThan(max(comp.contrastConditionNumberPlain), 1e4, tag);
                end
            end
        end

        function testOracleGroupCoefficientsMatchExtendedPrecision(testCase)
            % The references of the universe-score, relative, and absolute
            % error variances come from an enumeration of every pair of cells
            % of two scores under the definition of each universe (see the
            % generator script), not from the section 5 divisors. Agreement
            % here therefore also checks the oracle's projection and
            % allocation against the definitions, in exact arithmetic.
            doc = localReference();
            targets = {'population_marginal', 'typical_person'};
            for k = 1:localCaseCount(doc)
                c = localCase(doc, k);
                p = localParams(c.params);
                ref = c.reference;
                design = struct('ntrials', reshape(c.design.ntrials, 1, []), 'nocc', c.design.nocc);
                for t = 1:2
                    out = PsyRATGamma1516Oracle.evaluate(p, design, reshape(c.z, 1, []), 'Target', targets{t});
                    tag = ['case ' c.name ', ' targets{t} ': '];
                    localCheckBlock(testCase, out, ref.(targets{t}), tag);
                end
            end
        end

        function testOracleParticipantMatchesExtendedPrecision(testCase)
            % Eight of these participant blocks are formula-only (see
            % testParticipantReferencesWithFractionalMediansAreFormulaOnly).
            doc = localReference();
            for k = 1:localCaseCount(doc)
                c = localCase(doc, k);
                p = localParams(c.params);
                ref = c.reference;
                person = localPerson(c.participant);
                out = PsyRATGamma1516Oracle.participant(p, person, c.participant.nocc_projection);
                tag = ['case ' c.name ', participant: '];
                % The median over the occasions attended, not rounded.
                testCase.verifyEqual(out.ntrials, reshape(ref.participant.ntrials, 1, []), ...
                    'AbsTol', 0, [tag 'trial counts']);
                localCheckBlock(testCase, out, ref.participant, tag);
            end
        end

        function testOracleMatchesStoredSummaryReferences(testCase)
            % For the ill-conditioned cases the file also stores what the A2
            % summary comparison needs: the group quantities on the grid
            % z = -1, 0, 1 and three participants. Production is compared
            % with those stored values in block 7; here the oracle is.
            doc = localReference();
            targets = {'population_marginal', 'typical_person'};
            found = 0;
            for k = 1:localCaseCount(doc)
                c = localCase(doc, k);
                if ~isstruct(c.summary)
                    continue
                end
                found = found + 1;
                p = localParams(c.params);
                design = struct('ntrials', reshape(c.design.ntrials, 1, []), 'nocc', c.design.nocc);
                grid = reshape(c.summary.z_grid, 1, []);
                for a = 1:numel(grid)
                    block = localItem(c.summary.reference.grid, a);
                    for t = 1:2
                        out = PsyRATGamma1516Oracle.evaluate(p, design, grid(a), 'Target', targets{t});
                        tag = sprintf('case %s, summary grid z = %g, %s: ', c.name, grid(a), targets{t});
                        localCheckBlock(testCase, out, block.(targets{t}), tag);
                        localClose(testCase, out.contrastVariance, localNum(block.contrast_variance), ...
                            1e-12 * max(out.contrastConditionNumber), 0, [tag 'contrast variances']);
                    end
                end
                persons = localA2SummaryPersons(c);
                for q = 1:numel(persons)
                    item = localItem(c.summary.reference.participants, q);
                    own = PsyRATGamma1516Oracle.participant(p, persons{q}, design.nocc);
                    tag = sprintf('case %s, summary participant %d: ', c.name, q);
                    testCase.verifyEqual(own.ntrials, reshape(item.ntrials, 1, []), 'AbsTol', 0, [tag 'trial counts']);
                    localCheckBlock(testCase, own, item, tag);
                end
            end
            testCase.verifyEqual(found, numel(testCase.IllConditionedCases));
        end

        function testCalculusRouteAgreesWithDifferenceRoute(testCase)
            % Route 'calculus' applies the three difference rules
            % mechanically (the code the paired contrast also uses); route
            % 'difference' is the hand-derived expansion. Both are sums
            % without cancellation, so they agree to rounding.
            doc = localReference();
            for k = 1:localCaseCount(doc)
                c = localCase(doc, k);
                p = localParams(c.params);
                z = reshape(c.z, 1, []);
                a = PsyRATGamma1516Oracle.components(p, z, 'Route', 'difference');
                b = PsyRATGamma1516Oracle.components(p, z, 'Route', 'calculus');
                floorAbs = 1e-14 * max(a.totalVariance);
                localClose(testCase, b.eventVariance, a.eventVariance, 1e-13, floorAbs, ['case ' c.name ': event variances']);
                localClose(testCase, b.covariance, a.covariance, 1e-13, floorAbs, ['case ' c.name ': covariances']);
            end
        end

        function testInclusionRouteAgreesWithDifferenceRoute(testCase)
            % The plain alternating sum loses digits to cancellation: its
            % absolute rounding error is a few units of eps times the total
            % variance (2.8e-16 times the total in a Python-double check over
            % the reference cases). Hence the absolute tolerance relative to
            % the total variance.
            doc = localReference();
            for k = 1:localCaseCount(doc)
                c = localCase(doc, k);
                p = localParams(c.params);
                z = reshape(c.z, 1, []);
                a = PsyRATGamma1516Oracle.components(p, z, 'Route', 'difference');
                b = PsyRATGamma1516Oracle.components(p, z, 'Route', 'inclusion');
                tol = 1e-13 * max(a.totalVariance);
                testCase.verifyEqual(b.eventVariance, a.eventVariance, 'AbsTol', tol, ['case ' c.name]);
                testCase.verifyEqual(b.covariance, a.covariance, 'AbsTol', tol, ['case ' c.name]);
            end
        end

    end

    % =====================================================================
    % 2. Internal identities
    % =====================================================================
    methods (Test)

        function testComponentsSumToTotalsObtainedByQuadrature(testCase)
            % The total variance of each conditional mean, the covariance of
            % the two, and the variance of their difference are computed here
            % by numerical integration of normal densities, without the
            % lognormal moment formula and without the decomposition:
            %   log mu_e ~ N(alpha_e, V_e), and
            %   log mu_1 + log mu_2 ~ N(alpha_1 + alpha_2, V_1 + V_2 + 2*sum(c)).
            % The seven components must sum to them. Tolerance: the integrals
            % carry about 1e-12 relative error, amplified by E[mu]^2/Var(mu),
            % which is below 1e3 in every reference case.
            doc = localReference();
            for k = 1:localCaseCount(doc)
                c = localCase(doc, k);
                p = localParams(c.params);
                comp = PsyRATGamma1516Oracle.components(p, reshape(c.z, 1, []));
                V = comp.totalLogVariance;
                first = zeros(1, 2);
                second = zeros(1, 2);
                for e = 1:2
                    first(e) = localNormalExpectation(comp.alpha(e), sqrt(V(e)), 1);
                    second(e) = localNormalExpectation(comp.alpha(e), sqrt(V(e)), 2);
                end
                totalVar = second - first .^ 2;
                sdSum = sqrt(V(1) + V(2) + 2 * sum(comp.logCovariance));
                cross = localNormalExpectation(sum(comp.alpha), sdSum, 1);
                totalCov = cross - first(1) * first(2);
                tol = 1e-8 * max(second);
                tag = ['case ' c.name ': '];
                testCase.verifyEqual(sum(comp.eventVariance, 2), transpose(totalVar), ...
                    'AbsTol', tol, [tag 'event components do not sum to the variance of the mean']);
                testCase.verifyEqual(sum(comp.covariance), totalCov, ...
                    'AbsTol', tol, [tag 'covariance components do not sum to the covariance of the means']);
                % The quadrature total of the difference is itself a plain
                % difference of large numbers, so this identity is checked
                % to the same absolute tolerance and says little when the
                % events nearly coincide; block 1 covers that regime.
                testCase.verifyEqual(sum(comp.contrastVariance), sum(totalVar) - 2 * totalCov, ...
                    'AbsTol', tol, [tag 'contrast components do not sum to the variance of the difference']);
            end
        end

        function testContrastComponentsFromThePairCovarianceOfTheDifference(testCase)
            % The oracle forms a contrast component as event 1 plus event 2
            % minus twice the covariance. Here the same component is obtained
            % another way: the pair covariance of the DIFFERENCE of the two
            % means for a shared index set S,
            %   F(S) = F_11(S) + F_22(S) - 2*F_12(S),
            % followed by inclusion-exclusion over the subsets of S.
            doc = localReference();
            for k = 1:localCaseCount(doc)
                c = localCase(doc, k);
                p = localParams(c.params);
                comp = PsyRATGamma1516Oracle.components(p, reshape(c.z, 1, []));
                direct = localContrastByInclusionExclusion(comp);
                testCase.verifyEqual(comp.contrastVariance, direct, ...
                    'AbsTol', 1e-12 * max(comp.totalVariance), ['case ' c.name]);
                % Each component matrix [K1 C; C K2] is a covariance matrix
                % (specification section 3), so every contrast is nonnegative
                % up to rounding and |C| <= sqrt(K1*K2).
                testCase.verifyGreaterThanOrEqual(comp.contrastVariance, ...
                    -1e-12 * max(comp.totalVariance), ['case ' c.name]);
                bound = sqrt(comp.eventVariance(1, :) .* comp.eventVariance(2, :));
                testCase.verifyLessThanOrEqual(abs(comp.covariance), ...
                    bound * (1 + 1e-12) + 1e-300, ['case ' c.name]);
            end
        end

        function testCoefficientsLieInTheUnitIntervalAndAreOrdered(testCase)
            doc = localReference();
            for k = 1:localCaseCount(doc)
                c = localCase(doc, k);
                p = localParams(c.params);
                design = struct('ntrials', reshape(c.design.ntrials, 1, []), 'nocc', c.design.nocc);
                out = PsyRATGamma1516Oracle.evaluate(p, design, reshape(c.z, 1, []));
                for j = 1:3
                    r = out.(testCase.KindNames{j});
                    tag = ['case ' c.name ', ' localKindName(j)];
                    values = [r.G, r.D, r.iccG, r.iccD];
                    testCase.verifyGreaterThanOrEqual(values, 0, tag);
                    testCase.verifyLessThanOrEqual(values, 1, tag);
                    % Absolute error contains relative error.
                    testCase.verifyGreaterThanOrEqual(r.absoluteError, r.relativeError, tag);
                    testCase.verifyLessThanOrEqual(r.D, r.G, tag);
                    testCase.verifyLessThanOrEqual(r.iccD, r.iccG, tag);
                    testCase.verifyGreaterThanOrEqual(r.semAbsolute, r.semRelative, tag);
                end
                % No ordering between a coefficient and its single-
                % observation ICC is asserted: with unequal trial counts and
                % a positive cross-event covariance, adding trials to one
                % event only can increase the error of the difference.
            end
        end

        function testUnitRescalingScalesVariancesAndLeavesCoefficients(testCase)
            % Multiplying every score by a constant k multiplies mu and sigma
            % by k, that is, adds log(k) to both intercept vectors. Variances
            % scale by k^2, SEMs and the residual-contrast SD by k, and G, D,
            % and the ICCs do not change. The factors are those of R4 check A6.
            doc = localReference();
            c = localCaseByName(doc, 'distinct_blocks_one_moderator');
            p = localParams(c.params);
            design = struct('ntrials', [18 14], 'nocc', 3);
            base = PsyRATGamma1516Oracle.evaluate(p, design, 0.7);
            factors = [1e3, 1e-12];
            for f = 1:numel(factors)
                k = factors(f);
                q = p;
                q.b = p.b + log(k);
                q.b_sigma = p.b_sigma + log(k);
                out = PsyRATGamma1516Oracle.evaluate(q, design, 0.7);
                testCase.verifyEqual(out.eventVariance, k ^ 2 * base.eventVariance, 'RelTol', 1e-11);
                testCase.verifyEqual(out.covariance, k ^ 2 * base.covariance, 'RelTol', 1e-11);
                testCase.verifyEqual(out.observationVariance, k ^ 2 * base.observationVariance, 'RelTol', 1e-11);
                testCase.verifyEqual(out.residualContrastSD, k * base.residualContrastSD, 'RelTol', 1e-11);
                for j = 1:3
                    a = out.(testCase.KindNames{j});
                    b = base.(testCase.KindNames{j});
                    testCase.verifyEqual([a.semRelative, a.semAbsolute], k * [b.semRelative, b.semAbsolute], 'RelTol', 1e-11);
                    testCase.verifyEqual([a.G, a.D, a.iccG, a.iccD], [b.G, b.D, b.iccG, b.iccD], 'RelTol', 1e-11);
                end
            end
        end

        function testExchangingFacetsPermutesTheComponents(testCase)
            % The component formulas treat person, occasion, and trial
            % alike. Exchanging the parameters of two facets must exchange
            % the corresponding components and leave the others, including
            % the three-way remainder, unchanged. The oracle's expression for
            % the remainder is not symmetric in appearance, so this is a
            % check of its derivation.
            doc = localReference();
            c = localCaseByName(doc, 'distinct_blocks_one_moderator');
            p = localParams(c.params);
            base = PsyRATGamma1516Oracle.components(p, 0.7);

            % Occasion <-> trial: O<->T, PO<->PT; P, OT, POT stay.
            q = p;
            q.sd_occ = p.sd_trl;  q.sd_trl = p.sd_occ;
            q.sd_oid = p.sd_tid;  q.sd_tid = p.sd_oid;
            q.cor_o = p.cor_t;    q.cor_t = p.cor_o;
            q.cor_po = p.cor_pt;  q.cor_pt = p.cor_po;
            swapped = PsyRATGamma1516Oracle.components(q, 0.7);
            order = [1 3 2 5 4 6 7];
            testCase.verifyEqual(swapped.eventVariance, base.eventVariance(:, order), 'RelTol', 1e-12);
            testCase.verifyEqual(swapped.covariance, base.covariance(order), 'RelTol', 1e-12);

            % Person <-> trial: P<->T, PO<->OT; O, PT, POT stay.
            q = p;
            q.sd_id(1:2) = p.sd_trl;  q.sd_trl = p.sd_id(1:2);
            q.sd_oid = p.sd_to;       q.sd_to = p.sd_oid;
            q.cor_id(1, 2) = p.cor_t; q.cor_id(2, 1) = p.cor_t;
            q.cor_t = p.cor_id(1, 2);
            q.cor_po = p.cor_ot;      q.cor_ot = p.cor_po;
            swapped = PsyRATGamma1516Oracle.components(q, 0.7);
            order = [3 2 1 6 5 4 7];
            testCase.verifyEqual(swapped.eventVariance, base.eventVariance(:, order), 'RelTol', 1e-12);
            testCase.verifyEqual(swapped.covariance, base.covariance(order), 'RelTol', 1e-12);
        end

        function testExchangingEventsLeavesTheDifferenceScoreQuantities(testCase)
            % The variance of X1 - X2 equals that of X2 - X1. Exchanging the
            % two events (parameters and trial counts) must leave every
            % contrast component and every coefficient unchanged.
            doc = localReference();
            c = localCaseByName(doc, 'distinct_blocks_two_moderators');
            p = localParams(c.params);
            z = [0.8, -0.6];
            design = struct('ntrials', [7 12], 'nocc', 2);
            base = PsyRATGamma1516Oracle.evaluate(p, design, z);
            q = p;
            swapPair = @(x) x([2 1]);
            q.b = swapPair(p.b);  q.b_sigma = swapPair(p.b_sigma);
            q.b_dim = p.b_dim([2 1 4 3 6 5]);
            q.b_sigma_dim = p.b_sigma_dim([2 1 4 3 6 5]);
            q.sd_id = p.sd_id([2 1 4 3]);
            q.cor_id = p.cor_id([2 1 4 3], [2 1 4 3]);
            q.sd_occ = swapPair(p.sd_occ);  q.sd_trl = swapPair(p.sd_trl);
            q.sd_oid = swapPair(p.sd_oid);  q.sd_tid = swapPair(p.sd_tid);
            q.sd_to = swapPair(p.sd_to);
            out = PsyRATGamma1516Oracle.evaluate(q, struct('ntrials', [12 7], 'nocc', 2), z);
            testCase.verifyEqual(out.contrastVariance, base.contrastVariance, 'RelTol', 1e-11);
            testCase.verifyEqual(out.eventVariance, base.eventVariance([2 1], :), 'RelTol', 1e-12);
            testCase.verifyEqual(out.residualContrastSD, base.residualContrastSD, 'RelTol', 1e-11);
            for j = 1:3
                a = out.(testCase.KindNames{j});
                b = base.(testCase.KindNames{j});
                testCase.verifyEqual([a.universe, a.relativeError, a.absoluteError, a.G, a.D, a.iccG, a.iccD], ...
                    [b.universe, b.relativeError, b.absoluteError, b.G, b.D, b.iccG, b.iccD], 'RelTol', 1e-11);
            end
        end

        function testSpecificationExamplesOfTheRemainder(testCase)
            doc = localReference();
            c = localCaseByName(doc, 'distinct_blocks_one_moderator');
            p = localParams(c.params);

            % Section 2: with all two-way log-scale variances at zero,
            % R_e = m_e^2 * expm1(v_P) * expm1(v_O) * expm1(v_T).
            q = p;
            q.sd_oid = [0 0];  q.sd_tid = [0 0];  q.sd_to = [0 0];
            comp = PsyRATGamma1516Oracle.components(q, 0.7);
            v = comp.logVariance;
            expected = comp.mean .^ 2 .* expm1(v(1, :)) .* expm1(v(2, :)) .* expm1(v(3, :));
            testCase.verifyEqual(comp.eventVariance(:, 7), transpose(expected), 'RelTol', 1e-13);

            % Section 3: independent event-specific trial facets (zero
            % cross-event covariance in T, PT, OT) give exactly zero
            % covariance in every trial-indexed component.
            q = p;
            q.cor_t = 0;  q.cor_pt = 0;  q.cor_ot = 0;
            comp = PsyRATGamma1516Oracle.components(q, 0.7);
            testCase.verifyEqual(comp.covariance([3 5 6 7]), zeros(1, 4), 'AbsTol', 0);
        end

        function testSurfaceTargetsDifferOnlyInTheObservationVariance(testCase)
            % Section 4. Population-marginal: Q = exp(2*ell + 2*s_W^2).
            % Typical person: Q = exp(2*ell). Everything that does not
            % contain Q is the same under both.
            doc = localReference();
            c = localCaseByName(doc, 'distinct_blocks_two_moderators');
            p = localParams(c.params);
            z = [0.8, -0.6];
            design = struct('ntrials', [7 12], 'nocc', 2);
            pop = PsyRATGamma1516Oracle.evaluate(p, design, z, 'Target', 'population_marginal');
            typ = PsyRATGamma1516Oracle.evaluate(p, design, z, 'Target', 'typical_person');
            testCase.verifyEqual(typ.eventVariance, pop.eventVariance, 'AbsTol', 0);
            testCase.verifyEqual(typ.covariance, pop.covariance, 'AbsTol', 0);
            testCase.verifyEqual(pop.observationVariance ./ typ.observationVariance, ...
                exp(2 * p.sd_id(3:4) .^ 2), 'RelTol', 1e-13);
            for j = 1:3
                a = pop.(testCase.KindNames{j});
                b = typ.(testCase.KindNames{j});
                testCase.verifyEqual(b.universe, a.universe, 'AbsTol', 0);
                testCase.verifyEqual(a.absoluteError - a.relativeError, ...
                    b.absoluteError - b.relativeError, 'RelTol', 1e-11);
                % The whole difference in relative error is the observation
                % variance term of the residual slot.
                dQ = pop.observationVariance - typ.observationVariance;
                expected = (dQ(1) / 7 + dQ(2) / 12) / 2;
                testCase.verifyEqual(a.relativeError - b.relativeError, expected, 'RelTol', 1e-10);
            end
            % A typical-person surface has higher coefficients whenever the
            % log-SD effects vary.
            testCase.verifyGreaterThan(typ.combined.G, pop.combined.G);
        end

        function testParticipantTargetAndItsRelationToTheTypicalPerson(testCase)
            doc = localReference();
            c = localCaseByName(doc, 'distinct_blocks_one_moderator');
            p = localParams(c.params);
            design = struct('ntrials', [6 9], 'nocc', 2);
            person = struct('z', -1.1, 'scaleEffect', [0 0], 'cellCounts', [4 6 11; 5 9 16]);
            % Section 4: a participant whose scale effects are zero agrees
            % with the typical-person surface at the same z and counts, and
            % not with the population-marginal surface.
            own = PsyRATGamma1516Oracle.participant(p, person, 2);
            typ = PsyRATGamma1516Oracle.evaluate(p, design, -1.1, 'Target', 'typical_person');
            pop = PsyRATGamma1516Oracle.evaluate(p, design, -1.1, 'Target', 'population_marginal');
            testCase.verifyEqual(own.ntrials, [6 9]);
            testCase.verifyEqual(own.combined.G, typ.combined.G, 'RelTol', 1e-14);
            testCase.verifyEqual(own.combined.semAbsolute, typ.combined.semAbsolute, 'RelTol', 1e-14);
            testCase.verifyNotEqual(own.combined.G, pop.combined.G);
            % Moving the log-SD effect changes the participant's quantities;
            % the population mean components do not move.
            person.scaleEffect = [0.15 -0.25];
            moved = PsyRATGamma1516Oracle.participant(p, person, 2);
            testCase.verifyEqual(moved.eventVariance, own.eventVariance, 'AbsTol', 0);
            testCase.verifyEqual(moved.observationVariance, ...
                own.observationVariance .* exp(2 * [0.15 -0.25]), 'RelTol', 1e-14);
            testCase.verifyNotEqual(moved.combined.G, own.combined.G);
        end

        function testTrialCountRules(testCase)
            % Participant: median over the occasions attended, not rounded,
            % an occasion not attended not counted (R4 section 1.4).
            % Group: each event's median count per occupied cell, rounded
            % with halves away from zero (R4 section 4, check A2).
            testCase.verifyEqual(PsyRATGamma1516Oracle.participantTrialCounts([4 6 11; 5 9 16]), [6 9]);
            testCase.verifyEqual(PsyRATGamma1516Oracle.participantTrialCounts([4 0 11; 5 0 16]), [7.5 10.5]);
            testCase.verifyEqual(PsyRATGamma1516Oracle.participantTrialCounts([4 6 11 0; 9 0 0 0]), [6 9]);
            % The mean would give [7 10] for the first participant.
            testCase.verifyNotEqual(PsyRATGamma1516Oracle.participantTrialCounts([4 6 11; 5 9 16]), ...
                [mean([4 6 11]), mean([5 9 16])]);

            counts = zeros(3, 2, 2);
            counts(:, :, 1) = [2 3; 2 3; 0 4];      % occupied: 2 3 2 3 4, median 3
            counts(:, :, 2) = [10 11; 12 13; 0 20]; % occupied: 10 11 12 13 20, median 12
            [group, person] = PsyRATGamma1516Oracle.designCounts(counts);
            testCase.verifyEqual(group, [3 12]);
            testCase.verifyEqual(person, [2.5 10.5; 2.5 12.5; 4 20]);
            % Medians that fall on a half: 2 3 2 3 gives 2.5 and 10 11 12 13
            % gives 11.5; both round away from zero.
            halves = cat(3, [2 3; 2 3], [10 11; 12 13]);
            group = PsyRATGamma1516Oracle.designCounts(halves);
            testCase.verifyEqual(group, [3 12], 'A half must round away from zero.');

            % The definitions file states the same ruling separately.
            testCase.verifyEqual(PsyRATGamma1516Definitions.participantTrialCounts([4 6 11; 5 9 16]), [6 9]);
            testCase.verifyEqual(PsyRATGamma1516Definitions.participantTrialCounts([11 0 4 6; 16 9 0 5]), [6 9]);
            testCase.verifyError(@() PsyRATGamma1516Definitions.participantTrialCounts([4 0 11; 5 0 16]), ...
                'PsyRATGamma1516Definitions:fractionalMedian');
        end

        function testDegenerateInputsRaiseExplicitErrors(testCase)
            % No silent NaN: an event without an occupied cell has no group
            % trial count, and coefficients whose denominator is zero are
            % undefined. Both raise an error that says why.
            counts = zeros(2, 2, 2);
            counts(:, :, 1) = [3 4; 5 6];
            testCase.verifyError(@() PsyRATGamma1516Oracle.designCounts(counts), ...
                'PsyRATGamma1516Oracle:emptyEvent');
            nothing = struct('eventVariance', zeros(2, 7), 'covariance', zeros(1, 7));
            testCase.verifyError(@() PsyRATGamma1516Oracle.coefficients(nothing, [0 0], [5 5], 2), ...
                'PsyRATGamma1516Oracle:degenerate');
            % With any observation variance the same input is well defined:
            % nothing but error, so every coefficient is zero.
            out = PsyRATGamma1516Oracle.coefficients(nothing, [1 1], [5 5], 2);
            testCase.verifyEqual([out.combined.G, out.combined.D, out.consistency.iccG], [0 0 0]);
            testCase.verifyEqual({out.consistency.label, out.stability.label, out.combined.label}, ...
                {'CE', 'CS', 'CES'});
            % The stored group count: rounded half away from zero. A count
            % below 1 is outside the domain of the rule and is refused.
            testCase.verifyEqual(PsyRATGamma1516Oracle.defaultGroupCounts([6.5 1]), [7 1]);
            testCase.verifyEqual(PsyRATGamma1516Oracle.defaultGroupCounts([2.5; 11.5]), [3 12]);
            testCase.verifyError(@() PsyRATGamma1516Oracle.defaultGroupCounts([6.5 0.4]), ...
                'PsyRATGamma1516Oracle:storedCountBelowOne');
            testCase.verifyError(@() PsyRATGamma1516Oracle.defaultGroupCounts([0 3]), ...
                'PsyRATGamma1516Oracle:storedCountBelowOne');
            testCase.verifyError(@() PsyRATGamma1516Oracle.defaultGroupCounts([3 NaN]), ...
                'PsyRATGamma1516Oracle:storedCounts');
        end

        function testEqualCountsGiveTheSimpleDivisors(testCase)
            % With n_1 = n_2 = n every trial level is shared, and a
            % trial-indexed contrast component is divided by n as a whole
            % (specification section 5).
            doc = localReference();
            c = localCaseByName(doc, 'distinct_blocks_one_moderator');
            p = localParams(c.params);
            n = 9;
            no = 4;
            out = PsyRATGamma1516Oracle.evaluate(p, struct('ntrials', [n n], 'nocc', no), 0.7);
            K = out.contrastVariance;
            testCase.verifyEqual(out.projected.T, K(3) / n, 'RelTol', 1e-12);
            testCase.verifyEqual(out.projected.PT, K(5) / n, 'RelTol', 1e-12);
            testCase.verifyEqual(out.projected.OT, K(6) / (n * no), 'RelTol', 1e-12);
            testCase.verifyEqual(out.projected.E, out.residualContrastVariance / (n * no), 'RelTol', 1e-12);
            testCase.verifyEqual(out.projected.O, K(2) / no, 'RelTol', 1e-14);
            testCase.verifyEqual(out.projected.PO, K(4) / no, 'RelTol', 1e-14);
            testCase.verifyEqual(out.projected.P, K(1), 'RelTol', 1e-14);
        end

    end

    % =====================================================================
    % 3. Third point of comparison: the existing test helper
    % =====================================================================
    methods (Test)

        function testThirdPointExistingHelperAgrees(testCase)
            % PsyRATGammaDynamicTwoFacetRecovery.components sums products
            % over the 63 block subsets by support union, and its
            % coefficients method divides by counts with overlap min(n1,n2).
            % The oracle was derived without transcribing either. Agreement
            % is corroboration from code with a separate history, not the
            % validation of record (that is blocks 1 and 5). The helper has
            % itself been compared with production and uses production's
            % route for the components, so this corroborates arithmetic
            % only. Its coefficients method forms contrasts by the plain
            % expression, which cannot be compared in the ill-conditioned
            % cases; there only the event components are compared.
            doc = localReference();
            for k = 1:localCaseCount(doc)
                c = localCase(doc, k);
                p = localParams(c.params);
                cond = max(1, str2double(c.reference.contrast_condition_number));
                z = reshape(c.z, 1, []);
                counts = reshape(c.design.ntrials, 1, []);
                no = c.design.nocc;
                out = PsyRATGamma1516Oracle.evaluate(p, struct('ntrials', counts, 'nocc', no), z);
                sd = [p.sd_id(1:2); p.sd_occ; p.sd_trl; p.sd_oid; p.sd_tid; p.sd_to];
                rho = [p.cor_id(1, 2), p.cor_o, p.cor_t, p.cor_po, p.cor_pt, p.cor_ot];
                cross = rho .* transpose(sd(:, 1)) .* transpose(sd(:, 2));
                r = PsyRATGammaDynamicTwoFacetRecovery.components(out.alpha, ...
                    reshape(sd, 1, 6, 2), cross, out.logSigma, p.sd_id(3:4));
                floorAbs = 1e-14 * max(out.totalVariance);
                tag = ['case ' c.name ': '];
                helperVariance = transpose(reshape(r.variance, 7, 2));
                localClose(testCase, out.eventVariance, helperVariance, 1e-11, floorAbs, [tag 'event variances']);
                localClose(testCase, out.covariance, r.covariance, 1e-11, floorAbs, [tag 'covariances']);
                localClose(testCase, out.observationVariance, r.observation, 1e-12, 0, [tag 'observation variances']);
                localClose(testCase, out.residualVariance, r.residual, 1e-11, 0, [tag 'residual variances']);
                if c.ill_conditioned
                    continue
                end
                for j = 1:3
                    [G, D, relative, absolute] = PsyRATGammaDynamicTwoFacetRecovery.coefficients(r, counts, no, j);
                    [iccG, iccD] = PsyRATGammaDynamicTwoFacetRecovery.coefficients(r, [1 1], 1, j);
                    mine = out.(testCase.KindNames{j});
                    localClose(testCase, [mine.G, mine.D, mine.relativeError, mine.absoluteError, mine.iccG, mine.iccD], ...
                        [G, D, relative, absolute, iccG, iccD], 1e-11 * cond, 0, [tag localKindName(j)]);
                end
            end
        end

    end

    % =====================================================================
    % 4. Gaussian limit
    % =====================================================================
    methods (Test)

        function testGaussianLimitIsApproachedAtThePredictedRate(testCase)
            % LIMIT, FROM FIRST PRINCIPLES. Let every log-scale SD be eps
            % times a fixed pattern, s_{A,e} = eps*sigma_{A,e}, and let the
            % log residual SD be log(eps) + ell0_e with scale-effect SD
            % eps*sigma_W. To first order in the effects,
            %   mu_e = exp(alpha_e) * (1 + sum of the six effects),
            % a linear Gaussian two-facet model with
            %   component of block x, event e:  eps^2 * exp(2*alpha_e) * sigma_{x,e}^2
            %   covariance of block x:  eps^2 * exp(alpha_1 + alpha_2) * rho_x*sigma_{x,1}*sigma_{x,2}
            %   no three-way component;  Q_e = eps^2 * exp(2*ell0_e).
            % All variances carry the factor eps^2, so the coefficients of
            % the limit do not depend on eps.
            %
            % PREDICTED RATES (Taylor expansion of the exact expressions of
            % specification sections 2 to 4, V_e = sum of sigma_{A,e}^2):
            %   main-effect block x:  exact/limit - 1 = eps^2*(V_e + sigma_x^2/2) + O(eps^4)
            %       since m_e^2 = exp(2*alpha_e)*exp(eps^2*V_e) and
            %       expm1(u) = u*(1 + u/2 + ...)
            %   two-way block xy:  exact/limit - 1 = eps^2*(V_e + sigma_x^2 + sigma_y^2
            %       + sigma_xy^2/2 + sigma_x^2*sigma_y^2/sigma_xy^2) + O(eps^4)
            %   covariance of block x:  eps^2*((V_1 + V_2)/2 + rho_x*sigma_{x,1}*sigma_{x,2}/2)
            %   remainder:  R_e = eps^4*exp(2*alpha_e)*S_e + O(eps^6), S_e the sum of
            %       the six products of two block variances whose supports
            %       together cover person, occasion, and trial
            %   observation variance:  Q_pop/limit - 1 = expm1(2*eps^2*sigma_W^2)
            %   G and D:  deviation from the limit of order eps^2
            % Halving eps must therefore divide each deviation by 4. The
            % bounds below (leading coefficient within 1 percent at
            % eps = 0.025; ratio between 3.9 and 4.1) were set after
            % evaluating the same expressions in Python doubles, where the
            % leading coefficients were within 0.25 percent, the remainder
            % within 0.5 percent of its fourth-order limit, and the ratios
            % between 3.99 and 4.03.
            alpha = [1.9, 1.6];
            ell0 = [0.3, 0.1];
            sig = [0.9 1.2; 0.5 0.7; 0.8 0.6; 0.6 0.9; 1.0 0.75; 0.35 0.5];  % P O T PO PT OT
            rho = [0.35, -0.25, 0.30, 0.40, -0.20, 0.35];
            sigW = [1.1, 1.5];
            design = struct('ntrials', [4 6], 'nocc', 2);
            steps = [0.05, 0.025];
            V0 = sum(sig .^ 2, 1);
            S4 = sig(1, :) .^ 2 .* sig(6, :) .^ 2 + sig(2, :) .^ 2 .* sig(5, :) .^ 2 ...
                + sig(3, :) .^ 2 .* sig(4, :) .^ 2 + sig(4, :) .^ 2 .* sig(5, :) .^ 2 ...
                + sig(4, :) .^ 2 .* sig(6, :) .^ 2 + sig(5, :) .^ 2 .* sig(6, :) .^ 2;
            limitCoef = localGaussianLimitCoefficients(alpha, ell0, sig, rho, design);

            dev = struct('P', zeros(2, 2), 'PO', zeros(2, 2), 'C', zeros(2, 1), ...
                'Q', zeros(2, 2), 'R', zeros(2, 2), 'coef', zeros(2, 6));
            for i = 1:2
                step = steps(i);
                p = localLimitParams(alpha, ell0, sig, rho, sigW, step);
                out = PsyRATGamma1516Oracle.evaluate(p, design, 0);
                base = step ^ 2 * exp(2 * alpha);
                dev.P(i, :) = transpose(out.eventVariance(:, 1)) ./ (base .* sig(1, :) .^ 2) - 1;
                dev.PO(i, :) = transpose(out.eventVariance(:, 4)) ./ (base .* sig(4, :) .^ 2) - 1;
                dev.C(i) = out.covariance(1) / (step ^ 2 * exp(sum(alpha)) * rho(1) * prod(sig(1, :))) - 1;
                dev.Q(i, :) = out.observationVariance ./ (step ^ 2 * exp(2 * ell0)) - 1;
                dev.R(i, :) = transpose(out.eventVariance(:, 7)) ./ (step ^ 4 * exp(2 * alpha) .* S4) - 1;
                got = zeros(1, 6);
                for j = 1:3
                    got(2 * j - 1) = out.(testCase.KindNames{j}).G;
                    got(2 * j) = out.(testCase.KindNames{j}).D;
                end
                dev.coef(i, :) = got - limitCoef;
            end

            fine = steps(2) ^ 2;
            predP = V0 + sig(1, :) .^ 2 / 2;
            predPO = V0 + sig(1, :) .^ 2 + sig(2, :) .^ 2 + sig(4, :) .^ 2 / 2 ...
                + sig(1, :) .^ 2 .* sig(2, :) .^ 2 ./ sig(4, :) .^ 2;
            predC = sum(V0) / 2 + rho(1) * prod(sig(1, :)) / 2;
            predQ = 2 * sigW .^ 2;
            testCase.verifyEqual(dev.P(2, :) / fine, predP, 'RelTol', 0.01, 'person component: leading coefficient');
            testCase.verifyEqual(dev.PO(2, :) / fine, predPO, 'RelTol', 0.01, 'person-by-occasion component: leading coefficient');
            testCase.verifyEqual(dev.C(2) / fine, predC, 'RelTol', 0.01, 'person covariance: leading coefficient');
            testCase.verifyEqual(dev.Q(2, :) / fine, predQ, 'RelTol', 0.01, 'observation variance: leading coefficient');
            testCase.verifyLessThan(abs(dev.R(2, :)), 0.01, 'remainder: fourth-order limit');
            testCase.verifyLessThan(abs(dev.coef(2, :)), 1e-3, 'G and D: distance from the Gaussian limit');

            ratios = [dev.P(1, :) ./ dev.P(2, :), dev.PO(1, :) ./ dev.PO(2, :), ...
                dev.C(1) / dev.C(2), dev.Q(1, :) ./ dev.Q(2, :), ...
                dev.R(1, :) ./ dev.R(2, :), dev.coef(1, :) ./ dev.coef(2, :)];
            testCase.verifyGreaterThan(ratios, 3.9, 'Deviation does not fall as eps squared.');
            testCase.verifyLessThan(ratios, 4.1, 'Deviation does not fall as eps squared.');
        end

    end

    % =====================================================================
    % 5. Definitions: Monte Carlo (R4 check A3)
    % =====================================================================
    methods (Test)

        function testGammaSamplerMatchesTheGammaDistribution(testCase)
            % One call with mixed shapes below and above one, then a
            % Kolmogorov-Smirnov distance per shape against the regularized
            % incomplete gamma function. Bound: the Dvoretzky-Kiefer-
            % Wolfowitz inequality, P(D > d) <= 2*exp(-2*n*d^2), at level
            % 1e-4 per shape (4e-4 for the four shapes).
            stream = RandStream('mt19937ar', 'Seed', 151600);
            shapes = [0.4; 1; 3.7; 25];
            n = 20000;
            a = repmat(shapes, n, 1);
            g = PsyRATGamma1516Definitions.gammaDraws(stream, a);
            testCase.verifyEqual(size(g), size(a));
            bound = sqrt(log(2 / 1e-4) / (2 * n));
            for k = 1:numel(shapes)
                x = sort(g(k:numel(shapes):end));
                F = gammainc(x, shapes(k));
                steps = transpose(1:n);
                distance = max(max(steps / n - F), max(F - (steps - 1) / n));
                testCase.verifyLessThan(distance, bound, sprintf('shape %g', shapes(k)));
            end
            % Array shape is preserved and the stream, not the global
            % generator, is consumed.
            before = rng;
            h = PsyRATGamma1516Definitions.gammaDraws(stream, 2 * ones(3, 4, 2));
            after = rng;
            testCase.verifyEqual(size(h), [3 4 2]);
            testCase.verifyEqual(after.State, before.State, 'The global stream was touched.');
        end

        function testCriticalValueAndDetectionProbabilityOfR4(testCase)
            % R4 section 4, check A3: 40 replicates; critical value 5.0712
            % standard errors (t with 39 degrees of freedom, level 0.001 over
            % 100 comparisons); an error of 1 percent in an error variance is
            % 6.67 standard errors when the standard error is at its bound of
            % 0.15 percent, and is detected with probability 0.92 in one
            % attempt and about 0.85 when one repeat is allowed. The expected
            % values below were computed in R (qt and the noncentral pt) when
            % this file was written; a normal-replicate simulation in the
            % sizing script gave 0.9209, 0.4881, and 0.0690.
            crit = PsyRATGamma1516Definitions.criticalValue(0.001, 100, 40);
            testCase.verifyEqual(crit, 5.071247, 'AbsTol', 1e-5);
            testCase.verifyEqual(PsyRATGamma1516Definitions.criticalValue(0.001, 150, 40), 5.199248, 'AbsTol', 1e-5);
            p1 = PsyRATGamma1516Definitions.detectionProbability(0.01, 0.0015, 40, crit);
            testCase.verifyEqual(p1, 0.9208, 'AbsTol', 5e-4);
            testCase.verifyEqual(p1 ^ 2, 0.848, 'AbsTol', 2e-3, ...
                'Detection when a failed attempt may be repeated once: both attempts must reject.');
            testCase.verifyEqual(PsyRATGamma1516Definitions.detectionProbability(0.0075, 0.0015, 40, crit), 0.4875, 'AbsTol', 5e-4);
            testCase.verifyEqual(PsyRATGamma1516Definitions.detectionProbability(0.005, 0.0015, 40, crit), 0.0690, 'AbsTol', 5e-4);
            % With no error the rejection probability is the per-comparison level.
            testCase.verifyEqual(PsyRATGamma1516Definitions.detectionProbability(0, 0.0015, 40, crit), 1e-5, 'RelTol', 1e-3);
            % Blocks per replicate for a given standard error. The numbers
            % are exact in binary: (2 / 2^-9)^2 / 40 = 1048576 / 40 = 26214.4.
            testCase.verifyEqual(PsyRATGamma1516Definitions.blocksForStandardError(2, 2 ^ -9, 40), 26215);
        end

        function testDeclaredComparisonCountCoversEveryMonteCarloComparison(testCase)
            plan = localPlan();
            total = sum([plan.count]);
            testCase.verifyEqual(total, 129);
            testCase.verifyLessThanOrEqual(total, testCase.DeclaredComparisons);
        end

        function testDefinitionsRecoverPureObservationNoise(testCase)
            % A check of the simulation machinery that needs no oracle. With
            % every location SD at zero the score is a difference of two
            % means of independent Gamma observations with Var(Y) = sigma^2,
            % so, from the parameterization alone,
            %   universe-score variance = 0
            %   relative = absolute = E[sigma_1^2]/(n_1*n_o) + E[sigma_2^2]/(n_2*n_o)
            % with E[sigma_e^2] = exp(2*ell_e + 2*s_W,e^2) for a lognormal sigma.
            s = localScenario('noise');
            est = localMonteCarlo('noise:combined');
            crit = localCritical();
            expected = exp(2 * s.params.b_sigma + 2 * s.params.sd_id(3:4) .^ 2);
            error2 = (expected(1) / s.ntrials(1) + expected(2) / s.ntrials(2)) / s.nocc;
            localCompare(testCase, [0, error2, error2], est, crit, 'pure observation noise');
        end

        function testOracleAgreesWithDefinitionsOnCoefficientVariances(testCase)
            % Universe-score, relative, and absolute error variance of the
            % three kinds at three scenarios: one moderator at a nonzero
            % value with two occasions and unequal trial counts (A), two
            % moderators at nonzero values with three occasions and unequal
            % counts (B), the medians of the realistic-region priors with
            % one occasion (C).
            crit = localCritical();
            names = {'A', 'B', 'C'};
            for i = 1:numel(names)
                s = localScenario(names{i});
                out = PsyRATGamma1516Oracle.evaluate(s.params, ...
                    struct('ntrials', s.ntrials, 'nocc', s.nocc), s.z);
                for j = 1:3
                    kind = testCase.KindNames{j};
                    est = localMonteCarlo([names{i} ':' kind]);
                    localCompare(testCase, localTriplet(out.(kind)), est, crit, ...
                        sprintf('scenario %s, %s', names{i}, localKindName(j)));
                end
            end
        end

        function testOracleAgreesWithDefinitionsOnComponents(testCase)
            % Seven components of each event, of the cross-event covariance,
            % and of the difference score, and the two observation variances.
            crit = localCritical();
            names = {'A', 'B', 'C'};
            for i = 1:numel(names)
                s = localScenario(names{i});
                comp = PsyRATGamma1516Oracle.components(s.params, s.z);
                est = localMonteCarlo([names{i} ':components']);
                label = sprintf('scenario %s', names{i});
                for e = 1:2
                    localCompare(testCase, comp.eventVariance(e, :), ...
                        localRow(est.eventVariance, e, est.componentNames), crit, ...
                        sprintf('%s, event %d component', label, e));
                end
                localCompare(testCase, comp.covariance, ...
                    localRow(est.covariance, 1, est.componentNames), crit, [label ', covariance component']);
                localCompare(testCase, comp.contrastVariance, ...
                    localRow(est.contrastVariance, 1, est.componentNames), crit, [label ', difference component']);
                localCompare(testCase, comp.observationVariancePopulation, ...
                    localRow(est.observationVariance, 1, {'observation1', 'observation2'}), crit, ...
                    [label ', observation variance']);
            end
        end

        function testOracleAgreesWithDefinitionsForAParticipant(testCase)
            % Analysis 16: three occasions with unequal counts. The
            % definitions file takes the median count by its own statement of
            % the ruling and simulates persons at the participant's z with
            % the participant's log-SD effects.
            crit = localCritical();
            s = localScenario('participant');
            out = PsyRATGamma1516Oracle.participant(s.params, s.person, s.nocc);
            testCase.verifyEqual(out.ntrials, s.ntrials, 'Oracle and definitions disagree on the trial counts.');
            est = localMonteCarlo('participant:combined');
            localCompare(testCase, localTriplet(out.combined), est, crit, 'participant, combined (CES)');
        end

        function testOracleAgreesWithDefinitionsForTheTypicalPerson(testCase)
            crit = localCritical();
            s = localScenario('typical');
            out = PsyRATGamma1516Oracle.evaluate(s.params, ...
                struct('ntrials', s.ntrials, 'nocc', s.nocc), s.z, 'Target', 'typical_person');
            est = localMonteCarlo('typical:combined');
            localCompare(testCase, localTriplet(out.combined), est, crit, 'typical person, combined (CES)');
        end

        % ---- the third outcome: not evaluable ---------------------------

        function testCompareReturnsThreeOutcomes(testCase)
            % Synthetic estimates with stated diagnostics, so that the rule
            % itself is tested without random numbers. Targets, in order:
            %   1  within the critical value                      agree
            %   2  beyond the critical value                      disagree
            %   3  skewness of the grand mean above its limit     not evaluable
            %   4  influence of the largest block above its limit not evaluable
            %   5  every block equal (standard error zero)        agree or disagree by direct comparison
            limits = PsyRATGamma1516Definitions.evaluabilityLimits();
            d = struct('totalBlocks', 10000, 'blockMean', ones(1, 5), 'blockSD', [1 1 1 1 0], ...
                'blockRelativeSD', [1 1 1 1 0], 'blockSkewness', [0.5 0.5 250 0.5 0], ...
                'blockExcessKurtosis', zeros(1, 5), 'largestBlockZ', [4 4 4 60 0], ...
                'grandMeanSkewness', [0.005 0.005 2.5 0.005 0], ...
                'largestBlockInfluence', [0.04 0.04 0.04 0.6 0]);
            testCase.assertGreaterThan(2.5, limits.maxGrandMeanSkewness);
            testCase.assertGreaterThan(0.6, limits.maxLargestBlockInfluence);
            est = struct('mean', ones(1, 5), 'se', [0.01 0.01 0.01 0.01 0], 'diagnostics', d);
            result = PsyRATGamma1516Definitions.compare([1.02, 1.08, 1, 1, 1], est, 5);
            testCase.verifyEqual(result.outcome, {'agree', 'disagree', 'not evaluable', 'not evaluable', 'agree'});
            testCase.verifyEqual(result.evaluable, [true true false false true]);
            testCase.verifyEqual(result.statistic(1:2), [2 8], 'RelTol', 1e-9);
            % A value equal to the estimate does not turn "not evaluable"
            % into a pass, and the reason is stated.
            testCase.verifyNotEmpty(result.reason{3});
            testCase.verifyNotEmpty(result.reason{4});
            testCase.verifyEmpty(result.reason{1});
            % Standard error zero and a different value: disagree.
            result = PsyRATGamma1516Definitions.compare([1.02, 1.08, 1, 1, 1.5], est, 5);
            testCase.verifyEqual(result.outcome{5}, 'disagree');
        end

        function testBlockDiagnosticsMatchDirectMoments(testCase)
            % The running sums (shifted power sums over batches) against
            % moments computed directly from the whole sample.
            stream = RandStream('mt19937ar', 'Seed', 151611);
            x = exp(0.8 * randn(stream, 5000, 2)) + [100, 0];
            x(:, 3) = 7;                                   % a column without spread
            d = PsyRATGamma1516Definitions.blockDiagnostics(x, 700);
            n = size(x, 1);
            for k = 1:2
                v = x(:, k);
                m = mean(v);
                c2 = mean((v - m) .^ 2);
                testCase.verifyEqual(d.blockMean(k), m, 'RelTol', 1e-12);
                testCase.verifyEqual(d.blockSD(k), std(v), 'RelTol', 1e-10);
                testCase.verifyEqual(d.blockSkewness(k), mean((v - m) .^ 3) / c2 ^ 1.5, 'RelTol', 1e-8);
                testCase.verifyEqual(d.blockExcessKurtosis(k), mean((v - m) .^ 4) / c2 ^ 2 - 3, 'RelTol', 1e-8);
                testCase.verifyEqual(d.largestBlockZ(k), max(abs(v - m)) / std(v), 'RelTol', 1e-10);
                testCase.verifyEqual(d.grandMeanSkewness(k), d.blockSkewness(k) / sqrt(n), 'RelTol', 1e-12);
                testCase.verifyEqual(d.largestBlockInfluence(k), d.largestBlockZ(k) / sqrt(n), 'RelTol', 1e-12);
                testCase.verifyEqual(d.blockRelativeSD(k), std(v) / abs(m), 'RelTol', 1e-10);
            end
            testCase.verifyEqual(d.totalBlocks, n);
            testCase.verifyEqual([d.blockSD(3), d.blockSkewness(3), d.largestBlockZ(3)], [0 0 0]);
        end

        function testHeavyTailedRunIsNotEvaluable(testCase)
            % A shipped-scale parameter set at 4,000 blocks. Whatever the
            % statistic is, the outcome must be "not evaluable" for all three
            % targets: with 4,000 blocks a block skewness above 1.3 already
            % exceeds the limit on the skewness of the grand mean, and these
            % estimators (squares and products) have a skewness near 3 even
            % for normal scores. The pilot sizing must then say that the set
            % is not evaluable within a budget of one million blocks, while
            % the well-behaved scenario A fits a budget of five million.
            crit = localCritical();
            s = localScenario('heavy');
            out = PsyRATGamma1516Oracle.evaluate(s.params, struct('ntrials', s.ntrials, 'nocc', s.nocc), s.z);
            est = localMonteCarlo('heavy:combined');
            result = PsyRATGamma1516Definitions.compare(localTriplet(out.combined), est, crit);
            testCase.verifyEqual(result.outcome, repmat({'not evaluable'}, 1, 3), ...
                sprintf('skewness of the grand mean %s, influence %s', ...
                mat2str(est.diagnostics.grandMeanSkewness, 3), mat2str(est.diagnostics.largestBlockInfluence, 3)));
            testCase.verifyEqual(est.evaluable, [false false false]);
            plan = PsyRATGamma1516Definitions.sizeFromPilot(est, 0.0015, 1e6, localTriplet(out.combined));
            testCase.verifyFalse(plan.withinBudgetAll);
            testCase.verifyGreaterThan(plan.blocksNeededAll, 1e6);
            testCase.verifySubstring(plan.message, 'Not evaluable at this budget');

            a = localScenario('A');
            outA = PsyRATGamma1516Oracle.evaluate(a.params, struct('ntrials', a.ntrials, 'nocc', a.nocc), a.z);
            pilot = localMonteCarlo('A:combined');
            planA = PsyRATGamma1516Definitions.sizeFromPilot(pilot, 0.0015, 5e6, localTriplet(outA.combined));
            testCase.verifyTrue(planA.withinBudgetAll, planA.message);
            testCase.verifyGreaterThan(planA.blocksNeededAll, 5e5);
            % The standard error drives the size here, not the tail limits.
            testCase.verifyEqual(planA.blocksNeeded, planA.blocksForStandardError);
            % The reported diagnostics are consistent with the estimates.
            testCase.verifyEqual(pilot.diagnostics.blockMean, pilot.mean, 'RelTol', 1e-9);
            ratio = pilot.se ./ (pilot.diagnostics.blockSD / sqrt(pilot.totalBlocks));
            testCase.verifyGreaterThan(ratio, 0.6);
            testCase.verifyLessThan(ratio, 1.6);
        end

        % ---- deliberately wrong oracles ---------------------------------

        function testWrongOracleAllocationSwapIsRejected(testCase)
            % DEFECT: the allocations of the consistency and the stability
            % coefficient are exchanged (person-by-occasion counted as
            % universe score where occasions are random, and so on).
            crit = localCritical();
            s = localScenario('A');
            out = PsyRATGamma1516Oracle.evaluate(s.params, struct('ntrials', s.ntrials, 'nocc', s.nocc), s.z);
            wrong = out;
            wrong.consistency = out.stability;
            wrong.stability = out.consistency;
            for j = 1:2
                kind = testCase.KindNames{j};
                est = localMonteCarlo(['A:' kind]);
                t = localStatistic(localTriplet(wrong.(kind)), est);
                testCase.verifyGreaterThan(abs(t(1)), crit, ...
                    sprintf('The swapped universe-score variance (%s) was not rejected: statistic %.2f.', localKindName(j), t(1)));
                testCase.verifyGreaterThan(abs(t(2)), crit, ...
                    sprintf('The swapped relative error variance (%s) was not rejected: statistic %.2f.', localKindName(j), t(2)));
            end
        end

        function testWrongOracleMeanTrialCountIsRejected(testCase)
            % DEFECT: the MEAN of a participant's trial counts over three
            % occasions with unequal counts in place of the MEDIAN.
            crit = localCritical();
            s = localScenario('participant');
            comp = PsyRATGamma1516Oracle.components(s.params, s.person.z);
            Q = exp(2 * (comp.logSigma + s.person.scaleEffect));
            meanCounts = [mean(s.person.cellCounts(1, :)), mean(s.person.cellCounts(2, :))];
            testCase.assertNotEqual(meanCounts, s.ntrials, 'The scenario does not separate mean and median.');
            wrong = PsyRATGamma1516Oracle.coefficients(comp, Q, meanCounts, s.nocc);
            est = localMonteCarlo('participant:combined');
            t = localStatistic(localTriplet(wrong.combined), est);
            testCase.verifyGreaterThan(abs(t(2)), crit, ...
                sprintf('CES relative error variance at the mean count was not rejected: statistic %.2f.', t(2)));
            testCase.verifyGreaterThan(abs(t(3)), crit, ...
                sprintf('CES absolute error variance at the mean count was not rejected: statistic %.2f.', t(3)));
        end

        function testWrongOracleDroppedCrossEventCovarianceIsRejected(testCase)
            % DEFECT: one cross-event covariance term is left out of the
            % projection, as if the two events had independent facets.
            %   (a) the trial covariance C_T: absolute error, consistency
            %   (b) the person-by-trial covariance C_PT: relative error,
            %       consistency
            % LIMIT: leaving out the three-way covariance C_POT alone changes
            % the relative error of scenario A by 0.03 percent, far below
            % what this Monte Carlo check resolves. That term is covered by
            % the extended-precision references of block 1, which obtain the
            % error variances by enumeration of cell pairs.
            crit = localCritical();
            s = localScenario('A');
            comp = PsyRATGamma1516Oracle.components(s.params, s.z);
            Q = comp.observationVariancePopulation;
            est = localMonteCarlo('A:consistency');
            % The builder without a defect is the oracle.
            right = PsyRATGamma1516Defects.projection(comp, Q, s.ntrials, s.nocc, 'none');
            oracle = PsyRATGamma1516Oracle.coefficients(comp, Q, s.ntrials, s.nocc);
            testCase.verifyEqual(right.consistency, localTriplet(oracle.consistency), 'RelTol', 1e-12);

            wrong = PsyRATGamma1516Defects.projection(comp, Q, s.ntrials, s.nocc, 'covarianceDroppedT');
            t = localStatistic(wrong.consistency, est);
            testCase.verifyGreaterThan(abs(t(3)), crit, ...
                sprintf('Dropping the trial covariance was not rejected for the CE absolute error: statistic %.2f.', t(3)));

            wrong = PsyRATGamma1516Defects.projection(comp, Q, s.ntrials, s.nocc, 'covarianceDroppedPT');
            t = localStatistic(wrong.consistency, est);
            testCase.verifyGreaterThan(abs(t(2)), crit, ...
                sprintf('Dropping the person-by-trial covariance was not rejected for the CE relative error: statistic %.2f.', t(2)));
        end

        function testWrongOracleOccasionDivisorTwiceIsRejected(testCase)
            % DEFECT: the person-by-occasion component divided by the number
            % of occasions twice. It lowers the universe-score variance of
            % CE (consistency) by 10 percent in scenario A and the relative
            % error of CS (stability) by 29 percent.
            crit = localCritical();
            s = localScenario('A');
            comp = PsyRATGamma1516Oracle.components(s.params, s.z);
            wrong = PsyRATGamma1516Defects.projection(comp, comp.observationVariancePopulation, s.ntrials, s.nocc, ...
                'occasionDividedTwice');
            t = localStatistic(wrong.consistency, localMonteCarlo('A:consistency'));
            testCase.verifyGreaterThan(abs(t(1)), crit, ...
                sprintf('CE universe-score variance with the divisor applied twice was not rejected: statistic %.2f.', t(1)));
            t = localStatistic(wrong.stability, localMonteCarlo('A:stability'));
            testCase.verifyGreaterThan(abs(t(2)), crit, ...
                sprintf('CS relative error variance with the divisor applied twice was not rejected: statistic %.2f.', t(2)));
        end

        function testRealisticDefectsAreCaughtByTheEnumerationReferences(testCase)
            % WHAT THIS TEST SHOWS. The power of the stored references
            % against the named defects of PsyRATGamma1516Defects, and
            % nothing else. The defects an implementation or a reading could
            % plausibly contain move a variance by 0.03 to 2 percent in
            % scenario A, and the Monte Carlo check at unit-test size
            % detects them with probability 0.4 to 0.98, or not at all (see
            % the table in the class header). Here: (1) the projection
            % written out in the defects helper, without a defect,
            % reproduces the stored universe-score, relative, and absolute
            % error variances of the group at the population-marginal
            % target; (2) with each defect, at least one of those nine
            % variances of a case differs from its reference by more than
            % 100 times the tolerance, in at least the stated number of the
            % 27 well-conditioned cases (in the other cases the counts are
            % equal, there is one occasion, or a covariance is zero, and the
            % defect changes nothing).
            %
            % WHAT IT DOES NOT SHOW. It does not exercise the oracle's own
            % allocation or projection: the values compared come from the
            % defects helper, not from PsyRATGamma1516Oracle.coefficients.
            % That the ORACLE is free of these and other defects rests on
            % the strict comparison of the oracle with the stored references
            % in block 1 (testOracleGroupCoefficientsMatchExtendedPrecision,
            % testOracleParticipantMatchesExtendedPrecision,
            % testOracleMatchesStoredSummaryReferences). Covered only by
            % that strict comparison, and by no planted defect here:
            %   - the sign of the covariance terms when a cross-event
            %     correlation is negative (no defect flips a sign);
            %   - the participant path (the participant's own observation
            %     variance and the median trial counts);
            %   - the single-observation ICCs and the two SEMs (only the
            %     three variances are compared here);
            %   - the typical-person target.
            % The eight participant references with a fractional median
            % trial count have NO independent check at all: they compare
            % the oracle with decimal arithmetic of the same section 5
            % formula, and neither enumeration nor simulation can represent
            % a fractional count.
            defects = {'harmonicMultiplier', 'remainderOmitted', 'covarianceDroppedT', 'covarianceDroppedPT', ...
                'covarianceDroppedOT', 'covarianceDroppedPOT', 'occasionDividedTwice'};
            atLeast = [15, 25, 24, 24, 23, 23, 16];
            caught = zeros(1, numel(defects));
            smallest = inf(1, numel(defects));
            doc = localReference();
            for k = 1:localCaseCount(doc)
                c = localCase(doc, k);
                if c.ill_conditioned
                    continue    % the written-out projection is the plain form
                end
                p = localParams(c.params);
                comp = PsyRATGamma1516Oracle.components(p, reshape(c.z, 1, []));
                Q = comp.observationVariancePopulation;
                counts = reshape(c.design.ntrials, 1, []);
                block = c.reference.population_marginal;
                ref = zeros(1, 9);
                for j = 1:3
                    r = block.(testCase.KindKeys{j});
                    ref(3 * j - 2:3 * j) = [localNum(r.universe), localNum(r.relative_error), localNum(r.absolute_error)];
                end
                tol = 1e-12 * max(1, str2double(c.reference.contrast_condition_number));
                right = PsyRATGamma1516Defects.projection(comp, Q, counts, c.design.nocc, 'none');
                localClose(testCase, [right.consistency, right.stability, right.combined], ref, tol, 0, ...
                    ['case ' c.name ': the written-out projection without a defect']);
                for d = 1:numel(defects)
                    wrong = PsyRATGamma1516Defects.projection(comp, Q, counts, c.design.nocc, defects{d});
                    values = [wrong.consistency, wrong.stability, wrong.combined];
                    shift = max(abs(values - ref) ./ max(abs(ref), realmin));
                    if shift > 100 * tol
                        caught(d) = caught(d) + 1;
                        smallest(d) = min(smallest(d), shift);
                    end
                end
            end
            for d = 1:numel(defects)
                testCase.verifyGreaterThanOrEqual(caught(d), atLeast(d), sprintf( ...
                    'Defect %s disagrees with the references in %d cases; at least %d expected.', ...
                    defects{d}, caught(d), atLeast(d)));
            end
            testCase.log(matlab.unittest.Verbosity.Terse, sprintf( ...
                'Defects against the enumeration references: cases caught [%s]; smallest relative shift among them [%s].', ...
                num2str(caught), num2str(smallest, '%.2e ')));
        end

        function testWrongOracleOmittedScaleSDIsRejected(testCase)
            % DEFECT: the SD of the scale submodel is omitted from the
            % population observation variance, exp(2*ell) in place of
            % exp(2*ell + 2*s_W^2).
            crit = localCritical();
            s = localScenario('A');
            comp = PsyRATGamma1516Oracle.components(s.params, s.z);
            wrongQ = exp(2 * comp.logSigma);
            mc = localMonteCarlo('A:components');
            t = (wrongQ - mc.observationVariance.mean) ./ mc.observationVariance.se;
            testCase.verifyGreaterThan(abs(t), crit, 'The observation variance without the scale SD was not rejected.');
            wrong = PsyRATGamma1516Oracle.coefficients(comp, wrongQ, s.ntrials, s.nocc);
            est = localMonteCarlo('A:consistency');
            t = localStatistic(localTriplet(wrong.consistency), est);
            testCase.verifyGreaterThan(abs(t(2)), crit, ...
                sprintf('CE relative error variance without the scale SD was not rejected: statistic %.2f.', t(2)));
        end

        function testWrongOracleOnePercentErrorVarianceIsRejected(testCase)
            % DEFECT: an absolute error variance that is 1 percent too large.
            % The run is sized so that the standard error of the absolute
            % error variance is about 0.09 percent of the target (1.6 million
            % blocks; one block has a standard deviation of about 1.15 times
            % the target in the numpy prototype). The planted error is then
            % about 11 standard errors, and the probability of rejection at
            % 5.20 is above 0.9999 (the noncentral t probability is asserted
            % below from the realized standard error). At R4's own bound of
            % 0.15 percent the probability is 0.92; see
            % testCriticalValueAndDetectionProbabilityOfR4.
            crit = localCritical();
            s = localScenario('onepercent');
            out = PsyRATGamma1516Oracle.evaluate(s.params, struct('ntrials', s.ntrials, 'nocc', s.nocc), s.z);
            est = localMonteCarlo('onepercent:combined');
            % The correct oracle passes on this run.
            localCompare(testCase, localTriplet(out.combined), est, crit, 'high-precision run, combined (CES)');
            relativeSE = est.se(3) / out.combined.absoluteError;
            testCase.verifyLessThan(relativeSE, 0.0015, ...
                'The run does not reach the standard error bound of R4 (0.15 percent of the target).');
            rejection = PsyRATGamma1516Definitions.detectionProbability(0.01, relativeSE, testCase.Replicates, crit);
            testCase.verifyGreaterThan(rejection, 0.99, 'The run is too small to make rejection near certain.');
            wrong = 1.01 * out.combined.absoluteError;
            t = (wrong - est.mean(3)) / est.se(3);
            testCase.verifyGreaterThan(abs(t), crit, ...
                sprintf('A CES absolute error variance 1 percent too large was not rejected: statistic %.2f.', t));
        end

    end

    % =====================================================================
    % 6. Independence
    % =====================================================================
    methods (Test)

        function testOracleAndDefinitionsContainNoToolboxCall(testCase)
            % Text scan of the two helper files with comments and string
            % literals removed. Forbidden in code:
            %   - any identifier that is the name of a program file under
            %     subroutines/ or of an entry point in the repository root
            %     (names are listed from the folders; no file is opened);
            %   - any identifier that begins with psyrat_ in any letter case;
            %   - any PsyRAT class other than the file's own;
            %   - indirect calls that a name scan cannot follow: feval,
            %     str2func, func2str, eval, evalin, evalc, builtin, run.
            root = testCase.projectRoot();
            own = {'PsyRATGamma1516Oracle', 'PsyRATGamma1516Definitions'};
            files = {fullfile(root, 'tests', 'helpers', [own{1} '.m']), ...
                fullfile(root, 'tests', 'helpers', [own{2} '.m'])};
            listing = [dir(fullfile(root, 'subroutines', '**', '*.m')); dir(fullfile(root, '*.m'))];
            testCase.assertGreaterThan(numel(listing), 100, ...
                'The list of toolbox program files is implausibly short; the scan would pass vacuously.');
            toolboxNames = cell(numel(listing), 1);
            for k = 1:numel(listing)
                [~, toolboxNames{k}] = fileparts(listing(k).name);
            end
            indirect = {'feval', 'str2func', 'func2str', 'eval', 'evalin', 'evalc', 'builtin', 'run'};
            for k = 1:numel(files)
                raw = fileread(files{k});
                lines = regexp(raw, '\r\n|\n|\r', 'split');
                code = cell(size(lines));
                unbalanced = [];
                doubleQuoted = [];
                for i = 1:numel(lines)
                    cut = find(lines{i} == '%', 1);
                    if isempty(cut)
                        code{i} = lines{i};
                    else
                        code{i} = lines{i}(1:cut - 1);
                    end
                    % The convention that makes this cut safe: no string
                    % literal contains a percent sign, and neither file uses
                    % the transpose operator or double-quoted strings. A
                    % percent sign inside a char literal would leave an odd
                    % number of quotes before the cut.
                    if mod(nnz(code{i} == ''''), 2) ~= 0
                        unbalanced(end + 1) = i; %#ok<AGROW>
                    end
                    if any(code{i} == '"')
                        doubleQuoted(end + 1) = i; %#ok<AGROW>
                    end
                end
                testCase.verifyEmpty(unbalanced, ...
                    sprintf('%s: unbalanced quotes before a percent sign on the listed lines.', files{k}));
                testCase.verifyEmpty(doubleQuoted, ...
                    sprintf('%s: double-quoted strings on the listed lines.', files{k}));
                joined = strjoin(code, newline);
                hits = regexpi(joined, 'psyrat_\w*', 'match');
                testCase.verifyEmpty(hits, sprintf('%s calls a toolbox function.', files{k}));
                % Identifiers of the program text proper: string literals
                % (error identifiers and messages) are removed first.
                program = regexprep(joined, '''[^'']*''', ' ');
                identifiers = unique(regexp(program, '[A-Za-z_]\w*', 'match'));
                testCase.verifyEmpty(intersect(identifiers, toolboxNames), ...
                    sprintf('%s uses the name of a toolbox program file.', files{k}));
                testCase.verifyEmpty(intersect(identifiers, indirect), ...
                    sprintf('%s uses an indirect call that the scan cannot follow.', files{k}));
                classes = identifiers(~cellfun(@isempty, regexp(identifiers, '^PsyRAT', 'once')));
                testCase.verifyEmpty(setdiff(classes, own(k)), ...
                    sprintf('%s refers to another PsyRAT class.', files{k}));
            end
            % Positive controls: the scan would see the patterns if they were
            % in code. The production file names are present in the oracle's
            % comments, and a planted line is caught by the same expressions.
            testCase.verifyNotEmpty(regexpi(fileread(files{1}), 'psyrat_\w*', 'match', 'once'), ...
                'The comment block naming the production files is missing.');
            planted = 'x = psyrat_dynrel_summary(y) + PsyRATNativeFit.z + feval(f);';
            plantedIdentifiers = unique(regexp(planted, '[A-Za-z_]\w*', 'match'));
            testCase.verifyNotEmpty(intersect(plantedIdentifiers, toolboxNames), ...
                'The list of toolbox names does not contain a known production function.');
            testCase.verifyNotEmpty(intersect(plantedIdentifiers, indirect));
            % The comment block that lists the files consulted and not consulted.
            oracleText = fileread(files{1});
            testCase.verifySubstring(oracleText, 'Files that WERE consulted');
            testCase.verifySubstring(oracleText, 'Files that were NOT opened');
        end

        function testRequiredFilesAreOnlyTheFilesThemselves(testCase)
            % Static dependency analysis: it reads the files and runs
            % nothing. Each file may require only itself and base MATLAB.
            % On a development checkout (the repository root holds a .git
            % entry) a failure of the analysis itself is a test failure, so
            % that the check cannot be skipped silently where it matters;
            % elsewhere it is an unmet assumption.
            root = testCase.projectRoot();
            names = {'PsyRATGamma1516Oracle.m', 'PsyRATGamma1516Definitions.m'};
            developmentCheckout = exist(fullfile(root, '.git'), 'file') ~= 0;
            for k = 1:numel(names)
                file = fullfile(root, 'tests', 'helpers', names{k});
                required = {};
                products = struct('Name', {});
                problem = '';
                try
                    [required, products] = matlab.codetools.requiredFilesAndProducts(file);
                catch failure
                    problem = failure.message;
                    if isempty(problem)
                        problem = 'no message';
                    end
                end
                if ~isempty(problem)
                    if developmentCheckout
                        testCase.verifyFail(['The dependency analysis failed on a development checkout: ' problem]);
                    else
                        testCase.assumeFail(['requiredFilesAndProducts is not usable here: ' problem]);
                    end
                    continue
                end
                [~, base] = cellfun(@fileparts, required, 'UniformOutput', false);
                testCase.verifyEqual(sort(base(:)), {names{k}(1:end - 2)}, ...
                    sprintf('%s requires other program files.', names{k}));
                testCase.verifyEqual(unique({products.Name}), {'MATLAB'}, ...
                    sprintf('%s requires a product other than base MATLAB.', names{k}));
            end
        end

    end

    % =====================================================================
    % 7. A2 COMPARISON (not oracle validation)
    %
    % The production calculators are called through their public interface
    % for the parameter sets of the reference file and compared per
    % quantity. Tolerance of R4 check A2: relative 1e-8, or absolute 1e-12
    % where the expected value is below 1e-4 in magnitude. A difference here
    % is a finding to bring to the maintainer with the table this block
    % logs. It is not a reason to edit either side.
    %
    % WHAT PRODUCTION IS COMPARED WITH
    %   Well-conditioned cases: the double-precision oracle.
    %   Ill-conditioned cases (stored contrast condition number above 1e4):
    %   the STORED 30-digit values, rounded to double, at a relative
    %   tolerance of 1e-9. They are seven cases: events correlated 1 - 1e-6,
    %   1 - 1e-9, and 1 - 1e-12, and four more at 1 - 1e-9 with a log-scale
    %   SD above 1, with unequal trial counts, with one block correlated 0.3
    %   among the others, and with one SD exactly zero. The oracle is not
    %   the reference in that regime, although its paired route agrees with
    %   the stored values to rounding in block 1.
    %   With unequal trial counts and nearly coincident events the CE and
    %   CES coefficients are of the order of 1e-6 (the trial levels that
    %   only the longer event has carry that event's own trial-indexed
    %   variance, which is about 1/eps times the contrasts). Those values
    %   fall under the absolute tolerance of 1e-12.
    %
    % DRAWS
    %   Most comparisons pass identical rows as "draws", which makes the
    %   point estimate equal to the value and cannot see how production
    %   reduces draws. testA2DistinctDraws passes 64 different parameter
    %   draws, evaluates the oracle at each, and compares production's point
    %   estimate with the MEAN over draws and its interval limits with the
    %   equal-tailed QUANTILES at the stated width.
    %   ASSUMPTION on the quantile definition: MATLAB's quantile function
    %   with its default method (the sorted draws are the quantiles at
    %   (k - 0.5)/n, with linear interpolation between them and the extreme
    %   draws beyond). Source: the existing recovery helper compares
    %   production's limits with quantile(draws, [.025 .975]) to 1e-9, and
    %   the validation record says the reported limits follow MATLAB's
    %   convention and not the type-7 interpolation of the recovery
    %   diagnostics. The definition is written out in localQuantile so that
    %   this file does not depend on where quantile is supplied from.
    %
    % TRIAL-COUNT RULES
    %   testA2DefaultGroupCountRule stores per-event counts that end in one
    %   half (2.5 and 11.5; 6.5 and 1.5) in a result structure and requires
    %   the summary's default projection to round them away from zero (3
    %   and 12; 7 and 2). testA2StoredCountsBelowOneAreRejected requires the
    %   summary to refuse a stored count below 1 with
    %   dynrel:badPerEventCounts and to accept 1, 1.49, and 1.5 (counts 1,
    %   1, and 2). The per-participant median rule is a local function of
    %   the estimation code. testA2ParticipantMedianRuleOfTheEstimationCode
    %   extracts its text and calls it (a comparison of behavior; the text
    %   is not inspected). No calculator interface reaches it: the
    %   participant table of a result structure already holds the medians,
    %   and the other tests of this block supply the oracle's.
    %
    % SIGNATURES
    %   Not read from the production files. They are the ones used by
    %   tests/helpers/PsyRATGammaDynamicTwoFacetRecovery.m
    %   (localCompareProductionComponents, localCheckSurface,
    %   localSubjectAudit, localVarianceTableAudit) and by the fixture of
    %   tests/TestGammaDynamicTwoFacetSummary.m. Assumptions that those
    %   calls do not settle are marked ASSUMPTION below.
    %
    % NOT COVERED
    %   The summary and its variance table with TWO moderators. The layout
    %   of a two-moderator result structure (the second column of
    %   standardized values, the dimension names, the two grid axes) is not
    %   shown by any file that could be consulted, so no fixture can be
    %   built without guessing. The calculators themselves are compared with
    %   two moderators (ten of the reference cases); what is not compared is
    %   the summary's own grid construction and table for that layout.
    % =====================================================================
    methods (Test, TestTags = {'A2Comparison'})

        function testA2ComponentCalculators(testCase)
            % Event variances, residual and observation variances, the
            % highest-order remainder, and the seven cross-event covariances.
            doc = localReference();
            localA2Run(testCase, @localA2ComponentsCase, ...
                'A2 comparison, component calculators', 1:localCaseCount(doc));
        end

        function testA2GroupSurfaceCalculator(testCase)
            % G, D, the two ICCs, and the residual-contrast SD of CE, CS,
            % and CES under both surface targets, at each case's profile.
            doc = localReference();
            localA2Run(testCase, @localA2GroupCase, ...
                'A2 comparison, group surface calculator', 1:localCaseCount(doc));
        end

        function testA2ParticipantCalculator(testCase)
            % G, D, both SEMs, and both ICCs of CE, CS, and CES for three
            % participants per case (the stored participant only where the
            % case is ill-conditioned).
            doc = localReference();
            localA2Run(testCase, @localA2ParticipantCase, ...
                'A2 comparison, participant calculator', 1:localCaseCount(doc));
        end

        function testA2SummaryAndVarianceTable(testCase)
            % The summary function end to end, for every one-moderator
            % reference case: surfaces on its own grid, the displayed
            % variance table at z = 0, and the participant table.
            doc = localReference();
            indices = [];
            for k = 1:localCaseCount(doc)
                c = localCase(doc, k);
                if c.ndim == 1
                    indices(end + 1) = k; %#ok<AGROW>
                end
            end
            testCase.assertGreaterThanOrEqual(numel(indices), 16, 'One-moderator cases are missing.');
            localA2Run(testCase, @localA2SummaryCase, ...
                'A2 comparison, summary and variance table', indices);
        end

        function testA2DefaultGroupCountRule(testCase)
            % The last step of the group count rule, through the summary,
            % with no 'obs' argument: stored per-event counts that a data
            % set can produce (a median of whole counts is a whole number or
            % ends in one half, and is at least 1). Rule (R4 section 4,
            % check A2): rounded to the nearest whole number with halves
            % away from zero.
            %   stored 2.5 and 11.5  ->  3 and 12
            %   stored 6.5 and 1.5   ->  7 and 2
            %   stored 3 and 50      ->  3 and 50
            % Run u12o-det-b (2026-11-19) confirmed the first row: the
            % summary reported 3 and 12 and its coefficients equaled the
            % oracle's at those counts. A stored count below 1 is outside
            % the domain of the rule; see testA2StoredCountsBelowOneAreRejected.
            stored = [2.5, 11.5; 6.5, 1.5; 3, 50];
            [rows, failures] = localA2StoredCounts(stored, true);
            testCase.verifyEmpty(failures, sprintf('A2 default group count rule: could not be compared.\n%s', ...
                strjoin(failures, newline)));
            localA2Report(testCase, rows, 'A2 comparison, default group count rule');
        end

        function testA2StoredCountsBelowOneAreRejected(testCase)
            % The domain of the group count rule, through the summary's
            % public interface. A stored per-event count is a median of
            % positive whole counts over occupied cells and is therefore at
            % least 1. For analyses 15 and 16 the summary checks the pair
            % before it rounds and refuses any value below 1 with the error
            % dynrel:badPerEventCounts (observed in run u12o-det-b for 6.5
            % and 0.4; the condition was then confirmed by the coordinator,
            % who read the summary's validation, on 2026-11-19; the error's
            % wording, "finite and positive", is imprecise for a value such
            % as 0.4 and is recorded separately). The specification states
            % the rounding and no floor, so nothing contradicts a refusal.
            % The oracle's defaultGroupCounts refuses the same values.
            %   refused:  6.5 and 0.4;  6.5 and 0.49;  6.5 and 0.99;  0.4 and 6.5
            %   accepted: 6.5 and 1 -> 7 and 1;  6.5 and 1.49 -> 7 and 1;
            %             6.5 and 1.5 -> 7 and 2
            refused = [6.5, 0.4; 6.5, 0.49; 6.5, 0.99; 0.4, 6.5];
            accepted = [6.5, 1; 6.5, 1.49; 6.5, 1.5];
            expected = [7, 1; 7, 1; 7, 2];
            [~, ~, notes, identifiers] = localA2StoredCounts(refused, false);
            testCase.log(matlab.unittest.Verbosity.Terse, sprintf( ...
                'Stored counts below 1, as the summary handles them:\n%s', strjoin(notes, newline)));
            for i = 1:size(refused, 1)
                testCase.verifyEqual(identifiers{i}, 'dynrel:badPerEventCounts', sprintf( ...
                    'Stored counts [%g %g] were not refused with dynrel:badPerEventCounts.%s', ...
                    refused(i, 1), refused(i, 2), notes{i}));
                % The oracle refuses the same pair, with its own error.
                testCase.verifyError(@() PsyRATGamma1516Oracle.defaultGroupCounts(refused(i, :)), ...
                    'PsyRATGamma1516Oracle:storedCountBelowOne');
            end
            for i = 1:size(accepted, 1)
                testCase.verifyEqual(PsyRATGamma1516Oracle.defaultGroupCounts(accepted(i, :)), expected(i, :));
            end
            [rows, failures, notes] = localA2StoredCounts(accepted, true);
            testCase.log(matlab.unittest.Verbosity.Terse, sprintf( ...
                'Stored counts at and above 1, as the summary handles them:\n%s', strjoin(notes, newline)));
            testCase.verifyEmpty(failures, sprintf('Stored counts of at least 1 were not accepted.\n%s', ...
                strjoin(failures, newline)));
            if ~isempty(rows)
                localA2Report(testCase, rows, 'A2 comparison, stored counts at the lower edge of the rule');
            end
        end

        function testA2ParticipantMedianRuleOfTheEstimationCode(testCase)
            % The per-participant trial-count rule as the estimation code
            % applies it, compared in BEHAVIOR with the oracle's rule.
            %
            % The rule is a local function of
            % subroutines/estimation/psyrat_computevarcomp.m:
            %     function [trlspercell,nocc] = local_cellcounts(occidx)
            % (signature and header supplied by the coordinator: "Median
            % trials per occupied occasion + the number of occupied occasions
            % for one subject x event. occidx is the per-row occasion index
            % (1..NOCC) of that subject's rows for one event. Empty (no rows
            % for that event) -> (0,0)."). A local function cannot be called
            % from outside its file, so its text is extracted here: from its
            % function line up to the next function line at the start of a
            % line, by fileread and a text match only. The text is written,
            % unchanged, to local_cellcounts.m in a temporary folder that
            % this test owns, and is then called. Nothing of the text is
            % compared or inspected; the author of this test did not read it.
            % If the function is not found, or is found more than once, the
            % test fails.
            %
            % Inputs: occasion-index vectors (one entry per trial) built from
            % the oracle's own cell-count cases: whole and fractional
            % medians, three occasions with unequal counts, an unattended
            % occasion, rows in scrambled order, and an event with no rows.
            % Expected: the oracle's median over the occasions attended (not
            % rounded) and the number of occasions attended. For the empty
            % event the oracle raises an error (a participant must attend an
            % occasion), and the estimation code's stated result is (0, 0).
            root = testCase.projectRoot();
            source = fileread(fullfile(root, 'subroutines', 'estimation', 'psyrat_computevarcomp.m'));
            pattern = '(?m)^[ \t]*function\s*\[\s*trlspercell\s*,\s*nocc\s*\]\s*=\s*local_cellcounts\s*\(\s*occidx\s*\)';
            first = regexp(source, pattern, 'start');
            testCase.assertNumElements(first, 1, ...
                'The function line of local_cellcounts was not found exactly once in the estimation source.');
            later = regexp(source, '(?m)^function\>', 'start');
            later = later(later > first);
            if isempty(later)
                last = numel(source);
            else
                last = later(1) - 1;
            end
            text = source(first:last);
            temporary = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            folder = temporary.Folder;
            fid = fopen(fullfile(folder, 'local_cellcounts.m'), 'w', 'n', 'UTF-8');
            testCase.assertGreaterThan(fid, 0, 'The temporary file could not be opened.');
            fprintf(fid, '%s', text);
            fclose(fid);
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(folder));
            extracted = str2func('local_cellcounts');

            % One row per case: trial counts over the occasions, 0 = not attended.
            cases = {[4 6 11], [5 9 16], [4 0 11], [9 12], [20], [4 6 11 0], [3 3 8 10], [0 7 0 2 5], [1 1 1]};
            rows = localA2Rows();
            failures = {};
            for k = 1:numel(cases)
                counts = cases{k};
                occidx = zeros(0, 1);
                for o = 1:numel(counts)
                    occidx = [occidx; o * ones(counts(o), 1)]; %#ok<AGROW>
                end
                % Scrambled row order for every second case: the rule cannot
                % depend on the order of a participant's rows.
                if mod(k, 2) == 0
                    occidx = occidx(end:-1:1);
                    occidx = [occidx(2:2:end); occidx(1:2:end)];
                end
                expected = PsyRATGamma1516Oracle.participantTrialCounts([counts; counts]);
                label = sprintf('counts %s: ', mat2str(counts));
                try
                    [trials, occasions] = extracted(occidx);
                catch failure
                    failures{end + 1} = sprintf('%s%s [%s]', label, failure.message, failure.identifier); %#ok<AGROW>
                    continue
                end
                rows = localA2Add(rows, 'participant median rule', [label 'median trials per attended occasion'], ...
                    expected(1), trials);
                rows = localA2Add(rows, 'participant median rule', [label 'occasions attended'], ...
                    nnz(counts > 0), occasions);
            end
            % An event with no rows.
            testCase.verifyError(@() PsyRATGamma1516Oracle.participantTrialCounts([0 0 0; 0 0 0]), ...
                'PsyRATGamma1516Oracle:cellCounts');
            try
                [trials, occasions] = extracted(zeros(0, 1));
                rows = localA2Add(rows, 'participant median rule', 'no rows: trials (stated result 0)', 0, trials);
                rows = localA2Add(rows, 'participant median rule', 'no rows: occasions (stated result 0)', 0, occasions);
            catch failure
                failures{end + 1} = sprintf('no rows: %s [%s]', failure.message, failure.identifier);
            end
            testCase.verifyEmpty(failures, sprintf( ...
                'A2 participant median rule: the extracted function could not be called.\n%s', strjoin(failures, newline)));
            localA2Report(testCase, rows, 'A2 comparison, participant median rule of the estimation code');
        end

        function testA2DistinctDraws(testCase)
            % Sixty-four DIFFERENT parameter draws around two centers. The
            % oracle is evaluated at every draw; production's point estimate
            % must equal the mean over draws and its limits the equal-tailed
            % quantiles (see DRAWS above). A ratio of averaged components in
            % place of the average of per-draw ratios, or a median in place
            % of the mean, differs from these by far more than the
            % tolerance: a guard in the case function requires the spread
            % of G over the draws to exceed 0.005.
            doc = localReference();
            first = [];
            second = [];
            for k = 1:localCaseCount(doc)
                c = localCase(doc, k);
                if strcmp(c.name, 'distinct_blocks_one_moderator')
                    first = k;
                elseif strcmp(c.name, 'distinct_blocks_two_moderators')
                    second = k;
                end
            end
            testCase.assertNotEmpty(first);
            testCase.assertNotEmpty(second);
            localA2Run(testCase, @localA2DistinctDrawsCase, ...
                'A2 comparison, distinct draws (mean and equal-tailed limits)', [first, second]);
        end

    end
end

% =========================================================================
% Local functions: reference file
% =========================================================================

function doc = localReference()
persistent cached
if isempty(cached)
    here = fileparts(mfilename('fullpath'));
    file = fullfile(here, 'fixtures', 'gamma1516_oracle', 'gamma1516_oracle_reference.json');
    cached = jsondecode(fileread(file));
end
doc = cached;
end

function n = localCaseCount(doc)
n = numel(doc.cases);
end

function c = localCase(doc, k)
% jsondecode returns a struct array when every case has the same fields and
% a cell array otherwise; both are accepted.
if iscell(doc.cases)
    c = doc.cases{k};
else
    c = doc.cases(k);
end
end

function c = localCaseByName(doc, name)
for k = 1:localCaseCount(doc)
    c = localCase(doc, k);
    if strcmp(c.name, name)
        return
    end
end
error('TestGamma1516Oracle:case', 'Reference case %s not found.', name);
end

function p = localNamedParams(doc, name)
c = localCaseByName(doc, name);
p = localParams(c.params);
end

function p = localParams(raw)
% Row vectors and plain doubles, with the Stan names.
p = struct();
vectors = {'b', 'b_dim', 'b_sigma', 'b_sigma_dim', 'sd_id', 'sd_occ', 'sd_trl', 'sd_oid', 'sd_tid', 'sd_to'};
for k = 1:numel(vectors)
    p.(vectors{k}) = reshape(double(raw.(vectors{k})), 1, []);
end
p.cor_id = double(raw.cor_id);
scalars = {'cor_o', 'cor_t', 'cor_po', 'cor_pt', 'cor_ot'};
for k = 1:numel(scalars)
    p.(scalars{k}) = double(raw.(scalars{k}));
end
end

function person = localPerson(raw)
person = struct('z', reshape(raw.z, 1, []), ...
    'scaleEffect', reshape(raw.scale_effect, 1, []), ...
    'cellCounts', double(raw.cell_counts));
end

function x = localNum(v)
% Stored 30-digit strings (possibly nested lists of them) as a row of doubles.
if ischar(v) || isstring(v)
    x = str2double(v);
elseif iscell(v)
    x = zeros(1, 0);
    for k = 1:numel(v)
        x = [x, localNum(v{k})]; %#ok<AGROW>
    end
else
    x = reshape(double(v), 1, []);
end
end

function localClose(testCase, actual, expected, relTol, absTol, label)
% A value passes when it is within the relative OR the absolute tolerance.
% The absolute tolerance serves exact zeros of the reference.
testCase.verifyEqual(actual, reshape(expected, size(actual)), ...
    'RelTol', relTol, 'AbsTol', max(absTol, realmin), label);
end

function localCheckBlock(testCase, out, block, tag)
% One target block of the reference against one oracle result. Tolerance:
% 1e-12 times the largest contrast ratio the oracle reports for the route it
% kept, which must not exceed the cap.
ratio = max(out.contrastConditionNumber);
testCase.verifyLessThanOrEqual(ratio, TestGamma1516Oracle.ConditionCap, ...
    [tag 'the oracle reports a contrast it cannot deliver to the tolerance of this test.']);
tol = 1e-12 * ratio;
localClose(testCase, out.observationVariance, localNum(block.observation_variance), 1e-12, 0, [tag 'observation variance']);
localClose(testCase, out.residualVariance, localNum(block.residual_variance), 1e-12, 0, [tag 'residual variance']);
localClose(testCase, out.residualContrastVariance, localNum(block.residual_contrast_variance), tol, 0, ...
    [tag 'residual-contrast variance']);
localClose(testCase, out.residualContrastSD, localNum(block.residual_contrast_sd), tol, 0, [tag 'residual-contrast SD']);
names = TestGamma1516Oracle.KindNames;
keys = TestGamma1516Oracle.KindKeys;
for j = 1:3
    mine = out.(names{j});
    ref = block.(keys{j});
    testCase.verifyEqual(mine.label, keys{j}, [tag 'the paper label of kind ' names{j}]);
    got = [mine.universe, mine.relativeError, mine.absoluteError, mine.G, mine.D, ...
        mine.semRelative, mine.semAbsolute, mine.iccG, mine.iccD];
    want = [localNum(ref.universe), localNum(ref.relative_error), localNum(ref.absolute_error), ...
        localNum(ref.G), localNum(ref.D), localNum(ref.SEM_relative), localNum(ref.SEM_absolute), ...
        localNum(ref.ICC_G), localNum(ref.ICC_D)];
    % Exact zeros of the reference (exactly coincident events) are exact
    % zeros of the oracle as well, so no absolute floor is needed.
    localClose(testCase, got, want, tol, 0, [tag names{j} ' (' keys{j} ')' ...
        ' [universe, relative, absolute, G, D, SEM relative, SEM absolute, ICC G, ICC D]']);
end
end

% =========================================================================
% Local functions: identities and the Gaussian limit
% =========================================================================

function value = localNormalExpectation(center, sd, order)
% E[exp(order * L)] for L ~ N(center, sd^2), by numerical integration of
% the normal density. The lognormal moment formula is not used.
if sd == 0
    value = exp(order * center);
    return
end
f = @(x) exp(order * (center + sd * x) - x .^ 2 / 2) / sqrt(2 * pi);
value = integral(f, -Inf, Inf, 'RelTol', 1e-12, 'AbsTol', 0);
end

function K = localContrastByInclusionExclusion(comp)
% Components of mu_1 - mu_2 from the pair covariance of the difference.
% Blocks in the order P, O, T, PO, PT, OT; membership(s, :) flags the blocks
% whose indices lie in the s-th subset of {P, O, T}, the subsets taken in the
% order P, O, T, PO, PT, OT, POT.
membership = logical([ ...
    1 0 0 0 0 0; ...
    0 1 0 0 0 0; ...
    0 0 1 0 0 0; ...
    1 1 0 1 0 0; ...
    1 0 1 0 1 0; ...
    0 1 1 0 0 1; ...
    1 1 1 1 1 1]);
m = comp.mean;
v = comp.logVariance;
c = comp.logCovariance;
F = zeros(1, 7);
for s = 1:7
    in = membership(s, :);
    F(s) = m(1) ^ 2 * expm1(sum(v(in, 1))) + m(2) ^ 2 * expm1(sum(v(in, 2))) ...
        - 2 * m(1) * m(2) * expm1(sum(c(in)));
end
K = zeros(1, 7);
K(1:3) = F(1:3);
K(4) = F(4) - F(1) - F(2);
K(5) = F(5) - F(1) - F(3);
K(6) = F(6) - F(2) - F(3);
K(7) = F(7) - F(4) - F(5) - F(6) + F(1) + F(2) + F(3);
end

function p = localLimitParams(alpha, ell0, sig, rho, sigW, step)
% Parameters of the small-variance family of the Gaussian-limit test.
cor = eye(4);
cor(1, 2) = rho(1);
cor(2, 1) = rho(1);
p = struct('b', alpha, 'b_dim', [0 0], 'b_sigma', log(step) + ell0, 'b_sigma_dim', [0 0], ...
    'sd_id', [step * sig(1, :), step * sigW], 'cor_id', cor, ...
    'sd_occ', step * sig(2, :), 'sd_trl', step * sig(3, :), 'sd_oid', step * sig(4, :), ...
    'sd_tid', step * sig(5, :), 'sd_to', step * sig(6, :), ...
    'cor_o', rho(2), 'cor_t', rho(3), 'cor_po', rho(4), 'cor_pt', rho(5), 'cor_ot', rho(6));
end

function values = localGaussianLimitCoefficients(alpha, ell0, sig, rho, design)
% G and D of the three kinds for the LINEAR Gaussian model
%   Y_e = a_e*(1 + sum of effects) + noise,  a_e = exp(alpha_e),
% with effect SDs sig (rows P, O, T, PO, PT, OT), cross-event correlations
% rho, and noise variance exp(2*ell0_e). The common factor eps^2 cancels in
% every coefficient and is left out.
%
% For a linear model the variance of the difference of two means is a sum of
% independent block contributions. A block that does not carry the trial
% index contributes the variance of a_1*U_1 - a_2*U_2, divided by n_o when it
% carries the occasion index. A block that carries the trial index
% contributes Var(mean of n_1 terms a_1*U_1) + Var(mean of n_2 terms a_2*U_2)
% - 2*Cov, where the two means share min(n_1, n_2) levels, so the covariance
% of the means is min(n_1, n_2)/(n_1*n_2) times the covariance of one pair.
a = exp(alpha);
n1 = design.ntrials(1);
n2 = design.ntrials(2);
no = design.nocc;
shared = min(n1, n2) / (n1 * n2);
plain = @(k) a(1) ^ 2 * sig(k, 1) ^ 2 + a(2) ^ 2 * sig(k, 2) ^ 2 ...
    - 2 * a(1) * a(2) * rho(k) * sig(k, 1) * sig(k, 2);
trial = @(k) a(1) ^ 2 * sig(k, 1) ^ 2 / n1 + a(2) ^ 2 * sig(k, 2) ^ 2 / n2 ...
    - 2 * shared * a(1) * a(2) * rho(k) * sig(k, 1) * sig(k, 2);
P = plain(1);
O = plain(2) / no;
T = trial(3);
PO = plain(4) / no;
PT = trial(5);
OT = trial(6) / no;
noise = (exp(2 * ell0(1)) / n1 + exp(2 * ell0(2)) / n2) / no;
% consistency: occasions fixed; stability: trials fixed; combined: neither.
universe = [P + PO, P + PT, P];
relative = [PT + noise, PO + noise, PT + PO + noise];
absolute = relative + [T + OT, O + OT, T + O + OT];
values = zeros(1, 6);
for j = 1:3
    values(2 * j - 1) = universe(j) / (universe(j) + relative(j));
    values(2 * j) = universe(j) / (universe(j) + absolute(j));
end
end

% =========================================================================
% Local functions: Monte Carlo scenarios, cache, and statistics
% =========================================================================

function plan = localPlan()
% Every comparison of a correct quantity with a Monte Carlo estimate.
plan = struct('name', {}, 'count', {});
for name = {'A', 'B', 'C'}
    plan(end + 1) = struct('name', [name{1} ' coefficient variances'], 'count', 9); %#ok<AGROW>
    plan(end + 1) = struct('name', [name{1} ' components'], 'count', 30); %#ok<AGROW>
end
plan(end + 1) = struct('name', 'participant', 'count', 3);
plan(end + 1) = struct('name', 'typical person', 'count', 3);
plan(end + 1) = struct('name', 'pure observation noise', 'count', 3);
plan(end + 1) = struct('name', 'high-precision run', 'count', 3);
end

function crit = localCritical()
crit = PsyRATGamma1516Definitions.criticalValue(TestGamma1516Oracle.FamilyLevel, ...
    TestGamma1516Oracle.DeclaredComparisons, TestGamma1516Oracle.Replicates);
end

function s = localScenario(name)
% Parameter values, design, Monte Carlo size, and seed of one scenario.
% blocks = blocks per replicate (40 replicates). Sizes follow the numpy
% prototype: one block estimate has a standard deviation of about 1.1 to 2.2
% times its target for the coefficient variances, so 200,000 to 400,000
% blocks give standard errors of roughly 0.2 to 0.6 percent. The component
% runs use 3.2 million blocks: the estimate of the three-way remainder has
% a block skewness near 12, and at 400,000 blocks the skewness of its grand
% mean sat at the evaluability limit of 0.02 (0.005 to 0.007 at 3.2 million;
% influence of the largest block below 0.1 against a limit of 0.25).
doc = localReference();
s = struct('scaleEffect', 'population', 'person', [], 'componentBlocks', 80000);
switch name
    case 'A'
        s.params = localNamedParams(doc, 'distinct_blocks_one_moderator');
        s.z = 0.7;  s.ntrials = [4 6];  s.nocc = 2;  s.blocks = 10000;  s.seed = 15160100;
    case 'B'
        s.params = localNamedParams(doc, 'distinct_blocks_two_moderators');
        s.z = [0.8, -0.6];  s.ntrials = [5 3];  s.nocc = 3;  s.blocks = 5000;  s.seed = 15160200;
    case 'C'
        s.params = localNamedParams(doc, 'realistic_prior_medians');
        s.z = 0;  s.ntrials = [6 6];  s.nocc = 1;  s.blocks = 5000;  s.seed = 15160300;
    case 'participant'
        s.params = localNamedParams(doc, 'distinct_blocks_one_moderator');
        s.person = struct('z', -1.1, 'scaleEffect', [0.15, -0.25], 'cellCounts', [4 6 11; 5 9 16]);
        s.z = s.person.z;
        s.scaleEffect = s.person.scaleEffect;
        % The definitions file's own statement of the trial-count ruling.
        s.ntrials = PsyRATGamma1516Definitions.participantTrialCounts(s.person.cellCounts);
        s.nocc = 2;  s.blocks = 5000;  s.seed = 15160400;
    case 'typical'
        s.params = localNamedParams(doc, 'distinct_blocks_one_moderator');
        s.z = 0.7;  s.ntrials = [4 6];  s.nocc = 2;  s.blocks = 5000;  s.seed = 15160500;
        s.scaleEffect = [0 0];
    case 'onepercent'
        s.params = localNamedParams(doc, 'realistic_prior_medians');
        s.z = 0;  s.ntrials = [3 2];  s.nocc = 1;  s.blocks = 40000;  s.seed = 15160600;
    case 'heavy'
        % A shipped-scale draw whose block estimates are extremely skewed
        % (block skewness above 40 and block SDs 4 to 15 times the target in
        % the numpy prototype), run at a deliberately small size.
        s.params = localNamedParams(doc, 'shipped_draw_01');
        heavyCase = localCaseByName(doc, 'shipped_draw_01');
        s.z = reshape(heavyCase.z, 1, []);
        s.ntrials = [6 6];  s.nocc = 1;  s.blocks = 100;  s.seed = 15160800;
    case 'noise'
        s.params = struct('b', log([8 6]), 'b_dim', [0 0], 'b_sigma', log([1.8 1.4]), ...
            'b_sigma_dim', [0 0], 'sd_id', [0 0 0.2 0.3], 'cor_id', eye(4), ...
            'sd_occ', [0 0], 'sd_trl', [0 0], 'sd_oid', [0 0], 'sd_tid', [0 0], 'sd_to', [0 0], ...
            'cor_o', 0, 'cor_t', 0, 'cor_po', 0, 'cor_pt', 0, 'cor_ot', 0);
        s.z = 0;  s.ntrials = [3 5];  s.nocc = 2;  s.blocks = 5000;  s.seed = 15160700;
    otherwise
        error('TestGamma1516Oracle:scenario', 'Unknown scenario %s.', name);
end
end

function est = localMonteCarlo(key)
% Monte Carlo estimates of one scenario and target group, computed once per
% MATLAB session and reused by the tests that need them. Every run has its
% own explicit seed, so the estimates do not depend on the order of tests.
persistent cache
if isempty(cache)
    cache = containers.Map('KeyType', 'char', 'ValueType', 'any');
end
if isKey(cache, key)
    est = cache(key);
    return
end
parts = strsplit(key, ':');
s = localScenario(parts{1});
replicates = TestGamma1516Oracle.Replicates;
if strcmp(parts{2}, 'components')
    est = PsyRATGamma1516Definitions.componentVariances(s.params, s.z, ...
        'Seed', s.seed + 9, 'Replicates', replicates, ...
        'BlocksPerReplicate', s.componentBlocks, 'ScaleEffect', s.scaleEffect);
else
    offset = find(strcmp(parts{2}, TestGamma1516Oracle.KindNames));
    est = PsyRATGamma1516Definitions.universeVariances(s.params, s.z, s.ntrials, s.nocc, parts{2}, ...
        'Seed', s.seed + offset, 'Replicates', replicates, ...
        'BlocksPerReplicate', s.blocks, 'ScaleEffect', s.scaleEffect);
end
cache(key) = est;
end

function values = localTriplet(kindResult)
values = [kindResult.universe, kindResult.relativeError, kindResult.absoluteError];
end

function est = localRow(field, row, names)
% One row of a component estimate as a struct with mean, se, names, and the
% matching row of every diagnostic.
est = struct('mean', field.mean(row, :), 'se', field.se(row, :), 'names', {names});
est.diagnostics = struct('totalBlocks', field.diagnostics.totalBlocks);
keys = setdiff(fieldnames(field.diagnostics), {'totalBlocks'});
for k = 1:numel(keys)
    est.diagnostics.(keys{k}) = field.diagnostics.(keys{k})(row, :);
end
end

function t = localStatistic(values, est)
t = (values - est.mean) ./ est.se;
end

function localCompare(testCase, values, est, crit, label)
% A correct quantity must AGREE with its Monte Carlo estimate: the outcome
% "disagree" (more than crit standard errors apart) fails, and so does "not
% evaluable" (a diagnostic of the run exceeds its limit, so that the t
% reference cannot be used). Not evaluable is never counted as a pass.
result = PsyRATGamma1516Definitions.compare(values, est, crit);
for k = 1:numel(values)
    testCase.verifyEqual(result.outcome{k}, 'agree', sprintf( ...
        ['%s, %s: outcome "%s". Oracle %.10g, Monte Carlo %.10g, standard error %.3g, statistic %.2f, ' ...
        'critical value %.4f; block SD %.2f times the value, block skewness %.1f, skewness of the mean %.4f, ' ...
        'influence of the largest block %.3f. %s'], ...
        label, est.names{k}, result.outcome{k}, values(k), est.mean(k), est.se(k), result.statistic(k), crit, ...
        result.blockRelativeSD(k), est.diagnostics.blockSkewness(k), est.diagnostics.grandMeanSkewness(k), ...
        est.diagnostics.largestBlockInfluence(k), result.reason{k}));
end
end

% =========================================================================
% Local functions: A2 comparison
% =========================================================================

function localA2Run(testCase, caseFunction, title, indices)
% Runs one A2 comparison over the listed reference cases. A case whose
% production call raises an error is recorded and the remaining cases still
% run, so that one failing call does not hide the other comparisons.
doc = localReference();
rows = localA2Rows();
failures = {};
for k = indices
    c = localCase(doc, k);
    try
        rows = caseFunction(rows, c);
    catch failure
        where = 'unknown';
        if ~isempty(failure.stack)
            where = failure.stack(1).name;
        end
        failures{end + 1} = sprintf('case %s: %s [identifier %s, raised in %s]', ...
            c.name, failure.message, failure.identifier, where); %#ok<AGROW>
    end
end
testCase.verifyEmpty(failures, sprintf('%s: %d case(s) could not be compared.\n%s', ...
    title, numel(failures), strjoin(failures, newline)));
localA2Report(testCase, rows, title);
end

function item = localItem(list, k)
% Element k of a decoded JSON array, whether it arrived as a struct array
% or as a cell array.
if iscell(list)
    item = list{k};
else
    item = list(k);
end
end

function name = localKindName(j)
% A kind with the paper's label, for example 'consistency (CE)'.
name = [TestGamma1516Oracle.KindNames{j} ' (' TestGamma1516Oracle.KindKeys{j} ')'];
end

function rows = localA2ComponentsCase(rows, c)
p = localParams(c.params);
comp = PsyRATGamma1516Oracle.components(p, reshape(c.z, 1, []));
if c.ill_conditioned
    % Stored 30-digit values (see WHAT PRODUCTION IS COMPARED WITH).
    ref = c.reference;
    eventVariance = transpose(reshape(localNum(ref.event_variance), 7, 2));
    covariance = localNum(ref.covariance);
    observation = localNum(ref.population_marginal.observation_variance);
    residual = localNum(ref.population_marginal.residual_variance);
    source = 'stored: ';
else
    eventVariance = comp.eventVariance;
    covariance = comp.covariance;
    observation = comp.observationVariancePopulation;
    residual = comp.eventVariance(:, 7).' + comp.observationVariancePopulation;
    source = '';
end
sd = [p.sd_id(1:2); p.sd_occ; p.sd_trl; p.sd_oid; p.sd_tid; p.sd_to];
names = {'sigma_p2', 'sigma_o2', 'sigma_t2', 'sigma_po2', 'sigma_pt2', 'sigma_ot2'};
for e = 1:2
    v = psyrat_gamma_varcomps_trt_ls_stable(comp.alpha(e), sd(1, e), sd(2, e), sd(3, e), ...
        sd(4, e), sd(5, e), sd(6, e), comp.logSigma(e), p.sd_id(2 + e));
    for j = 1:6
        rows = localA2Add(rows, c.name, sprintf('%sevent %d %s', source, e, comp.componentNames{j}), ...
            eventVariance(e, j), v.(names{j}));
    end
    rows = localA2Add(rows, c.name, sprintf('%sevent %d residual', source, e), residual(e), v.sigma_res2);
    rows = localA2Add(rows, c.name, sprintf('%sevent %d observation', source, e), observation(e), v.e_cond_var);
    remainder = psyrat_gamma_mean_remainder_trt(comp.alpha(e), sd(1, e), sd(2, e), sd(3, e), ...
        sd(4, e), sd(5, e), sd(6, e));
    rows = localA2Add(rows, c.name, sprintf('%sevent %d remainder', source, e), eventVariance(e, 7), remainder);
end
cc = psyrat_gamma_crosscov_trt_stable( ...
    comp.alpha(1), sd(1, 1), sd(2, 1), sd(3, 1), sd(4, 1), sd(5, 1), sd(6, 1), ...
    comp.alpha(2), sd(1, 2), sd(2, 2), sd(3, 2), sd(4, 2), sd(5, 2), sd(6, 2), ...
    p.cor_id(1, 2), p.cor_o, p.cor_t, p.cor_po, p.cor_pt, p.cor_ot);
covNames = {'cov_p', 'cov_o', 'cov_t', 'cov_po', 'cov_pt', 'cov_ot', 'cov_res'};
for j = 1:7
    rows = localA2Add(rows, c.name, [source 'covariance ' comp.componentNames{j}], covariance(j), cc.(covNames{j}));
end
end

function rows = localA2GroupCase(rows, c)
kinds = TestGamma1516Oracle.KindNames;
keys = TestGamma1516Oracle.KindKeys;
targets = {'population_marginal', 'typical_person'};
nd = 3;     % identical rows: the point estimate is then the value itself
p = localParams(c.params);
z = reshape(c.z, 1, []);
design = struct('ntrials', reshape(c.design.ntrials, 1, []), 'nocc', c.design.nocc);
args = localProductionDraws(p, nd);
extra = {'ndim', numel(z), 'z1', z(1)};
if numel(z) == 2
    extra = [extra, {'z2', z(2)}];
end
for t = 1:2
    oracle = PsyRATGamma1516Oracle.evaluate(p, design, z, 'Target', targets{t});
    for j = 1:3
        % reltype: 1 equivalence (CE), 2 stability (CS), 3 both (CES).
        out = psyrat_rel_diffdynrel_trt_nonconcurrent_gamma_ls(args{:}, extra{:}, ...
            'obs', design.ntrials, 'nocc', design.nocc, 'reltype', j, 'CI', .95, ...
            'surface_target', targets{t});
        if c.ill_conditioned
            block = c.reference.(targets{t});
            kind = block.(keys{j});
            want = [localNum(kind.G), localNum(kind.D), localNum(kind.ICC_G), localNum(kind.ICC_D), ...
                localNum(block.residual_contrast_sd)];
            source = 'stored: ';
        else
            mine = oracle.(kinds{j});
            want = [mine.G, mine.D, mine.iccG, mine.iccD, oracle.residualContrastSD];
            source = '';
        end
        label = sprintf('%s%s %s ', source, targets{t}, localKindName(j));
        rows = localA2Add(rows, c.name, [label 'G'], want(1), out.G.pt);
        rows = localA2Add(rows, c.name, [label 'D'], want(2), out.D.pt);
        rows = localA2Add(rows, c.name, [label 'ICC G'], want(3), out.ICCg.pt);
        rows = localA2Add(rows, c.name, [label 'ICC D'], want(4), out.ICCd.pt);
        rows = localA2Add(rows, c.name, [label 'residual-contrast SD'], want(5), out.sige_pt);
    end
end
end

function rows = localA2ParticipantCase(rows, c)
kinds = TestGamma1516Oracle.KindNames;
keys = TestGamma1516Oracle.KindKeys;
nd = 3;
p = localParams(c.params);
ndim = c.ndim;
nocc = c.participant.nocc_projection;
persons = localA2Persons(c);
args = localProductionDraws(p, nd);
[people, er1, er2] = localA2People(p, persons, nd, ndim);
for j = 1:3
    [gen, dep] = psyrat_ssrel_diffdynrel_trt_gamma_ls(args{:}, 'ndim', ndim, ...
        'idtable', people, 'er_ss1', er1, 'er_ss2', er2, ...
        'nocc', nocc, 'reltype', j, 'CI', .95);
    for q = 1:numel(persons)
        if c.ill_conditioned
            if q > 1
                % Only the case's own participant has stored values; the
                % two derived participants are passed to production (so
                % that the table has the usual shape) and not compared.
                continue
            end
            kind = c.reference.participant.(keys{j});
            want = [localNum(kind.G), localNum(kind.D), localNum(kind.SEM_relative), ...
                localNum(kind.SEM_absolute), localNum(kind.ICC_G), localNum(kind.ICC_D)];
            source = 'stored: ';
        else
            oracle = PsyRATGamma1516Oracle.participant(p, persons{q}, nocc);
            mine = oracle.(kinds{j});
            want = [mine.G, mine.D, mine.semRelative, mine.semAbsolute, mine.iccG, mine.iccD];
            source = '';
        end
        label = sprintf('%sparticipant %d %s ', source, q, localKindName(j));
        rows = localA2Add(rows, c.name, [label 'G'], want(1), gen.rel_pt(q));
        rows = localA2Add(rows, c.name, [label 'D'], want(2), dep.rel_pt(q));
        rows = localA2Add(rows, c.name, [label 'relative SEM'], want(3), gen.sem_pt(q));
        rows = localA2Add(rows, c.name, [label 'absolute SEM'], want(4), dep.sem_pt(q));
        rows = localA2Add(rows, c.name, [label 'ICC G'], want(5), gen.icc_pt(q));
        rows = localA2Add(rows, c.name, [label 'ICC D'], want(6), dep.icc_pt(q));
    end
end
end

function rows = localA2SummaryCase(rows, c)
kinds = TestGamma1516Oracle.KindNames;
keys = TestGamma1516Oracle.KindKeys;
targets = {'population_marginal', 'typical_person'};
p = localParams(c.params);
design = struct('ntrials', reshape(c.design.ntrials, 1, []), 'nocc', c.design.nocc);
persons = localA2SummaryPersons(c);
r = localA2SummaryFixture(p, design, c, persons);
stored = c.ill_conditioned;
source = '';
if stored
    source = 'stored: ';
end
for t = 1:2
    for j = 1:3
        s = psyrat_dynrel_summary(r, 'ngrid', 3, 'nocc', design.nocc, 'reltype', j, ...
            'surface_target', targets{t}, 'obs', design.ntrials);
        st = s.strata(1);
        kind = kinds{j};
        label = sprintf('%s%s %s ', source, targets{t}, localKindName(j));
        for a = 1:numel(st.z1)
            if stored
                block = localA2StoredGrid(c, st.z1(a));
                target = block.(targets{t});
                k = target.(keys{j});
                want = [localNum(k.G), localNum(k.D), localNum(k.ICC_G), localNum(k.ICC_D), ...
                    localNum(target.residual_contrast_sd)];
            else
                oracle = PsyRATGamma1516Oracle.evaluate(p, design, st.z1(a), 'Target', targets{t});
                want = [oracle.(kind).G, oracle.(kind).D, oracle.(kind).iccG, oracle.(kind).iccD, ...
                    oracle.residualContrastSD];
            end
            at = sprintf('at z = %g ', st.z1(a));
            rows = localA2Add(rows, c.name, [label at 'G'], want(1), st.G.pt(a));
            rows = localA2Add(rows, c.name, [label at 'D'], want(2), st.D.pt(a));
            rows = localA2Add(rows, c.name, [label at 'ICC G'], want(3), st.ICCg.pt(a));
            rows = localA2Add(rows, c.name, [label at 'ICC D'], want(4), st.ICCd.pt(a));
            rows = localA2Add(rows, c.name, [label at 'residual-contrast SD'], want(5), st.sige_pt(a));
        end
        % Variance table at the reference profile z = 0.
        if stored
            block = localA2StoredGrid(c, 0);
            target = block.(targets{t});
            zero = struct( ...
                'eventVariance', transpose(reshape(localNum(block.event_variance), 7, 2)), ...
                'covariance', localNum(block.covariance), ...
                'contrastVariance', localNum(block.contrast_variance), ...
                'observationVariance', localNum(target.observation_variance), ...
                'residualVariance', localNum(target.residual_variance), ...
                'residualContrastVariance', localNum(target.residual_contrast_variance));
        else
            zero = PsyRATGamma1516Oracle.evaluate(p, design, 0, 'Target', targets{t});
        end
        rows = localA2VarianceTable(rows, c.name, label, st.varcomp, zero);
        % Participant table. The participant quantities do not depend on
        % the surface target.
        table16 = st.ssrel_table;
        for q = 1:numel(persons)
            if stored
                item = localItem(c.summary.reference.participants, q);
                k = item.(keys{j});
                want = [localNum(k.G), localNum(k.D), localNum(k.ICC_G), localNum(k.ICC_D), ...
                    localNum(k.SEM_relative), localNum(k.SEM_absolute)];
            else
                own = PsyRATGamma1516Oracle.participant(p, persons{q}, design.nocc);
                want = [own.(kind).G, own.(kind).D, own.(kind).iccG, own.(kind).iccD, ...
                    own.(kind).semRelative, own.(kind).semAbsolute];
            end
            row = find(table16.id2 == q, 1);
            tagq = sprintf('%sparticipant %d ', label, q);
            rows = localA2Add(rows, c.name, [tagq 'G'], want(1), table16.gen_pt(row));
            rows = localA2Add(rows, c.name, [tagq 'D'], want(2), table16.dep_pt(row));
            rows = localA2Add(rows, c.name, [tagq 'ICC G'], want(3), table16.iccg_pt(row));
            rows = localA2Add(rows, c.name, [tagq 'ICC D'], want(4), table16.iccd_pt(row));
            rows = localA2Add(rows, c.name, [tagq 'relative SEM'], want(5), table16.sem_gen_pt(row));
            rows = localA2Add(rows, c.name, [tagq 'absolute SEM'], want(6), table16.sem_dep_pt(row));
        end
    end
end
end

function block = localA2StoredGrid(c, z)
% The stored group reference of an ill-conditioned case at one point of the
% summary's grid.
grid = reshape(c.summary.z_grid, 1, []);
index = find(abs(grid - z) < 1e-9, 1);
if isempty(index)
    error('TestGamma1516Oracle:grid', ...
        'The summary evaluated z = %g, for which no stored reference exists (stored: %s).', z, mat2str(grid));
end
block = localItem(c.summary.reference.grid, index);
end

function rows = localA2DistinctDrawsCase(rows, c)
% Production's reduction over DIFFERENT draws: point estimate = mean of the
% per-draw values, limits = equal-tailed quantiles at 95 percent.
kinds = TestGamma1516Oracle.KindNames;
targets = {'population_marginal', 'typical_person'};
nd = 64;
center = localParams(c.params);
z = reshape(c.z, 1, []);
ndim = numel(z);
design = struct('ntrials', reshape(c.design.ntrials, 1, []), 'nocc', c.design.nocc);
stream = RandStream('mt19937ar', 'Seed', 15160900 + ndim);
draws = localA2Draws(stream, center, nd);
args = localProductionDrawsFrom(draws);
extra = {'ndim', ndim, 'z1', z(1)};
if ndim == 2
    extra = [extra, {'z2', z(2)}];
end

% Group surface.
for t = 1:2
    G = zeros(nd, 3);
    D = zeros(nd, 3);
    iccG = zeros(nd, 3);
    iccD = zeros(nd, 3);
    residualSD = zeros(nd, 1);
    for d = 1:nd
        o = PsyRATGamma1516Oracle.evaluate(draws(d), design, z, 'Target', targets{t});
        for j = 1:3
            G(d, j) = o.(kinds{j}).G;
            D(d, j) = o.(kinds{j}).D;
            iccG(d, j) = o.(kinds{j}).iccG;
            iccD(d, j) = o.(kinds{j}).iccD;
        end
        residualSD(d) = o.residualContrastSD;
    end
    if max(G(:, 3)) - min(G(:, 3)) < 0.005
        error('TestGamma1516Oracle:draws', ...
            'The draws are too alike to separate a mean of ratios from a ratio of means.');
    end
    for j = 1:3
        out = psyrat_rel_diffdynrel_trt_nonconcurrent_gamma_ls(args{:}, extra{:}, ...
            'obs', design.ntrials, 'nocc', design.nocc, 'reltype', j, 'CI', .95, ...
            'surface_target', targets{t});
        label = sprintf('%s %s ', targets{t}, localKindName(j));
        rows = localA2AddReduced(rows, c.name, [label 'G'], G(:, j), out.G.pt, out.G.ll, out.G.ul);
        rows = localA2AddReduced(rows, c.name, [label 'D'], D(:, j), out.D.pt, out.D.ll, out.D.ul);
        rows = localA2AddReduced(rows, c.name, [label 'ICC G'], iccG(:, j), out.ICCg.pt, out.ICCg.ll, out.ICCg.ul);
        rows = localA2AddReduced(rows, c.name, [label 'ICC D'], iccD(:, j), out.ICCd.pt, out.ICCd.ll, out.ICCd.ul);
        rows = localA2Add(rows, c.name, [label 'residual-contrast SD, mean over draws'], ...
            mean(residualSD), out.sige_pt);
    end
end

% Participants: the log-SD effects also differ between draws.
persons = localA2Persons(c);
nPersons = numel(persons);
nocc = c.participant.nocc_projection;
[people, ~, ~] = localA2People(center, persons, nd, ndim);
effects = zeros(nd, nPersons, 2);
er1 = zeros(nd, nPersons);
er2 = zeros(nd, nPersons);
values = zeros(nd, nPersons, 3, 6);
for d = 1:nd
    for q = 1:nPersons
        effects(d, q, :) = reshape(persons{q}.scaleEffect, 1, 1, 2) + 0.05 * randn(stream, 1, 1, 2);
        % ASSUMPTION as in localA2People: intercept plus the participant's effect.
        er1(d, q) = draws(d).b_sigma(1) + effects(d, q, 1);
        er2(d, q) = draws(d).b_sigma(2) + effects(d, q, 2);
        person = persons{q};
        person.scaleEffect = [effects(d, q, 1), effects(d, q, 2)];
        o = PsyRATGamma1516Oracle.participant(draws(d), person, nocc);
        for j = 1:3
            k = o.(kinds{j});
            values(d, q, j, :) = [k.G, k.D, k.semRelative, k.semAbsolute, k.iccG, k.iccD];
        end
    end
end
for j = 1:3
    [gen, dep] = psyrat_ssrel_diffdynrel_trt_gamma_ls(args{:}, 'ndim', ndim, ...
        'idtable', people, 'er_ss1', er1, 'er_ss2', er2, ...
        'nocc', nocc, 'reltype', j, 'CI', .95);
    for q = 1:nPersons
        label = sprintf('participant %d %s ', q, localKindName(j));
        v = reshape(values(:, q, j, :), nd, 6);
        rows = localA2AddReduced(rows, c.name, [label 'G'], v(:, 1), gen.rel_pt(q), gen.rel_ll(q), gen.rel_ul(q));
        rows = localA2AddReduced(rows, c.name, [label 'D'], v(:, 2), dep.rel_pt(q), dep.rel_ll(q), dep.rel_ul(q));
        rows = localA2AddReduced(rows, c.name, [label 'relative SEM'], v(:, 3), gen.sem_pt(q), gen.sem_ll(q), gen.sem_ul(q));
        rows = localA2AddReduced(rows, c.name, [label 'absolute SEM'], v(:, 4), dep.sem_pt(q), dep.sem_ll(q), dep.sem_ul(q));
        rows = localA2AddReduced(rows, c.name, [label 'ICC G'], v(:, 5), gen.icc_pt(q), gen.icc_ll(q), gen.icc_ul(q));
        rows = localA2AddReduced(rows, c.name, [label 'ICC D'], v(:, 6), dep.icc_pt(q), dep.icc_ll(q), dep.icc_ul(q));
    end
end
end

function rows = localA2AddReduced(rows, caseName, label, perDraw, point, lower, upper)
% The oracle's per-draw values reduced as R4 states (posterior mean;
% equal-tailed limits at 95 percent) against production's three numbers.
limits = localQuantile(perDraw, [0.025, 0.975]);
rows = localA2Add(rows, caseName, [label ', mean over draws'], mean(perDraw), point);
rows = localA2Add(rows, caseName, [label ', lower limit'], limits(1), lower);
rows = localA2Add(rows, caseName, [label ', upper limit'], limits(2), upper);
end

function q = localQuantile(x, probabilities)
% The default definition of MATLAB's quantile function, written out: the
% sorted values x(1) <= ... <= x(n) are the quantiles at (k - 0.5)/n; other
% probabilities are interpolated linearly between neighbors, and those
% below 0.5/n or above (n - 0.5)/n take the smallest or largest value.
x = sort(x(:));
n = numel(x);
q = zeros(size(probabilities));
for k = 1:numel(probabilities)
    position = probabilities(k) * n + 0.5;
    if position <= 1
        q(k) = x(1);
    elseif position >= n
        q(k) = x(n);
    else
        below = floor(position);
        q(k) = x(below) + (position - below) * (x(below + 1) - x(below));
    end
end
end

function draws = localA2Draws(stream, center, nd)
% nd different parameter sets around a center: intercepts and slopes
% shifted, SDs scaled, correlations moved on the Fisher scale. Only the
% cross-event person correlation of cor_id is moved; its other entries stay
% at the center (they enter no reported quantity).
draws = repmat(center, 1, nd);
move = @(rho, shift) tanh(atanh(rho) + shift);
pairs = {'sd_occ', 'sd_trl', 'sd_oid', 'sd_tid', 'sd_to'};
scalars = {'cor_o', 'cor_t', 'cor_po', 'cor_pt', 'cor_ot'};
for d = 1:nd
    q = center;
    q.b = center.b + 0.05 * randn(stream, 1, 2);
    q.b_dim = center.b_dim + 0.03 * randn(stream, 1, numel(center.b_dim));
    q.b_sigma = center.b_sigma + 0.05 * randn(stream, 1, 2);
    q.b_sigma_dim = center.b_sigma_dim + 0.02 * randn(stream, 1, numel(center.b_sigma_dim));
    q.sd_id = center.sd_id .* exp(0.15 * randn(stream, 1, 4));
    for k = 1:numel(pairs)
        q.(pairs{k}) = center.(pairs{k}) .* exp(0.15 * randn(stream, 1, 2));
    end
    for k = 1:numel(scalars)
        q.(scalars{k}) = move(center.(scalars{k}), 0.15 * randn(stream, 1, 1));
    end
    moved = move(center.cor_id(1, 2), 0.15 * randn(stream, 1, 1));
    q.cor_id(1, 2) = moved;
    q.cor_id(2, 1) = moved;
    draws(d) = q;
end
end

function args = localProductionDrawsFrom(draws)
% The name-value list of localProductionDraws for DIFFERENT draws: row d of
% every array is draw d.
nd = numel(draws);
names = {'b', 'b_dim', 'b_sigma', 'b_sigma_dim', 'cor_o', 'cor_ot', 'cor_po', 'cor_pt', 'cor_t', ...
    'sd_id', 'sd_occ', 'sd_oid', 'sd_tid', 'sd_to', 'sd_trl'};
corId = zeros(nd, 4, 4);
for d = 1:nd
    corId(d, :, :) = draws(d).cor_id;
end
args = {'cor_id', corId};
for k = 1:numel(names)
    width = numel(draws(1).(names{k}));
    stacked = zeros(nd, width);
    for d = 1:nd
        stacked(d, :) = reshape(draws(d).(names{k}), 1, []);
    end
    args = [args, {names{k}, stacked}]; %#ok<AGROW>
end
end

function [rows, failures, notes, identifiers] = localA2StoredCounts(stored, compare)
% One summary call per row of stored (the per-event counts a result
% structure holds), with no 'obs' argument, on the fixture of the reference
% case distinct_blocks_one_moderator.
%   rows      A2 comparison rows (when compare is true): the counts the
%             summary reports against PsyRATGamma1516Oracle.defaultGroupCounts,
%             and G and D of CES on the summary's grid against the oracle at
%             the expected counts
%   failures  one line per row of stored for which the summary raised an error
%   notes     one line per row of stored saying what the summary did
%   identifiers  per row of stored, the identifier of the error the summary
%             raised, or an empty char if it accepted the counts
rows = localA2Rows();
failures = {};
notes = cell(1, size(stored, 1));
identifiers = repmat({''}, 1, size(stored, 1));
doc = localReference();
c = localCaseByName(doc, 'distinct_blocks_one_moderator');
p = localParams(c.params);
for i = 1:size(stored, 1)
    label = sprintf('stored counts [%g %g]: ', stored(i, 1), stored(i, 2));
    design = struct('ntrials', stored(i, :), 'nocc', c.design.nocc);
    r = localA2SummaryFixture(p, design, c, localA2SummaryPersons(c));
    try
        % No 'obs' argument: the summary must take the stored counts.
        s = psyrat_dynrel_summary(r, 'ngrid', 3, 'nocc', design.nocc, 'reltype', 3, ...
            'surface_target', 'population_marginal');
    catch failure
        failures{end + 1} = sprintf('%s%s [%s]', label, failure.message, failure.identifier); %#ok<AGROW>
        notes{i} = sprintf('  %srejected with %s (%s)', label, failure.identifier, failure.message);
        identifiers{i} = failure.identifier;
        continue
    end
    st = s.strata(1);
    used = reshape(st.obs_ev, 1, []);
    notes{i} = sprintf('  %saccepted; counts used %s', label, mat2str(used));
    if ~compare
        continue
    end
    expected = PsyRATGamma1516Oracle.defaultGroupCounts(stored(i, :));
    rows = localA2Add(rows, c.name, [label 'count used, event 1'], expected(1), used(1));
    rows = localA2Add(rows, c.name, [label 'count used, event 2'], expected(2), used(2));
    for a = 1:numel(st.z1)
        oracle = PsyRATGamma1516Oracle.evaluate(p, ...
            struct('ntrials', expected, 'nocc', design.nocc), st.z1(a));
        at = sprintf('at z = %g ', st.z1(a));
        rows = localA2Add(rows, c.name, [label at 'combined (CES) G'], oracle.combined.G, st.G.pt(a));
        rows = localA2Add(rows, c.name, [label at 'combined (CES) D'], oracle.combined.D, st.D.pt(a));
    end
end
end

function rows = localA2Rows()
rows = struct('case_name', {}, 'quantity', {}, 'oracle', {}, 'production', {}, ...
    'difference', {}, 'allowed', {}, 'pass', {});
end

function rows = localA2Add(rows, caseName, quantity, expected, production)
% Tolerance of R4 check A2: relative 1e-8, or absolute 1e-12 where the
% quantity is below 1e-4 in magnitude. "expected" is the oracle's value, or
% the stored 30-digit value where the quantity label begins with "stored: ".
%
% For those stored comparisons (the ill-conditioned cases) the relative
% tolerance is 1e-9, ten times tighter than R4 asks. The largest difference
% observed there so far is about 2e-10 relative (run u12o-det-b, events
% correlated 1 - 1e-12), so 1e-9 leaves a factor of five. A case that
% exceeds it is to be reported with its number; the tolerance is not to be
% widened to make it pass.
production = double(production);
if isempty(production) || ~isscalar(production)
    production = NaN;
end
relativeTolerance = 1e-8;
if strncmp(quantity, 'stored: ', 8)
    relativeTolerance = 1e-9;
end
if abs(expected) < 1e-4
    allowed = 1e-12;
else
    allowed = relativeTolerance * abs(expected);
end
difference = production - expected;
rows(end + 1) = struct('case_name', caseName, 'quantity', quantity, 'oracle', expected, ...
    'production', production, 'difference', difference, 'allowed', allowed, ...
    'pass', abs(difference) <= allowed);
end

function localA2Report(testCase, rows, title)
% Logs the largest differences and every failing quantity, then verifies.
if isempty(rows)
    testCase.verifyFail([title ': nothing was compared.']);
    return
end
ratio = abs([rows.difference]) ./ [rows.allowed];
ratio(isnan(ratio)) = Inf;
[~, order] = sort(ratio, 'descend');
show = order(1:min(15, numel(order)));
text = sprintf('%s: %d quantities, %d outside the A2 tolerance. Largest differences relative to the tolerance:\n', ...
    title, numel(rows), nnz(~[rows.pass]));
for k = show
    text = [text, sprintf('  %-34s %-60s expected %.12g production %.12g difference %.3g (allowed %.3g)\n', ...
        rows(k).case_name, rows(k).quantity, rows(k).oracle, rows(k).production, ...
        rows(k).difference, rows(k).allowed)]; %#ok<AGROW>
end
testCase.log(matlab.unittest.Verbosity.Terse, text);
failing = find(~[rows.pass]);
detail = '';
for k = failing(1:min(40, numel(failing)))
    detail = [detail, sprintf('  %s | %s | expected %.15g | production %.15g\n', ...
        rows(k).case_name, rows(k).quantity, rows(k).oracle, rows(k).production)]; %#ok<AGROW>
end
testCase.verifyEmpty(failing, sprintf( ...
    '%s: %d of %d quantities differ by more than the A2 tolerance. Bring these to the maintainer; do not edit either side.\n%s', ...
    title, numel(failing), numel(rows), detail));
end

function args = localProductionDraws(p, nd)
% Name-value list of constant draws with the field names and shapes that
% the existing recovery helper passes to the production calculators: nd
% rows per parameter, one column per element, cor_id as nd-by-4-by-4.
rep = @(x) repmat(reshape(x, 1, []), nd, 1);
args = {'b', rep(p.b), 'b_dim', rep(p.b_dim), 'b_sigma', rep(p.b_sigma), ...
    'b_sigma_dim', rep(p.b_sigma_dim), ...
    'cor_id', repmat(reshape(p.cor_id, 1, 4, 4), nd, 1, 1), ...
    'cor_o', rep(p.cor_o), 'cor_ot', rep(p.cor_ot), 'cor_po', rep(p.cor_po), ...
    'cor_pt', rep(p.cor_pt), 'cor_t', rep(p.cor_t), ...
    'sd_id', rep(p.sd_id), 'sd_occ', rep(p.sd_occ), 'sd_oid', rep(p.sd_oid), ...
    'sd_tid', rep(p.sd_tid), 'sd_to', rep(p.sd_to), 'sd_trl', rep(p.sd_trl)};
end

function persons = localA2Persons(c)
% Three participants per case: the one stored with the case, one with zero
% scale effects and whole trial counts, one with fractional medians.
first = localPerson(c.participant);
counts = reshape(c.design.ntrials, 2, 1);
second = struct('z', -first.z, 'scaleEffect', [0 0], 'cellCounts', counts);
third = struct('z', first.z / 2, 'scaleEffect', -first.scaleEffect, ...
    'cellCounts', [counts(1), counts(1) + 3; counts(2), counts(2) + 1]);
persons = {first, second, third};
end

function [people, er1, er2] = localA2People(p, persons, nd, ndim)
% The participant table and the per-participant log residual SDs.
%
% ASSUMPTION (from the recovery helper's call): er_ss1 and er_ss2 hold, per
% draw and participant, the event intercept of the log residual SD plus the
% participant's log-SD effect, b_sigma(e) + r_id(p, 2 + e), WITHOUT the
% moderator term, which the calculator adds from the table's z columns.
% ASSUMPTION: column q of er_ss1 belongs to the participant with id2 == q;
% id2 is 1, 2, 3 in table order here, so no permutation is exercised.
% ASSUMPTION: trls1 and trls2 are the participant's median trial counts (the
% rule is applied upstream of this calculator, in the estimation function,
% and cannot be reached through a calculator interface); occs1 and occs2
% are descriptive and equal.
n = numel(persons);
id = cell(n, 1);
id2 = transpose(1:n);
z1 = zeros(n, 1);
z2 = zeros(n, 1);
trls1 = zeros(n, 1);
trls2 = zeros(n, 1);
occs = zeros(n, 1);
er1 = zeros(nd, n);
er2 = zeros(nd, n);
for q = 1:n
    id{q} = sprintf('P%03d', q);
    z1(q) = persons{q}.z(1);
    if ndim == 2
        z2(q) = persons{q}.z(2);
    end
    counts = PsyRATGamma1516Oracle.participantTrialCounts(persons{q}.cellCounts);
    trls1(q) = counts(1);
    trls2(q) = counts(2);
    occs(q) = nnz(persons{q}.cellCounts(1, :) > 0);
    er1(:, q) = p.b_sigma(1) + persons{q}.scaleEffect(1);
    er2(:, q) = p.b_sigma(2) + persons{q}.scaleEffect(2);
end
trls = round((trls1 + trls2) / 2);
occs1 = occs;
occs2 = occs;
if ndim == 2
    people = table(id, id2, z1, z2, trls1, trls2, trls, occs1, occs2);
else
    people = table(id, id2, z1, trls1, trls2, trls, occs1, occs2);
end
end

function persons = localA2SummaryPersons(c)
% The three participants of the summary fixture, at z = -1, 0, 1: the
% case's participant; one with zero scale effects and the design counts;
% one with the opposite scale effects and fractional medians. For an
% ill-conditioned case they are read from the reference file, which stores
% their reference values, and are the same three by construction.
persons = cell(1, 3);
if isstruct(c.summary)
    for q = 1:3
        item = localItem(c.summary.participants, q);
        persons{q} = struct('z', item.z(1), 'scaleEffect', reshape(item.scale_effect, 1, []), ...
            'cellCounts', double(item.cell_counts));
    end
    return
end
first = localPerson(c.participant);
counts = reshape(c.design.ntrials, 2, 1);
zs = [-1, 0, 1];
effects = [first.scaleEffect; 0, 0; -first.scaleEffect];
cells = {first.cellCounts, counts, [counts(1), counts(1) + 3; counts(2), counts(2) + 1]};
for q = 1:3
    persons{q} = struct('z', zs(q), 'scaleEffect', effects(q, :), 'cellCounts', cells{q});
end
end

function r = localA2SummaryFixture(p, design, c, persons) %#ok<INUSL>
% A result structure with constant draws, laid out as the fixture of
% tests/TestGammaDynamicTwoFacetSummary.m lays it out (one moderator, three
% participants at z = -1, 0, 1, analysis 16). design.ntrials is what the
% structure STORES as per-event counts (it need not be whole).
%
% ASSUMPTION: er_var_ss1 and er_var_ss2 hold b_sigma(e) plus the
% participant's log-SD effect, as in that fixture (its values equal the
% intercepts plus -0.1, 0, 0.1).
n = 5;
rep = @(x) repmat(reshape(x, 1, []), n, 1);
zs = zeros(1, 3);
effects = zeros(3, 2);
trls1 = zeros(3, 1);
trls2 = zeros(3, 1);
for q = 1:3
    zs(q) = persons{q}.z;
    effects(q, :) = persons{q}.scaleEffect;
    counts = PsyRATGamma1516Oracle.participantTrialCounts(persons{q}.cellCounts);
    trls1(q) = counts(1);
    trls2(q) = counts(2);
end
r = struct('analysis', 'ic_diff_dynrel_sserrvar_trt', 'family', 'gamma', 'gammascale', 2, ...
    'ndim', 1, 'dim_names', {{'dim1'}});
values = struct('b', rep(p.b), 'b_sigma', rep(p.b_sigma), ...
    'b_dim', rep(p.b_dim), 'b_sigma_dim', rep(p.b_sigma_dim), ...
    'sd_id', rep(p.sd_id), 'sd_trl', rep(p.sd_trl), 'sd_occ', rep(p.sd_occ), ...
    'sd_tid', rep(p.sd_tid), 'sd_oid', rep(p.sd_oid), 'sd_to', rep(p.sd_to), ...
    'cor_t', rep(p.cor_t), 'cor_o', rep(p.cor_o), 'cor_pt', rep(p.cor_pt), ...
    'cor_po', rep(p.cor_po), 'cor_ot', rep(p.cor_ot));
values.cor_id = repmat(reshape(p.cor_id, 1, 4, 4), n, 1, 1);
r.out = struct();
f = fieldnames(values);
for k = 1:numel(f)
    r.out.(f{k}) = {num2cell(values.(f{k}))};
end
r.out.labels = {'none'};
r.out.dimz = {transpose(zs)};
r.out.ntrials = round(mean(design.ntrials));
r.out.ntrials_ev = reshape(design.ntrials, 2, 1);
r.out.nocc = design.nocc;
r.out.elabels = {'A'; 'B'};
r.out.glabels = {'none'};
r.out.er_var_ss1 = {num2cell(rep(p.b_sigma(1) + transpose(effects(:, 1))))};
r.out.er_var_ss2 = {num2cell(rep(p.b_sigma(2) + transpose(effects(:, 2))))};
r.out.ssinfo = {table(transpose(1:3), transpose(1:3), transpose(zs), trls1, trls2, ...
    round((trls1 + trls2) / 2), design.nocc * ones(3, 1), design.nocc * ones(3, 1), ...
    'VariableNames', {'id', 'id2', 'z1', 'trls1', 'trls2', 'trls', 'occs1', 'occs2'})};
end

function rows = localA2VarianceTable(rows, caseName, label, T, zero)
% Rows of the displayed variance table at z = 0, by the symbols that the
% recovery helper's table audit uses.
symbols = {'p', 'o', 'i', 'po', 'pt', 'io'};
for k = 1:6
    for e = 1:2
        rows = localA2Row(rows, caseName, label, T, sprintf('sigma^2_%s,%d(0)', symbols{k}, e), ...
            zero.eventVariance(e, k));
    end
    rows = localA2Row(rows, caseName, label, T, sprintf('sigma_%s,12(0)', symbols{k}), zero.covariance(k));
    rows = localA2Row(rows, caseName, label, T, sprintf('sigma^2_%s_delta(0)', symbols{k}), ...
        zero.contrastVariance(k));
end
for e = 1:2
    rows = localA2Row(rows, caseName, label, T, sprintf('R_%d(0)', e), zero.eventVariance(e, 7));
    rows = localA2Row(rows, caseName, label, T, sprintf('Q_%d(0)', e), zero.observationVariance(e));
    rows = localA2Row(rows, caseName, label, T, sprintf('sigma^2_pto,e,%d(0)', e), zero.residualVariance(e));
end
rows = localA2Row(rows, caseName, label, T, 'sigma_pto,12(0)', zero.covariance(7));
rows = localA2Row(rows, caseName, label, T, 'sigma^2_pto,e_delta(0)', zero.residualContrastVariance);
end

function rows = localA2Row(rows, caseName, label, T, symbol, expected)
match = strcmp(T.symbol, symbol);
if nnz(match) == 1
    value = T.estimate(match);
else
    value = NaN;    % a missing or repeated row is reported as a difference
end
rows = localA2Add(rows, caseName, [label 'table ' symbol], expected, value);
end
