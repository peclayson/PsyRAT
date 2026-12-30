classdef TestGammaDifftrtSensitivity < PsyRATTestBase
    %TESTGAMMADIFFTRTSENSITIVITY The prior-sensitivity record and table of the
    %Gamma analyses 15/16 (subroutines/calculation/
    %psyrat_gamma_difftrt_sensitivity.m and ..._sensitivity_table.m).
    %
    % No CmdStan. Results are synthetic and are built by
    % tests/helpers/PsyRATGammaGateFixture, as in tests/TestGammaDifftrtGate.m:
    % the draws live in a real bundled MatlabStan store, the stored fields are
    % its permuted extract, and psyrat_gamma_difftrt_capture made the draw
    % index, so chain order is the production record. The fixture stores no
    % priors and no seed and says four occasions were fitted while its
    % occasion effects have two levels; localResult adds the default priors
    % and a seed and sets the stored occasion count to two.
    %
    % THREE KINDS OF RESULT ARE USED.
    %  D   the fixture as it is (4,000 draws). Its occasion effects are
    %      0.01 times a standard normal stream, so S is tiny and the weights
    %      of every alternative are nearly constant (Python port of the
    %      engine: Kish effective sample size 97% to 100% of the draws,
    %      weight k between -0.2 and 0.02). It is not a posterior of
    %      anything, and its redrawn occasion SDs are far from its stored
    %      ones; it serves the tests of logic. No test relies on which of
    %      its CELLS pass the cell rules at the policy's numbers: that
    %      cannot be computed without MATLAB, so every such test either
    %      moves the other rules out of the way or compares two tables.
    %  K   8,000 draws whose occasion SDs, correlation and occasion effects
    %      are draws of (theta, O) from p(theta) N(O | 0, Sigma(theta)) with
    %      no likelihood, read from the fixtures of the engine's own test
    %      (tests/fixtures/gamma_difftrt_occ_marginal), and whose other
    %      parameters are the fixture's independent streams. For this result
    %      the answer under an alternative prior is known: theta is then a
    %      draw from the alternative prior, independent of everything else,
    %      so the same result with theta replaced by direct draws from that
    %      prior is a direct sample of the target.
    %  K2  the same with a stored custom fitted prior, half-t(3, 0.50).
    %
    % WHAT THE EXPECTED VALUES REST ON. Exact identities (the fitted row
    % against the production seam), comparisons with a from-scratch
    % recomputation written in this file, and Monte Carlo comparisons with
    % direct samples at stated bounds. MATLAB was not run when this file was
    % written. Figures marked "port" were obtained with the Python port of
    % the engine on the same inputs: tests/fixtures/
    % gamma_difftrt_sensitivity/design_evidence.py, whose output is
    % design_evidence.txt beside it. They concern the weights only; the
    % cell diagnostics have no port. The port's weight k is a
    % transcription of psyrat_pareto_khat with the tail length taken at a
    % relative efficiency of one, so it is close to MATLAB's k, not equal
    % to it.
    %
    % THE POLICY. The two functions read seven numbers from
    % psyrat_gamma_difftrt_policy that it did not hold when this file was
    % written (P.sensitivity.kish_fraction_min and six more). The proposed
    % addition is in design/unit08b_policy.diff of the release folder.
    % localPolicy returns the installed policy when it holds them and the
    % installed policy plus the proposed values otherwise; in the second
    % case every call here uses the test seam, the expected table status is
    % 'test_override' instead of 'completed', and
    % testInstalledPolicyHoldsTheSensitivityNumbers fails, which is the
    % reminder to apply the diff.
    %
    % RUN TIME. 451 seconds for the first 21 tests in the coordinator's run
    % of 2026-11-19 (MATLAB R2025b). Four tests were added after that run;
    % they add one engine run of 8,000 draws, three of 4,000, and two
    % tables, so expect about one more minute. Not measured. The two tests
    % of the Sol round (testConstantUpperEndpointIndicatorIsUnavailable and
    % testRecordWhoseContentsChangedIsStale) add two engine runs of 4,000
    % draws and thirteen tables, eight of them refused before any seam call.

    properties
        Store    %fixtures, records and tables built once per run of the class
    end

    properties (Constant)
        %Monte Carlo bound in standard errors for the comparisons with direct
        %samples. A two-sided normal tail beyond 5 has probability 5.7e-7;
        %with 108 comparisons the chance that a correct implementation fails
        %on fresh inputs is below 1e-4. The two samples share the draws of
        %every parameter other than theta, which makes their difference
        %smaller than the bound assumes, so the bound is conservative.
        ZBound = 5
    end

    methods (TestClassSetup)
        function createStore(t)
            t.Store = containers.Map('KeyType','char','ValueType','any');
        end
    end

    methods (TestMethodSetup)
        function addBundledMatlabStan(t)
            addpath(genpath(fullfile(t.projectRoot(),'bundled_dependents', ...
                'MatlabStan-2.15.1.0')));
            name = 'PSYRAT_GAMMA_DIFFTRT_RECORD_DIR';
            old = getenv(name);
            t.addTeardown(@() setenv(name,old));
            setenv(name,'');
        end
    end

    % =====================================================================
    % Policy
    % =====================================================================
    methods (Test)

        function testInstalledPolicyHoldsTheSensitivityNumbers(t)
            %The numbers of the row and cell rules belong to the hashed
            %policy file (specification, "P5 in detail": "constants of the
            %hashed policy file"). This test fails until they are there, and
            %then pins them to the texts.
            P = psyrat_gamma_difftrt_policy();
            [numbers,missing] = psyrat_gamma_difftrt_sensitivity('policy_numbers',P);
            t.assertEmpty(missing,['psyrat_gamma_difftrt_policy lacks: ' strjoin(missing,', ') ...
                '. Apply design/unit08b_policy.diff.']);
            t.verifyEqual(numbers.kish_fraction_min,0.10);              %Spec 6, "Row"
            t.verifyEqual(numbers.weight_khat_max,0.7);                 %Spec 6, "Row"
            t.verifyEqual(numbers.influence_khat_max,0.5);              %Spec 6, "Cell"
            t.verifyEqual(numbers.ess_endpoint_min,1000);               %Spec 6, "Cell"
            t.verifyEqual(numbers.validation_influence_khat_max,0.25);  %Ruling 2
            t.verifyEqual(numbers.quadrature_shell_max,1e-6);           %Spec 6, candidate
            t.verifyEqual(numbers.quadrature_logweight_change_max,1e-3);
            t.verifyEqual(numbers.bounded_mcse_abs_max,P.gate.bounded.mcse_abs_max);
            t.verifyEqual(numbers.positive_mcse_rel_mean_max,P.gate.positive.mcse_rel_mean_max);
            t.verifyEqual(numbers.positive_mcse_rel_sd_max,P.gate.positive.mcse_rel_sd_max);
            %The specification gives the same number for a sensitivity cell
            %and for the positive class of the gate; the policy assigns the
            %first from the second, so the two cannot drift apart.
            t.verifyEqual(P.sensitivity.ess_endpoint_min,P.gate.positive.ess_endpoint_min);
            t.verifyEqual(P.sensitivity.influence_khat_max,P.gate.positive.khat_max);
        end

        function testSourcesHoldNoThresholdLiteral(t)
            %Every threshold comes from the policy. The two files may not
            %contain the numbers of the rules as literals in code.
            literals = {'0.7','0.25','0.10','0.1','0.5','1000','1e-6','1e-3','0.005','0.05'};
            for f = {'psyrat_gamma_difftrt_sensitivity.m','psyrat_gamma_difftrt_sensitivity_table.m'}
                text = fileread(fullfile(t.projectRoot(),'subroutines','calculation',f{1}));
                code = localCodeWithoutComments(text);
                for k = 1:numel(literals)
                    pattern = ['(?<![\w.])' regexptranslate('escape',literals{k}) '(?![\w.])'];
                    t.verifyEmpty(regexp(code,pattern,'match','once'), ...
                        sprintf('%s holds the literal %s in code.',f{1},literals{k}));
                end
            end
        end

        function testAlternativesComeFromThePolicyAndMatchThePriorSet(t)
            %The six alternatives are read from the policy. The engine's own
            %prior-set function lists the same six; if the two ever differ,
            %this fails.
            [P,~] = localPolicy();
            REL = localResult(t,'D');
            [priors,why] = psyrat_gamma_difftrt_sensitivity('prior_list',REL,P);
            t.assertEmpty(why);
            other = psyrat_gamma_difftrt_occ_prior_set(REL.priors.gamma);
            t.verifyEqual({priors.family},{other.family});
            t.verifyEqual([priors.scale],[other.scale]);
            t.verifyEqual([priors.tail_scale],[other.tail_scale]);
            t.verifyEqual([priors.lkj],[other.lkj]);
            %A policy family the engine does not have is refused, not guessed.
            Q = P;
            Q.sensitivity.alternative_priors(2).family = 'cauchy';
            [~,why] = psyrat_gamma_difftrt_sensitivity('prior_list',REL,Q);
            t.verifyTrue(strncmp(why,'policy_incomplete',numel('policy_incomplete')));
        end
    end

    % =====================================================================
    % Identity
    % =====================================================================
    methods (Test)

        function testFittedRowIsTheMainTableExactly(t)
            %Failure mode: a reduction that differs from production's in any
            %bit, or a seam called at other settings than the selection. Row
            %1 must equal, exactly, the numbers of the per-draw seam at the
            %same selection (which the seam has itself checked against the
            %stored summary numbers), at three widths and projections; and
            %for the SEMs, the mean and quantile of the calculator's draws.
            REL = localResult(t,'D');
            sels = {struct(), struct('CI',0.80,'obs',[10 12],'nocc',3), ...
                struct('CI',0.99,'surface_target','typical_person')};
            for k = 1:numel(sels)
                T = localTable(t,'D',sprintf('sel%d',k),sels{k},true);
                t.assertEqual(T.status,localExpectedStatus(),strjoin(T.reasons,'; '));
                Q = psyrat_gamma_difftrt_reported_draws(REL,1,sels{k});   %default grid
                t.assertTrue(Q.seam_ok);
                t.verifyEqual(T.selection.CI,Q.ci);
                t.verifyEqual(T.selection.obs_ev,Q.obs_ev);
                t.verifyEqual(T.selection.nocc,Q.nocc);
                names = {Q.quantities.name};
                row = T.rows(1);
                t.verifyTrue(row.available);
                t.verifyEqual(row.role,'fitted');
                P = localPolicy();
                edge = (1 - Q.ci)/2;
                for c = 1:15
                    cell_ = row.cells(c);
                    g = P.sensitivity.quantities(c).gated_name;
                    t.verifyTrue(cell_.available,cell_.name);
                    if ~isempty(g)
                        q = Q.quantities(strcmp(names,g));
                        t.verifyTrue(isequal(cell_.printed,[q.pt q.ll q.ul]), ...
                            sprintf('%s is not the seam''s number (selection %d).',cell_.name,k));
                        t.verifyTrue(isequal(cell_.draws,q.draws(:)),cell_.name);
                        if q.has_stored_comparator
                            %where the main table prints the quantity
                            t.verifyTrue(isequal(cell_.printed(q.has_printed), ...
                                q.printed(q.has_printed)),cell_.name);
                        end
                    else
                        interval = quantile(cell_.draws,[edge 1-edge]);
                        t.verifyTrue(isequal(cell_.printed, ...
                            [mean(cell_.draws) interval(1) interval(2)]),cell_.name);
                        t.verifyGreaterThan(min(cell_.draws),0,cell_.name);
                    end
                end
                %the three printed occasion components are rows of the main table
                t.verifyTrue(Q.quantities(strcmp(names,'varcomp.sigma^2_o_delta(0)')).has_stored_comparator);
            end
        end

        function testAlternativeEqualToTheFittedPriorIsTheIdentityRow(t)
            %Failure mode: a row labeled with the fitted prior that shows
            %other numbers than the main table. With a stored half-t(3, 0.35)
            %the second alternative is the fitted prior: its log weights are
            %written as exact zeros by the record (not taken from two
            %quadrature columns), and its cells are row 1 bit for bit.
            rec = localRecord(t,'Dcustom');
            t.assertEqual(rec.status,'computed',strjoin(rec.reasons,'; '));
            t.verifyEqual(rec.identical_to_fitted,[false true false false false false]);
            t.verifyEqual(rec.logw(:,2),zeros(rec.ndraws,1));
            t.verifyEqual(rec.rows(2).weight_khat_reason,'constant_weights');
            t.verifyTrue(rec.rows(2).weights_constant);
            t.verifyTrue(rec.rows(2).available);
            t.verifyEqual(rec.rows(2).kish_fraction,1);
            t.verifyEqual(rec.rows(2).reasons,{});
            for k = 1:2
                sel = struct();
                if k == 2; sel = struct('CI',0.90,'obs',[6 9],'nocc',2); end
                T = localTable(t,'Dcustom',sprintf('sel%d',k),sel,false);
                t.assertEqual(T.status,localExpectedStatus(),strjoin(T.reasons,'; '));
                t.assertTrue(T.rows(3).available,strjoin(T.rows(3).reasons,'; '));
                t.verifyTrue(T.rows(3).identical_to_fitted);
                for c = 1:15
                    a = T.rows(1).cells(c);       %the fitted row
                    b = T.rows(3).cells(c);       %the alternative that equals it
                    t.verifyTrue(isequal(b.estimate,a.printed),a.name);
                    %the same draws and unit weights: the same diagnostics
                    t.verifyTrue(isequaln([b.mcse b.sd b.khat_influence b.ess_lower b.ess_upper], ...
                        [a.mcse a.sd a.khat_influence a.ess_lower a.ess_upper]),a.name);
                    %shown unless one of its own rules fails; never other numbers
                    t.verifyEqual(b.available,isempty(b.reasons),a.name);
                    if b.available
                        t.verifyTrue(isequal(b.printed,a.printed),a.name);
                    end
                end
                %and a row that is NOT the fitted prior differs
                t.assertTrue(T.rows(2).available,strjoin(T.rows(2).reasons,'; '));
                t.verifyFalse(isequal(T.rows(2).cells(7).estimate,T.rows(1).cells(7).estimate));
            end
        end

        function testStoredCustomFittedPriorIsTheDenominatorOfEveryWeight(t)
            %Failure mode: weights formed against the default prior when the
            %fit was made under another. The same draws under a stored
            %half-t(3, 0.35): every log weight must equal the default-prior
            %log weight of that alternative minus the default-prior log
            %weight of half-t(3, 0.35) itself (column 2), draw by draw.
            d = localRecord(t,'D');
            c = localRecord(t,'Dcustom');
            t.assertEqual(d.status,'computed');
            t.assertEqual(c.status,'computed');
            t.verifyEqual(c.fitted_prior.family,'halft3');
            t.verifyEqual(c.fitted_prior.scale,0.35);
            t.verifyEqual(d.fitted_prior.family,'halfnormal');
            t.verifyEqual(d.fitted_prior.scale,0.15);
            t.verifyEqual(c.logw,d.logw - d.logw(:,2),'AbsTol',1e-9);
            %the two differ materially (port: the shift is 1.35 to 1.63)
            t.verifyGreaterThan(min(abs(d.logw(:,2))),1);
        end
    end

    % =====================================================================
    % A case with a known answer
    % =====================================================================
    methods (Test)

        function testRedrawnRowsAgreeWithDirectSamplingAndTheShortcutDoesNot(t)
            %Failure modes: (1) weights or redraws that target another
            %distribution than the alternative prior; (2) the deliberately
            %wrong transformation the instruction names, the old component
            %draws reweighted without the redraw.
            %Result K: fitted half-normal(0.15); alternatives half-normal
            %0.10 and 0.05 (port: Kish effective sample size 80% and 32% of
            %the draws). For each, the same result with theta replaced by
            %direct draws from the alternative prior is a direct sample.
            %Compared: for the nine cells the seam returns, the mean, and
            %at each endpoint the weighted fraction of draws at or below the
            %reweighted endpoint against the fraction of direct draws at or
            %below it (the bounded indicator statistic of Ruling 2).
            localKnownAnswer(t,'K',[5 6],[5 6]);
        end

        function testKnownAnswerUnderAStoredCustomFittedPrior(t)
            %The same from a stored half-t(3, 0.50), to half-t(3, 0.35) and
            %half-normal(0.25) (port: Kish 94% and 66%). The shortcut is
            %scored for half-normal(0.25) only: half-t(0.35) is too close to
            %the fitted prior for the old draws to be far off.
            localKnownAnswer(t,'K2',[2 4],4);
        end
    end

    % =====================================================================
    % Rejection paths
    % =====================================================================
    methods (Test)

        function testLowKishFailsTheRowForThatReasonAlone(t)
            %Result K, half-t(3, 0.50) against half-normal(0.15). THIS SET IS
            %NOT TYPICAL, and is used because it is not: it lets the Kish
            %rule fire alone. By the port its Kish effective sample size is
            %8.7% of 8,000 draws and its weight k 0.54 (between 0.49 and 0.59
            %for tail lengths at relative efficiencies from 0.5 to 2, so
            %below the 0.7 of the rule). In the unit 8b review's 40
            %prior-predictive sets of 8,000 draws (a simulation, not real
            %results) the same row had a median Kish of 3.1% and a median
            %weight k of 0.75, with k at or above 0.7 in 70% of the sets and
            %Kish below 10% in 95%: a typical set fails both rules, and a
            %row that fails both is covered by
            %testHeavyWeightTailFailsTheRowThroughWeightK. Here the row must
            %be unavailable for Kish, and for nothing else.
            rec = localRecord(t,'K');
            t.assertEqual(rec.status,'computed',strjoin(rec.reasons,'; '));
            [~,installed] = localPolicy();
            row = rec.rows(1);
            t.verifyFalse(row.available);
            t.verifyEqual(row.reasons,{'kish_low'});
            t.verifyLessThan(row.kish_fraction,0.10);
            t.verifyTrue(row.c_quadrature && row.c_weight_khat && ~row.c_kish);
            %the other five pass all three screens (port: Kish 17% to 91%;
            %weight k at most 0.50, and at most 0.64 over the same range of
            %tail lengths)
            t.verifyTrue(all([rec.rows(2:6).available]));
            %in the table: named, not dropped, with the text and no cells
            T = localTable(t,'K','default',struct(),false);
            t.verifyEqual(numel(T.rows),7);
            t.verifyFalse(T.rows(2).available);
            t.verifyEqual(T.rows(2).text,'not estimable by reweighting (kish_low)');
            t.verifyEmpty(T.rows(2).cells);
            t.verifyEqual(T.rows(2).label,'half-Student-t(3, 0, 0.5)');
            t.verifyEqual(T.complete,installed);
            %the rule follows the policy's number: at 60% four rows fail
            %(port: 8.7, 17, 54 and 32 percent) and two pass (91 and 80)
            P = localPolicy();
            P.sensitivity.kish_fraction_min = 0.6;
            r2 = psyrat_gamma_difftrt_sensitivity(localResult(t,'K'),1,P);
            t.verifyEqual([r2.rows.available],[false false true false true false]);
        end

        function testHeavyWeightTailFailsTheRowThroughWeightK(t)
            %Planted weights with a Pareto tail of shape 1.2 (log weight 1.2
            %times a standard exponential), on alternative 3 (port: weight k
            %1.34, Kish 0.03% of the draws). With the Kish rule moved out of
            %the way the only reason is the weight k.
            REL = localResult(t,'D');
            P = localPolicy();
            P.sensitivity.kish_fraction_min = 0;
            eng = struct('logw_factor',zeros(4000,6));
            eng.logw_factor(:,3) = 1.2*localExponential(t,4000);
            rec = psyrat_gamma_difftrt_sensitivity(REL,1,P,eng);
            t.assertEqual(rec.status,'computed',strjoin(rec.reasons,'; '));
            t.verifyTrue(rec.engine_override);
            t.verifyFalse(rec.rows(3).available);
            t.verifyEqual(rec.rows(3).reasons,{'weight_khat_high'});
            t.verifyGreaterThan(rec.rows(3).weight_khat,P.sensitivity.weight_khat_max);
            t.verifyTrue(all([rec.rows([1 2 4 5 6]).available]));
            %with the default Kish rule the same row fails for both reasons
            P.sensitivity.kish_fraction_min = 0.10;
            rec = psyrat_gamma_difftrt_sensitivity(REL,1,P,eng);
            t.verifyEqual(rec.rows(3).reasons,{'kish_low','weight_khat_high'}, ...
                'A row that fails both screens must say both (the typical case of a wide half-t row).');
            %a table made from a record with planted weights is never complete
            T = psyrat_gamma_difftrt_sensitivity_table(REL,1,[],rec,struct('policy',P));
            t.verifyEqual(T.status,'test_override');
            t.verifyFalse(T.complete);
        end

        function testCellRulesFireOneAtATime(t)
            %Failure mode: a cell hidden for a reason that is not its own, or
            %shown although one rule fails. Each block moves the other rules
            %out of the way through the policy and checks that every cell of
            %an alternative row carries exactly the one reason, keeps its
            %numbers, and prints the text; and that the fitted row is shown
            %regardless.
            REL = localResult(t,'D');
            %A policy under which no cell rule and no row screen can fail
            %for a finite diagnostic: each block below restores one rule.
            base = localPolicy();
            lax = base;
            lax.sensitivity.kish_fraction_min = 0;
            lax.sensitivity.weight_khat_max = Inf;
            lax.sensitivity.influence_khat_max = Inf;
            lax.sensitivity.ess_endpoint_min = 0;
            lax.gate.bounded.mcse_abs_max = Inf;
            lax.gate.positive.mcse_rel_mean_max = Inf;
            lax.gate.positive.mcse_rel_sd_max = Inf;
            T0 = localOverrideTable(REL,lax,[]);
            for j = 1:7
                t.assertTrue(T0.rows(j).available,strjoin(T0.rows(j).reasons,'; '));
                for c = 1:15
                    t.verifyEqual(T0.rows(j).cells(c).reasons,{}, ...
                        sprintf('Control: row %d, %s should pass every relaxed rule.', ...
                        j,T0.rows(j).cells(c).name));
                end
            end

            %(1) endpoint effective sample size: a minimum no cell can reach
            P = lax;
            P.sensitivity.ess_endpoint_min = 1e9;
            T = localOverrideTable(REL,P,[]);
            localVerifyCellReason(t,T,T0,@(cl) {'ess_endpoint_low'},'endpoint');

            %(2) the standard error: tolerances of zero
            P = lax;
            P.gate.bounded.mcse_abs_max = 0;
            P.gate.positive.mcse_rel_mean_max = 0;
            P.gate.positive.mcse_rel_sd_max = 0;
            T = localOverrideTable(REL,P,[]);
            localVerifyCellReason(t,T,T0,@localMcseReasons,'standard error');

            %(3) k of the influence values, at the policy's own maximum:
            %planted weights with a Pareto tail of shape 1.2 on alternative 2
            %(the tail of the absolute influence values is then the tail of
            %the weights; with stand-in cell values the Python estimate of k
            %is 1.15 or more, design_evidence.txt, part 5). Every cell of
            %that row fails for k and only for k; the other rows are, cell
            %for cell, what they are without the planted weights.
            P = lax;
            P.sensitivity.influence_khat_max = base.sensitivity.influence_khat_max;
            eng = struct('logw_factor',zeros(4000,6));
            Tb = localOverrideTable(REL,P,eng);              %zeros: no planted weights
            eng.logw_factor(:,2) = 1.2*localExponential(t,4000);
            T = localOverrideTable(REL,P,eng);
            t.assertTrue(T.rows(3).available,strjoin(T.rows(3).reasons,'; '));
            for c = 1:15
                cell_ = T.rows(3).cells(c);
                t.verifyEqual(cell_.reasons,{'influence_khat_high'},cell_.name);
                t.verifyEqual(cell_.khat_class,'at_or_above_maximum',cell_.name);
                t.verifyEqual(cell_.text,'not estimable by reweighting (influence_khat_high)');
                t.verifyFalse(cell_.available);
                t.verifyGreaterThan(cell_.khat_influence,P.sensitivity.influence_khat_max);
            end
            for j = [1 2 4 5 6 7]
                t.verifyTrue(isequaln(T.rows(j),Tb.rows(j)), ...
                    sprintf('Row %d changed although its weights did not.',j));
            end
        end

        function testConstantUpperEndpointIndicatorIsUnavailable(t)
            %Failure mode (Sol u08b-1): a cell shown as available although its
            %upper endpoint is a single draw. At CI = 0.99 the weighted upper
            %endpoint is the largest value of the cell as soon as the draw
            %that holds it carries at least 1% of the normalized weight (its
            %plotting position 1 - wn/2 is then at or below 0.995). Every
            %draw of positive weight is then at or below the endpoint, the
            %indicator is constant, and the precision of the endpoint cannot
            %be measured. Before the fix the fraction was sum(wn), which
            %rounds to 1 within a few units in the last place; the series
            %below - F was that residue times the weights, and the ESS came
            %out near 1e15 (the cell was shown) or negative (wrong reason).
            %PLANTED: 3% of the normalized weight on one draw of alternative 5
            %(half-normal 0.10), the draw with the largest value of the
            %positive cell occasion.event1. LOWER CONTROL: the same share on
            %the draw with the smallest value of that cell in alternative 6
            %(half-normal 0.05). The lower indicator cannot be constant (that
            %draw is always at or below the lower endpoint), so it must stay
            %MEASURED, and an endpoint resting on one draw of 3% of the weight
            %must fail as low (expected ESS about 1/(F(1 - F)), near 34).
            %Every rule except the endpoint rule is moved out of the way
            %through the policy, so the endpoint rule alone decides.
            REL = localResult(t,'D');
            base = localPolicy();
            lax = base;                    %ess_endpoint_min keeps its number
            lax.sensitivity.kish_fraction_min = 0;
            lax.sensitivity.weight_khat_max = Inf;
            lax.sensitivity.influence_khat_max = Inf;
            lax.gate.bounded.mcse_abs_max = Inf;
            lax.gate.positive.mcse_rel_mean_max = Inf;
            lax.gate.positive.mcse_rel_sd_max = Inf;
            sel = struct('CI',0.99);
            c = find(strcmp({base.sensitivity.quantities.name},'occasion.event1'));
            t.assertNumElements(c,1);
            t.assertEqual(base.sensitivity.quantities(c).class,'positive');
            jU = 5;                        %alternative of the upper case
            jL = 6;                        %alternative of the lower control
            N = 4000;

            %(1) Without planted weights: the per-draw values of the cell in
            %the two rows. They do not depend on the weights: the redraw uses
            %the stored uniforms only, and planted log weights are added
            %after it (psyrat_gamma_difftrt_sensitivity, step g).
            rec0 = psyrat_gamma_difftrt_sensitivity(REL,1,lax,struct('logw_factor',zeros(N,6)));
            t.assertEqual(rec0.status,'computed',strjoin(rec0.reasons,'; '));
            T0 = psyrat_gamma_difftrt_sensitivity_table(REL,1,sel,rec0, ...
                struct('policy',lax,'return_draws',true));
            t.assertEqual(T0.status,'test_override',strjoin(T0.reasons,'; '));
            t.assertTrue(T0.rows(jU+1).available && T0.rows(jL+1).available);
            [~,iU] = max(T0.rows(jU+1).cells(c).draws);
            [~,iL] = min(T0.rows(jL+1).cells(c).draws);

            %(2) The planted log weights. The engine adds the factor to its
            %log weights (rec0.logw + 0 is the engine's own), and the table
            %forms w = exp(lw - max(lw)) and wn = w/sum(w); the same is done
            %here. The share is taken from a short list so that sum(wn) is
            %NOT exactly 1: with a sum of exactly 1 the code before the fix
            %happened to give an unavailable ESS too, and this test could
            %not have failed on it.
            f = zeros(N,6);
            f(iL,jL) = localPlant(rec0.logw(:,jL),iL,0.03);
            found = false;
            for share = [0.03 0.031 0.032 0.033 0.034 0.035 0.036 0.037]
                f(iU,jU) = localPlant(rec0.logw(:,jU),iU,share);
                lw = rec0.logw(:,jU) + f(:,jU);
                w = exp(lw - max(lw));
                wn = w/sum(w);
                if sum(wn) ~= 1
                    found = true;
                    break
                end
            end
            t.assertTrue(found,['Test design: no planted share in the list gives a sum of ' ...
                'normalized weights other than 1; extend the list.']);
            rec = psyrat_gamma_difftrt_sensitivity(REL,1,lax,struct('logw_factor',f));
            t.assertEqual(rec.status,'computed',strjoin(rec.reasons,'; '));
            T = psyrat_gamma_difftrt_sensitivity_table(REL,1,sel,rec, ...
                struct('policy',lax,'return_draws',true));
            t.assertEqual(T.status,'test_override',strjoin(T.reasons,'; '));
            t.assertTrue(T.rows(jU+1).available,strjoin(T.rows(jU+1).reasons,'; '));
            t.assertTrue(T.rows(jL+1).available,strjoin(T.rows(jL+1).reasons,'; '));

            %(3) The upper case.
            u = T.rows(jU+1).cells(c);
            t.assertGreaterThanOrEqual(u.weights(iU),0.01,'Precondition: the top draw holds 1% of the weight.');
            t.assertNotEqual(sum(u.weights),1,'Precondition: sum(wn) differs from 1 by rounding.');
            t.assertEqual(u.draws(iU),max(u.draws),'Precondition: the planted draw holds the largest value.');
            t.verifyEqual(u.estimate(3),max(u.draws),'The upper endpoint is the top draw.');
            t.verifyEqual(u.fraction_upper,1,'A constant indicator has a fraction of exactly 1.');
            t.verifyTrue(isnan(u.se_fraction_upper));
            t.verifyTrue(isnan(u.ess_upper), ...
                sprintf('The ESS of a constant indicator must be unavailable, not %g.',u.ess_upper));
            t.verifyFalse(u.c_ess_upper);
            t.verifyEqual(u.reasons,{'ess_endpoint_unavailable'});
            t.verifyFalse(u.available,'An endpoint that is one draw was shown.');
            t.verifyTrue(all(isnan(u.printed)));
            t.verifyEqual(u.text,'not estimable by reweighting (ess_endpoint_unavailable)');
            %its lower endpoint is interior and measured as before
            t.verifyGreaterThan(u.fraction_lower,0);
            t.verifyLessThan(u.fraction_lower,1);

            %(4) The lower control: one draw holds the lower endpoint; the
            %indicator varies, so the ESS is measured, and it is low.
            l = T.rows(jL+1).cells(c);
            t.assertGreaterThanOrEqual(l.weights(iL),0.01,'Precondition: the bottom draw holds 1% of the weight.');
            t.verifyEqual(l.estimate(2),min(l.draws),'The lower endpoint is the bottom draw.');
            t.verifyEqual(l.fraction_lower,sum(l.weights(l.draws <= l.estimate(2))),'RelTol',1e-12);
            t.verifyLessThan(l.fraction_lower,1);
            t.verifyTrue(isfinite(l.ess_lower) && isfinite(l.se_fraction_lower), ...
                'A varying lower indicator must be measured, not declared unavailable.');
            t.verifyLessThan(l.ess_lower,lax.sensitivity.ess_endpoint_min);
            t.verifyFalse(l.c_ess_lower);
            t.verifyFalse(l.available);

            %(5) The fitted row (unit weights) is untouched: it does not
            %depend on the planted weights, and at this width its upper
            %indicator varies (type-5 quantile below the largest draw), so
            %the fix does not apply to it.
            t.verifyTrue(isequaln(T.rows(1),T0.rows(1)),'The fitted row changed.');
            fr = T.rows(1).cells(c);
            t.verifyGreaterThan(fr.fraction_upper,0);
            t.verifyLessThan(fr.fraction_upper,1);
            t.verifyTrue(fr.available,'The fitted row is always shown.');
        end

        function testQuadratureFailureFailsEveryRowForThatReasonAlone(t)
            %(a) The engine's correlation grid cut at exp(-0.5) of its peak:
            %the outermost shell then holds about 2% of every cell (the
            %engine's own test). (b) The policy's tolerance set to 1e-30:
            %the rule follows the policy's number. (c) One draw whose
            %occasion effects are exactly collinear: the engine refuses it
            %(numerically singular), and one refused draw fails every row.
            REL = localResult(t,'D');
            P = localPolicy();
            rec = psyrat_gamma_difftrt_sensitivity(REL,1,P,struct('opts',struct('L_u',0.5)));
            t.assertEqual(rec.status,'computed',strjoin(rec.reasons,'; '));
            for j = 1:6
                t.verifyFalse(rec.rows(j).available);
                t.verifyEqual(rec.rows(j).reasons,{'quadrature_failed:4000'});
                t.verifyTrue(rec.rows(j).c_kish && rec.rows(j).c_weight_khat);
            end
            t.verifyGreaterThan(min(rec.quad.max_shell),1e-3);

            Q = P;
            Q.sensitivity.quadrature_shell_max = 1e-30;
            rec = psyrat_gamma_difftrt_sensitivity(REL,1,Q);
            t.verifyEqual(rec.quad.tol_shell,1e-30);
            t.verifyFalse(any([rec.rows.available]));
            t.verifyTrue(all(arrayfun(@(r) strncmp(r.reasons{1},'quadrature_failed',17),rec.rows)));

            R = REL;
            r = R.out.r_occ{1};
            r(17,2,:) = 2*r(17,1,:);            %occasion 2 = twice occasion 1
            R.out.r_occ{1} = r;
            rec = psyrat_gamma_difftrt_sensitivity(R,1,P);
            t.assertEqual(rec.status,'computed',strjoin(rec.reasons,'; '));
            t.verifyEqual(rec.quad.n_unusable,1);
            t.verifyEqual(double(rec.quad.draw_reason(17)),4);
            for j = 1:6
                t.verifyFalse(rec.rows(j).available);
                t.verifyTrue(ismember('quadrature_unusable_draws:1',rec.rows(j).reasons));
            end
        end

        function testInfluenceKClassIsRecordedOnBothSidesAndHidesNothing(t)
            %Ruling 2: the validation gates below one bound, the product
            %prints up to another. Every computed cell of every row, the
            %fitted row included (the "refit side" when the table is made
            %for a direct refit), must carry a k and the class the policy's
            %two numbers give it; and moving the validation bound must move
            %the class and nothing else.
            T = localTable(t,'D','default',struct(),false);
            P = localPolicy();
            lo = P.sensitivity.validation_influence_khat_max;
            hi = P.sensitivity.influence_khat_max;
            n = 0;
            for j = 1:7
                for c = 1:numel(T.rows(j).cells)
                    cell_ = T.rows(j).cells(c);
                    k = cell_.khat_influence;
                    if ~isfinite(k)
                        want = 'unavailable';
                    elseif ~(k < hi)
                        want = 'at_or_above_maximum';
                    elseif k < lo
                        want = 'below_validation_bound';
                    else
                        want = 'printed_not_gated';
                    end
                    t.verifyEqual(cell_.khat_class,want,cell_.name);
                    n = n + 1;
                end
            end
            t.verifyEqual(n,7*15,'Every row of result D should have its fifteen cells.');
            %the fitted row has unit weights: its influence values are the
            %centered draws, and their k is finite
            t.verifyTrue(all(isfinite([T.rows(1).cells.khat_influence])));

            %Move the validation bound up to the product's maximum: every
            %cell that was printed without being gated is now below the
            %bound, and nothing else about any cell changes.
            REL = localResult(t,'D');
            Q = P;
            Q.sensitivity.validation_influence_khat_max = hi;
            T2 = localOverrideTable(REL,Q,[]);
            for j = 1:7
                for c = 1:15
                    a = T.rows(j).cells(c); b = T2.rows(j).cells(c);
                    t.verifyEqual(b.available,a.available,a.name);
                    t.verifyTrue(isequaln(b.printed,a.printed),a.name);
                    t.verifyTrue(isequaln(b.khat_influence,a.khat_influence),a.name);
                    if strcmp(a.khat_class,'printed_not_gated')
                        t.verifyEqual(b.khat_class,'below_validation_bound',a.name);
                    else
                        t.verifyEqual(b.khat_class,a.khat_class,a.name);
                    end
                end
            end
            %And down to zero: only cells with a negative k stay below it.
            Q.sensitivity.validation_influence_khat_max = 0;
            T3 = localOverrideTable(REL,Q,[]);
            for j = 1:7
                for c = 1:15
                    a = T.rows(j).cells(c); b = T3.rows(j).cells(c);
                    t.verifyEqual(b.available,a.available,a.name);
                    if strcmp(a.khat_class,'below_validation_bound') && a.khat_influence >= 0
                        t.verifyEqual(b.khat_class,'printed_not_gated',a.name);
                    else
                        t.verifyEqual(b.khat_class,a.khat_class,a.name);
                    end
                end
            end
        end

        function testGateRulingOnTailKDoesNotReachTheSensitivityCells(t)
            %REGRESSION for owner ruling 1 of 2026-11-20 (policy version 4).
            %That ruling changed what a tail-k crossing does to a GATED
            %QUANTITY OF THE FIT: its mean is marked "not certified" and the
            %fit's gate no longer fails for it. It did not change the
            %sensitivity cells, whose rule is its own sentence of the
            %specification (section 6, "Product-side availability"): a cell
            %is unavailable if "the k of the absolute centered influence
            %values of its mean is 0.5 or more or unavailable". This test
            %would fail if the gate's new rule leaked into the cells.

            %(1) The number is still 0.5, and still the gate's number.
            installed = psyrat_gamma_difftrt_policy();
            t.verifyEqual(installed.sensitivity.influence_khat_max,0.5);
            t.verifyEqual(installed.sensitivity.influence_khat_max, ...
                installed.gate.positive.khat_max);
            t.verifyEqual(installed.version,4);

            %(2) "0.5 OR MORE": a cell whose influence k EQUALS the maximum
            %is unavailable, and one whose k is below it is shown. Through
            %the policy seam the maximum is placed exactly on the k of one
            %cell, with every other rule moved out of the way (the policy of
            %testCellRulesFireOneAtATime), so that the comparison is made at
            %equality whatever the fixture's values are.
            REL = localResult(t,'D');
            lax = localPolicy();
            lax.sensitivity.kish_fraction_min = 0;
            lax.sensitivity.weight_khat_max = Inf;
            lax.sensitivity.influence_khat_max = Inf;
            lax.sensitivity.ess_endpoint_min = 0;
            lax.gate.bounded.mcse_abs_max = Inf;
            lax.gate.positive.mcse_rel_mean_max = Inf;
            lax.gate.positive.mcse_rel_sd_max = Inf;
            T0 = localOverrideTable(REL,lax,[]);
            k0 = T0.rows(2).cells(1).khat_influence;
            t.assertTrue(isfinite(k0),'Fixture control: the cell has an estimated influence k.');
            P = lax;
            P.sensitivity.influence_khat_max = k0;
            T = localOverrideTable(REL,P,[]);
            at = T.rows(2).cells(1);
            t.verifyEqual(at.khat_influence,k0);
            t.verifyFalse(at.available,'A cell with k equal to the maximum must be unavailable.');
            t.verifyEqual(at.reasons,{'influence_khat_high'});
            t.verifyEqual(at.khat_class,'at_or_above_maximum');
            t.verifyEqual(at.text,'not estimable by reweighting (influence_khat_high)');
            t.verifyTrue(all(isnan(at.printed)));
            %Every cell of every alternative row follows the same strict
            %comparison, and none is merely "marked": below the maximum it is
            %shown, at or above it it is not.
            nbelow = 0;
            nabove = 0;
            for j = 2:7
                t.assertTrue(T.rows(j).available,strjoin(T.rows(j).reasons,'; '));
                for c = 1:15
                    cell_ = T.rows(j).cells(c);
                    below = cell_.khat_influence < k0;
                    t.verifyEqual(cell_.available,below,cell_.name);
                    if below
                        t.verifyEqual(cell_.reasons,{},cell_.name);
                        nbelow = nbelow + 1;
                    else
                        t.verifyEqual(cell_.reasons,{'influence_khat_high'},cell_.name);
                        nabove = nabove + 1;
                    end
                end
            end
            t.verifyGreaterThanOrEqual(nabove,1);
            %One unit in the last place above that k: the same cell is shown.
            P.sensitivity.influence_khat_max = k0 + eps(k0);
            T1 = localOverrideTable(REL,P,[]);
            t.verifyTrue(T1.rows(2).cells(1).available);
            t.verifyEqual(T1.rows(2).cells(1).reasons,{});

            %(3) The gate's list of marks plays no part in the cells: with
            %the list emptied the table is, cell for cell, the same.
            P.sensitivity.influence_khat_max = k0;
            Q = P;
            Q.gate.mean_not_certified_reasons = {};
            T2 = localOverrideTable(REL,Q,[]);
            t.verifyTrue(isequaln(T2.rows,T.rows), ...
                'The sensitivity cells changed with the gate''s list of tail-k marks.');

            %(4) Neither sensitivity file reads that list.
            for f = {'psyrat_gamma_difftrt_sensitivity.m','psyrat_gamma_difftrt_sensitivity_table.m'}
                text = fileread(fullfile(t.projectRoot(),'subroutines','calculation',f{1}));
                code = localCodeWithoutComments(text);
                t.verifyEmpty(strfind(code,'mean_not_certified'), ...
                    [f{1} ' reads the gate''s list of tail-k marks.']);
            end
        end
    end

    % =====================================================================
    % Constant weights, the engine check of an identical prior, the
    % descriptive comparison, and the stored qualification of the fit
    % =====================================================================
    methods (Test)

        function testConstantWeightsPassOnlyForTheIdenticalPrior(t)
            %Failure mode: a broken engine (or a mixed-up prior list) that
            %returns equal log weights for an alternative that is NOT the
            %fitted prior. Unit weights with a redraw would be the unweighted
            %shortcut, and the row would look perfect (Kish 100%). Planted
            %here by adding the negative of the engine's own log weights of
            %alternative 4, which gives exact zeros.
            REL = localResult(t,'D');
            base = localRecord(t,'D');
            P = localPolicy();
            eng = struct('logw_factor',zeros(base.ndraws,6));
            eng.logw_factor(:,4) = -base.logw(:,4);
            rec = psyrat_gamma_difftrt_sensitivity(REL,1,P,eng);
            t.assertEqual(rec.status,'computed',strjoin(rec.reasons,'; '));
            t.verifyEqual(rec.logw(:,4),zeros(base.ndraws,1));
            row = rec.rows(4);
            t.verifyTrue(row.weights_constant);
            t.verifyFalse(row.identical_to_fitted);
            t.verifyFalse(row.available);
            t.verifyEqual(row.reasons,{'weights_constant_not_identical'});
            t.verifyTrue(row.c_quadrature && row.c_kish && ~row.c_weight_khat);
            t.verifyEqual(row.kish_fraction,1);
            t.verifyTrue(all([rec.rows([1 2 3 5 6]).available]));
            T = psyrat_gamma_difftrt_sensitivity_table(REL,1,[],rec,struct('policy',P));
            t.verifyFalse(T.rows(5).available);
            t.verifyEmpty(T.rows(5).cells);
            t.verifyEqual(T.rows(5).text, ...
                'not estimable by reweighting (weights_constant_not_identical)');
            %The identity row is the one case in which equal weights pass.
            same = localRecord(t,'Dcustom');
            t.verifyTrue(same.rows(2).weights_constant && same.rows(2).identical_to_fitted);
            t.verifyTrue(same.rows(2).available);
        end

        function testEngineColumnsOfAnIdenticalPriorAgree(t)
            %A check of the ENGINE, kept apart from the identity row (whose
            %zeros are written by the record): for an alternative that is
            %the fitted prior the engine's own log weights must be zero. The
            %record keeps their largest absolute value; it is exactly 0 when
            %the two quadrature columns agree bit for bit (they do in the
            %Python port), and the row fails closed above the policy's
            %tolerance for a log weight.
            rec = localRecord(t,'Dcustom');
            t.assertEqual(rec.status,'computed',strjoin(rec.reasons,'; '));
            t.verifyEqual(rec.quad.identical_logw_max_abs(2),0, ...
                'The engine returned different log m for one and the same prior.');
            t.verifyTrue(all(isnan(rec.quad.identical_logw_max_abs([1 3 4 5 6]))));
            t.verifyTrue(all(rec.quad.identical_ok));
            %and directly, without the record: fitted prior listed twice
            REL = localResult(t,'Dcustom');
            r = REL.out.r_occ{1};
            S11 = sum(r(:,:,1).^2,2); S22 = sum(r(:,:,2).^2,2); S12 = sum(r(:,:,1).*r(:,:,2),2);
            priors = psyrat_gamma_difftrt_sensitivity('prior_list',REL,localPolicy());
            E = psyrat_gamma_difftrt_occ_marginal([S11 S22 S12],2, ...
                rmfield(priors([1 3]),{'label','role'}),[]);
            t.verifyTrue(isequal(E.logw,zeros(size(E.logw))), ...
                'Two columns of the engine for one prior are not equal bit for bit.');
            %No identical alternative under the default prior: nothing to check.
            d = localRecord(t,'D');
            t.verifyTrue(all(isnan(d.quad.identical_logw_max_abs)));
            t.verifyTrue(all(d.quad.identical_ok));
        end

        function testFittedRedrawComparisonSeparatesAHeldAndABrokenPremise(t)
            %The record compares the stored occasion SDs and correlation
            %with their redraw under the fitted prior. If each stored draw
            %of the occasion effects is an exact conditional draw the two
            %have the same distribution. Result K is built so that this
            %holds exactly (theta and the effects are joint draws of the
            %prior and the model). Result Kbroken is K with the stored
            %occasion SDs multiplied by 1.25, which breaks it for the two
            %SDs and leaves the correlation alone. Port (design_evidence.txt,
            %part 7): held, absolute z of at most 2.2 over 36 values; broken,
            %29 to 31 for the two means and 11 to 14 for the upper fractions.
            %The statistic is RECORDED. It is not a verdict and hides nothing.
            held = localRecord(t,'K');
            broken = localRecord(t,'Kbroken');
            t.assertEqual(held.status,'computed',strjoin(held.reasons,'; '));
            t.assertEqual(broken.status,'computed',strjoin(broken.reasons,'; '));
            h = held.fitted_redraw_comparison_descriptive;
            b = broken.fitted_redraw_comparison_descriptive;
            t.assertTrue(h.available,h.reason);
            t.assertTrue(b.available,b.reason);
            t.verifyFalse(h.is_a_verdict);
            t.verifyEqual(h.parameters,{'sd_occ_1','sd_occ_2','cor_o'});
            t.verifyEqual(size(h.z_paired),[3 3]);
            t.verifyEqual(h.probabilities,[0.025 0.975],'AbsTol',1e-15);
            %held: a two-sided normal tail beyond 4.5 has probability 7e-6;
            %nine values
            t.verifyLessThanOrEqual(max(abs(h.z_paired(:))),4.5, ...
                sprintf('Premise holds by construction, yet z_paired reaches %.1f.', ...
                max(abs(h.z_paired(:)))));
            t.verifyTrue(all(isfinite(h.z_separate(:))));
            %the recorded means are the means
            REL = localResult(t,'K');
            sd = cell2mat(REL.out.sd_occ{1});
            t.verifyEqual(h.stored(1:2,1)',mean(sd,1),'RelTol',1e-12);
            t.verifyEqual(h.redraw(:,1)',mean(held.theta_fitted_redraw,1),'RelTol',1e-12);
            t.verifyEqual(h.difference,h.stored - h.redraw,'AbsTol',1e-12);
            %broken: the two SD means stand far out; the correlation, which
            %was not touched, has the statistics it had
            t.verifyGreaterThan(min(abs(b.z_paired(1:2,1))),15, ...
                sprintf('A 25%% error in the stored SDs gives z of only %.1f and %.1f.', ...
                b.z_paired(1,1),b.z_paired(2,1)));
            t.verifyGreaterThan(min(abs(b.z_paired(1:2,3))),5);
            t.verifyTrue(isequaln(b.z_paired(3,:),h.z_paired(3,:)));
            %and it decides nothing: the redraw and every row screen are the
            %same for the two results, and no reason mentions the comparison
            t.verifyTrue(isequaln(broken.theta_fitted_redraw,held.theta_fitted_redraw));
            t.verifyTrue(isequaln(broken.rows,held.rows));
            t.verifyTrue(isequaln(broken.logw,held.logw));
            %the table exposes the record's comparison unchanged
            T = localTable(t,'K','default',struct(),false);
            t.verifyTrue(isequaln(T.fitted_redraw_comparison_descriptive,h));
            %without chain order there is no comparison, and still a record
            R = REL;
            R.out.draw_index{1}.verified = false;
            none = psyrat_gamma_difftrt_sensitivity(R,1,localPolicy());
            t.verifyEmpty(none.fitted_redraw_comparison_descriptive);
        end

        function testStoredFitQualificationIsCopiedAndDecidesNothing(t)
            %The table carries the stored qualification of the fit when the
            %result has one, copied unchanged, so that a display can show
            %the rows together with it. Nothing depends on it: the same
            %table comes out with it, without it, and with an unqualified one.
            T0 = localTable(t,'D','default',struct(),false);
            t.verifyFalse(T0.fit_qualification_present);
            t.verifyEmpty(T0.fit_qualification_as_stored);
            REL = localResult(t,'D');
            rec = localRecord(t,'D');
            [P,installed] = localPolicy();
            opts = struct('return_draws',false);
            if ~installed; opts.policy = P; end
            Q = struct('qualified',false,'analysis15',struct('passed',false,'codes',{{'rhat'}}), ...
                'label_precluded_by',{{'gate_not_passed'}});
            R = REL;
            R.out.conv.gamma_difftrt_qualification = Q;
            T1 = psyrat_gamma_difftrt_sensitivity_table(R,1,struct(),rec,opts);
            t.verifyTrue(T1.fit_qualification_present);
            t.verifyTrue(isequaln(T1.fit_qualification_as_stored,Q));
            t.verifyEqual(T1.status,T0.status);
            t.verifyTrue(isequaln(T1.rows,T0.rows),'The stored qualification changed a row.');
            %also carried when there is no table to show
            T2 = psyrat_gamma_difftrt_sensitivity_table(R,1,[],[],opts);
            t.verifyEqual(T2.status,'record_missing');
            t.verifyTrue(isequaln(T2.fit_qualification_as_stored,Q));
            %a malformed conv field is ignored, not an error
            R.out.conv = 'text';
            T3 = psyrat_gamma_difftrt_sensitivity_table(R,1,[],[],opts);
            t.verifyFalse(T3.fit_qualification_present);
        end
    end

    % =====================================================================
    % Chain order
    % =====================================================================
    methods (Test)

        function testChainOrderDecidesTheStandardErrors(t)
            %Failure mode: standard errors formed in the stored (shuffled)
            %order. Result Dar1 has an autocorrelated intercept of event 1
            %(the fixture's signed_ar1 column, 1.2 + 0.05 times an AR(1)
            %series with coefficient 0.95, whose mean has an effective
            %sample size of 78 in 4,000 draws by R package posterior) and
            %constant stored occasion SDs and correlation, so the occasion
            %component of event 1 at the reference profile, which is
            %proportional to exp(2*intercept), is autocorrelated through the
            %intercept. Its standard error in chain order must be much
            %larger than under a forged index that takes the stored order
            %for chain order (expected ratio about 7, the root of 4000/78;
            %required: 3), while the estimate is the same. The fitted row is
            %used because it does not depend on the uniforms, which do
            %change with the index.
            REL = localResult(t,'Dar1');
            p0 = REL.out.draw_index{1}.perm;
            n = numel(p0);
            t.assertNotEqual(double(p0(:)),(1:n)');
            T = localTable(t,'Dar1','default',struct(),false);
            t.assertEqual(T.status,localExpectedStatus(),strjoin(T.reasons,'; '));
            F = REL;
            F.out.draw_index{1}.perm = reshape(cast(1:n,'like',p0),size(p0));   %forged: identity
            [P,installed] = localPolicy();
            if installed
                recF = psyrat_gamma_difftrt_sensitivity(F,1);
                TF = psyrat_gamma_difftrt_sensitivity_table(F,1,[],recF);
            else
                recF = psyrat_gamma_difftrt_sensitivity(F,1,P);
                TF = psyrat_gamma_difftrt_sensitivity_table(F,1,[],recF,struct('policy',P));
            end
            t.assertEqual(recF.status,'computed',strjoin(recF.reasons,'; '));
            a = T.rows(1).cells(7);       %occasion.event1
            b = TF.rows(1).cells(7);
            t.assertEqual(a.name,'occasion.event1');
            t.verifyTrue(isequal(a.estimate,b.estimate),'The estimate does not depend on the order.');
            t.verifyGreaterThan(a.mcse,3*b.mcse, ...
                'Treating shuffled draws as chain order hides the autocorrelation.');
            %the record made under the forged index does not serve the real result
            Tx = localTableWith(REL,recF);
            t.verifyEqual(Tx.status,'record_stale');
            t.verifyTrue(ismember('record_stale:stored_perm',Tx.reasons));
        end

        function testMissingOrUnverifiedIndexIsNeverAStandardError(t)
            %No draw index, or one the capture did not verify: the record
            %says so and no row is available; with an index that lost its
            %verification after the record was made, the fitted row is still
            %the main table, every alternative row is unavailable for chain
            %order, and no cell diagnostic is reported.
            REL = localResult(t,'D');
            P = localPolicy();
            R = REL;
            R.out.draw_index{1}.verified = false;
            rec = psyrat_gamma_difftrt_sensitivity(R,1,P);
            t.verifyEqual(rec.status,'unavailable');
            t.verifyEqual(rec.reasons,{'chain_order_unavailable:index_unverified'});
            R2 = REL;
            R2.out = rmfield(R2.out,'draw_index');
            rec2 = psyrat_gamma_difftrt_sensitivity(R2,1,P);
            t.verifyEqual(rec2.status,'unavailable');
            t.verifyTrue(strncmp(rec2.reasons{1},'chain_order_unavailable',23));
            %a stored-order result whose index the capture could not verify
            U = PsyRATGammaGateFixture.build('StoreUnpermuted',true);
            U.out.nocc(1) = 2; U.seed = 12345; U.priors = psyrat_default_priors();
            t.assertFalse(U.out.draw_index{1}.available, ...
                'Fixture control: the capture should not verify this index.');
            rec3 = psyrat_gamma_difftrt_sensitivity(U,1,P);
            t.verifyEqual(rec3.status,'unavailable');
            t.verifyEqual(rec3.reasons,{'chain_order_unavailable:index_unavailable'});

            good = localRecord(t,'D');
            T = localTableWith(R,good);
            t.verifyTrue(T.rows(1).available);
            t.verifyTrue(all(isfinite(T.rows(1).cells(1).printed)));
            t.verifyTrue(isnan(T.rows(1).cells(1).mcse));
            for j = 2:7
                t.verifyFalse(T.rows(j).available);
                t.verifyEqual(T.rows(j).reasons,{'chain_order_unavailable:index_unverified'});
                t.verifyEmpty(T.rows(j).cells);
            end
        end
    end

    % =====================================================================
    % Results that cannot have rows
    % =====================================================================
    methods (Test)

        function testResultsWithoutOccasionEffectsPriorsOrSeedHaveNoAvailableRow(t)
            %Failure mode: a table that looks complete for a result that
            %lacks what the rows need. Each damage gives its own reason, in
            %the record and in every one of the seven rows of the table.
            REL = localResult(t,'D');
            P = localPolicy();
            cases = cell(0,3);
            R = REL; R.out = rmfield(R.out,'r_occ');
            cases(end+1,:) = {R,'unavailable','occasion_effects_unavailable'};
            R = REL; R.out.r_occ{1} = []; R.out.r_occ_reason{1} = 'absent_in_program';
            cases(end+1,:) = {R,'unavailable','occasion_effects_unavailable:absent_in_program'};
            R = REL; R = rmfield(R,'priors');
            cases(end+1,:) = {R,'unavailable','prior_fields_unavailable'};
            R = REL; R.priors.gamma.dynamic_trt_occ_sd_family = 'cauchy';
            cases(end+1,:) = {R,'unavailable','prior_fields_unavailable'};
            R = REL; R.priors.gamma = rmfield(R.priors.gamma,'dynamic_trt_tail_scale');
            cases(end+1,:) = {R,'unavailable','prior_fields_unavailable'};
            R = REL; R = rmfield(R,'seed');
            cases(end+1,:) = {R,'unavailable','seed_unavailable'};
            R = REL; R.out = rmfield(R.out,{'draw_index','sampler_diag','r_occ'});   %a legacy result
            cases(end+1,:) = {R,'unavailable','occasion_effects_unavailable'};
            R = REL; R.out.nocc(1) = 4;          %the sources of the count disagree
            cases(end+1,:) = {R,'unavailable','occasion_count_inconsistent'};
            for k = 1:size(cases,1)
                R = cases{k,1};
                rec = psyrat_gamma_difftrt_sensitivity(R,1,P);
                t.verifyEqual(rec.status,cases{k,2},sprintf('case %d',k));
                t.verifyTrue(strncmp(rec.reasons{1},cases{k,3},numel(cases{k,3})), ...
                    sprintf('case %d: %s',k,rec.reasons{1}));
                t.verifyEmpty(rec.logw);
                T = localTableWith(R,rec);
                t.verifyFalse(T.complete,sprintf('case %d',k));
                t.verifyEqual(numel(T.rows),7,'No row may be dropped.');
                for j = 1:7
                    t.verifyFalse(T.rows(j).available);
                    t.verifyTrue(strncmp(T.rows(j).text,'not estimable by reweighting (',30));
                    t.verifyNotEmpty(T.rows(j).reasons);
                end
            end
            %no record at all, and a record of another kind
            T = psyrat_gamma_difftrt_sensitivity_table(REL,1,[],[],struct('policy',P));
            t.verifyEqual(T.status,'record_missing');
            t.verifyFalse(T.complete);
            t.verifyEqual(numel(T.rows),7);
            T = localTableWith(REL,struct('status','computed'));
            t.verifyEqual(T.status,'record_stale');
        end

        function testThreeOccasionsAreNotApplicable(t)
            %Under the adopted texts the rows exist for two fitted occasion
            %levels. A third level (here appended to the stored effects, with
            %both counts set to three) is "not applicable", which is not a
            %failure and not a table.
            REL = localResult(t,'D');
            P = localPolicy();
            R = REL;
            r = R.out.r_occ{1};
            R.out.r_occ{1} = cat(2,r,r(:,1,:));
            R.out.nocc(1) = 3;
            R.out.gamma_difftrt_design{1}.NOCC = 3;
            rec = psyrat_gamma_difftrt_sensitivity(R,1,P);
            t.verifyEqual(rec.status,'not_applicable');
            t.verifyEqual(rec.reasons,{'fitted_occasion_levels:3'});
            t.verifyFalse(rec.applicable);
            t.verifyEmpty(rec.logw);
            T = localTableWith(R,rec);
            t.verifyEqual(T.status,'not_applicable');
            t.verifyFalse(T.complete);
            t.verifyFalse(any([T.rows.available]));
            t.verifyTrue(strncmp(T.rows(2).text,'not applicable (',16));
            %another design, and things that are not results
            other = REL; other.family = 'gaussian';
            rec = psyrat_gamma_difftrt_sensitivity(other,1,P);
            t.verifyEqual(rec.status,'not_applicable');
            t.verifyEqual(rec.reasons,{'not_gamma_difftrt'});
            for bad = {[],struct(),42,{},struct('analysis',{'a','b'})}
                rec = psyrat_gamma_difftrt_sensitivity(bad{1},1,P);
                t.verifyEqual(rec.status,'not_applicable');
                T = psyrat_gamma_difftrt_sensitivity_table(bad{1},1,[],[],struct('policy',P));
                t.verifyEqual(T.status,'not_applicable');
                t.verifyFalse(T.complete);
            end
            %Text in the first argument is a service call of the record
            %function; an unknown one returns nothing and says so.
            [nothing,why] = psyrat_gamma_difftrt_sensitivity('text',1,P);
            t.verifyEmpty(nothing);
            t.verifyEqual(why,'unknown_service_call');
            T = psyrat_gamma_difftrt_sensitivity_table('text',1,[],[],struct('policy',P));
            t.verifyEqual(T.status,'not_applicable');
            %a bad stratum, a bad selection: a status, not an error
            rec = psyrat_gamma_difftrt_sensitivity(REL,7,P);
            t.verifyEqual(rec.status,'unavailable');
            good = localRecord(t,'D');
            T = psyrat_gamma_difftrt_sensitivity_table(REL,1,struct('ngrid',5),good,struct('policy',P));
            t.verifyEqual(T.status,'bad_selection');
            T = psyrat_gamma_difftrt_sensitivity_table(REL,9,[],good,struct('policy',P));
            t.verifyEqual(T.status,'bad_selection');
        end

        function testStaleRecordIsNeverPresentedAsComplete(t)
            %Failure mode: a record applied to draws, a prior, a seed or a
            %policy other than its own. Each change after the record was made
            %must give 'record_stale' with what changed, and seven
            %unavailable rows.
            REL = localResult(t,'D');
            rec = localRecord(t,'D');
            P = localPolicy();
            changed = cell(0,2);
            R = REL; v = cell2mat(R.out.sd_occ{1}); v(5,1) = v(5,1)*1.01;
            R.out.sd_occ{1} = num2cell(v);
            changed(end+1,:) = {R,'record_stale:stored_sd_occ'};
            R = REL; v = R.out.r_occ{1}; v(9,1,2) = v(9,1,2) + 1e-6; R.out.r_occ{1} = v;
            changed(end+1,:) = {R,'record_stale:stored_r_occ'};
            R = REL; R.seed = REL.seed + 1;
            changed(end+1,:) = {R,'record_stale:seed'};
            R = REL; R.priors.gamma.dynamic_trt_occ_sd_scale = 0.2;
            changed(end+1,:) = {R,'record_stale:priors'};
            R = REL; R.priors.gamma.lkj = 2;
            changed(end+1,:) = {R,'record_stale:priors'};
            for k = 1:size(changed,1)
                T = psyrat_gamma_difftrt_sensitivity_table(changed{k,1},1,[],rec,struct('policy',P));
                t.verifyEqual(T.status,'record_stale',sprintf('case %d',k));
                t.verifyTrue(ismember(changed{k,2},T.reasons),strjoin(T.reasons,'; '));
                t.verifyFalse(T.complete);
                t.verifyFalse(any([T.rows.available]));
                t.verifyEqual(numel(T.rows),7);
            end
            %another policy version, another number of the policy
            Q = P; Q.version = P.version + 1;
            T = psyrat_gamma_difftrt_sensitivity_table(REL,1,[],rec,struct('policy',Q));
            t.verifyEqual(T.status,'record_stale');
            t.verifyTrue(ismember('record_stale:policy',T.reasons));
            Q = P; Q.sensitivity.kish_fraction_min = 0.2;
            T = psyrat_gamma_difftrt_sensitivity_table(REL,1,[],rec,struct('policy',Q));
            t.verifyTrue(ismember('record_stale:policy',T.reasons));
            %the closure hash is empty on purpose and is never read as verified
            t.verifyEmpty(rec.summary_closure_hash);
            T = localTable(t,'D','default',struct(),false);
            t.verifyFalse(T.closure_hash_verified);
        end

        function testRecordWhoseContentsChangedIsStale(t)
            %Failure mode (Sol u08b-2): a record whose redraws, log weights,
            %row screens or identity flags were changed after it was made
            %(a damaged file, a partial merge, a hand edit) still gives a
            %table. The bindings check only the SHAPES of the redraws and the
            %log weights, and the row screens are reused from the record, so
            %before the content digest such a record gave a table as if it
            %were the record of the result. Each change below must give
            %'record_stale' with 'record_stale:content' and seven unavailable
            %rows. The table is made through the POLICY seam only
            %(localTableWith), which must not skip the content check.
            REL = localResult(t,'D');
            rec = localRecord(t,'D');
            t.assertEqual(rec.status,'computed',strjoin(rec.reasons,'; '));
            %the record carries the digest of its four fields
            [d,why] = psyrat_gamma_difftrt_sensitivity('content_digest',rec);
            t.assertEmpty(why);
            t.verifyEqual(rec.content_digest,d);
            t.verifyEqual(numel(rec.content_digest),64);
            %control: the record as made is not stale
            T = localTableWith(REL,rec);
            t.assertEqual(T.status,'test_override',strjoin(T.reasons,'; '));
            changed = cell(0,2);
            r = rec; r.theta(5,1,5) = r.theta(5,1,5)*1.01;
            changed(end+1,:) = {r,'one redrawn occasion SD'};
            r = rec; r.logw(9,2) = r.logw(9,2) + 1e-9;
            changed(end+1,:) = {r,'one log weight'};
            r = rec; r.rows(3).kish_fraction = r.rows(3).kish_fraction/2;
            changed(end+1,:) = {r,'one row screen number'};
            r = rec; r.rows(4).available = false; r.rows(4).reasons = {'kish_low'};
            changed(end+1,:) = {r,'one row verdict'};
            r = rec; r.identical_to_fitted(4) = true;
            changed(end+1,:) = {r,'one identity flag'};
            r = rec; r.content_digest = repmat('0',1,64);
            changed(end+1,:) = {r,'another digest'};
            r = rec; r.content_digest = '';
            changed(end+1,:) = {r,'an empty digest'};
            r = rmfield(rec,'content_digest');
            changed(end+1,:) = {r,'no digest (a record made before the digest existed)'};
            for k = 1:size(changed,1)
                T = localTableWith(REL,changed{k,1});
                t.verifyEqual(T.status,'record_stale',changed{k,2});
                t.verifyTrue(ismember('record_stale:content',T.reasons), ...
                    [changed{k,2} ': ' strjoin(T.reasons,'; ')]);
                t.verifyFalse(T.complete,changed{k,2});
                t.verifyFalse(any([T.rows.available]),changed{k,2});
                t.verifyEqual(numel(T.rows),7,changed{k,2});
            end
            %Fields written AFTER the record is made are outside the digest:
            %psyrat_gamma_difftrt_finalize writes summary_closure_hash (here
            %'', its "not certified" value) and its note into every record.
            r = rec;
            r.summary_closure_hash = '';
            r.summary_closure_hash_note = 'Written by finalize after the record was made.';
            T = localTableWith(REL,r);
            t.verifyEqual(T.status,'test_override',strjoin(T.reasons,'; '));
            %The explicit test seam accepts an edited record, and the table is
            %then never 'completed'.
            [P,installed] = localPolicy();
            opts = struct('unbound_record_for_test',true);
            if ~installed; opts.policy = P; end
            T = psyrat_gamma_difftrt_sensitivity_table(REL,1,[],changed{1,1},opts);
            t.verifyEqual(T.status,'test_override',strjoin(T.reasons,'; '));
            t.verifyFalse(T.complete);
            t.verifyTrue(T.rows(6).available,strjoin(T.rows(6).reasons,'; '));
        end
    end

    % =====================================================================
    % Reproducibility and the selection
    % =====================================================================
    methods (Test)

        function testRecordIsBitReproducibleAndTouchesNothing(t)
            %A rerun must give the same record bit for bit, and the global
            %random stream must be as it was. (The comparison of REL with its
            %copy is kept for completeness; under MATLAB's value semantics a
            %function cannot change its caller's struct, so it can fail only
            %for a handle object inside the result.) The uniforms are tied
            %to chain and iteration: the documented derivation, repeated
            %here, gives the redraw the engine returns.
            REL = localResult(t,'D');
            P = localPolicy();
            before = REL;
            state = rng;
            [a,timing] = psyrat_gamma_difftrt_sensitivity(REL,1,P);
            b = psyrat_gamma_difftrt_sensitivity(REL,1,P);
            t.verifyTrue(isequal(rng,state),'The global random stream was touched.');
            t.verifyTrue(isequaln(REL,before),'The input result was changed.');
            t.assertEqual(a.status,'computed',strjoin(a.reasons,'; '));
            t.verifyTrue(isequaln(a,b),'Two runs gave different records.');
            t.verifyGreaterThan(timing.seconds_total,0);
            t.verifyFalse(isfield(a,'seconds_total'),'No time may enter the record.');
            %An integer-class stratum number gives the same record: in
            %integer arithmetic the seed formula would saturate and every
            %stratum would get the same stream.
            t.verifyTrue(isequaln(psyrat_gamma_difftrt_sensitivity(REL,uint8(1),P),a), ...
                'A stratum number of class uint8 changed the record.');
            %the seed derivation, as the header states it
            t.verifyEqual(a.seed.stream_seed,mod(12345 + 1000003*1 + 15485863*15,2^32));
            stream = RandStream('mt19937ar','Seed',a.seed.stream_seed);
            Uc = rand(stream,a.ndraws,3);
            U = Uc(double(REL.out.draw_index{1}.perm),:);
            r = REL.out.r_occ{1};
            S11 = sum(r(:,:,1).^2,2); S22 = sum(r(:,:,2).^2,2); S12 = sum(r(:,:,1).*r(:,:,2),2);
            detO = r(:,1,1).*r(:,2,2) - r(:,2,1).*r(:,1,2);
            priors = psyrat_gamma_difftrt_sensitivity('prior_list',REL,P);
            E = psyrat_gamma_difftrt_occ_marginal([S11 S22 S12 detO.^2./(S11.*S22)],2, ...
                rmfield(priors,{'label','role'}),U);
            t.verifyEqual(a.logw,E.logw,'AbsTol',1e-12);
            t.verifyEqual(a.theta,E.theta(:,:,2:7),'RelTol',1e-12);
            t.verifyEqual(a.theta_fitted_redraw,E.theta(:,:,1),'RelTol',1e-12);
            %uniforms in the stored order instead of chain order give another redraw
            E2 = psyrat_gamma_difftrt_occ_marginal([S11 S22 S12 detO.^2./(S11.*S22)],2, ...
                rmfield(priors,{'label','role'}),Uc);
            t.verifyEqual(E2.logw,E.logw,'AbsTol',1e-12);       %weights use no uniforms
            t.verifyGreaterThan(max(max(abs(E2.theta(:,:,2) - a.theta(:,:,1)))),1e-3);
            %another stratum number or the other analysis gives another stream
            t.verifyNotEqual(mod(12345 + 1000003*2 + 15485863*15,2^32),a.seed.stream_seed);
            t.verifyNotEqual(mod(12345 + 1000003*1 + 15485863*16,2^32),a.seed.stream_seed);
            %the table changes nothing either
            T1 = localTableWith(REL,a);
            T2 = localTableWith(REL,a);
            t.verifyTrue(isequal(rng,state));
            t.verifyTrue(isequaln(REL,before));
            t.verifyTrue(isequaln(T1,T2));
        end

        function testTableForANonDefaultSelectionEqualsAFromScratchRecomputation(t)
            %Failure mode: a table that is right at the default selection
            %only (stored quantity draws, a projection applied to the wrong
            %result). For an 80% interval, 10 and 12 trials and three
            %occasions, every cell of an alternative row is recomputed here:
            %the result is copied, the redraw replaces the stored occasion
            %SDs and correlation, the production seam is called on its
            %default grid, and the weighted mean and endpoints are formed
            %with this file's own code (plotting positions and interp1).
            REL = localResult(t,'D');
            rec = localRecord(t,'D');
            sel = struct('CI',0.80,'obs',[10 12],'nocc',3);
            T = localTable(t,'D','sel2',sel,true);
            t.assertEqual(T.status,localExpectedStatus(),strjoin(T.reasons,'; '));
            P = localPolicy();
            j = 6;                                  %half-normal(0.05)
            Rj = REL;
            Rj.out.sd_occ{1} = num2cell(rec.theta(:,1:2,j));
            Rj.out.cor_o{1} = num2cell(rec.theta(:,3,j));
            Q = psyrat_gamma_difftrt_reported_draws(Rj,1,sel);
            t.assertTrue(Q.seam_ok,strjoin(Q.reasons,'; '));
            names = {Q.quantities.name};
            w = exp(rec.logw(:,j) - max(rec.logw(:,j)));
            wn = w/sum(w);
            t.assertGreaterThan(max(w) - min(w),0.01,'The weights of this row should vary.');
            row = T.rows(j+1);
            t.assertTrue(row.available,strjoin(row.reasons,'; '));
            for c = 1:15
                cell_ = row.cells(c);
                g = P.sensitivity.quantities(c).gated_name;
                if ~isempty(g)
                    x = Q.quantities(strcmp(names,g)).draws(:);
                else
                    x = localSemDraws(Rj,Q,P.sensitivity.quantities(c));
                end
                t.verifyTrue(isequal(cell_.draws,x),cell_.name);
                t.verifyEqual(cell_.weights,wn,'RelTol',1e-12);
                t.verifyEqual(cell_.estimate(1),sum(wn.*x),'RelTol',1e-12,cell_.name);
                t.verifyEqual(cell_.estimate(2),localWeightedQuantile(x,wn,0.10),'RelTol',1e-9,cell_.name);
                t.verifyEqual(cell_.estimate(3),localWeightedQuantile(x,wn,0.90),'RelTol',1e-9,cell_.name);
                t.verifyEqual(cell_.sd,sqrt(sum(wn.*(x - sum(wn.*x)).^2)),'RelTol',1e-10,cell_.name);
                %the weighted fraction at or below each endpoint is the
                %nominal probability up to the weight of one draw
                t.verifyEqual(cell_.fraction_lower,0.10,'AbsTol',2*max(wn),cell_.name);
                t.verifyEqual(cell_.fraction_upper,0.90,'AbsTol',2*max(wn),cell_.name);
            end
            %the projection matters: the default selection gives other numbers
            T0 = localTable(t,'D','default',struct(),false);
            t.verifyNotEqual(T0.rows(j+1).cells(1).estimate(1),row.cells(1).estimate(1));
        end

        function testWeightedQuantileDefinitionReducesToQuantileForEqualWeights(t)
            %The definition (plotting positions at the middle of each draw's
            %stretch of probability, linear in between) is MATLAB's quantile
            %when the weights are equal, as functions; and it has the values
            %a hand computation gives for three draws with weights 1, 2, 1.
            %(The table's own weighted quantile is a local function; it is
            %tied to this helper by
            %testTableForANonDefaultSelectionEqualsAFromScratchRecomputation.)
            x = randn(RandStream('mt19937ar','Seed',20261121),4000,1);
            for p = [0.005 0.025 0.05 0.5 0.95 0.975 0.995]
                t.verifyEqual(localWeightedQuantile(x,ones(4000,1)/4000,p),quantile(x,p), ...
                    'AbsTol',1e-10,sprintf('p = %g',p));
            end
            %positions 0.125, 0.5, 0.875: q(0.25) = 1 + (0.125/0.375)*(2-1),
            %q(0.6875) = 2 + (0.1875/0.375)*(4-2), and the ends are held
            h = [4; 1; 2]; w = [1; 1; 2]/4;
            t.verifyEqual(localWeightedQuantile(h,w,0.25),4/3,'AbsTol',1e-14);
            t.verifyEqual(localWeightedQuantile(h,w,0.6875),3,'AbsTol',1e-14);
            t.verifyEqual(localWeightedQuantile(h,w,0.01),1);
            t.verifyEqual(localWeightedQuantile(h,w,0.99),4);
        end
    end
end

% ---------------------------------------------------------------------------
% Local helpers
% ---------------------------------------------------------------------------

function [P,installed] = localPolicy()
%The installed policy when it holds the sensitivity numbers; otherwise the
%installed policy plus the values proposed in design/unit08b_policy.diff.
P = psyrat_gamma_difftrt_policy();
[~,missing] = psyrat_gamma_difftrt_sensitivity('policy_numbers',P);
installed = isempty(missing);
if ~installed
    P.sensitivity.kish_fraction_min = 0.10;
    P.sensitivity.weight_khat_max = 0.7;
    P.sensitivity.influence_khat_max = 0.5;
    P.sensitivity.ess_endpoint_min = 1000;
    P.sensitivity.validation_influence_khat_max = 0.25;
    P.sensitivity.quadrature_shell_max = 1e-6;
    P.sensitivity.quadrature_logweight_change_max = 1e-3;
end
end

function status = localExpectedStatus()
%'completed' with the installed policy, 'test_override' while the numbers
%still come through the test seam.
[~,installed] = localPolicy();
if installed
    status = 'completed';
else
    status = 'test_override';
end
end

function REL = localResult(t,key)
%A named synthetic result, built once per run of the class.
store = t.Store;
tag = ['result:' key];
if ~isKey(store,tag)
    custom = [];
    switch key
        case 'D'
            REL = PsyRATGammaGateFixture.build();
        case 'Dcustom'
            REL = PsyRATGammaGateFixture.build();
            custom = {'halft3',0.35};
        case 'Dar1'
            REL = PsyRATGammaGateFixture.build('Plant',{'signed_ar1','b',1}, ...
                'Override',{'sd_occ',1,0.15; 'sd_occ',2,0.18; 'cor_o',1,0.20});
        case 'K'
            REL = localPriorPredictiveResult(t,'synthetic_nocc2.bin');
        case 'Kbroken'
            %K with the stored occasion SDs multiplied by 1.25: they are then
            %no longer conditional draws given the stored occasion effects.
            REL = localResult(t,'K');
            REL.out.sd_occ{1} = num2cell(1.25*cell2mat(REL.out.sd_occ{1}));
        case 'K2'
            REL = localPriorPredictiveResult(t,'calibration_nocc2_halft3_050.bin');
            custom = {'halft3',0.50};
        otherwise
            error('Unknown fixture key %s.',key);
    end
    REL.out.nocc(1) = 2;             %two fitted occasion levels, as r_occ has
    REL.seed = 12345;
    REL.priors = psyrat_default_priors();
    if ~isempty(custom)
        REL.priors.gamma.dynamic_trt_occ_sd_family = custom{1};
        REL.priors.gamma.dynamic_trt_occ_sd_scale = custom{2};
    end
    store(tag) = REL;
end
REL = store(tag);
end

function REL = localPriorPredictiveResult(t,file)
%8,000 draws (4 chains of 2,000) whose occasion SDs, correlation and occasion
%effects are draws of (theta, O) from the prior and N(O | 0, Sigma(theta)),
%read from a fixture of the engine's own test (float32, column major; columns
%s1, s2, rho, O11, O21, O12, O22, with O_ok occasion o, event k).
x = localReadBin(t,file,8000,7);
over = {'sd_occ',1,x(:,1); 'sd_occ',2,x(:,2); 'cor_o',1,x(:,3); ...
    'r_occ',1,x(:,4); 'r_occ',2,x(:,5); 'r_occ',3,x(:,6); 'r_occ',4,x(:,7)};
REL = PsyRATGammaGateFixture.build('NIter',2000,'Override',over);
end

function x = localReadBin(t,name,rows,cols)
file = fullfile(t.projectRoot(),'tests','fixtures','gamma_difftrt_occ_marginal',name);
fid = fopen(file,'r','ieee-le');
t.assertGreaterThan(fid,0,['Cannot open ' file]);
closer = onCleanup(@() fclose(fid)); %#ok<NASGU>
x = fread(fid,[rows cols],'single=>double');
t.assertEqual(size(x),[rows cols]);
end

function v = localPlant(lw,i,share)
%The increment of log weight i that gives draw i the share SHARE of the
%normalized weight: exp(lw(i) + v) = share/(1 - share) times the sum of
%exp(lw(k)) over the other draws. Computed relative to max(lw), so nothing
%overflows.
m = max(lw);
others = exp(lw - m);
others(i) = 0;
v = log(share/(1 - share)) + log(sum(others)) + m - lw(i);
end

function e = localExponential(t,n)
%n standard exponential values from the stored uniforms of the engine's test.
u = localReadBin(t,'uniforms.bin',20000,3);
e = -log(u(1:n,2));
end

function rec = localRecord(t,key)
%The record of stratum 1 of a named result, made once per run.
store = t.Store;
tag = ['record:' key];
if ~isKey(store,tag)
    [P,installed] = localPolicy();
    if installed
        store(tag) = psyrat_gamma_difftrt_sensitivity(localResult(t,key),1);
    else
        store(tag) = psyrat_gamma_difftrt_sensitivity(localResult(t,key),1,P);
    end
end
rec = store(tag);
end

function T = localTable(t,key,name,sel,draws)
%The table of a named result for one selection, made once per run.
store = t.Store;
tag = sprintf('table:%s:%s:%d',key,name,draws);
if ~isKey(store,tag)
    [P,installed] = localPolicy();
    opts = struct('return_draws',draws);
    if ~installed
        opts.policy = P;
    end
    store(tag) = psyrat_gamma_difftrt_sensitivity_table(localResult(t,key),1,sel, ...
        localRecord(t,key),opts);
end
T = store(tag);
end

function T = localTableWith(REL,rec,unbound)
%A table at the default selection from a given record, with the policy of
%localPolicy passed through the test seam (so the status is never
%'completed'; these calls examine rows and reasons). unbound = true also
%passes the seam unbound_record_for_test, for a record this file edited on
%purpose (its content digest no longer matches; without the seam the table
%is 'record_stale:content').
opts = struct('policy',localPolicy());
if nargin > 2 && unbound
    opts.unbound_record_for_test = true;
end
T = psyrat_gamma_difftrt_sensitivity_table(REL,1,[],rec,opts);
end

function T = localOverrideTable(REL,P,eng)
%Record and table of one result under an edited policy (and planted weights).
rec = psyrat_gamma_difftrt_sensitivity(REL,1,P,eng);
assert(strcmp(rec.status,'computed'),'Record not computed: %s',strjoin(rec.reasons,'; '));
T = psyrat_gamma_difftrt_sensitivity_table(REL,1,[],rec,struct('policy',P));
assert(strcmp(T.status,'test_override'),'Unexpected table status %s.',T.status);
end

function localVerifyCellReason(t,T,T0,reasonsOf,label)
%T was made under a policy in which one cell rule cannot be met and no other
%rule can fail; T0 under the same policy without that rule. Every cell of
%every alternative row of T must carry exactly the reasons of that rule
%(reasonsOf maps the cell's class to them), must not be shown, and must keep
%the numbers it has in T0. The fitted row records the same reasons and is
%shown all the same, with the numbers of T0.
for j = 1:7
    t.assertTrue(T.rows(j).available,sprintf('%s: row %d: %s',label,j, ...
        strjoin(T.rows(j).reasons,'; ')));
    for c = 1:15
        cell_ = T.rows(j).cells(c);
        was = T0.rows(j).cells(c);
        reasons = reasonsOf(cell_.class);
        where = sprintf('%s: row %d, %s',label,j,cell_.name);
        t.verifyEqual(cell_.reasons,reasons,where);
        t.verifyTrue(isequaln(cell_.estimate,was.estimate),[where ': the numbers changed.']);
        t.verifyTrue(all(isfinite(cell_.estimate)),where);
        if j == 1
            t.verifyTrue(cell_.available,[where ': the fitted row is always shown.']);
            t.verifyTrue(isequaln(cell_.printed,was.printed),where);
            t.verifyEqual(cell_.text,'',where);
        else
            t.verifyFalse(cell_.available,where);
            t.verifyTrue(all(isnan(cell_.printed)),where);
            t.verifyEqual(cell_.text, ...
                ['not estimable by reweighting (' strjoin(reasons,', ') ')'],where);
        end
    end
end
end

function reasons = localMcseReasons(class_)
%Reason codes of a standard error that fails every tolerance of its class.
if strcmp(class_,'bounded')
    reasons = {'mcse_abs_high'};
else
    reasons = {'mcse_rel_mean_high','mcse_rel_sd_high'};
end
end

function localKnownAnswer(t,key,scored,shortcut)
%Reweighted and redrawn rows of a prior-predictive result against direct
%sampling under the alternative prior.
%  scored    alternatives (1..6) whose rows must agree with the direct sample
%  shortcut  alternatives for which the same weights applied to the STORED
%            theta (no redraw) must miss the occasion components widely
REL = localResult(t,key);
rec = localRecord(t,key);
t.assertEqual(rec.status,'computed',strjoin(rec.reasons,'; '));
T = localTable(t,key,'default',struct(),false);
t.assertEqual(T.status,localExpectedStatus(),strjoin(T.reasons,'; '));
P = localPolicy();
N = rec.ndraws;
stream = RandStream('mt19937ar','Seed',20261120);      %local; the global stream is not used
%the same rows with the stored theta in place of the redraw. The edited
%record no longer matches its content digest, so the table is made through
%the seam unbound_record_for_test (status 'test_override').
wrong = rec;
stored = [cell2mat(REL.out.sd_occ{1}) cell2mat(REL.out.cor_o{1})];
for j = shortcut
    wrong.theta(:,:,j) = stored;
end
TW = localTableWith(REL,wrong,true);
t.assertEqual(TW.status,'test_override',strjoin(TW.reasons,'; '));
ncompared = 0;
for j = scored
    row = T.rows(j+1);
    t.assertTrue(row.available,sprintf('%s: row %d: %s',key,j,strjoin(row.reasons,'; ')));
    %a direct sample: theta from the alternative prior, everything else as stored
    prior = rec.alternatives(j);
    theta = localPriorDraws(stream,N,prior);
    D = REL;
    D.out.sd_occ{1} = num2cell(theta(:,1:2));
    D.out.cor_o{1} = num2cell(theta(:,3));
    Q = psyrat_gamma_difftrt_reported_draws(D,1,struct('ngrid',2));   %two nodes: cheapest
    t.assertTrue(Q.seam_ok,strjoin(Q.reasons,'; '));
    names = {Q.quantities.name};
    for c = 1:15
        g = P.sensitivity.quantities(c).gated_name;
        if isempty(g); continue; end          %the SEMs have no seam record
        x = Q.quantities(strcmp(names,g)).draws(:);
        cell_ = row.cells(c);
        label = sprintf('%s, %s, %s',key,prior.label,cell_.name);
        %mean
        z = (cell_.estimate(1) - mean(x))/sqrt(cell_.mcse^2 + var(x)/N);
        t.verifyLessThanOrEqual(abs(z),t.ZBound,sprintf('%s: mean, z = %.2f',label,z));
        %each endpoint, by the bounded indicator statistic
        ends = {cell_.estimate(2),cell_.fraction_lower,cell_.se_fraction_lower; ...
            cell_.estimate(3),cell_.fraction_upper,cell_.se_fraction_upper};
        for e = 1:2
            F = mean(x <= ends{e,1});
            z = (ends{e,2} - F)/sqrt(ends{e,3}^2 + F*(1 - F)/N);
            t.verifyLessThanOrEqual(abs(z),t.ZBound,sprintf('%s: endpoint %d, z = %.2f',label,e,z));
        end
        ncompared = ncompared + 3;
        %the shortcut: old theta under the new weights. The three occasion
        %components depend on theta alone and must be far off.
        if any(j == shortcut) && strncmp(cell_.name,'occasion.',9)
            bad = TW.rows(j+1).cells(c);
            zbad = (bad.estimate(1) - mean(x))/sqrt(bad.mcse^2 + var(x)/N);
            t.verifyGreaterThan(abs(zbad),10,sprintf( ...
                '%s: reweighting the stored draws without the redraw should miss (z = %.1f).', ...
                label,zbad));
            t.verifyGreaterThan(abs(bad.estimate(1)/mean(x) - 1),0.2,label);
        end
    end
end
t.verifyEqual(ncompared,numel(scored)*9*3);
end

function theta = localPriorDraws(stream,n,prior)
%n draws of [s1 s2 rho] from a prior of the engine's kind with LKJ shape 1:
%each SD from its core (|normal| or |Student-t(3)| times the scale; the t as
%a normal over the root of a chi-square(3)/3), accepted with probability
%exp(-(s/tail)^4), which is exact rejection sampling for the product; rho
%uniform on (-1,1).
assert(prior.lkj == 1,'This sampler is written for LKJ shape 1.');
theta = zeros(n,3);
for k = 1:2
    got = zeros(0,1);
    while numel(got) < n
        z = randn(stream,2*n,1);
        if strcmp(prior.family,'halft3')
            g = randn(stream,2*n,3);
            z = z./sqrt(sum(g.^2,2)/3);
        end
        sd = abs(z)*prior.scale;
        keep = rand(stream,2*n,1) < exp(-(sd/prior.tail_scale).^4);
        got = [got; sd(keep)]; %#ok<AGROW>
    end
    theta(:,k) = got(1:n);
end
theta(:,3) = 2*rand(stream,n,1) - 1;
end

function q = localWeightedQuantile(x,wn,p)
%The weighted quantile of the table's header, written independently: sort,
%plotting positions at the middle of each draw's weight, interp1, ends held.
[xs,order] = sort(x);
ws = wn(order)/sum(wn);
pos = cumsum(ws) - ws/2;
if p <= pos(1)
    q = xs(1);
elseif p >= pos(end)
    q = xs(end);
else
    q = interp1(pos,xs,p,'linear');
end
end

function x = localSemDraws(R,Q,quantity)
%Per-draw SEM of one policy quantity at the reference profile, from a direct
%call of the surface calculator with the stored arrays of R and the settings
%the seam returned (a from-scratch copy of what the table does).
out = R.out;
names = {Q.quantities.name};
ndim = numel(Q.quantities(strcmp(names,'surface.CE.reference.G')).z);
args = {'b',cell2mat(out.b{1}),'b_sigma',cell2mat(out.b_sigma{1}), ...
    'b_dim',cell2mat(out.b_dim{1}),'b_sigma_dim',cell2mat(out.b_sigma_dim{1}), ...
    'sd_id',cell2mat(out.sd_id{1}),'cor_id',cell2mat(out.cor_id{1}), ...
    'sd_trl',cell2mat(out.sd_trl{1}),'sd_occ',cell2mat(out.sd_occ{1}), ...
    'sd_tid',cell2mat(out.sd_tid{1}),'sd_oid',cell2mat(out.sd_oid{1}), ...
    'sd_to',cell2mat(out.sd_to{1}),'cor_t',cell2mat(out.cor_t{1}), ...
    'cor_o',cell2mat(out.cor_o{1}),'cor_pt',cell2mat(out.cor_pt{1}), ...
    'cor_po',cell2mat(out.cor_po{1}),'cor_ot',cell2mat(out.cor_ot{1}), ...
    'ndim',ndim,'nocc',Q.nocc,'CI',Q.ci,'reltype',quantity.reltype, ...
    'obs',Q.obs_ev,'surface_target',Q.surface_target,'z1',0};
if ndim == 2
    args = [args,{'z2',0}];
end
[~,d] = psyrat_rel_diffdynrel_trt_nonconcurrent_gamma_ls(args{:});
if strncmp(quantity.name,'SEMg',4)
    x = d.G.sem(:,1,1);
else
    x = d.D.sem(:,1,1);
end
end

function code = localCodeWithoutComments(text)
%Source text with line comments removed: a percent sign starts a comment when
%an even number of single quotes precedes it on the line (the rule of
%tests/TestGammaDifftrtGate.m). A line that holds a transpose before a
%comment keeps its comment, which can only add a false alarm.
lines = regexp(text,'\r\n|\n|\r','split');
for k = 1:numel(lines)
    line = lines{k};
    marks = strfind(line,'%');
    for m = 1:numel(marks)
        if mod(count(line(1:marks(m) - 1),''''),2) == 0
            line = line(1:marks(m) - 1);
            break
        end
    end
    lines{k} = line;
end
code = strjoin(lines,newline);
end
