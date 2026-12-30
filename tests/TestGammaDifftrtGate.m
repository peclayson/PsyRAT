classdef TestGammaDifftrtGate < PsyRATTestBase
    %TESTGAMMADIFFTRTGATE The convergence and precision gate of the Gamma
    %analyses 15/16 (subroutines/estimation/psyrat_gamma_difftrt_gate.m) and
    %its policy constants (psyrat_gamma_difftrt_policy.m).
    %
    % No CmdStan. Every result is synthetic and is built by
    % tests/helpers/PsyRATGammaGateFixture: the per-draw fields have the layout
    % psyrat_dynrel_summary reads, the draws live in a real bundled MatlabStan
    % mcmc store, the stored fields are MatlabStan's own permuted extract, and
    % psyrat_gamma_difftrt_capture is run on that store. Chain order, its
    % binding and the sampler arrays are therefore the production records.
    %
    % WHAT THE EXPECTED VALUES REST ON.
    %  - A stored parameter that is gated from its own draws (a sampled
    %    hyperparameter, a joint log-likelihood scalar) has reference
    %    diagnostics from R package posterior 1.6.0, written by
    %    tests/fixtures/gamma_difftrt_gate/generate_gate_fixtures.R without
    %    any input from the MATLAB code. The tests that compare against them
    %    can therefore fail for a wrong estimator, a wrong draw order, a wrong
    %    endpoint or a wrong decision.
    %  - The quantities the calculators derive from the parameters (variance
    %    components, coefficients, participant values) have no external
    %    reference here. Tests that need "everything else passes" rely on the
    %    base draws being independent and tightly concentrated, which R
    %    verified for the parameters only.
    %
    % WHAT THE TESTS DO NOT ESTABLISH: that the thresholds are the right ones,
    % that the gate's false-fail rate is acceptable, or anything about a real
    % fit (no CmdStan output is read).

    properties
        %A handle shared by every test method of one run: fixtures and gate
        %results are built once, on first use, and never kept between runs
        %(a cache that outlived a run could hide an edit to the gate).
        Store
    end

    methods (TestClassSetup)
        function createStore(testCase)
            testCase.Store = containers.Map('KeyType','char','ValueType','any');
        end
    end

    methods (TestMethodSetup)
        function addBundledMatlabStan(testCase)
            %The bundled MatlabStan (mcmc). PsyRATTestBase restores the path.
            addpath(genpath(fullfile(testCase.projectRoot(),'bundled_dependents', ...
                'MatlabStan-2.15.1.0')));
            %The fixtures run psyrat_gamma_difftrt_capture, whose development
            %recording hook writes a file per call when this variable names a
            %folder. Clear it for every test and restore it afterward.
            name = 'PSYRAT_GAMMA_DIFFTRT_RECORD_DIR';
            old = getenv(name);
            testCase.addTeardown(@() setenv(name,old));
            setenv(name,'');
        end
    end

    % =====================================================================
    % Policy
    % =====================================================================
    methods (Test)

        function testPolicyIsPinnedValueByValue(t)
            %An accidental edit of any number or list in the policy file must
            %be visible. The whole struct is written out here; a deliberate
            %change edits both files and raises P.version.
            P = psyrat_gamma_difftrt_policy();
            t.verifyEqual(P,localPinnedPolicy(), ...
                ['psyrat_gamma_difftrt_policy changed. If the change is deliberate, ' ...
                'raise its version and update the pinned copy in this test.']);
            t.verifyEqual(sort(fieldnames(P)),sort({'version';'date';'specification'; ...
                'gate';'efficiency_notice';'sampler';'refit';'sensitivity'; ...
                'default_selection';'participant_table'}));
            %The reading on the participant table is one named value.
            t.verifyEqual(P.participant_table.reltype,[1 2 3]);
            t.verifyFalse(isfield(P.default_selection,'reltype'));
            %Sensitivity rows: six alternative priors and fifteen cells.
            t.verifyNumElements(P.sensitivity.alternative_priors,6);
            t.verifyNumElements(P.sensitivity.quantities,15);
            t.verifyEqual(nnz(strcmp({P.sensitivity.quantities.class},'bounded')),6);
            t.verifyEqual(nnz(strcmp({P.sensitivity.quantities.class},'positive')),9);
        end

        function testPolicyTakesNoInputAndKeepsNoState(t)
            t.verifyEqual(nargin('psyrat_gamma_difftrt_policy'),0);
            t.verifyEqual(psyrat_gamma_difftrt_policy(),psyrat_gamma_difftrt_policy());
        end

        function testEveryReasonCodeIsOnExactlyOneRefitList(t)
            %Spec 3.3: a refit is allowed only when every failure is on the
            %allowed list. A code on both lists, or on neither, would make
            %that rule ambiguous. The list below is every code the gate's
            %header documents. Since policy version 4 there are THREE lists:
            %the two refit lists hold the failure codes, and
            %gate.mean_not_certified_reasons holds the two codes of the
            %tail-k rule, which mark a quantity and are not failures (owner
            %ruling 1 of 2026-11-20). Every code is on exactly one of them.
            P = psyrat_gamma_difftrt_policy();
            allowed = P.refit.allowed_reasons;
            never = P.refit.never_retried_reasons;
            marks = P.gate.mean_not_certified_reasons;
            t.verifyEmpty(intersect(allowed,never),'A code is on both refit lists.');
            t.verifyEqual(numel(unique(allowed)),numel(allowed));
            t.verifyEqual(numel(unique(never)),numel(never));
            t.verifyEqual(numel(unique(marks)),numel(marks));
            %FAILURE MODE: a crossing that can still trigger, or block, a
            %refit. Neither tail-k code may be on a refit list.
            t.verifyEqual(sort(marks),{'khat_high','khat_unavailable'});
            t.verifyEmpty(intersect(marks,[allowed never]), ...
                'A tail-k code is on a refit list: a crossing would decide a refit.');
            %FAILURE MODE: a frozen chain that gets refitted (owner ruling 2
            %of 2026-11-20: "no refit by adding iterations").
            t.verifyTrue(ismember('frozen_chain',never));
            t.verifyFalse(ismember('frozen_chain',allowed));
            documented = {'rhat_high','ess_bulk_low','ess_tail_low','ess_endpoint_low', ...
                'mcse_abs_high','mcse_rel_mean_high','mcse_rel_sd_high','khat_high', ...
                'divergent_transitions','treedepth_saturated','ebfmi_low','frozen_chain', ...
                'sampler_diag_unavailable','rhat_unavailable','ess_bulk_unavailable', ...
                'ess_tail_unavailable','ess_endpoint_unavailable','mcse_unavailable', ...
                'khat_unavailable','nonfinite_draws','precision_unavailable', ...
                'draws_unavailable','constant_chain','constant_not_in_contract', ...
                'structural_constant_value_mismatch', ...
                'structural_constant_value_unavailable','chain_order_unavailable', ...
                'legacy_no_capture','seam_not_ok','gated_set_incomplete', ...
                'hyperparameter_row_mismatch','class_unknown','building_block_error', ...
                'malformed_result','bad_selection','not_gamma_difftrt','policy_override', ...
                'seam_override'};
            for k = 1:numel(documented)
                hits = nnz(strcmp(allowed,documented{k})) + nnz(strcmp(never,documented{k})) + ...
                    nnz(strcmp(marks,documented{k}));
                t.verifyEqual(hits,1,['Not on exactly one of the three lists: ' documented{k}]);
            end
            t.verifyEmpty(setdiff([allowed never marks],documented), ...
                'A list holds a code the gate does not document.');
            %The allowed list is exactly the three kinds of failure that are
            %left of Spec 3.3 after the ruling (R-hat, an effective sample
            %size, a standard error). The estimated tail k is no longer a
            %failure, so it is not there.
            t.verifyEqual(sort(allowed),sort({'rhat_high','ess_bulk_low','ess_tail_low', ...
                'ess_endpoint_low','mcse_abs_high','mcse_rel_mean_high', ...
                'mcse_rel_sd_high'}));
            %The gate hands the three lists on as the policy holds them.
            G = localGate(t,'h15_1',localSel());
            t.verifyEqual(G.reason_codes.allowed,allowed);
            t.verifyEqual(G.reason_codes.never_retried,never);
            t.verifyEqual(G.reason_codes.mean_not_certified,marks);
        end

        function testGateSourceHoldsNoThresholdLiteral(t)
            %Two checks show that the gate takes every threshold from the
            %policy. The behavioral one (testEveryCriterionFollowsThePolicy)
            %is the stronger: it changes each policy number and watches the
            %matching criterion move, however the code is written. This
            %source scan is the complement: it catches a literal that agrees
            %with the policy today and would silently stop following it.
            %FAILURE MODE (owner ruling 2 of 2026-11-20): the frozen-run
            %cutoff read from a literal instead of the policy. The pattern
            %therefore also looks for the cutoff (10) and for the longest run
            %that passes (9), in the gate and in the two functions that act
            %on its record.
            text = fileread(which('psyrat_gamma_difftrt_gate'));
            code = localCodeWithoutComments(text);
            pattern = ['(?<![\w.])(1\.01|400|0?\.005|0?\.05|1000|0?\.5|0?\.3|0?\.10?|10|9)' ...
                '(?![\w.])'];
            hits = regexp(code,pattern,'match');
            t.verifyEmpty(hits,sprintf('Threshold-like literal in the gate: %s', ...
                strjoin(hits,', ')));
            %Control: the pattern does find such literals in the policy file,
            %the run length among them.
            policy = localCodeWithoutComments(fileread(which('psyrat_gamma_difftrt_policy')));
            t.verifyNotEmpty(regexp(policy,pattern,'match','once'));
            t.verifyNotEmpty(regexp(policy,'lp_frozen_run_min\s*=\s*10\s*;','match','once'), ...
                'Control: the policy assigns the run length as a number.');
            runlength = '(?<![\w.])(10|9)(?![\w.])';
            for f = {'psyrat_gamma_difftrt_postfit','psyrat_gamma_difftrt_finalize'}
                other = localCodeWithoutComments(fileread(which(f{1})));
                found = regexp(other,runlength,'match');
                t.verifyEmpty(found,sprintf('%s holds the literal %s in code.', ...
                    f{1},strjoin(found,', ')));
            end
        end

        function testEveryCriterionFollowsThePolicy(t)
            %Through the documented test seam (third argument). Each policy
            %number is replaced by a value no draw can satisfy; the matching
            %criterion must then fail for every quantity it applies to, and
            %the criteria of the other classes must not move.
            REL = localBuild(t,'h15_1');
            sel = localSel();
            base = localGate(t,'h15_1',sel);
            T0 = base.strata(1).quantities;
            t.assertTrue(base.analysis15.passed,strjoin(base.analysis15.reasons,' | '));

            P = psyrat_gamma_difftrt_policy();
            P.gate.rhat_max = 0;
            P.gate.ess_bulk_min = Inf;
            P.gate.ess_tail_min = Inf;
            P.gate.bounded.mcse_abs_max = 0;
            P.gate.positive.mcse_rel_mean_max = 0;   %the product is then zero
            P.gate.positive.mcse_rel_sd_max = 0;
            P.gate.positive.ess_endpoint_min = Inf;
            P.gate.positive.khat_max = -Inf;
            P.gate.ebfmi_min = Inf;
            P.gate.divergent_max = -1;
            P.gate.treedepth_saturated_max = -1;
            %Every chain has a run of at least one value, so a shortest
            %failing run of one fails every chain.
            P.gate.lp_frozen_run_min = 1;
            P.efficiency_notice.fraction_min = 2;
            G = psyrat_gamma_difftrt_gate(REL,sel,P);
            T = G.strata(1).quantities;
            gated = T.gated;
            isB = strcmp(T.class,'bounded');
            isP = strcmp(T.class,'positive');
            isS = strcmp(T.class,'signed');
            t.verifyTrue(all(strcmp(T.c_rhat(gated),'failed')));
            t.verifyTrue(all(strcmp(T.c_ess_bulk(gated),'failed')));
            t.verifyTrue(all(strcmp(T.c_ess_tail(gated),'failed')));
            t.verifyTrue(all(strcmp(T.c_mcse_abs(gated & isB),'failed')));
            t.verifyTrue(all(strcmp(T.c_mcse_rel_mean(gated & isP),'failed')));
            t.verifyTrue(all(strcmp(T.c_mcse_rel_sd(gated & isP),'failed')));
            t.verifyTrue(all(strcmp(T.c_ess_lower(gated & isP),'failed')));
            t.verifyTrue(all(strcmp(T.c_ess_upper(gated & isP),'failed')));
            t.verifyTrue(all(strcmp(T.c_khat(gated & isP),'failed')));
            t.verifyTrue(all(T.efficiency_notice(gated)));
            %The signed class reads its own two numbers, which were left alone.
            t.verifyEqual(T.c_mcse_rel_sd(isS),T0.c_mcse_rel_sd(isS));
            t.verifyEqual(T.c_ess_lower(isS),T0.c_ess_lower(isS));
            t.verifyEqual(G.strata(1).sampler.c_ebfmi,'failed');
            t.verifyEqual(G.strata(1).sampler.c_divergent,'failed');
            t.verifyEqual(G.strata(1).sampler.c_treedepth,'failed');
            t.verifyEqual(G.strata(1).sampler.c_frozen,'failed');
            t.verifyEqual(G.strata(1).sampler.lp_frozen_run_min,1);
            t.verifyEqual(base.strata(1).sampler.c_frozen,'passed');
            %A call through the seam can never pass and says why.
            t.verifyFalse(G.analysis15.passed);
            t.verifyFalse(G.analysis15.refit_allowed);
            t.verifyTrue(ismember('policy_override',G.analysis15.codes));
            t.verifyEqual(G.policy_source,'test_seam_override');

            %Second call: only the two numbers of the signed class.
            P = psyrat_gamma_difftrt_policy();
            P.gate.signed.mcse_rel_sd_max = 0;
            P.gate.signed.ess_endpoint_min = Inf;
            G = psyrat_gamma_difftrt_gate(REL,sel,P);
            T = G.strata(1).quantities;
            t.verifyTrue(all(strcmp(T.c_mcse_rel_sd(gated & isS),'failed')));
            printed = gated & isS & T.printed_lower;
            t.verifyTrue(any(printed));
            t.verifyTrue(all(strcmp(T.c_ess_lower(printed),'failed')));
            t.verifyEqual(T.c_mcse_rel_sd(isP),T0.c_mcse_rel_sd(isP));
            t.verifyEqual(T.c_ess_lower(isP),T0.c_ess_lower(isP));
            t.verifyEqual(T.c_rhat,T0.c_rhat);

            %An unmodified copy of the policy through the seam still cannot
            %pass, although every criterion does.
            G = psyrat_gamma_difftrt_gate(REL,sel,psyrat_gamma_difftrt_policy());
            t.verifyFalse(G.analysis15.passed);
            t.verifyEqual(G.strata(1).analysis15.counts.failed,0);
        end
    end

    % =====================================================================
    % The gated set
    % =====================================================================
    methods (Test)

        function testBaseDrawsAreTheStreamsRVerified(t)
            %The base streams generated in MATLAB must be the streams the R
            %generator checked against every criterion. If this
            %fails, the tests below still run, but nothing external then says
            %that the base parameters are healthy.
            C = PsyRATGammaGateFixture.baseCheck();
            seeds = unique(C.seed,'stable');
            t.verifyEqual(reshape(seeds,1,[]),PsyRATGammaGateFixture.BaseSeeds);
            for k = 1:numel(seeds)
                rows = C(C.seed == seeds(k),:);
                Z = PsyRATGammaGateFixture.baseNormal(seeds(k),rows.ndraws(1), ...
                    PsyRATGammaGateFixture.BaseStreams);
                t.verifyEqual(size(Z,2),height(rows));
                %The file holds 17 significant digits. A tolerance of a few
                %units in the last place allows for the decimal parser and
                %nothing else: another stream would differ by order 1.
                t.verifyEqual(Z(1,:).',rows.first,'AbsTol',1e-14, ...
                    sprintf('first draw, seed %d',seeds(k)));
                t.verifyEqual(Z(end,:).',rows.last,'AbsTol',1e-14, ...
                    sprintf('last draw, seed %d',seeds(k)));
                %The sum is accumulated in another order than in R.
                t.verifyEqual(sum(Z,1).',rows.total,'AbsTol',1e-9);
            end
        end

        function testHealthyResultPassesAndTheGatedSetIsTheWrittenEnumeration(t)
            %A healthy result passes both gates, and its gated set is exactly
            %the enumeration written out in localExpectedSet: every quantity
            %once, with its class, for one and for two moderators.
            for subject = [false true]
                for ndim = [1 2]
                    key = sprintf('h%d_%d',15 + subject,ndim);
                    sel = localSel();
                    G = localGate(t,key,sel);
                    ctx = sprintf('analysis %d, %d moderator(s)',15 + subject,ndim);
                    t.verifyTrue(G.analysis15.passed,[ctx ': ' strjoin(G.analysis15.reasons,' | ')]);
                    t.verifyEqual(G.analysis15.status,'passed',ctx);
                    t.verifyEmpty(G.analysis15.reasons,ctx);
                    t.verifyFalse(G.analysis15.refit_allowed,ctx);
                    t.verifyTrue(G.analysis15.evaluable,ctx);
                    t.verifyEqual(G.policy_version,psyrat_gamma_difftrt_policy().version);
                    t.verifyEqual(G.schema,2,'The record of policy version 4 is schema 2.');
                    t.verifyEqual(G.selection.CI,0.95,ctx);
                    %Nothing is marked in a healthy result, and its chains do
                    %not repeat a log-density value.
                    for a = {'analysis15','analysis16'}
                        t.verifyEqual(G.(a{1}).mean_not_certified.count,0,[ctx ': ' a{1}]);
                        t.verifyEmpty(G.(a{1}).mean_not_certified.quantities,[ctx ': ' a{1}]);
                        t.verifyEqual(G.(a{1}).counts.mean_not_certified,0,[ctx ': ' a{1}]);
                    end
                    t.verifyEqual(G.strata(1).sampler.c_frozen,'passed',ctx);
                    t.verifyTrue(all(cellfun(@isempty,G.strata(1).quantities.not_certified)),ctx);
                    if subject
                        t.verifyTrue(G.analysis16.passed,[ctx ': ' strjoin(G.analysis16.reasons,' | ')]);
                        t.verifyEqual(G.analysis16.status,'passed',ctx);
                    else
                        t.verifyEqual(G.analysis16.status,'not_applicable',ctx);
                    end

                    T = G.strata(1).quantities;
                    [names,classes,in16only,ungated] = localExpectedSet(ndim,subject,{'CES'});
                    gated = T(T.gated,:);
                    t.verifyEqual(numel(unique(T.name)),height(T),[ctx ': a name occurs twice']);
                    t.verifyEmpty(setdiff(names,gated.name),[ctx ': missing from the gated set']);
                    t.verifyEmpty(setdiff(gated.name,names),[ctx ': not in the written enumeration']);
                    t.verifyEqual(height(gated),numel(names),ctx);
                    [found,where] = ismember(gated.name,names);
                    t.assertTrue(all(found),ctx);
                    t.verifyEqual(gated.class,reshape(classes(where),[],1),ctx);
                    t.verifyEqual(~gated.in15,reshape(in16only(where),[],1),ctx);
                    t.verifyEqual(gated.in16,repmat(subject,height(gated),1),ctx);
                    t.verifyEqual(sort(T.name(~T.gated)),sort(reshape(ungated,[],1)),ctx);
                    t.verifyTrue(all(strcmp(T.outcome(~T.gated),'not_gated')),ctx);
                    t.verifyTrue(all(strcmp(gated.outcome,'passed')),ctx);

                    %The counts per class, as numbers. Gate of analysis 15:
                    %bounded 12 x (1 + 2^ndim); positive 41; signed 23 table
                    %rows + 4 slopes per extra moderator term + 3 correlations
                    %without a row (or one more table row and 2 for analysis
                    %16) + 3 log likelihoods.
                    a15 = gated(gated.in15,:);
                    expectBounded = [36 60];
                    expectSigned = [29 37];
                    t.verifyEqual(nnz(strcmp(a15.class,'bounded')),expectBounded(ndim),ctx);
                    t.verifyEqual(nnz(strcmp(a15.class,'positive')),41,ctx);
                    t.verifyEqual(nnz(strcmp(a15.class,'signed')),expectSigned(ndim),ctx);
                    t.verifyEqual(G.strata(1).analysis15.counts.gated, ...
                        expectBounded(ndim) + 41 + expectSigned(ndim),ctx);
                    if subject
                        %Three participants, one coefficient type: 4 bounded
                        %and 2 positive rows each.
                        only16 = gated(~gated.in15,:);
                        t.verifyEqual(nnz(strcmp(only16.class,'bounded')),12,ctx);
                        t.verifyEqual(nnz(strcmp(only16.class,'positive')),6,ctx);
                        t.verifyTrue(all(strcmp(only16.role,'participant')),ctx);
                    end
                end
            end
        end

        function testDefaultSelectionGatesTheParticipantTableOfAllThreeTypes(t)
            %Spec 3.2: the default selection covers all three coefficient
            %kinds. For analysis 16 that is one participant table per kind.
            REL = localBuild(t,'h16_1');
            [G,timing] = psyrat_gamma_difftrt_gate(REL,struct('ngrid',3));
            t.verifyEqual(G.selection.reltype,[1 2 3]);
            t.verifyEqual(G.selection.CI,0.95);
            t.verifyTrue(G.analysis16.passed,strjoin(G.analysis16.reasons,' | '));
            T = G.strata(1).quantities;
            names = localExpectedSet(1,true,{'CE','CS','CES'});
            t.verifyEqual(sort(T.name(T.gated)),sort(reshape(names,[],1)));
            part = T(strcmp(T.role,'participant'),:);
            t.verifyEqual(height(part),3 * 3 * 6);
            t.verifyEqual(sort(unique(part.reltype)),[1;2;3]);
            %The analysis-15 gate does not depend on how many kinds are asked.
            G1 = localGate(t,'h16_1',localSel());
            t.verifyEqual(G.strata(1).analysis15.counts,G1.strata(1).analysis15.counts);

            %THE COST OF THAT READING IS VISIBLE IN THE RECORD: three seam
            %calls (nine summaries) and three participant tables, against
            %one call and one table when a single kind is selected.
            t.verifyEqual(G.cost.seam_calls,3);
            t.verifyEqual(G.cost.seam_reltypes,[1 2 3]);
            t.verifyEqual(G.cost.summaries,9);
            t.verifyEqual(G.cost.table_summary_calls,1);
            t.verifyEqual(G.cost.ungated_rows,nnz(~T.gated));
            t.verifyEqual(G.cost.participant_rows,3 * 3 * 6);
            t.verifyEqual(G.cost.rows,height(T));
            t.verifyEqual(G.cost.gated_rows,nnz(T.gated));
            t.verifyEqual(G.cost.precision_calls,height(T), ...
                'One call of the precision kernel per row of the table.');
            t.verifyEqual(G.cost.ndraws,G.strata(1).ndraws);
            t.verifyGreaterThanOrEqual(G.cost.chainorder_blocks,3);
            t.verifyEqual(G1.cost.seam_calls,1);
            t.verifyEqual(G1.cost.seam_reltypes,3);
            %How much of the work is repeated: two of the three seam calls,
            %six of the nine summaries, and every record of those two calls
            %but their 18 participant rows.
            t.verifyEqual(G.cost.repeated_seam_calls,2);
            t.verifyEqual(G.cost.repeated_summaries,6);
            t.verifyEqual(G1.cost.repeated_seam_calls,0);
            t.verifyEqual(G1.cost.repeated_summaries,0);
            per_call = G1.cost.seam_records;
            t.verifyEqual(G1.cost.seam_records_used,per_call, ...
                'With one call every record is used.');
            t.verifyEqual(G.cost.seam_records,3 * per_call);
            t.verifyEqual(G.cost.seam_records_used,per_call + 2 * 3 * 6);
            %The table holds the used records and the five directly gated
            %rows of an analysis-16 result (two correlations, three log
            %likelihoods).
            t.verifyEqual(G.cost.rows,G.cost.seam_records_used + 5);
            t.verifyEqual(G1.cost.participant_rows,3 * 6);
            t.verifyEqual(G.cost.precision_calls - G1.cost.precision_calls,2 * 3 * 6);
            %An analysis-15 result needs one seam call whatever is asked.
            G15 = psyrat_gamma_difftrt_gate(localBuild(t,'h15_1'),struct('ngrid',3));
            t.verifyEqual(G15.cost.seam_calls,1);
            t.verifyEqual(G15.cost.participant_rows,0);

            %Wall-clock seconds per stage are a second output, never part of
            %G (G must be identical when the gate is run again).
            t.verifyEqual(timing.cost,G.cost);
            sec = timing.seconds;
            t.verifySize(sec.seam,[1 3]);
            t.verifySize(sec.diagnostics,[1 3]);
            parts = [sec.prepare, sec.seam, sec.diagnostics, sec.table, sec.finalize];
            t.verifyTrue(all(isfinite(parts)) && all(parts >= 0));
            t.verifyGreaterThan(sum(sec.seam),0);
            t.verifyGreaterThanOrEqual(sec.total,sum(parts) - 1e-3);
            t.verifyFalse(isfield(G,'timing') || isfield(G.cost,'seconds'));
            %A refusal still reports: no seam call was made.
            [R,rt] = psyrat_gamma_difftrt_gate(42);
            t.verifyEqual(R.cost.seam_calls,0);
            t.verifyTrue(isfinite(rt.seconds.total) && rt.seconds.total >= 0);
        end

        function testEverySampledHyperparameterIsGatedExactlyOnce(t)
            %The sampled hyperparameters are read from the emitted program,
            %not from the gate, and compared with the gate's own list. Then
            %each is traced to its row, and the row's diagnostics must equal
            %those of the known chain-ordered draws of that parameter.
            root = t.projectRoot();
            text16 = fileread(fullfile(root,'tests','golden','stan', ...
                'dynrel_gamma_ls_diff_sserr_trt_onefacet.stan'));
            text15 = fileread(fullfile(root,'tests','golden','stan', ...
                'dynrel_gamma_ls_diff_trt_onefacet.stan'));
            %Control on the test's own name parser (a first version read
            %every name as column 1).
            [f,c] = localParseStanName('sd_id[3]');
            t.assertEqual({f,c},{'sd_id',3});
            [f,c] = localParseStanName('cor_id[2,4]');
            t.assertEqual({f,c},{'cor_id',[2 4]});
            [f,c] = localParseStanName('cor_pt');
            t.assertEqual({f,c},{'cor_pt',1});
            [sampled,others] = localProgramHyperparameters(t,text16);
            [sampled15,others15] = localProgramHyperparameters(t,text15);
            t.verifyEqual(sampled15,sampled,'The two programs sample different hyperparameters.');
            t.verifyEqual(others15,others);
            %Every other sampled object is a population, person, trial or cell coordinate.
            %A new parameter in the program must be classified here before
            %this test passes again.
            t.verifyEqual(sort(others),sort({'w_pop','u_po1','u_po2','w_disp_mean','w_disp','w_trl','w_tid','w_to'}));
            t.verifyEqual(nnz(strncmp(sampled,'sd_',3)),14,'14 sampled SDs');
            t.verifyEqual(nnz(strncmp(sampled,'cor_',4)),11,'11 sampled correlations');

            for subject = [false true]
                for ndim = [1 2]
                    key = sprintf('h%d_%d',15 + subject,ndim);
                    ctx = sprintf('analysis %d, %d moderator(s)',15 + subject,ndim);
                    [~,truth] = localBuild(t,key);
                    G = localGate(t,key,localSel());
                    T = G.strata(1).quantities;
                    H = G.strata(1).hyperparameters;
                    kdim = 2 * (2 * ndim - 1);
                    expected = sampled;
                    for k = 1:kdim
                        expected{end+1} = sprintf('b_dim[%d]',k); %#ok<AGROW>
                        expected{end+1} = sprintf('b_sigma_dim[%d]',k); %#ok<AGROW>
                    end
                    expected = [expected {'b[1]','b[2]','b_sigma[1]','b_sigma[2]'}]; %#ok<AGROW>
                    %33 with one moderator and 41 with two (Spec section 5).
                    t.verifyEqual(numel(expected),33 + 8 * (ndim - 1),ctx);
                    t.verifyEqual(sort({H.stan_name}),sort(expected),ctx);
                    t.verifyEqual(numel(unique({H.gated_as})),numel(H), ...
                        [ctx ': two hyperparameters share one row']);
                    t.verifyTrue(all([H.verified]),ctx);
                    t.verifyEqual(nnz(T.is_hyperparameter),numel(H),ctx);
                    direct = {H(strcmp({H.via},'stored_draws')).stan_name};
                    if subject
                        t.verifyEqual(sort(direct),{'cor_id[1,4]','cor_id[2,3]'},ctx);
                    else
                        t.verifyEqual(sort(direct),{'cor_id[1,4]','cor_id[2,3]','cor_id[3,4]'},ctx);
                    end
                    for k = 1:numel(H)
                        row = localRow(t,T,H(k).gated_as);
                        t.verifyTrue(row.gated && row.in15 && row.is_hyperparameter,H(k).stan_name);
                        t.verifyEqual(row.stan_name{1},H(k).stan_name);
                        t.verifyEmpty(row.same_draws_as{1}, ...
                            [H(k).stan_name ' has the draws of another gated row']);
                        [field,column] = localParseStanName(H(k).stan_name);
                        x = PsyRATGammaGateFixture.chainMatrix(truth,1,field,column);
                        d = psyrat_mcmc_precision(x);
                        %Exact: the gate must have handed the kernel this
                        %matrix, in this chain order.
                        t.verifyEqual(row.mean,d.mean,[ctx ': ' H(k).stan_name]);
                        t.verifyEqual(row.rhat,d.rhat,[ctx ': ' H(k).stan_name]);
                        t.verifyEqual(row.ess_bulk,d.ess_bulk,[ctx ': ' H(k).stan_name]);
                        t.verifyEqual(row.mcse_mean,d.mcse_mean,[ctx ': ' H(k).stan_name]);
                    end
                    %The same parameter under a second name is said to be so.
                    for e = 1:2
                        row = localRow(t,T,sprintf('varcomp.sigma_%d(0)',e));
                        t.verifyNotEmpty(strfind(row.note{1}, ...
                            sprintf('varcomp.logsigma_%d(0)',e)),ctx);
                    end
                    t.verifyNotEmpty(localRow(t,T,'loglik.joint').note{1},ctx);
                end
            end
        end

        function testIdenticalDrawsUnderTwoNamesAreMarked(t)
            %Two gated rows with the same draws must say so. Here the trial
            %SD of event 2 is given the draws of event 1.
            [~,truth] = localBuild(t,'h15_1');
            REL = PsyRATGammaGateFixture.build('Override', ...
                {'sd_trl',2,truth(1).fields.sd_trl(:,1)});
            G = psyrat_gamma_difftrt_gate(REL,localSel());
            T = G.strata(1).quantities;
            t.verifyEqual(localRow(t,T,'varcomp.s_i,2').same_draws_as{1},'varcomp.s_i,1');
            t.verifyEmpty(localRow(t,T,'varcomp.s_i,1').same_draws_as{1});
            %Both are still gated: marking is information, not exclusion.
            t.verifyTrue(localRow(t,T,'varcomp.s_i,2').gated);
        end
    end

    % =====================================================================
    % The central case and the classes
    % =====================================================================
    methods (Test)

        function testHeavyRightTailFailsThroughMeanAndTailRulesOnly(t)
            %THE CENTRAL CASE (instruction, section 2). The event-2 occasion
            %SD has excellent R-hat and bulk effective sample size and a
            %heavy right tail. It does not meet the mean rule and the tail-k
            %rule, and nothing else. Under owner ruling 1 of 2026-11-20 it
            %FAILS FOR THE MEAN RULE ONLY: its crossing is recorded as a
            %mark, not as a failure reason ("a quantity with a crossing and
            %another failed criterion of its own is failed"). The event-1
            %occasion SD misses the tail-k rule alone: it is in the state
            %'mean_not_certified' and does not fail the gate.
            G = localGate(t,'central',localSel());
            localAssertEvaluated(t,G);
            T = G.strata(1).quantities;
            heavy = localRow(t,T,'varcomp.s_o,2');
            t.verifyEqual(heavy.c_rhat{1},'passed');
            t.verifyEqual(heavy.c_ess_bulk{1},'passed');
            t.verifyEqual(heavy.c_ess_tail{1},'passed');
            t.verifyEqual(heavy.c_mcse_rel_mean{1},'failed');
            t.verifyEqual(heavy.c_khat{1},'failed');
            t.verifyEqual(heavy.c_ess_lower{1},'passed');
            t.verifyEqual(heavy.c_ess_upper{1},'passed');
            t.verifyEqual(heavy.outcome{1},'failed');
            t.verifyEqual(heavy.reason{1},'mcse_rel_mean_high', ...
                'A crossing is not a failure reason; the mean rule is.');
            t.verifyEqual(heavy.not_certified{1},'khat_high', ...
                'The record keeps the crossing of a failed quantity as well.');
            t.verifyFalse(heavy.tail_only);
            %The numbers behind the decision are R's.
            E = PsyRATGammaGateFixture.expectedRow('pos_heavy_mean',0.95);
            t.verifyEqual(heavy.rhat,E.rhat,'AbsTol',1e-9);
            t.verifyEqual(heavy.ess_bulk,E.ess_bulk,'RelTol',1e-8);
            t.verifyEqual(heavy.khat,E.khat_right,'AbsTol',1e-8);
            t.verifyGreaterThan(heavy.mcse_mean,0.05 * abs(heavy.mean));

            konly = localRow(t,T,'varcomp.s_o,1');
            t.verifyEqual(konly.c_khat{1},'failed');
            t.verifyEqual(konly.outcome{1},'mean_not_certified');
            t.verifyEmpty(konly.reason{1},'A marked quantity has no failure reason.');
            t.verifyEqual(konly.not_certified{1},'khat_high');
            t.verifyTrue(konly.tail_only);
            t.verifyEqual(konly.c_mcse_rel_mean{1},'passed');
            t.verifyEqual(konly.c_mcse_rel_sd{1},'passed');

            %The gate fails, for the mean rule of the other quantity, and
            %the refit decision follows that real failure alone.
            A = G.strata(1).analysis15;
            t.verifyFalse(A.passed);
            t.verifyFalse(G.analysis15.passed);
            t.verifyEqual(G.analysis15.status,'failed');
            P = psyrat_gamma_difftrt_policy();
            t.verifyTrue(ismember('mcse_rel_mean_high',A.codes));
            t.verifyEmpty(intersect(A.codes,P.gate.mean_not_certified_reasons), ...
                'A tail-k code among the failure codes of the gate.');
            t.verifyTrue(all(ismember(A.codes,P.refit.allowed_reasons)), ...
                ['Codes: ' strjoin(A.codes,', ')]);
            t.verifyTrue(A.refit_allowed);
            t.verifyTrue(G.analysis15.refit_allowed);
            %Not failed by R-hat or bulk ESS anywhere: the inputs are
            %independent draws.
            t.verifyFalse(any(ismember({'rhat_high','ess_bulk_low'},A.codes)));

            %The record of quantities whose mean is not certified lists the
            %k-only quantity with its k and its mark, and not the one that
            %failed the mean rule.
            M = A.mean_not_certified;
            t.verifyTrue(ismember('varcomp.s_o,1',M.quantities));
            t.verifyFalse(ismember('varcomp.s_o,2',M.quantities));
            t.verifyEqual(M.count,numel(M.quantities));
            t.verifyEqual(M.count, ...
                nnz(T.gated & T.in15 & strcmp(T.outcome,'mean_not_certified')));
            t.verifyEqual(A.counts.mean_not_certified,M.count);
            where = strcmp(M.quantities,'varcomp.s_o,1');
            t.verifyEqual(M.khat(where),konly.khat);
            t.verifyEqual(M.reasons(where),{'khat_high'});
            t.verifyEqual(M.n_khat_high + M.n_khat_unavailable,M.count);
            t.verifyTrue(ismember('stratum 1: varcomp.s_o,1', ...
                G.analysis15.mean_not_certified.quantities));
            %The older tail-only record agrees: it holds the marked rows
            %with an estimated k, every crossing is counted (the failed
            %quantity's too), and its last field now repeats passed.
            t.verifyTrue(ismember('varcomp.s_o,1',A.tail_only.quantities));
            t.verifyFalse(ismember('varcomp.s_o,2',A.tail_only.quantities));
            t.verifyEqual(A.tail_only.count,nnz(T.tail_only & T.gated & T.in15));
            t.verifyEqual(A.tail_only.count,M.n_khat_high);
            t.verifyGreaterThanOrEqual(A.tail_only.n_khat_crossings,A.tail_only.count + 1);
            t.verifyEqual(A.tail_only.passes_without_tail_only,A.passed);
            localVerifyRuleFromTheTable(t,G);
            %Worst k names a quantity and a profile.
            t.verifyGreaterThanOrEqual(A.worst.khat.value,heavy.khat);
            t.verifyNotEmpty(A.worst.khat.quantity);
            t.verifyNotEmpty(A.worst.khat.profile);
            t.verifyEqual(A.worst.khat.stratum,1);
        end

        function testOneTailKCrossingMarksTheQuantityAndPassesTheGate(t)
            %OWNER RULING 1 OF 2026-11-20: "A tail-k crossing disqualifies
            %the quantity only." The trial-by-occasion SD of event 1 is given
            %a column whose only unmet criterion is the tail-k rule
            %(PsyRATGammaGateFixture.crossingColumn: R package posterior
            %gives k 0.964 and passes everything else), and whose spread is
            %too small to reach any derived quantity. It is the only item of
            %the fit that does not pass.
            %FAILURE MODES this test catches: a crossing that still fails
            %the fit; a crossing that counts as fully passed, with no mark;
            %a crossing that makes the fit refit-eligible.
            G = localGate(t,'crossing15',localSel());
            localAssertEvaluated(t,G);
            P = psyrat_gamma_difftrt_policy();
            T = G.strata(1).quantities;
            row = localRow(t,T,'varcomp.s_io,1');
            %Fixture control, against R: every criterion but the tail-k rule
            %is met by the planted row.
            for c = {'c_rhat','c_ess_bulk','c_ess_tail','c_mcse_rel_mean', ...
                    'c_mcse_rel_sd','c_ess_lower','c_ess_upper'}
                t.assertEqual(row.(c{1}){1},'passed',['Fixture control: ' c{1}]);
            end
            t.assertEqual(row.c_khat{1},'failed','Fixture control: the crossing.');
            t.verifyGreaterThanOrEqual(row.khat,P.gate.positive.khat_max);
            %posterior::pareto_khat(x, tail = "right"), posterior 1.6.0.
            t.verifyEqual(row.khat,0.9642827288,'AbsTol',1e-6);

            %THE STATE: neither passed nor failed, with its k and its mark.
            t.verifyEqual(row.outcome{1},'mean_not_certified');
            t.verifyEqual(row.not_certified{1},'khat_high');
            t.verifyEmpty(row.reason{1},'A marked quantity has no failure reason.');
            t.verifyTrue(row.tail_only);
            t.verifyTrue(row.gated && row.in15);

            %It is the only item that did not pass.
            others = T(T.gated & ~strcmp(T.name,'varcomp.s_io,1'),:);
            odd = others(~strcmp(others.outcome,'passed'),:);
            t.verifyEmpty(odd.name,['Rows other than the planted one did not pass: ' ...
                localListRows(odd)]);

            %THE GATE PASSES, and says how many means are not certified.
            A = G.strata(1).analysis15;
            t.verifyTrue(A.passed,strjoin(A.reasons,' | '));
            t.verifyEqual(A.status,'passed');
            t.verifyTrue(G.analysis15.passed,strjoin(G.analysis15.reasons,' | '));
            t.verifyEqual(G.analysis15.status,'passed');
            t.verifyTrue(G.analysis15.evaluable);
            t.verifyEmpty(A.reasons);
            t.verifyEmpty(A.codes);
            t.verifyEmpty(G.analysis15.failing_strata);
            M = A.mean_not_certified;
            t.verifyEqual(M.count,1);
            t.verifyEqual(M.quantities,{'varcomp.s_io,1'});
            t.verifyEqual(M.khat,row.khat);
            t.verifyEqual(M.reasons,{'khat_high'});
            t.verifyEqual(M.n_khat_high,1);
            t.verifyEqual(M.n_khat_unavailable,0);
            t.verifyEqual(A.counts.mean_not_certified,1);
            t.verifyEqual(A.counts.failed,0);
            t.verifyEqual(A.counts.passed,A.counts.gated - 1);
            t.verifyEqual(G.analysis15.mean_not_certified.count,1);
            t.verifyEqual(G.analysis15.mean_not_certified.quantities, ...
                {'stratum 1: varcomp.s_io,1'});
            t.verifyEqual(G.analysis15.counts.mean_not_certified,1);

            %NO REFIT: the gate passed, so there is nothing to refit.
            t.verifyFalse(A.refit_allowed);
            t.verifyFalse(G.analysis15.refit_allowed);

            %The older record agrees.
            t.verifyEqual(A.tail_only.count,1);
            t.verifyEqual(A.tail_only.n_khat_crossings,1);
            t.verifyTrue(A.tail_only.passes_without_tail_only);
            localVerifyRuleFromTheTable(t,G);
        end

        function testUnavailableTailKAloneMarksTheQuantityAndPassesTheGate(t)
            %The same ruling, its second case: "or whose k cannot be
            %estimated". The planted column has 400 tied draws just below
            %its 100 largest (PsyRATGammaGateFixture.tiedTailColumn), so the
            %tail fit is undefined and k is NaN, while every other criterion
            %passes. Under policy version 3 an unavailable k failed the fit
            %and forbade a refit; now it marks the quantity.
            G = localGate(t,'tied15',localSel());
            localAssertEvaluated(t,G);
            T = G.strata(1).quantities;
            row = localRow(t,T,'varcomp.s_io,1');
            for c = {'c_rhat','c_ess_bulk','c_ess_tail','c_mcse_rel_mean', ...
                    'c_mcse_rel_sd','c_ess_lower','c_ess_upper'}
                t.assertEqual(row.(c{1}){1},'passed',['Fixture control: ' c{1}]);
            end
            t.assertTrue(isnan(row.khat),'Fixture control: k is not estimable.');
            t.verifyEqual(row.c_khat{1},'unavailable');
            t.verifyEqual(row.outcome{1},'mean_not_certified');
            t.verifyEqual(row.not_certified{1},'khat_unavailable');
            t.verifyEmpty(row.reason{1});
            t.verifyFalse(row.tail_only,'tail_only is for an estimated k.');

            others = T(T.gated & ~strcmp(T.name,'varcomp.s_io,1'),:);
            odd = others(~strcmp(others.outcome,'passed'),:);
            t.verifyEmpty(odd.name,['Rows other than the planted one did not pass: ' ...
                localListRows(odd)]);

            A = G.strata(1).analysis15;
            t.verifyTrue(A.passed,strjoin(A.reasons,' | '));
            t.verifyTrue(G.analysis15.passed,strjoin(G.analysis15.reasons,' | '));
            t.verifyEmpty(A.codes);
            t.verifyFalse(G.analysis15.refit_allowed);
            M = A.mean_not_certified;
            t.verifyEqual(M.count,1);
            t.verifyEqual(M.quantities,{'varcomp.s_io,1'});
            t.verifyTrue(isnan(M.khat));
            t.verifyEqual(M.reasons,{'khat_unavailable'});
            t.verifyEqual(M.n_khat_high,0);
            t.verifyEqual(M.n_khat_unavailable,1);
            t.verifyEqual(A.tail_only.count,0);
            t.verifyEqual(A.tail_only.n_khat_crossings,0);
            localVerifyRuleFromTheTable(t,G);
        end

        function testCrossingBesideARealFailureLeavesTheDecisionToTheRealFailure(t)
            %A crossing together with a real failure on ANOTHER quantity:
            %the gate fails for the real failure only, the crossing stays on
            %record in its own state, and the refit decision is the one the
            %real failure alone gives.
            sel = localSel();
            P = psyrat_gamma_difftrt_policy();
            marks = P.gate.mean_not_certified_reasons;

            %(a) A failure a refit may cure: the event-1 intercept is
            %strongly autocorrelated (special column signed_ar1).
            G = localGate(t,'crossing_ar1',sel);
            localAssertEvaluated(t,G);
            T = G.strata(1).quantities;
            row = localRow(t,T,'varcomp.s_io,1');
            t.verifyEqual(row.outcome{1},'mean_not_certified');
            t.verifyEqual(row.not_certified{1},'khat_high');
            alpha = localRow(t,T,'varcomp.alpha_1(0)');
            t.verifyEqual(alpha.outcome{1},'failed');
            t.verifyTrue(ismember('ess_bulk_low',strsplit(alpha.reason{1},';')));
            A = G.strata(1).analysis15;
            t.verifyFalse(A.passed);
            t.verifyEqual(G.analysis15.status,'failed');
            t.verifyEmpty(intersect(A.codes,marks),'A tail-k code among the failure codes.');
            t.verifyTrue(all(ismember(A.codes,P.refit.allowed_reasons)), ...
                ['Codes: ' strjoin(A.codes,', ')]);
            t.verifyTrue(G.analysis15.refit_allowed, ...
                'An allowed failure is refit-eligible whether or not a quantity is marked.');
            t.verifyTrue(ismember('varcomp.s_io,1',A.mean_not_certified.quantities));
            t.verifyGreaterThanOrEqual(A.mean_not_certified.count,1);
            t.verifyGreaterThan(A.counts.failed,0);
            localVerifyRuleFromTheTable(t,G);
            %Control: the same result without the crossing takes the same
            %decision, and the planted row passes there.
            C = psyrat_gamma_difftrt_gate( ...
                PsyRATGammaGateFixture.build('Plant',{'signed_ar1','b',1}),sel);
            t.verifyEqual(C.analysis15.refit_allowed,G.analysis15.refit_allowed);
            t.verifyFalse(C.analysis15.passed);
            t.verifyEqual(localRow(t,C.strata(1).quantities,'varcomp.s_io,1').outcome{1},'passed');

            %(b) A failure that is never retried: one divergence. The gate
            %fails for it alone, and no refit is allowed.
            R = localBuild(t,'crossing15');
            R.out.sampler_diag{1}.divergent(5,2) = 1;
            G = psyrat_gamma_difftrt_gate(R,sel);
            t.verifyFalse(G.analysis15.passed);
            t.verifyEqual(G.analysis15.codes,{'divergent_transitions'});
            t.verifyFalse(G.analysis15.refit_allowed);
            t.verifyEqual(G.strata(1).analysis15.mean_not_certified.quantities, ...
                {'varcomp.s_io,1'});
            t.verifyEqual(G.strata(1).analysis15.counts.failed,0);
        end

        function testEveryPositiveQuantityCanBeMarkedAndNoBoundedOneEver(t)
            %The tail-k rule belongs to the positive class alone, so only a
            %positive quantity can be in the state 'mean_not_certified'. A
            %BOUNDED COEFFICIENT (G, D, an ICC) NEVER IS, and neither is a
            %signed quantity. Shown at the extreme: through the policy seam
            %the maximum of k is set where no estimate can meet it, so every
            %positive quantity of a healthy result crosses. All of them are
            %marked, none fails, and every bounded and signed quantity
            %passes as before. (A call through the seam cannot pass; what is
            %checked is the rows and the counts.)
            %This is also where ANALYSIS 15 WITHIN AN ANALYSIS-16 RESULT is
            %shown to keep its own count: the participant rows (two standard
            %errors of measurement per participant) belong to the gate of
            %analysis 16 alone.
            sel = localSel();
            P = psyrat_gamma_difftrt_policy();
            P.gate.positive.khat_max = -Inf;
            for subject = [false true]
                key = sprintf('h%d_1',15 + subject);
                REL = localBuild(t,key);
                G = psyrat_gamma_difftrt_gate(REL,sel,P);
                ctx = sprintf('analysis %d',15 + subject);
                T = G.strata(1).quantities;
                g = T.gated;
                isP = g & strcmp(T.class,'positive');
                isB = g & strcmp(T.class,'bounded');
                isS = g & strcmp(T.class,'signed');
                t.assertTrue(any(isB) && any(isS) && any(isP),ctx);
                t.verifyTrue(all(strcmp(T.outcome(isP),'mean_not_certified')),ctx);
                t.verifyTrue(all(strcmp(T.not_certified(isP),'khat_high')),ctx);
                t.verifyTrue(all(T.tail_only(isP)),ctx);
                t.verifyTrue(all(cellfun(@isempty,T.reason(isP))),ctx);
                %Never a bounded coefficient, never a signed quantity.
                t.verifyTrue(all(strcmp(T.outcome(isB | isS),'passed')),ctx);
                t.verifyTrue(all(cellfun(@isempty,T.not_certified(isB | isS))),ctx);
                t.verifyTrue(all(strcmp(T.c_khat(isB | isS),'not_applicable')),ctx);
                t.verifyFalse(any(T.tail_only(isB | isS)),ctx);
                %Rows that are not gated carry no state.
                t.verifyTrue(all(strcmp(T.outcome(~g),'not_gated')),ctx);
                t.verifyTrue(all(cellfun(@isempty,T.not_certified(~g))),ctx);

                %Analysis 15: its 41 positive quantities, whatever the result.
                A15 = G.strata(1).analysis15;
                t.verifyEqual(A15.mean_not_certified.count,41,ctx);
                t.verifyEqual(sort(A15.mean_not_certified.quantities), ...
                    sort(reshape(T.name(isP & T.in15),1,[])),ctx);
                t.verifyEqual(A15.mean_not_certified.n_khat_high,41,ctx);
                t.verifyEqual(A15.counts.mean_not_certified,41,ctx);
                t.verifyEqual(A15.counts.failed,0,ctx);
                t.verifyEqual(A15.counts.passed,A15.counts.gated - 41,ctx);
                t.verifyEqual(A15.tail_only.n_khat_applicable,41,ctx);
                t.verifyFalse(any(strncmp(A15.mean_not_certified.quantities, ...
                    'participant.',numel('participant.'))), ...
                    [ctx ': a participant row in the record of analysis 15.']);
                t.verifyEqual(A15.codes,{'policy_override'},ctx);
                %No row of the analysis-15 set depends on the coefficient
                %kind, so a table of any one kind holds all 41.
                t.verifyEqual(A15.mean_not_certified.count_at_kind,[41 41 41],ctx);
                t.verifyEqual(A15.mean_not_certified.n_participant_rows,0,ctx);
                if subject
                    %Analysis 16: those 41 and two per participant (three
                    %participants, one coefficient kind).
                    A16 = G.strata(1).analysis16;
                    t.verifyEqual(A16.mean_not_certified.count,41 + 6,ctx);
                    %Only the combined kind (CES, the third) was gated in
                    %this call. The other two are NaN, "not evaluated",
                    %never zero.
                    t.verifyEqual(A16.mean_not_certified.count_at_kind,[NaN NaN 41 + 6],ctx);
                    t.verifyEqual(A16.mean_not_certified.n_participant_rows,6,ctx);
                    t.verifyEqual(sort(A16.mean_not_certified.quantities), ...
                        sort(reshape(T.name(isP),1,[])),ctx);
                    t.verifyEqual(nnz(strncmp(A16.mean_not_certified.quantities, ...
                        'participant.',numel('participant.'))),6,ctx);
                    t.verifyEqual(A16.counts.mean_not_certified,41 + 6,ctx);
                    t.verifyEqual(A16.counts.failed,0,ctx);
                    t.verifyEqual(G.analysis16.mean_not_certified.count,41 + 6,ctx);
                    t.verifyEqual(G.analysis15.mean_not_certified.count,41,ctx);
                else
                    t.verifyEqual(G.analysis16.status,'not_applicable',ctx);
                    t.verifyEqual(G.analysis16.mean_not_certified.count,0,ctx);
                end
                localVerifyRuleFromTheTable(t,G);
            end

            %WHAT THE COUNT COUNTS OVER THE THREE COEFFICIENT KINDS
            %(statistical review of 2026-11-20, Minor 5). At the default
            %selection the participant table of analysis 16 is gated at all
            %three kinds, and a participant quantity is one table row per
            %kind. count is of ROWS, so a participant quantity that is
            %marked at all three kinds adds THREE to it. count_at_kind is
            %what a table of one kind holds, and there the same quantity
            %counts ONCE.
            G = psyrat_gamma_difftrt_gate(localBuild(t,'h16_1'),struct('ngrid',3),P);
            T = G.strata(1).quantities;
            M16 = G.strata(1).analysis16.mean_not_certified;
            M15 = G.strata(1).analysis15.mean_not_certified;
            t.assertEqual(G.selection.reltype,[1 2 3],'Fixture control: all three kinds.');
            nrows = 3 * 3 * 2;   %three participants, three kinds, two standard errors
            t.verifyEqual(M16.count,41 + nrows,'count is of table rows.');
            t.verifyEqual(M16.n_participant_rows,nrows);
            t.verifyEqual(M16.count_at_kind,[41 + 6, 41 + 6, 41 + 6], ...
                'a table of one kind holds each participant quantity once.');
            t.verifyEqual(M16.count,nnz(T.gated & strcmp(T.outcome,'mean_not_certified')));
            for kind = {'CE','CS','CES'}
                t.verifyTrue(ismember(['participant.' kind{1} '.30.SEMd'],M16.quantities), ...
                    ['the same participant quantity is listed once per kind: ' kind{1}]);
            end
            t.verifyEqual(M15.count,41);
            t.verifyEqual(M15.count_at_kind,[41 41 41]);
            t.verifyEqual(G.analysis16.mean_not_certified.count,41 + nrows);
            t.verifyEqual(G.analysis16.mean_not_certified.count_at_kind,[41 + 6, 41 + 6, 41 + 6]);
            t.verifyEqual(G.analysis16.mean_not_certified.n_participant_rows,nrows);
            t.verifyEqual(G.analysis15.mean_not_certified.count_at_kind,[41 41 41]);
            localVerifyRuleFromTheTable(t,G);
        end

        function testWhatIfRecordIsDescriptiveAndDecidesNothing(t)
            %READING 13 of the gate (the two relative standard-error rules
            %still fail a quantity whose mean is already marked) is with the
            %owner. For the pilot each analysis carries the record
            %whatif_not_a_criterion: which rows failed through those rules
            %alone while their tail-k rule was unmet, and whether the
            %verdict would differ if the rules were not applied to them.
            %IT MUST BE INERT: no verdict, no reason, no count and no refit
            %decision may depend on it. That the gate's verdicts follow from
            %the criterion columns alone, whatever this record holds, is
            %checked for every fixture by localVerifyRuleFromTheTable, which
            %also recomputes the record itself from the table.
            sel = localSel();

            %(a) A healthy result: no row concerned, nothing would differ.
            G = localGate(t,'h15_1',sel);
            W = G.strata(1).analysis15.whatif_not_a_criterion;
            t.verifyEqual(W.count,0);
            t.verifyEmpty(W.quantities);
            t.verifyTrue(W.would_pass);
            t.verifyFalse(W.verdict_would_differ);
            t.verifyTrue(contains(W.question,'decides nothing'), ...
                'the record must say in its own words that it is not a criterion');
            t.verifyFalse(G.analysis15.whatif_not_a_criterion.verdict_would_differ);
            localVerifyRuleFromTheTable(t,G);

            %(b) The central case. The event-2 occasion SD misses the
            %relative-to-mean rule and the tail-k rule and nothing else
            %(R's reference), so it is a row concerned; the event-1 SD is
            %only marked and is not. The verdict and the refit decision are
            %what they are without the record
            %(testHeavyRightTailFailsThroughMeanAndTailRulesOnly).
            G = localGate(t,'central',sel);
            A = G.strata(1).analysis15;
            W = A.whatif_not_a_criterion;
            t.verifyTrue(ismember('varcomp.s_o,2',W.quantities));
            t.verifyFalse(ismember('varcomp.s_o,1',W.quantities));
            t.verifyEqual(W.count,numel(W.quantities));
            t.verifyEqual(W.reasons(strcmp(W.quantities,'varcomp.s_o,2')),{'mcse_rel_mean_high'});
            t.verifyFalse(A.passed);
            t.verifyTrue(A.refit_allowed);
            t.verifyTrue(ismember('mcse_rel_mean_high',A.codes));
            t.verifyEqual(W.verdict_would_differ,W.would_pass && ~A.passed);
            t.verifyTrue(ismember('stratum 1: varcomp.s_o,2', ...
                G.analysis15.whatif_not_a_criterion.quantities));
            localVerifyRuleFromTheTable(t,G);

            %(c) Every positive row concerned at once, through the policy
            %seam: no k can meet its maximum and no standard error its
            %relative-to-mean tolerance. All 41 positive rows fail, for the
            %mean rule only, and all are listed; the gate still FAILS for
            %them, with their code (a call through the seam cannot pass in
            %any case, so would_pass is false as well).
            P = psyrat_gamma_difftrt_policy();
            P.gate.positive.khat_max = -Inf;
            P.gate.positive.mcse_rel_mean_max = 0;
            G = psyrat_gamma_difftrt_gate(localBuild(t,'h15_1'),sel,P);
            A = G.strata(1).analysis15;
            W = A.whatif_not_a_criterion;
            t.verifyEqual(W.count,41);
            t.verifyEqual(A.counts.failed,41,'the rows concerned still fail the gate');
            t.verifyEqual(A.mean_not_certified.count,0);
            t.verifyTrue(all(strcmp(W.reasons,'mcse_rel_mean_high')));
            t.verifyEqual(sort(A.codes),{'mcse_rel_mean_high','policy_override'});
            t.verifyFalse(A.passed);
            t.verifyFalse(W.would_pass);
            t.verifyFalse(W.verdict_would_differ);
            localVerifyRuleFromTheTable(t,G);

            %(d) A row that fails another criterion as well is not a row
            %concerned: with the bulk effective sample size out of reach
            %too, none is listed.
            P.gate.ess_bulk_min = Inf;
            G = psyrat_gamma_difftrt_gate(localBuild(t,'h15_1'),sel,P);
            t.verifyEqual(G.strata(1).analysis15.whatif_not_a_criterion.count,0);
            localVerifyRuleFromTheTable(t,G);
        end

        function testMarkedCodesAreThePolicysListAndNothingElse(t)
            %The gate takes the codes that mark, instead of fail, from the
            %policy (gate.mean_not_certified_reasons). Through the policy
            %seam (so no call here can pass):
            sel = localSel();
            crossing = localBuild(t,'crossing15');
            tied = localBuild(t,'tied15');

            %(a) the installed list: both planted rows are marked.
            P = psyrat_gamma_difftrt_policy();
            G = psyrat_gamma_difftrt_gate(crossing,sel,P);
            t.verifyEqual(localRow(t,G.strata(1).quantities,'varcomp.s_io,1').outcome{1}, ...
                'mean_not_certified');
            t.verifyEqual(G.analysis15.codes,{'policy_override'});

            %(b) an empty list: a crossing is a failure again, under its own
            %code, which is on neither refit list and so allows no refit.
            P.gate.mean_not_certified_reasons = {};
            G = psyrat_gamma_difftrt_gate(crossing,sel,P);
            row = localRow(t,G.strata(1).quantities,'varcomp.s_io,1');
            t.verifyEqual(row.outcome{1},'failed');
            t.verifyEqual(row.reason{1},'khat_high');
            t.verifyEmpty(row.not_certified{1});
            t.verifyFalse(row.tail_only);
            t.verifyTrue(ismember('khat_high',G.analysis15.codes));
            t.verifyEqual(G.strata(1).analysis15.mean_not_certified.count,0);
            t.verifyEqual(G.strata(1).analysis15.counts.failed,1);
            t.verifyFalse(G.analysis15.refit_allowed);

            %(c) only the unavailable k on the list: the crossing fails and
            %the row whose k cannot be estimated is marked.
            P.gate.mean_not_certified_reasons = {'khat_unavailable'};
            G = psyrat_gamma_difftrt_gate(crossing,sel,P);
            t.verifyEqual(localRow(t,G.strata(1).quantities,'varcomp.s_io,1').outcome{1}, ...
                'failed');
            G = psyrat_gamma_difftrt_gate(tied,sel,P);
            row = localRow(t,G.strata(1).quantities,'varcomp.s_io,1');
            t.verifyEqual(row.outcome{1},'mean_not_certified');
            t.verifyEqual(row.not_certified{1},'khat_unavailable');

            %(d) and only the estimated k: the other way round.
            P.gate.mean_not_certified_reasons = {'khat_high'};
            G = psyrat_gamma_difftrt_gate(tied,sel,P);
            row = localRow(t,G.strata(1).quantities,'varcomp.s_io,1');
            t.verifyEqual(row.outcome{1},'failed');
            t.verifyEqual(row.reason{1},'khat_unavailable');
            G = psyrat_gamma_difftrt_gate(crossing,sel,P);
            t.verifyEqual(localRow(t,G.strata(1).quantities,'varcomp.s_io,1').outcome{1}, ...
                'mean_not_certified');
        end

        function testEachStratumAndEachAnalysisKeepsItsOwnCountOfMarkedQuantities(t)
            %Two strata. Stratum 2 has two planted columns (one crossing,
            %one k that cannot be estimated); stratum 1 has none. Each
            %stratum's record holds its own rows, and the overall record
            %sums them and names the stratum of each.
            sel = localSel();
            G = localGate(t,'marks_2strata',sel);
            t.assertEqual(G.nstrata,2);
            M1 = G.strata(1).analysis15.mean_not_certified;
            M2 = G.strata(2).analysis15.mean_not_certified;
            t.verifyEqual(M1.count,0);
            t.verifyEmpty(M1.quantities);
            t.verifyEqual(M2.count,2);
            t.verifyEqual(sort(M2.quantities),{'varcomp.s_io,1','varcomp.s_io,2'});
            t.verifyEqual(M2.n_khat_high,1);
            t.verifyEqual(M2.n_khat_unavailable,1);
            T2 = G.strata(2).quantities;
            t.verifyEqual(localRow(t,T2,'varcomp.s_io,1').not_certified{1},'khat_high');
            t.verifyEqual(localRow(t,T2,'varcomp.s_io,2').not_certified{1},'khat_unavailable');
            t.verifyTrue(all(cellfun(@isempty,G.strata(1).quantities.not_certified)));
            O = G.analysis15.mean_not_certified;
            t.verifyEqual(O.count,2);
            t.verifyEqual(sort(O.quantities), ...
                {'stratum 2: varcomp.s_io,1','stratum 2: varcomp.s_io,2'});
            t.verifyEqual(O.n_khat_high,1);
            t.verifyEqual(O.n_khat_unavailable,1);
            t.verifyEqual(numel(O.khat),2);
            t.verifyEqual(nnz(isnan(O.khat)),1);
            t.verifyEqual(sort(O.reasons),{'khat_high','khat_unavailable'});
            t.verifyEqual(G.analysis15.counts.mean_not_certified,2);
            t.verifyEqual(G.strata(1).analysis15.counts.mean_not_certified,0);
            t.verifyEqual(G.strata(2).analysis15.counts.mean_not_certified,2);
            %The marks change no verdict. Control: the same two strata with
            %nothing planted. Each stratum, and the overall gate, has the
            %verdict it has there, and the control passes, so the overall
            %gate passes with two means not certified.
            C = psyrat_gamma_difftrt_gate(PsyRATGammaGateFixture.build('NStrata',2),sel);
            t.verifyTrue(C.analysis15.passed,['Fixture control, the unplanted result: ' ...
                strjoin(C.analysis15.reasons,' | ')]);
            t.verifyEqual(C.analysis15.mean_not_certified.count,0,'Fixture control.');
            for k = 1:2
                t.verifyEqual(G.strata(k).analysis15.passed,C.strata(k).analysis15.passed, ...
                    sprintf('stratum %d: %s',k,strjoin(G.strata(k).analysis15.reasons,' | ')));
                t.verifyEqual(G.strata(k).analysis15.counts.failed, ...
                    C.strata(k).analysis15.counts.failed,sprintf('stratum %d',k));
            end
            t.verifyEqual(G.analysis15.passed,C.analysis15.passed);
            t.verifyTrue(G.analysis15.passed,strjoin(G.analysis15.reasons,' | '));
            t.verifyFalse(G.analysis15.refit_allowed);
            localVerifyRuleFromTheTable(t,G);

            %An analysis-16 result with the crossing in a row of the
            %analysis-15 set: both gates pass, and both list it.
            G = localGate(t,'crossing16',sel);
            localAssertEvaluated(t,G);
            t.verifyTrue(G.analysis15.passed,strjoin(G.analysis15.reasons,' | '));
            t.verifyTrue(G.analysis16.passed,strjoin(G.analysis16.reasons,' | '));
            t.verifyEqual(G.strata(1).analysis15.mean_not_certified.quantities, ...
                {'varcomp.s_io,1'});
            t.verifyTrue(ismember('varcomp.s_io,1', ...
                G.strata(1).analysis16.mean_not_certified.quantities));
            T = G.strata(1).quantities;
            t.verifyEqual(G.strata(1).analysis16.mean_not_certified.count, ...
                nnz(T.gated & strcmp(T.outcome,'mean_not_certified')));
            t.verifyEqual(G.strata(1).analysis15.mean_not_certified.count, ...
                nnz(T.gated & T.in15 & strcmp(T.outcome,'mean_not_certified')));
            localVerifyRuleFromTheTable(t,G);
        end

        function testHeavyTailedSpecialColumnFollowsTheSameRule(t)
            %The special column pos_konly (0.15 + 0.0005 * Pareto, shape
            %1.25) as the event-1 occasion SD. R verified that the planted
            %row misses the tail-k rule and nothing else, so it must be
            %marked. Its tail is wide enough to reach quantities the
            %calculators derive from it, and what those do has no external
            %reference; whatever they do, the gate must follow the rule: it
            %passes exactly when no quantity failed, no tail-k code is among
            %its failure codes, and a refit is allowed only for real
            %failures on the allowed list.
            G = localGate(t,'konly',localSel());
            localAssertEvaluated(t,G);
            T = G.strata(1).quantities;
            row = localRow(t,T,'varcomp.s_o,1');
            t.verifyEqual(row.outcome{1},'mean_not_certified');
            t.verifyEqual(row.not_certified{1},'khat_high');
            A = G.strata(1).analysis15;
            t.verifyTrue(ismember('varcomp.s_o,1',A.mean_not_certified.quantities));
            t.verifyEqual(A.passed,A.counts.failed == 0);
            t.verifyEmpty(intersect(A.codes, ...
                psyrat_gamma_difftrt_policy().gate.mean_not_certified_reasons));
            localVerifyRuleFromTheTable(t,G);
        end

        function testEachClassGetsExactlyItsRules(t)
            %Spec 3.2, Part 2. Bounded: absolute standard error only. Signed:
            %the SD rule and the endpoint rule, no relative-to-mean rule and
            %no tail rule. Positive: all of them.
            G = localGate(t,'specialB',localSelCI(0.95));
            localAssertEvaluated(t,G);
            T = G.strata(1).quantities;
            T = T(T.gated,:);
            isB = strcmp(T.class,'bounded');
            isP = strcmp(T.class,'positive');
            isS = strcmp(T.class,'signed');
            na = 'not_applicable';
            %Bounded: a heavy tail in the parameters behind a coefficient
            %must not bring the tail rule, the relative rules or the
            %endpoint rule to it.
            t.verifyTrue(any(isB));
            for c = {'c_mcse_rel_mean','c_mcse_rel_sd','c_ess_lower','c_ess_upper','c_khat'}
                t.verifyTrue(all(strcmp(T.(c{1})(isB),na)),['bounded: ' c{1}]);
            end
            t.verifyFalse(any(strcmp(T.c_mcse_abs(isB),na)));
            t.verifyTrue(all(isnan(T.khat(isB))),'No k is estimated for a bounded quantity.');
            t.verifyFalse(any(~cellfun(@isempty,strfind(T.reason(isB),'khat'))));
            %Signed.
            for c = {'c_mcse_abs','c_mcse_rel_mean','c_khat'}
                t.verifyTrue(all(strcmp(T.(c{1})(isS),na)),['signed: ' c{1}]);
            end
            t.verifyFalse(any(strcmp(T.c_mcse_rel_sd(isS),na)));
            %Positive.
            t.verifyTrue(all(strcmp(T.c_mcse_abs(isP),na)));
            for c = {'c_mcse_rel_mean','c_mcse_rel_sd','c_khat'}
                t.verifyFalse(any(strcmp(T.(c{1})(isP),na)),['positive: ' c{1}]);
            end
            %Part 1 applies to every class.
            for c = {'c_rhat','c_ess_bulk','c_ess_tail'}
                t.verifyFalse(any(strcmp(T.(c{1}),na)),c{1});
            end

            %A correlation near zero passes, although a relative-to-mean
            %rule would have failed it (R's verdict on that rule is in the
            %fixture; Ruling 1 forbids applying it).
            zero = localRow(t,T,'varcomp.rho_i');
            E = PsyRATGammaGateFixture.expectedRow('signed_zero',0.95);
            t.verifyFalse(localTruthy(E.rel_mean_rule_would_pass));
            t.verifyGreaterThan(zero.mcse_mean,0.05 * abs(zero.mean));
            t.verifyEqual(zero.outcome{1},'passed');
            t.verifyEqual(zero.c_mcse_rel_mean{1},na);

            %The endpoint rule applies only where an interval is printed:
            %not to the log likelihoods and not to a correlation no row
            %prints, whose numbers are recorded all the same.
            for name = {'loglik.joint','loglik.event1','loglik.event2', ...
                    'hyper.cor_id[1,4]','hyper.cor_id[2,3]','hyper.cor_id[3,4]'}
                row = localRow(t,T,name{1});
                t.verifyEqual(row.class{1},'signed',name{1});
                t.verifyFalse(row.printed_lower || row.printed_upper,name{1});
                t.verifyEqual(row.c_ess_lower{1},na,name{1});
                t.verifyEqual(row.c_ess_upper{1},na,name{1});
                t.verifyTrue(isfinite(row.ess_lower) && isfinite(row.thr_lower),name{1});
            end
        end

        function testSignedQuantityWithPoorEndpointPrecisionFails(t)
            %A correlation whose extreme draws come in one run: Part 1 and
            %the SD rule pass, the indicator at a 99% endpoint does not.
            G = localGate(t,'specialA',localSelCI(0.99));
            localAssertEvaluated(t,G);
            row = localRow(t,G.strata(1).quantities,'varcomp.rho_ps,1');
            t.verifyEqual(row.c_rhat{1},'passed');
            t.verifyEqual(row.c_ess_bulk{1},'passed');
            t.verifyEqual(row.c_ess_tail{1},'passed');
            t.verifyEqual(row.c_mcse_rel_sd{1},'passed');
            t.verifyEqual(row.c_ess_lower{1},'failed');
            t.verifyEqual(row.c_ess_upper{1},'failed');
            t.verifyEqual(row.reason{1},'ess_endpoint_low');
            t.verifyFalse(G.analysis15.passed);
            %An effective sample size below its threshold is refit-eligible.
            t.verifyTrue(ismember('ess_endpoint_low',G.analysis15.codes));
            W = G.strata(1).analysis15.worst.ess_endpoint;
            t.verifyLessThanOrEqual(W.value,min(row.ess_lower,row.ess_upper));
            t.verifyNotEmpty(W.quantity);
        end

        function testEndpointRuleFollowsTheSelectedWidth(t)
            %The same result passes at 90% and fails at 99%, and the
            %thresholds are the unrounded endpoints the summary prints at
            %each width.
            REL = localBuild(t,'specialA');
            wide = localGate(t,'specialA',localSelCI(0.99));
            narrow = localGate(t,'specialA',localSelCI(0.90));
            localAssertEvaluated(t,narrow);
            t.verifyTrue(narrow.analysis15.passed,strjoin(narrow.analysis15.reasons,' | '));
            t.verifyFalse(wide.analysis15.passed);
            t.verifyEqual(wide.analysis15.codes,{'ess_endpoint_low'});
            t.verifyTrue(wide.analysis15.refit_allowed);
            t.verifyEqual(narrow.selection.CI,0.90);
            t.verifyEqual(wide.selection.CI,0.99);
            t.verifyEqual(narrow.strata(1).resolved.ci,0.90);

            widths = [0.90 0.99];
            gates = {narrow,wide};
            for w = 1:2
                T = gates{w}.strata(1).quantities;
                row = localRow(t,T,'varcomp.rho_ps,1');
                %(a) R's endpoints (quantile definition 5) and R's indicator
                %effective sample sizes at them.
                E = PsyRATGammaGateFixture.expectedRow('signed_cluster',widths(w));
                t.verifyEqual(row.thr_lower,E.thr_lower,'RelTol',1e-12);
                t.verifyEqual(row.thr_upper,E.thr_upper,'RelTol',1e-12);
                t.verifyEqual(row.ess_lower,E.ess_lower,'RelTol',1e-8);
                t.verifyEqual(row.ess_upper,E.ess_upper,'RelTol',1e-8);
                t.verifyEqual(row.c_ess_lower{1},E.d_ess_lower{1});
                t.verifyEqual(row.c_ess_upper{1},E.d_ess_upper{1});
                %(b) Exactly the numbers the summary stores at that width,
                %for every printed row of the table: no rounding in between.
                summ = psyrat_dynrel_summary(REL,'CI',widths(w),'ngrid',3);
                V = summ.strata(1).varcomp;
                for r = 1:height(V)
                    g = localRow(t,T,['varcomp.' V.symbol{r}]);
                    t.verifyEqual(g.thr_lower,V.ci_lower(r),V.symbol{r});
                    t.verifyEqual(g.thr_upper,V.ci_upper(r),V.symbol{r});
                    t.verifyEqual(g.pt,V.estimate(r),V.symbol{r});
                    t.verifyTrue(g.printed_lower && g.printed_upper,V.symbol{r});
                end
            end
        end

        function testGateArithmeticAgreesWithPosterior(t)
            %CROSS-CHECK AGAINST R (posterior 1.6.0). Eight stored parameters
            %are special columns with known reference diagnostics. For each,
            %at three widths, the gate's table must hold R's numbers and
            %reach R's decision on every criterion.
            map = {'pos_light','varcomp.s_p,1'; 'pos_heavy_mean','varcomp.s_o,2'; ...
                'pos_konly','varcomp.s_o,1'; 'signed_cluster','varcomp.rho_ps,1'; ...
                'signed_ar1','varcomp.alpha_1(0)'; 'signed_zero','varcomp.rho_i'; ...
                'signed_loglik','loglik.event1'; 'signed_direct','hyper.cor_id[1,4]'};
            for ci = [0.90 0.95 0.99]
                G = localGate(t,'specialB',localSelCI(ci));
                localAssertEvaluated(t,G);
                T = G.strata(1).quantities;
                for k = 1:size(map,1)
                    ctx = sprintf('%s as %s at %.2f',map{k,1},map{k,2},ci);
                    E = PsyRATGammaGateFixture.expectedRow(map{k,1},ci);
                    localCompareWithReference(t,localRow(t,T,map{k,2}),E,ctx);
                end
                %Control on the fixture: the eight rows cover both a printed
                %and an unprinted quantity, and both pass and fail outcomes.
                planted = T(ismember(T.name,map(:,2)),:);
                t.verifyEqual(height(planted),size(map,1));
                t.verifyTrue(any(planted.printed_lower) && any(~planted.printed_lower));
                t.verifyTrue(any(strcmp(planted.outcome,'passed')) && ...
                    any(strcmp(planted.outcome,'failed')));
            end
        end
    end

    % =====================================================================
    % Chain order
    % =====================================================================
    methods (Test)

        function testMissingOrUntrustedDrawIndexIsNeverAPass(t)
            %Spec 3.2: "a missing chain or draw index ... makes the result
            %unqualified with the reason recorded". Each damage below must
            %give its own reason, and never a pass or a refit.
            REL = localBuild(t,'h15_1');
            sel = localSel();

            R = REL;
            R.out = rmfield(R.out,'draw_index');
            localVerifyUnqualified(t,psyrat_gamma_difftrt_gate(R,sel), ...
                'chain_order_unavailable:field_absent:draw_index');

            R = REL;
            R.out = rmfield(R.out,{'draw_index','sampler_diag'});
            localVerifyUnqualified(t,psyrat_gamma_difftrt_gate(R,sel),'legacy_no_capture');

            R = REL;
            R.out.draw_index{1}.verified = false;
            localVerifyUnqualified(t,psyrat_gamma_difftrt_gate(R,sel), ...
                'chain_order_unavailable:index_unverified');

            R = REL;
            R.out.draw_index{1}.available = false;
            localVerifyUnqualified(t,psyrat_gamma_difftrt_gate(R,sel), ...
                'chain_order_unavailable:index_unavailable');

            R = REL;
            R.out.draw_index{1}.stratum = 2;   %a record made for another stratum
            localVerifyUnqualified(t,psyrat_gamma_difftrt_gate(R,sel), ...
                'chain_order_unavailable:stratum_mismatch');

            R = REL;
            R.out.b{1}{1,1} = R.out.b{1}{1,1} + 1;   %b replaced after the fit
            localVerifyUnqualified(t,psyrat_gamma_difftrt_gate(R,sel), ...
                'chain_order_unavailable:fingerprint_mismatch');

            R = REL;
            R.out.draw_index{1}.perm = R.out.draw_index{1}.perm(1:end - 1);
            localVerifyUnqualified(t,psyrat_gamma_difftrt_gate(R,sel), ...
                'chain_order_unavailable:perm_length_mismatch');
        end

        function testDrawsStoredInAnotherOrderThanTheIndexAreRefused(t)
            %A result whose stored draws are in chain order while MatlabStan
            %recorded a permutation: the capture cannot verify the index, and
            %the gate refuses the result.
            REL = PsyRATGammaGateFixture.build('StoreUnpermuted',true);
            t.assertFalse(REL.out.draw_index{1}.available, ...
                'Fixture control: the capture should not verify this index.');
            G = psyrat_gamma_difftrt_gate(REL,localSel());
            t.verifyFalse(G.analysis15.passed);
            t.verifyFalse(G.analysis15.refit_allowed);
            t.verifyTrue(ismember('chain_order_unavailable',G.analysis15.codes));
            t.verifyEqual(height(G.strata(1).quantities),0);
        end

        function testChainOrderDecidesTheDiagnostics(t)
            %An autocorrelated chain has a low effective sample size in
            %chain order and a high one when its draws are shuffled. The gate
            %must report the chain-order value (R's reference), and a forged
            %index that treats the stored, shuffled order as chain order must
            %change the numbers, which shows that the index is in use.
            [REL,truth] = localBuild(t,'specialB');
            G = localGate(t,'specialB',localSelCI(0.95));
            localAssertEvaluated(t,G);
            row = localRow(t,G.strata(1).quantities,'varcomp.alpha_1(0)');
            E = PsyRATGammaGateFixture.expectedRow('signed_ar1',0.95);
            t.verifyEqual(row.ess_bulk,E.ess_bulk,'RelTol',1e-8);
            t.verifyEqual(row.c_ess_bulk{1},'failed');
            %Fixture control: MatlabStan's permutation really shuffles.
            n = truth(1).ndraws;
            t.assertNotEqual(truth(1).perm,(1:n)');

            %Forge the index: an identity permutation, still marked verified.
            %Nothing can detect this (the record is hand-edited); the point
            %is what it does to the numbers.
            R = REL;
            R.out.draw_index{1}.perm = uint32((1:n)');
            F = psyrat_gamma_difftrt_gate(R,localSelCI(0.95));
            frow = localRow(t,F.strata(1).quantities,'varcomp.alpha_1(0)');
            stored = cell2mat(REL.out.b{1});
            shuffled = reshape(stored(:,1),truth(1).niter,truth(1).nchains);
            d = psyrat_mcmc_precision(shuffled);
            t.verifyEqual(frow.ess_bulk,d.ess_bulk);
            t.verifyGreaterThan(frow.ess_bulk,10 * row.ess_bulk);
            t.verifyEqual(frow.c_ess_bulk{1},'passed', ...
                'Treating shuffled draws as chain order hides the autocorrelation.');
            %The mean does not depend on the order; the standard error does.
            t.verifyEqual(frow.mean,row.mean,'RelTol',1e-12);
            t.verifyLessThan(frow.mcse_mean,row.mcse_mean / 3);
        end
    end

    % =====================================================================
    % Sampler diagnostics
    % =====================================================================
    methods (Test)

        function testOneDivergenceFailsAndIsNeverRefitted(t)
            REL = localBuild(t,'h15_1');
            REL.out.sampler_diag{1}.divergent(5,2) = 1;
            G = psyrat_gamma_difftrt_gate(REL,localSel());
            t.verifyFalse(G.analysis15.passed);
            t.verifyFalse(G.analysis15.refit_allowed);
            t.verifyEqual(G.analysis15.codes,{'divergent_transitions'});
            t.verifyEqual(G.strata(1).sampler.c_divergent,'failed');
            t.verifyEqual(G.strata(1).sampler.n_divergent,[0 1 0 0]);
            t.verifyEqual(G.strata(1).analysis15.worst.divergent.value,1);
            %Every quantity still passed: the sampler alone failed the gate.
            t.verifyEqual(G.strata(1).analysis15.counts.failed,0);
            t.verifyTrue(G.analysis15.evaluable);
        end

        function testOneSaturatedIterationFailsAndIsNeverRefitted(t)
            REL = localBuild(t,'h15_1');
            limit = REL.out.sampler_diag{1}.args.max_treedepth;
            t.assertEqual(limit,12,'Fixture control: the recorded tree-depth limit.');
            REL.out.sampler_diag{1}.treedepth(7,3) = limit;
            G = psyrat_gamma_difftrt_gate(REL,localSel());
            t.verifyFalse(G.analysis15.passed);
            t.verifyFalse(G.analysis15.refit_allowed);
            t.verifyEqual(G.analysis15.codes,{'treedepth_saturated'});
            t.verifyEqual(G.strata(1).sampler.n_max_depth,[0 0 1 0]);
            t.verifyEqual(G.strata(1).sampler.max_depth,12);
        end

        function testLowEbfmiInOneChainFailsAndIsNeverRefitted(t)
            %The energy of chain 4 creeps: its successive differences are
            %tiny against its spread, so its E-BFMI is far below the minimum
            %while the other three chains are healthy. The rule is per chain.
            REL = localBuild(t,'h15_1');
            n = size(REL.out.sampler_diag{1}.energy,1);
            REL.out.sampler_diag{1}.energy(:,4) = 5000 + (1:n)' / n;
            G = psyrat_gamma_difftrt_gate(REL,localSel());
            S = G.strata(1).sampler;
            minimum = psyrat_gamma_difftrt_policy().gate.ebfmi_min;
            t.verifyLessThan(S.ebfmi(4),minimum);
            t.verifyGreaterThanOrEqual(min(S.ebfmi(1:3)),minimum);
            t.verifyEqual(S.c_ebfmi,'failed');
            t.verifyFalse(G.analysis15.passed);
            t.verifyFalse(G.analysis15.refit_allowed);
            t.verifyEqual(G.analysis15.codes,{'ebfmi_low'});
            W = G.strata(1).analysis15.worst.ebfmi;
            t.verifyEqual(W.value,S.ebfmi(4));
            t.verifyEqual(W.profile,'chain 4');
        end

        function testMissingSamplerDiagnosticsFailAsUnavailable(t)
            %(a) A program output without the energy column: the capture
            %marks the sampler record unavailable.
            REL = PsyRATGammaGateFixture.build('Drop',{'energy__'});
            t.assertFalse(REL.out.sampler_diag{1}.available,'Fixture control.');
            G = psyrat_gamma_difftrt_gate(REL,localSel());
            localVerifyUnqualified(t,G,'sampler_diag_unavailable:missing_column:energy__');
            %The per-quantity diagnostics do not need the sampler columns and
            %are still computed, so the record is complete.
            t.verifyGreaterThan(height(G.strata(1).quantities),0);
            t.verifyEqual(G.strata(1).analysis15.counts.failed,0);

            %(b) The record removed altogether.
            R = localBuild(t,'h15_1');
            R.out = rmfield(R.out,'sampler_diag');
            localVerifyUnqualified(t,psyrat_gamma_difftrt_gate(R,localSel()), ...
                'sampler_diag_unavailable:field_absent');

            %(c) No recorded tree-depth limit: a saturation count has no
            %meaning without it.
            R = localBuild(t,'h15_1');
            R.out.sampler_diag{1}.args.max_treedepth = [];
            G = psyrat_gamma_difftrt_gate(R,localSel());
            localVerifyUnqualified(t,G,'sampler_diag_unavailable:max_treedepth_unknown');
            t.verifyEqual(G.strata(1).sampler.c_treedepth,'unavailable');
            t.verifyEqual(G.strata(1).sampler.c_divergent,'passed');

            %(d) CmdStan's echo contradicts the recorded limit.
            R = localBuild(t,'h15_1');
            R.out.sampler_diag{1}.args_echo.mismatches = {'max_treedepth:chain2'};
            localVerifyUnqualified(t,psyrat_gamma_difftrt_gate(R,localSel()), ...
                'sampler_diag_unavailable:max_treedepth_echo_mismatch');

            %(e) A nonfinite energy.
            R = localBuild(t,'h15_1');
            R.out.sampler_diag{1}.energy(3,1) = NaN;
            G = psyrat_gamma_difftrt_gate(R,localSel());
            localVerifyUnqualified(t,G,'sampler_diag_unavailable:energy');
            t.verifyEqual(G.strata(1).sampler.c_ebfmi,'unavailable');
        end

        function testAllowedFailurePlusDivergenceIsNotRefitted(t)
            %A mixed failure: reasons on the allowed list together with one
            %that is never retried.
            REL = localBuild(t,'central');
            REL.out.sampler_diag{1}.divergent(11,1) = 1;
            G = psyrat_gamma_difftrt_gate(REL,localSel());
            t.verifyFalse(G.analysis15.passed);
            t.verifyTrue(ismember('mcse_rel_mean_high',G.analysis15.codes));
            t.verifyTrue(ismember('divergent_transitions',G.analysis15.codes));
            t.verifyFalse(G.analysis15.refit_allowed);
            t.verifyFalse(G.strata(1).analysis15.refit_allowed);
        end
    end

    % =====================================================================
    % Unavailable diagnostics and structural constants
    % =====================================================================
    methods (Test)

        function testNonfiniteDrawFailsWithItsReason(t)
            for bad = [NaN Inf -Inf]
                REL = localBuild(t,'h15_1');
                REL.out.joint_log_lik{1}(17) = bad;
                G = psyrat_gamma_difftrt_gate(REL,localSel());
                row = localRow(t,G.strata(1).quantities,'loglik.joint');
                t.verifyEqual(row.outcome{1},'failed');
                t.verifyEqual(row.reason{1},'nonfinite_draws');
                t.verifyEqual(row.c_rhat{1},'unavailable');
                t.verifyEqual(row.c_ess_bulk{1},'unavailable');
                t.verifyEqual(row.c_mcse_rel_sd{1},'unavailable');
                t.verifyFalse(G.analysis15.passed);
                t.verifyFalse(G.analysis15.refit_allowed);
                t.verifyEqual(G.analysis15.codes,{'nonfinite_draws'});
                t.verifyEqual(G.strata(1).analysis15.worst.rhat.outcome,'unavailable');
                t.verifyEqual(G.strata(1).analysis15.worst.rhat.quantity,'loglik.joint');
            end
        end

        function testQuantityAbsentFromTheProgramFails(t)
            %A program emitted before the joint log likelihood existed: the
            %three scalars are gated quantities, so their absence fails.
            REL = PsyRATGammaGateFixture.build('Drop', ...
                {'joint_log_lik','joint_log_lik_event'});
            G = psyrat_gamma_difftrt_gate(REL,localSel());
            T = G.strata(1).quantities;
            for name = {'loglik.joint','loglik.event1','loglik.event2'}
                row = localRow(t,T,name{1});
                t.verifyTrue(row.gated);
                t.verifyEqual(row.outcome{1},'failed');
                t.verifyEqual(row.reason{1},'draws_unavailable');
                t.verifyEqual(row.detail{1},'absent_in_program');
            end
            t.verifyFalse(G.analysis15.passed);
            t.verifyFalse(G.analysis15.refit_allowed);
            t.verifyEqual(G.analysis15.codes,{'draws_unavailable'});
        end

        function testUnavailableTailKBesideAnotherUnavailableDiagnosticStillFails(t)
            %A positive parameter that takes three values only. Its 95%
            %indicator is constant, so its tail effective sample size is
            %unavailable, and with it the k estimate. The quantity FAILS,
            %through the tail effective sample size, which is a criterion of
            %Part 1 and is never retried. Its unavailable k is recorded as a
            %mark and is not among the failure reasons (owner ruling 1 of
            %2026-11-20: the state 'mean_not_certified' requires every other
            %criterion to pass). The case in which the unavailable k is the
            %ONLY unmet criterion is
            %testUnavailableTailKAloneMarksTheQuantityAndPassesTheGate.
            [~,truth] = localBuild(t,'h15_1');
            x = truth(1).fields.sd_to(:,1);
            n = numel(x);
            [~,order] = sort(x);
            level = zeros(n,1);
            level(order) = floor((0:n - 1)' * 3 / n);
            REL = PsyRATGammaGateFixture.build('Override',{'sd_to',1,0.05 + 0.01 * level});
            G = psyrat_gamma_difftrt_gate(REL,localSel());
            localAssertEvaluated(t,G);
            row = localRow(t,G.strata(1).quantities,'varcomp.s_io,1');
            t.verifyTrue(isnan(row.khat));
            t.verifyEqual(row.c_khat{1},'unavailable');
            t.verifyEqual(row.c_ess_tail{1},'unavailable');
            t.verifyEqual(row.outcome{1},'failed');
            reasons = strsplit(row.reason{1},';');
            t.verifyTrue(ismember('ess_tail_unavailable',reasons));
            t.verifyFalse(any(ismember({'khat_unavailable','khat_high'},reasons)), ...
                'A tail-k code is a mark, never a failure reason.');
            t.verifyEqual(row.not_certified{1},'khat_unavailable');
            t.verifyFalse(row.tail_only,'An unavailable k is not a crossing.');
            t.verifyFalse(ismember('varcomp.s_io,1', ...
                G.strata(1).analysis15.mean_not_certified.quantities), ...
                'A failed quantity is not in the state mean_not_certified.');
            t.verifyFalse(G.analysis15.passed);
            t.verifyFalse(G.analysis15.refit_allowed);
            localVerifyRuleFromTheTable(t,G);
        end

        function testConstantNotNamedByTheContractFails(t)
            %Spec 3.2: "A quantity that is constant in the draws without
            %being named by the contract is not excluded: its diagnostics
            %are unavailable, and it fails."
            REL = localBuild(t,'h15_1');
            REL.out.joint_log_lik_event{1}(:,1) = -1000;
            G = psyrat_gamma_difftrt_gate(REL,localSel());
            row = localRow(t,G.strata(1).quantities,'loglik.event1');
            t.verifyEqual(row.outcome{1},'failed');
            t.verifyEqual(row.reason{1},'constant_not_in_contract');
            t.verifyEmpty(row.exclusion{1});
            t.verifyEqual(row.c_rhat{1},'unavailable');
            t.verifyFalse(G.analysis15.passed);
            t.verifyFalse(G.analysis15.refit_allowed);

            %A chain stuck at one value while the others move also fails.
            REL = localBuild(t,'h15_1');
            di = REL.out.draw_index{1};
            chain_of_row = ceil(double(di.perm) / di.niter);   %chain of each stored row
            REL.out.joint_log_lik_event{1}(chain_of_row == 3,2) = -1100;
            G = psyrat_gamma_difftrt_gate(REL,localSel());
            row = localRow(t,G.strata(1).quantities,'loglik.event2');
            t.verifyEqual(row.reason{1},'constant_chain');
            t.verifyEqual(row.outcome{1},'failed');
            t.verifyFalse(G.analysis15.refit_allowed);
        end

        function testStructuralConstantIsExcludedOnlyThroughTheContract(t)
            %Spec 3.2, "Structural constants". The present contract can name
            %no gated quantity, so the contract record is synthetic here: it
            %names the event-1 log likelihood as a proved zero.
            base = localBuild(t,'h15_1');
            named = PsyRATGammaGateFixture.convTable( ...
                {'joint_log_lik_event[1]'},{'joint_log_lik_event[1]'});
            sel = localSel();

            %(a) Named as a proved zero, and every stored draw is zero:
            %excluded with the recorded reason, and the gate can pass.
            R = base;
            R.out.joint_log_lik_event{1}(:,1) = 0;
            R.out.joint_log_lik{1} = R.out.joint_log_lik_event{1}(:,2);
            R.out.conv.data{1} = named;
            G = psyrat_gamma_difftrt_gate(R,sel);
            T = G.strata(1).quantities;
            row = localRow(t,T,'loglik.event1');
            t.verifyEqual(row.outcome{1},'excluded');
            t.verifyEqual(row.exclusion{1},'structural constant (contract)');
            t.verifyEmpty(row.reason{1});
            t.verifyEqual(row.mean,0);
            for c = {'c_rhat','c_ess_bulk','c_ess_tail','c_mcse_rel_sd'}
                t.verifyEqual(row.(c{1}){1},'not_applicable',c{1});
            end
            t.verifyTrue(G.analysis15.passed,strjoin(G.analysis15.reasons,' | '));
            t.verifyEqual(G.strata(1).analysis15.counts.excluded,1);
            t.verifyEqual(G.strata(1).contract.zero_names,{'joint_log_lik_event[1]'});
            %The total now has the draws of event 2, and the table says so.
            t.verifyEqual(localRow(t,T,'loglik.event2').same_draws_as{1},'loglik.joint');

            %(b) The same zeros WITHOUT the contract naming them: not
            %excluded.
            R.out.conv.data{1} = base.out.conv.data{1};
            G = psyrat_gamma_difftrt_gate(R,sel);
            row = localRow(t,G.strata(1).quantities,'loglik.event1');
            t.verifyEqual(row.outcome{1},'failed');
            t.verifyEqual(row.reason{1},'constant_not_in_contract');
            t.verifyFalse(G.analysis15.passed);

            %(c) Named as a proved zero, but the stored constant is not zero:
            %the stored value does not equal the contract value.
            R = base;
            R.out.joint_log_lik_event{1}(:,1) = -1000;
            R.out.conv.data{1} = named;
            G = psyrat_gamma_difftrt_gate(R,sel);
            row = localRow(t,G.strata(1).quantities,'loglik.event1');
            t.verifyEqual(row.outcome{1},'failed');
            t.verifyEqual(row.reason{1},'structural_constant_value_mismatch');

            %(d) Named as a proved zero, but the draws vary.
            R = base;
            R.out.conv.data{1} = named;
            G = psyrat_gamma_difftrt_gate(R,sel);
            row = localRow(t,G.strata(1).quantities,'loglik.event1');
            t.verifyEqual(row.outcome{1},'failed');
            t.verifyEqual(row.reason{1},'structural_constant_value_mismatch');
            t.verifyFalse(G.analysis15.refit_allowed);

            %(e) Permitted as a constant, with no value on record to check
            %the stored draws against.
            R = base;
            R.out.joint_log_lik_event{1}(:,1) = -1000;
            R.out.conv.data{1} = PsyRATGammaGateFixture.convTable( ...
                {'joint_log_lik_event[1]'},{});
            G = psyrat_gamma_difftrt_gate(R,sel);
            row = localRow(t,G.strata(1).quantities,'loglik.event1');
            t.verifyEqual(row.outcome{1},'failed');
            t.verifyEqual(row.reason{1},'structural_constant_value_unavailable');

            %(f) A contract record laid out as that of a fit saved before
            %2026-12-25 (the fixture's default, hand-built in
            %PsyRATGammaGateFixture.convTable: it
            %names structural entries of a Cholesky factor, a correlation
            %diagonal and a conditional covariance) names no gated quantity.
            G = localGate(t,'h15_1',sel);
            t.verifyTrue(G.strata(1).contract.available);
            T = G.strata(1).quantities;
            t.verifyFalse(any(strcmp(T.outcome,'excluded')));
            t.verifyEmpty(intersect(G.strata(1).contract.names,T.stan_name));

            %(g) The record of a fit of the present program: the structural
            %entries of its correlation matrices, and no record of proved
            %zeros. The gate reads it, and a constant that it does not name
            %still fails.
            R = base;
            present = PsyRATGammaGateFixture.convTable( ...
                {'L_id[1,1]','L_id[1,2]','cor_id[1,1]'},{});
            present{1,8} = rmfield(present{1,8},'gamma_difftrt_covariance_zeros');
            R.out.conv.data{1} = present;
            G = psyrat_gamma_difftrt_gate(R,sel);
            t.verifyTrue(G.strata(1).contract.available);
            t.verifyEqual(G.strata(1).contract.names,{'L_id[1,1]','L_id[1,2]','cor_id[1,1]'});
            t.verifyEmpty(G.strata(1).contract.zero_names);
            t.verifyTrue(G.analysis15.passed,strjoin(G.analysis15.reasons,' | '));
            R.out.joint_log_lik_event{1}(:,1) = 0;
            G = psyrat_gamma_difftrt_gate(R,sel);
            row = localRow(t,G.strata(1).quantities,'loglik.event1');
            t.verifyEqual(row.reason{1},'constant_not_in_contract');
            t.verifyFalse(G.analysis15.passed);
        end

        function testRelativeRuleNeverDividesByTheMean(t)
            %A nonnegative quantity with a tiny mean passes by the product
            %comparison (the rule is scale-free), and one that is exactly
            %zero in every draw fails as a constant the contract does not
            %name. Neither divides by the mean, and neither adds a warning
            %to what a healthy result produces.
            [~,truth] = localBuild(t,'h15_1');
            x = truth(1).fields.sd_to(:,1);
            %Run here, not taken from the store, so that whatever warning a
            %healthy result produces is produced now.
            lastwarn('');
            psyrat_gamma_difftrt_gate(localBuild(t,'h15_1'),localSel());
            [~,healthyWarning] = lastwarn;

            tiny = PsyRATGammaGateFixture.build('Override',{'sd_to',1,1e-8 * (x / 0.05)});
            lastwarn('');
            G = psyrat_gamma_difftrt_gate(tiny,localSel());
            [~,id] = lastwarn;
            t.verifyEqual(id,healthyWarning);
            localAssertEvaluated(t,G);
            row = localRow(t,G.strata(1).quantities,'varcomp.s_io,1');
            t.verifyLessThan(row.mean,2e-8);
            t.verifyEqual(row.c_mcse_rel_mean{1},'passed');
            t.verifyEqual(row.outcome{1},'passed');
            t.verifyTrue(G.analysis15.passed,strjoin(G.analysis15.reasons,' | '));

            zero = PsyRATGammaGateFixture.build('Override',{'sd_to',1,0});
            lastwarn('');
            G = psyrat_gamma_difftrt_gate(zero,localSel());
            [~,id] = lastwarn;
            t.verifyEqual(id,healthyWarning);
            localAssertEvaluated(t,G);
            T = G.strata(1).quantities;
            row = localRow(t,T,'varcomp.s_io,1');
            t.verifyEqual(row.mean,0);
            t.verifyEqual(row.sd,0);
            t.verifyEqual(row.outcome{1},'failed');
            t.verifyEqual(row.reason{1},'constant_not_in_contract');
            t.verifyEqual(row.c_mcse_rel_mean{1},'unavailable');
            %It is the only constant row. The observed-scale trial-by-occasion
            %component is NOT zero when the log-scale interaction SD is: it
            %also holds the product of the two main effects
            %(psyrat_gamma_varcomps_trt_ls_stable, sigma_ot2). The first
            %version of this test expected a constant zero there; that
            %expectation was wrong about the calculator, not about the gate.
            constant = T.name(strcmp(T.reason,'constant_not_in_contract'));
            t.verifyEqual(constant,{'varcomp.s_io,1'});
            derived = localRow(t,T,'varcomp.sigma^2_io,1(0)');
            t.verifyGreaterThan(derived.mean,0);
            t.verifyGreaterThan(derived.sd,0);
            t.verifyNotEqual(derived.kernel_status{1},'unavailable');
            t.verifyTrue(ismember('constant_not_in_contract',G.analysis15.codes));
            t.verifyFalse(G.analysis15.passed);
            t.verifyFalse(G.analysis15.refit_allowed);
            %The worst-case report names a constant row as unavailable; it
            %does not turn 0/0 into a number.
            W = G.strata(1).analysis15.worst.mcse_rel_mean;
            t.verifyEqual(W.outcome,'unavailable');
            t.verifyTrue(isnan(W.value));
            t.verifyEqual(localRow(t,T,W.quantity).reason{1},'constant_not_in_contract');
        end
    end

    % =====================================================================
    % Two analyses, two strata
    % =====================================================================
    methods (Test)

        function testParticipantFailureFailsAnalysis16Only(t)
            %The log residual SD of one participant is strongly
            %autocorrelated. Only that participant's rows can fail, and they
            %belong to the gate of analysis 16 alone.
            %
            %WHICH PARTICIPANT. The columns of er_var_ss1 are indexed by the
            %participant's Stan index id2, not by the row of the participant
            %table (psyrat_ssrel_diffdynrel_trt_rescor_gamma_ls:
            %col = idtable.id2(c)). Column 2 therefore belongs to the
            %participant whose id2 is 2. The first version of this test took
            %the second table row instead (id 10, whose id2 is 3), which was
            %wrong about the calculator; the participant is now read from the
            %result's own table.
            column = 2;
            ar = PsyRATGammaGateFixture.special('signed_ar1');
            %Standardized (the column is 1.2 + 0.05 * AR(1)) and given a log-SD
            %spread of 0.5, so that this participant's residual variance
            %dominates the variation of its SEMs across draws.
            values = -0.3 + 0.5 * ((ar(:) - 1.2) / 0.05);
            [REL,truth] = PsyRATGammaGateFixture.build('Subject',true, ...
                'Override',{'er_var_ss1',column,values});
            people = REL.out.ssinfo{1};
            who = people.id(people.id2 == column);
            t.assertNumElements(who,1,'Fixture control: one participant has this Stan index.');
            idtext = char(string(who));
            profile = ['participant:' idtext];
            %Fixture controls: the planted draws are what the result stores
            %for that column, their effective sample size in chain order is
            %below the gate's minimum (so a quantity they dominate must
            %fail), and the other participants' columns are independent draws.
            minimum = psyrat_gamma_difftrt_policy().gate.ess_bulk_min;
            planted = psyrat_mcmc_precision( ...
                PsyRATGammaGateFixture.chainMatrix(truth,1,'er_var_ss1',column));
            t.assertLessThan(planted.ess_bulk,minimum / 2);
            for other = setdiff(1:3,column)
                d = psyrat_mcmc_precision( ...
                    PsyRATGammaGateFixture.chainMatrix(truth,1,'er_var_ss1',other));
                t.assertGreaterThan(d.ess_bulk,2 * minimum);
            end

            G = psyrat_gamma_difftrt_gate(REL,localSel());
            localAssertEvaluated(t,G);
            t.verifyTrue(G.analysis15.passed,strjoin(G.analysis15.reasons,' | '));
            t.verifyFalse(G.analysis16.passed);
            t.verifyEqual(G.analysis16.status,'failed');
            T = G.strata(1).quantities;
            failed = T(T.gated & strcmp(T.outcome,'failed'),:);
            t.verifyGreaterThan(height(failed),0);
            t.verifyTrue(all(strcmp(failed.role,'participant')));
            t.verifyTrue(all(strcmp(failed.profile,profile)), ...
                strjoin(unique(failed.profile),', '));
            t.verifyFalse(any(failed.in15));
            sem = localRow(t,T,['participant.CES.' idtext '.SEMd']);
            t.verifyEqual(sem.outcome{1},'failed');
            t.verifyEqual(sem.c_ess_bulk{1},'failed');
            %The other participants' rows all passed.
            others = T(strcmp(T.role,'participant') & ~strcmp(T.profile,profile),:);
            t.verifyEqual(height(others),2 * 6);
            t.verifyTrue(all(strcmp(others.outcome,'passed')));
            %Low effective sample sizes are refit-eligible.
            t.verifyTrue(G.analysis16.refit_allowed,strjoin(G.analysis16.codes,', '));
            t.verifyFalse(G.analysis15.refit_allowed);   %nothing to refit: it passed
            t.verifyEqual(G.strata(1).analysis15.counts.failed,0);
            t.verifyEqual(G.strata(1).analysis16.counts.failed,height(failed));
            t.verifyEqual(G.strata(1).analysis16.worst.ess_bulk.profile,profile);
        end

        function testAnalysis16GateIsNotApplicableToAnAnalysis15Result(t)
            G = localGate(t,'central',localSel());
            t.verifyFalse(G.analysis15.passed);
            A = G.analysis16;
            t.verifyFalse(A.applicable);
            t.verifyEqual(A.status,'not_applicable');
            t.verifyFalse(A.passed);
            t.verifyFalse(A.refit_allowed);
            t.verifyEmpty(A.reasons,'Not applicable is not a failure and has no reason.');
            t.verifyEmpty(A.failing_strata);
            t.verifyEqual(G.strata(1).analysis16.status,'not_applicable');
            t.verifyFalse(any(G.strata(1).quantities.in16));
        end

        function testOneFailingStratumFailsTheOverallGateAndIsNamed(t)
            %Two strata; the heavy tail is planted in the second only.
            REL = PsyRATGammaGateFixture.build('NStrata',2,'Stratum',2, ...
                'Plant',{'pos_heavy_mean','sd_occ',2});
            G = psyrat_gamma_difftrt_gate(REL,localSel());
            t.verifyEqual(G.nstrata,2);
            t.verifyNumElements(G.strata,2);
            t.verifyTrue(G.strata(1).analysis15.passed, ...
                strjoin(G.strata(1).analysis15.reasons,' | '));
            t.verifyFalse(G.strata(2).analysis15.passed);
            t.verifyFalse(G.analysis15.passed);
            t.verifyEqual(G.analysis15.failing_strata,2);
            t.verifyEqual(G.analysis15.failing_labels,{'G2'});
            t.verifyTrue(G.analysis15.refit_allowed);
            t.verifyEqual(G.analysis15.worst.khat.stratum,2);
            t.verifyEqual(G.strata(2).stratum,2);
            t.verifyEqual(G.strata(2).label,'G2');
            %Each stratum has its own table and its own index.
            t.verifyEqual(G.strata(1).quantities.name,G.strata(2).quantities.name);
            t.verifyNotEqual(G.strata(1).quantities.mean,G.strata(2).quantities.mean);

            %A record bound to the other stratum is refused for that stratum
            %only, and the overall gate then cannot be refitted.
            R = REL;
            R.out.draw_index(1,[1 2]) = R.out.draw_index(1,[2 1]);
            G = psyrat_gamma_difftrt_gate(R,localSel());
            t.verifyFalse(G.analysis15.passed);
            t.verifyFalse(G.analysis15.refit_allowed);
            t.verifyEqual(G.analysis15.failing_strata,[1 2]);
            t.verifyTrue(ismember('chain_order_unavailable:stratum_mismatch', ...
                G.strata(1).reasons));
        end
    end

    % =====================================================================
    % Refusals, damage, and side effects
    % =====================================================================
    methods (Test)

        function testOtherDesignsAndGarbageAreRefusedWithoutAnError(t)
            REL = localBuild(t,'h15_1');
            other = REL;
            other.family = 'gaussian';
            cases = {other, struct(), [], 42, 'text', {REL}, struct('analysis','ic_diff_dynrel_trt')};
            for k = 1:numel(cases)
                G = psyrat_gamma_difftrt_gate(cases{k},localSel());
                for a = {'analysis15','analysis16'}
                    t.verifyFalse(G.(a{1}).passed);
                    t.verifyFalse(G.(a{1}).refit_allowed);
                    t.verifyEqual(G.(a{1}).reasons,{'not_gamma_difftrt'});
                end
            end
            %Called with the result alone: the default selection is used.
            G = psyrat_gamma_difftrt_gate(42);
            t.verifyEqual(G.analysis15.reasons,{'not_gamma_difftrt'});
            %Called with no argument at all: refused like any other input
            %that is not a result, without an error.
            [G,timing] = psyrat_gamma_difftrt_gate();
            for a = {'analysis15','analysis16'}
                t.verifyFalse(G.(a{1}).passed);
                t.verifyFalse(G.(a{1}).refit_allowed);
                t.verifyEqual(G.(a{1}).reasons,{'not_gamma_difftrt'});
            end
            t.verifyEqual(G.cost.seam_calls,0);
            t.verifyTrue(isfinite(timing.seconds.total));
        end

        function testBadSelectionsAreRefused(t)
            REL = localBuild(t,'h15_1');
            G = psyrat_gamma_difftrt_gate(REL,5);
            localVerifyUnqualified(t,G,'bad_selection:sel_must_be_a_scalar_struct_or_empty');
            G = psyrat_gamma_difftrt_gate(REL,struct('reltype',4));
            t.verifyTrue(ismember('bad_selection',G.analysis15.codes));
            t.verifyFalse(G.analysis15.passed);
            %A misspelled setting must not fall back to a default silently.
            G = psyrat_gamma_difftrt_gate(REL,struct('ngrid',3,'CIwidth',0.9));
            localVerifyUnqualified(t,G,'seam_not_ok:unknown_sel_field');
            %The seam's test hook is not a selection and cannot be reached
            %through the gate.
            G = psyrat_gamma_difftrt_gate(REL,struct('ngrid',3,'fault','permute_draws'));
            localVerifyUnqualified(t,G,'bad_selection:fault_is_not_a_selection');
            t.verifyEqual(G.cost.seam_calls,0);
            %A one-node grid would leave corners out of the surface.
            for bad = {1, 0, 2.5, NaN, 'three', [2 3]}
                G = psyrat_gamma_difftrt_gate(REL,struct('ngrid',bad{1},'reltype',3));
                localVerifyUnqualified(t,G, ...
                    'bad_selection:ngrid_must_be_an_integer_of_at_least_2');
            end
        end

        function testCornersAreTheSameForEveryAdmissibleGrid(t)
            %The corners are the first and last node of each axis, and
            %linspace returns its end points exactly for two nodes or more,
            %so the smallest admissible grid gates the same surface numbers
            %as a larger one.
            REL = localBuild(t,'h15_2');
            G3 = localGate(t,'h15_2',localSel());
            G2 = psyrat_gamma_difftrt_gate(REL,struct('ngrid',2,'reltype',3));
            t.verifyTrue(G2.analysis15.passed,strjoin(G2.analysis15.reasons,' | '));
            T2 = G2.strata(1).quantities;
            T3 = G3.strata(1).quantities;
            t.verifyEqual(T2.name,T3.name);
            surface = strcmp(T2.role,'surface');
            t.verifyEqual(nnz(surface),60);
            %To a tolerance, not exactly: with two moderators the surface is a
            %matrix product, which may round differently for another number
            %of nodes.
            t.verifyEqual(T2.mean(surface),T3.mean(surface),'RelTol',1e-9);
            t.verifyEqual(T2.ess_bulk(surface),T3.ess_bulk(surface),'RelTol',1e-9);
            t.verifyEqual(G2.strata(1).resolved.z1([1 end]),G3.strata(1).resolved.z1([1 end]));
        end

        function testDamagedResultsNeverThrowAndNeverPass(t)
            REL = localBuild(t,'h16_1');
            damaged = cell(1,0);
            R = REL; R.out = 5;                               damaged{end+1} = R;
            R = REL; R.out = rmfield(R.out,'labels');         damaged{end+1} = R;
            R = REL; R.out.b{1} = 'not draws';                damaged{end+1} = R;
            R = REL; R.out.sampler_diag{1} = 'not a record';  damaged{end+1} = R;
            R = REL; R.out.draw_index{1} = [];                damaged{end+1} = R;
            R = REL; R.out.cor_id{1} = R.out.cor_id{1}(1:10,:,:); damaged{end+1} = R;
            R = REL; R.out.sd_occ{1}{3,1} = NaN;              damaged{end+1} = R;
            R = REL; R.out.ssinfo{1} = [];                    damaged{end+1} = R;
            R = REL; R.out.joint_log_lik{1} = 'x';            damaged{end+1} = R;
            R = REL; R.out.sampler_diag{1}.energy = [];       damaged{end+1} = R;
            for k = 1:numel(damaged)
                G = psyrat_gamma_difftrt_gate(damaged{k},localSel());
                ctx = sprintf('damage %d',k);
                t.verifyFalse(G.analysis16.passed,ctx);
                t.verifyFalse(G.analysis16.refit_allowed,ctx);
                t.verifyNotEmpty(G.analysis16.reasons,ctx);
                t.verifyEqual(G.analysis16.status,'failed',ctx);
                P = psyrat_gamma_difftrt_policy();
                t.verifyTrue(any(ismember(G.analysis16.codes,P.refit.never_retried_reasons)), ...
                    [ctx ': ' strjoin(G.analysis16.codes,', ')]);
            end
        end

        function testGateLeavesItsInputAndTheRandomStreamUntouched(t)
            %MATLAB passes REL by value, so the gate cannot change the
            %caller's copy of plain data; the comparison guards against a
            %handle object entering a result. The random stream is the real
            %risk: MatlabStan seeds it, and a diagnostic that drew from it
            %would make later results depend on whether the gate ran.
            REL = localBuild(t,'h16_1');
            before = REL;
            rng(20261119,'twister');
            state = rng;
            reference = rand(1,5);
            rng(state);
            G = psyrat_gamma_difftrt_gate(REL,localSel());
            t.verifyEqual(rng,state);
            t.verifyEqual(rand(1,5),reference);
            t.verifyTrue(isequaln(REL,before));
            t.verifyTrue(G.analysis16.passed,strjoin(G.analysis16.reasons,' | '));
            %Same input, same record: no hidden state between calls.
            t.verifyTrue(isequaln(psyrat_gamma_difftrt_gate(REL,localSel()),G));
        end

        function testFrozenStretchFailsTheSamplerPartAtThePolicyLengthAndNotBelow(t)
            %OWNER RULING 2 OF 2026-11-20: "A run of 10 or more consecutive
            %identical log-density values in any chain fails the sampler
            %criteria. It is classed with divergences and tree-depth
            %saturation: no refit by adding iterations. The pilot records
            %the longest run in every chain."
            %The run is planted in the stored log density of a healthy
            %result, at the policy's length (which fails) and one below it
            %(which passes). The length is read from the policy, so the test
            %follows the policy's number; that the number is 10 is pinned in
            %testPolicyIsPinnedValueByValue.
            %FAILURE MODES this test catches: no criterion at all; a wrong
            %boundary (9 failing, or 10 passing); a frozen chain that is
            %refit-eligible; a longest run that is not recorded per chain.
            [REL,truth] = localBuild(t,'h15_1');
            sel = localSel();
            P = psyrat_gamma_difftrt_policy();
            cut = P.gate.lp_frozen_run_min;
            n = truth(1).niter;
            lp0 = REL.out.sampler_diag{1}.lp;
            t.assertEqual(lp0,reshape(truth(1).fields.lp__,n,truth(1).nchains), ...
                'Fixture control: the capture stores lp__ as iterations by chains, in chain order.');
            t.assertGreaterThan(n,200 + 2 * cut,'Fixture control: room for the planted runs.');

            %A healthy result: no value repeats, and the record says so for
            %every chain.
            G = localGate(t,'h15_1',sel);
            S = G.strata(1).sampler;
            t.verifyEqual(S.c_frozen,'passed');
            t.verifyEqual(S.lp_longest_repeat_run,[1 1 1 1]);
            t.verifyEqual(S.lp_frozen_run_min,cut);
            t.verifyEqual(G.strata(1).analysis15.worst.frozen.value,1);
            t.verifyEqual(G.strata(1).analysis15.worst.frozen.outcome,'passed');

            %(a) ONE BELOW THE LENGTH, in chain 3 from iteration 201: passes,
            %and the run is on record although it is below the cutoff.
            R = REL;
            R.out.sampler_diag{1}.lp(201:200 + cut - 1,3) = lp0(201,3);
            G = psyrat_gamma_difftrt_gate(R,sel);
            S = G.strata(1).sampler;
            t.verifyEqual(S.lp_longest_repeat_run,[1 1 cut - 1 1]);
            t.verifyEqual(S.c_frozen,'passed');
            t.verifyEqual(G.strata(1).lp.run_start,[1 1 201 1]);
            t.verifyTrue(G.analysis15.passed,strjoin(G.analysis15.reasons,' | '));
            t.verifyEqual(G.strata(1).analysis15.worst.frozen.value,cut - 1);
            t.verifyEqual(G.strata(1).analysis15.worst.frozen.profile,'chain 3');

            %(b) AT THE LENGTH: fails the sampler part, with its own reason.
            R.out.sampler_diag{1}.lp(201:200 + cut,3) = lp0(201,3);
            G = psyrat_gamma_difftrt_gate(R,sel);
            S = G.strata(1).sampler;
            A = G.strata(1).analysis15;
            t.verifyEqual(S.lp_longest_repeat_run,[1 1 cut 1]);
            t.verifyEqual(S.c_frozen,'failed');
            t.verifyEqual({S.c_divergent,S.c_treedepth,S.c_ebfmi},{'passed','passed','passed'});
            t.verifyTrue(S.available,'A frozen chain is a failure, not an unavailable diagnostic.');
            t.verifyFalse(A.passed);
            t.verifyFalse(G.analysis15.passed);
            t.verifyEqual(G.analysis15.status,'failed');
            t.verifyEqual(G.analysis15.codes,{'frozen_chain'});
            t.verifyEqual(G.analysis15.reasons,{'frozen_chain'});
            t.verifyTrue(G.analysis15.evaluable);
            %Every quantity still passed: the sampler alone failed the gate.
            t.verifyEqual(A.counts.failed,0);
            t.verifyEqual(A.worst.frozen.value,cut);
            t.verifyEqual(A.worst.frozen.outcome,'failed');
            t.verifyEqual(A.worst.frozen.profile,'chain 3');
            t.verifyEqual(A.worst.frozen.quantity,'sampler');
            %NOT REFIT-ELIGIBLE: it is on the never-retried list.
            t.verifyFalse(A.refit_allowed);
            t.verifyFalse(G.analysis15.refit_allowed);
            t.verifyTrue(ismember('frozen_chain',P.refit.never_retried_reasons));

            %(c) THE LENGTH IS THE POLICY'S. Through the policy seam (so the
            %gate cannot pass; the criterion is what is read): one shorter,
            %and the run of (a) fails; one longer, and the run of (b) passes.
            below = REL;
            below.out.sampler_diag{1}.lp(201:200 + cut - 1,3) = lp0(201,3);
            Q = P;
            Q.gate.lp_frozen_run_min = cut - 1;
            G = psyrat_gamma_difftrt_gate(below,sel,Q);
            t.verifyEqual(G.strata(1).sampler.c_frozen,'failed');
            t.verifyEqual(G.strata(1).sampler.lp_frozen_run_min,cut - 1);
            t.verifyTrue(ismember('frozen_chain',G.analysis15.codes));
            Q.gate.lp_frozen_run_min = cut + 1;
            G = psyrat_gamma_difftrt_gate(R,sel,Q);
            t.verifyEqual(G.strata(1).sampler.c_frozen,'passed');
            t.verifyFalse(ismember('frozen_chain',G.analysis15.codes));
        end

        function testFrozenRunIsCountedWithinEachChainAndRecordedForEveryChain(t)
            %FAILURE MODE: a run counted across chains. The stored log
            %density is iterations by chains; read as one long column, the
            %end of chain 1 is followed by the start of chain 2. A value
            %repeated over the last iterations of chain 1 and the first of
            %chain 2 is two short runs, one per chain, and must pass, while
            %the same number of equal values inside one chain fails.
            [REL,truth] = localBuild(t,'h15_1');
            sel = localSel();
            cut = psyrat_gamma_difftrt_policy().gate.lp_frozen_run_min;
            n = truth(1).niter;
            lp0 = REL.out.sampler_diag{1}.lp;
            half = ceil(cut / 2) + 1;
            t.assertGreaterThanOrEqual(2 * half,cut, ...
                'Fixture control: read across the boundary, the run would reach the cutoff.');
            t.assertLessThan(half,cut,'Fixture control: within a chain it does not.');
            v = lp0(n,1);
            R = REL;
            R.out.sampler_diag{1}.lp(n - half + 1:n,1) = v;
            R.out.sampler_diag{1}.lp(1:half,2) = v;
            %Control on the fixture: in the column-major reading the equal
            %values are consecutive.
            stacked = R.out.sampler_diag{1}.lp(:);
            t.assertTrue(all(stacked(n - half + 1:n + half) == v));
            G = psyrat_gamma_difftrt_gate(R,sel);
            S = G.strata(1).sampler;
            t.verifyEqual(S.lp_longest_repeat_run,[half half 1 1]);
            t.verifyEqual(S.c_frozen,'passed','A run was counted across a chain boundary.');
            t.verifyTrue(G.analysis15.passed,strjoin(G.analysis15.reasons,' | '));
            t.verifyEqual(G.strata(1).lp.run_start,[n - half + 1, 1, 1, 1]);
            %The same number of equal values within chain 1 alone: fails.
            R = REL;
            R.out.sampler_diag{1}.lp(n - 2 * half + 1:n,1) = v;
            G = psyrat_gamma_difftrt_gate(R,sel);
            t.verifyEqual(G.strata(1).sampler.lp_longest_repeat_run,[2 * half 1 1 1]);
            t.verifyEqual(G.strata(1).sampler.c_frozen,'failed');
            %Equal values ACROSS the chains at one iteration are not a run
            %either: a run is along the iterations of one chain.
            R = REL;
            R.out.sampler_diag{1}.lp(50,:) = lp0(50,1);
            G = psyrat_gamma_difftrt_gate(R,sel);
            t.verifyEqual(G.strata(1).sampler.lp_longest_repeat_run,[1 1 1 1]);
            t.verifyEqual(G.strata(1).sampler.c_frozen,'passed');

            %EQUAL VALUES THAT ARE NOT NEXT TO EACH OTHER ARE NOT A RUN
            %(statistical review of 2026-11-20, Minor 2). One value at every
            %second iteration of chain 4, as many times as the policy's
            %length: no two of them are neighbors, so the longest run stays
            %one. A count of the most frequent value in the chain, instead of
            %a count of identical CONSECUTIVE values, would fail the fit.
            v = lp0(101,4);
            R = REL;
            R.out.sampler_diag{1}.lp(101:2:101 + 2 * (cut - 1),4) = v;
            t.assertEqual(nnz(R.out.sampler_diag{1}.lp(:,4) == v),cut, ...
                'Fixture control: the value occurs as often as the policy''s length.');
            G = psyrat_gamma_difftrt_gate(R,sel);
            t.verifyEqual(G.strata(1).sampler.lp_longest_repeat_run,[1 1 1 1], ...
                'Equal values that are not consecutive were counted as a run.');
            t.verifyEqual(G.strata(1).lp.n_repeats,[0 0 0 0]);
            t.verifyEqual(G.strata(1).sampler.c_frozen,'passed');
            t.verifyTrue(G.analysis15.passed,strjoin(G.analysis15.reasons,' | '));

            %CONSECUTIVE VALUES THAT DIFFER IN THE LAST PLACE ARE NOT EQUAL.
            %As many consecutive iterations as the policy's length alternate
            %between a value and the next double above it. Equality is
            %exact, so the longest run stays one; a comparison with a
            %tolerance would see a run of the full length and fail the fit.
            w = v + eps(v);
            t.assertNotEqual(v,w,'Fixture control: two different doubles.');
            R = REL;
            R.out.sampler_diag{1}.lp(101:100 + cut,4) = v;
            R.out.sampler_diag{1}.lp(102:2:100 + cut,4) = w;
            t.assertLessThanOrEqual(max(abs(diff(R.out.sampler_diag{1}.lp(101:100 + cut,4)))),eps(v), ...
                'Fixture control: neighbors differ by one unit in the last place.');
            G = psyrat_gamma_difftrt_gate(R,sel);
            t.verifyEqual(G.strata(1).sampler.lp_longest_repeat_run,[1 1 1 1], ...
                'Values that differ in the last place were counted as equal.');
            t.verifyEqual(G.strata(1).sampler.c_frozen,'passed');
            t.verifyTrue(G.analysis15.passed,strjoin(G.analysis15.reasons,' | '));
            %THE NUMBER IS A COUNT OF VALUES: the same stretch made exactly
            %equal is a run of the policy's length, not of one fewer.
            R.out.sampler_diag{1}.lp(101:100 + cut,4) = v;
            G = psyrat_gamma_difftrt_gate(R,sel);
            t.verifyEqual(G.strata(1).sampler.lp_longest_repeat_run,[1 1 1 cut]);
            t.verifyEqual(G.strata(1).lp.n_repeats,[0 0 0 cut - 1]);
            t.verifyEqual(G.strata(1).sampler.c_frozen,'failed');

            %THE RECORD, THROUGH THE REAL CAPTURE. The runs are planted in
            %the sampled values themselves: chain 3 repeats its 400th value
            %for iterations 401 to 430 (31 equal values starting at 400) and
            %has a second, separate run of 3 starting at iteration 800;
            %chain 1 has a run of 5 starting at iteration 10. The longest
            %run of EVERY chain is recorded, the short ones too, and the
            %fit fails for chain 3.
            lp = reshape(truth(1).fields.lp__,n,truth(1).nchains);
            lp(401:430,3) = lp(400,3);
            lp(801:802,3) = lp(800,3);
            lp(11:14,1) = lp(10,1);
            frozen = PsyRATGammaGateFixture.build('Override',{'lp__',1,lp(:)});
            t.assertEqual(frozen.out.sampler_diag{1}.lp,lp, ...
                'Fixture control: the capture stored the planted values.');
            G = psyrat_gamma_difftrt_gate(frozen,sel);
            L = G.strata(1).lp;
            t.verifyTrue(L.available);
            t.verifyEqual(L.source,'sampler_diag.lp');
            t.verifyEqual(L.longest_repeat_run,[5 1 31 1]);
            t.verifyEqual(L.run_start,[10 1 400 1]);
            %Iterations equal to the one before them: L - 1 per run. Chain
            %3 has runs of 31 and 3, so 30 + 2.
            t.verifyEqual(L.n_repeats,[4 0 32 0]);
            %Iterations inside runs of two or more: L per run, 31 + 3.
            t.verifyEqual(L.n_in_runs,[5 0 34 0]);
            t.verifyEqual(L.niter,n);
            t.verifyEqual(G.strata(1).sampler.lp_longest_repeat_run,L.longest_repeat_run);
            t.assertGreaterThanOrEqual(31,cut,'Fixture control: the long run is at or above the cutoff.');
            t.assertLessThan(5,cut,'Fixture control: the short run is below it.');
            t.verifyEqual(G.strata(1).sampler.c_frozen,'failed');
            t.verifyEqual(G.analysis15.codes,{'frozen_chain'});
            t.verifyFalse(G.analysis15.refit_allowed);
            t.verifyEqual(G.strata(1).analysis15.worst.frozen.value,31);
            t.verifyEqual(G.strata(1).analysis15.worst.frozen.profile,'chain 3');
        end

        function testFrozenChainIsNeverRefittedWhateverElseFailed(t)
            %"Classed with divergences and tree-depth saturation: no refit by
            %adding iterations." A fit that fails only through criteria a
            %refit may cure is refit-eligible; the same fit with a frozen
            %stretch is not. FAILURE MODE: a frozen chain that gets refitted.
            sel = localSel();
            cut = psyrat_gamma_difftrt_policy().gate.lp_frozen_run_min;
            REL = localBuild(t,'crossing_ar1');
            G0 = localGate(t,'crossing_ar1',sel);
            t.assertTrue(G0.analysis15.refit_allowed, ...
                'Fixture control: without the frozen stretch the fit is refit-eligible.');
            R = REL;
            R.out.sampler_diag{1}.lp(301:300 + cut,2) = R.out.sampler_diag{1}.lp(301,2);
            G = psyrat_gamma_difftrt_gate(R,sel);
            t.verifyFalse(G.analysis15.passed);
            t.verifyTrue(ismember('frozen_chain',G.analysis15.codes));
            t.verifyEqual(setdiff(G.analysis15.codes,'frozen_chain'),sort(G0.analysis15.codes), ...
                'The precision failures are still on record beside the frozen chain.');
            t.verifyFalse(G.analysis15.refit_allowed);
            t.verifyFalse(G.strata(1).analysis15.refit_allowed);
            t.verifyTrue(G.analysis15.evaluable);
            %A frozen stretch alone, in a result with a marked quantity: the
            %gate fails for the chain and the mark stays on record.
            R = localBuild(t,'crossing15');
            R.out.sampler_diag{1}.lp(301:300 + cut,2) = R.out.sampler_diag{1}.lp(301,2);
            G = psyrat_gamma_difftrt_gate(R,sel);
            t.verifyEqual(G.analysis15.codes,{'frozen_chain'});
            t.verifyFalse(G.analysis15.refit_allowed);
            t.verifyEqual(G.strata(1).analysis15.mean_not_certified.count,1);
        end

        function testUnavailableLogDensityFailsTheSamplerPartAsUnavailable(t)
            %Owner ruling 2 of 2026-11-20 with Spec 3.2, "Unavailable
            %diagnostics fail": when the log density or the chain order is
            %unavailable, the frozen-stretch criterion is unavailable, and
            %the gate fails without a refit. Under policy version 3 a
            %missing log density had no effect on the gate.
            REL = localBuild(t,'h15_1');
            sel = localSel();

            %(a) A result captured before the field existed.
            R = REL;
            R.out.sampler_diag{1} = rmfield(R.out.sampler_diag{1},'lp');
            G = psyrat_gamma_difftrt_gate(R,sel);
            localVerifyUnqualified(t,G,'sampler_diag_unavailable:lp_unavailable');
            S = G.strata(1).sampler;
            t.verifyEqual(S.c_frozen,'unavailable');
            t.verifyEqual({S.c_divergent,S.c_treedepth,S.c_ebfmi},{'passed','passed','passed'});
            t.verifyFalse(S.available);
            t.verifyFalse(G.analysis15.evaluable);
            t.verifyEqual(G.analysis15.codes,{'sampler_diag_unavailable'});
            t.verifyFalse(G.strata(1).lp.available);
            t.verifyEqual(G.strata(1).lp.reason,'lp_unavailable');
            t.verifyEqual(G.strata(1).analysis15.worst.frozen.outcome,'unavailable');
            t.verifyTrue(isnan(G.strata(1).analysis15.worst.frozen.value));
            %The per-quantity diagnostics do not need it and are complete.
            t.verifyEqual(G.strata(1).analysis15.counts.failed,0);

            %(b) An empty field.
            R = REL;
            R.out.sampler_diag{1}.lp = [];
            localVerifyUnqualified(t,psyrat_gamma_difftrt_gate(R,sel), ...
                'sampler_diag_unavailable:lp_unavailable');

            %(c) A field of the wrong shape is not read as a run length.
            R = REL;
            R.out.sampler_diag{1}.lp = R.out.sampler_diag{1}.lp(1:10,:);
            G = psyrat_gamma_difftrt_gate(R,sel);
            localVerifyUnqualified(t,G,'sampler_diag_unavailable:lp_unusable');
            t.verifyEqual(G.strata(1).lp.reason,'lp_unusable');
            t.verifyEqual(G.strata(1).sampler.c_frozen,'unavailable');

            %(d) A nonfinite value.
            for bad = [NaN Inf]
                R = REL;
                R.out.sampler_diag{1}.lp(7,2) = bad;
                localVerifyUnqualified(t,psyrat_gamma_difftrt_gate(R,sel), ...
                    'sampler_diag_unavailable:lp_unusable');
            end

            %(e) A program output without the lp__ column: the capture marks
            %its whole sampler record unavailable, and says which column.
            R = PsyRATGammaGateFixture.build('Drop',{'lp__'});
            t.assertFalse(R.out.sampler_diag{1}.available,'Fixture control.');
            G = psyrat_gamma_difftrt_gate(R,sel);
            localVerifyUnqualified(t,G,'sampler_diag_unavailable:missing_column:lp__');
            t.verifyEqual(G.strata(1).sampler.c_frozen,'unavailable');

            %(f) Chain order unavailable: the criterion is unavailable, the
            %stratum fails for its chain-order reason, and no second reason
            %is added for the log density.
            R = REL;
            R.out.draw_index{1}.verified = false;
            G = psyrat_gamma_difftrt_gate(R,sel);
            localVerifyUnqualified(t,G,'chain_order_unavailable:index_unverified');
            t.verifyEqual(G.strata(1).sampler.c_frozen,'unavailable');
            t.verifyFalse(any(strncmp(G.analysis15.reasons,'sampler_diag_unavailable:lp', ...
                numel('sampler_diag_unavailable:lp'))));
        end
    end

    % =====================================================================
    % Boundaries of every comparison
    % =====================================================================
    methods (Test)

        function testEveryComparisonHasTheSpecifiedStrictness(t)
            %Spec 3.2 states the strictness of every rule: R-hat BELOW its
            %maximum, effective sample sizes AT LEAST their minimum, standard
            %errors AT MOST their tolerance, k BELOW its maximum, E-BFMI AT
            %LEAST its minimum. Through the policy seam each threshold is set
            %exactly equal to a value the healthy result holds, and then one
            %unit in the last place to the other side. The outcome of every
            %row must be the stated comparison of its own number with the
            %threshold, so a gate with any operator flipped fails here.
            REL = localBuild(t,'h15_1');
            sel = localSel();
            base = localGate(t,'h15_1',sel);
            t.assertTrue(base.analysis15.passed,strjoin(base.analysis15.reasons,' | '));
            T0 = base.strata(1).quantities;
            S0 = base.strata(1).sampler;
            g = T0.gated;
            isB = g & strcmp(T0.class,'bounded');
            isP = g & strcmp(T0.class,'positive');
            isS = g & strcmp(T0.class,'signed');
            printedS = isS & T0.printed_lower & T0.printed_upper;
            t.assertTrue(all(T0.printed_lower(isP) & T0.printed_upper(isP)));

            %Observed values to stand on: a middle one for each criterion,
            %so that rows fall on both sides of it.
            rhat = localMiddle(T0.rhat(g));
            bulk = localMiddle(T0.ess_bulk(g));
            tail = localMiddle(T0.ess_tail(g));
            mabs = localMiddle(T0.mcse_mean(isB));
            khat = localMiddle(T0.khat(isP));
            endP = localMiddle(T0.ess_lower(isP));
            endS = localMiddle(T0.ess_upper(printedS));
            ebfmi = min(S0.ebfmi);
            %The two relative rules are product comparisons. A tolerance at
            %which tolerance * base equals the standard error exactly, and
            %the nearest tolerance at which the product is below it.
            [meanP,meanPbelow] = localProductBoundary(t,T0.mcse_mean(isP),abs(T0.mean(isP)));
            [sdP,sdPbelow] = localProductBoundary(t,T0.mcse_mean(isP),T0.sd(isP));
            [sdS,sdSbelow] = localProductBoundary(t,T0.mcse_mean(isS),T0.sd(isS));

            %--- (A) Every threshold exactly at an observed value.
            P = psyrat_gamma_difftrt_policy();
            P.gate.rhat_max = rhat;
            P.gate.ess_bulk_min = bulk;
            P.gate.ess_tail_min = tail;
            P.gate.bounded.mcse_abs_max = mabs;
            P.gate.positive.khat_max = khat;
            P.gate.positive.ess_endpoint_min = endP;
            P.gate.signed.ess_endpoint_min = endS;
            P.gate.ebfmi_min = ebfmi;
            P.gate.positive.mcse_rel_mean_max = meanP;
            P.gate.positive.mcse_rel_sd_max = sdP;
            P.gate.signed.mcse_rel_sd_max = sdS;
            A = psyrat_gamma_difftrt_gate(REL,sel,P);
            TA = A.strata(1).quantities;
            t.assertEqual(TA.name,T0.name);
            %R-hat strictly below: the row AT the threshold fails.
            localVerifyOutcome(t,TA.c_rhat(g),T0.rhat(g) < rhat,T0.rhat(g) == rhat,'failed','R-hat');
            %Effective sample sizes at least: the row at the threshold passes.
            localVerifyOutcome(t,TA.c_ess_bulk(g),T0.ess_bulk(g) >= bulk, ...
                T0.ess_bulk(g) == bulk,'passed','bulk ESS');
            localVerifyOutcome(t,TA.c_ess_tail(g),T0.ess_tail(g) >= tail, ...
                T0.ess_tail(g) == tail,'passed','tail ESS');
            localVerifyOutcome(t,TA.c_ess_lower(isP),T0.ess_lower(isP) >= endP, ...
                T0.ess_lower(isP) == endP,'passed','endpoint ESS, positive');
            localVerifyOutcome(t,TA.c_ess_upper(printedS),T0.ess_upper(printedS) >= endS, ...
                T0.ess_upper(printedS) == endS,'passed','endpoint ESS, signed');
            %Standard errors at most: the row at the tolerance passes.
            localVerifyOutcome(t,TA.c_mcse_abs(isB),T0.mcse_mean(isB) <= mabs, ...
                T0.mcse_mean(isB) == mabs,'passed','absolute MCSE');
            localVerifyOutcome(t,TA.c_mcse_rel_mean(isP), ...
                T0.mcse_mean(isP) <= meanP .* abs(T0.mean(isP)), ...
                T0.mcse_mean(isP) == meanP .* abs(T0.mean(isP)),'passed','MCSE against the mean');
            localVerifyOutcome(t,TA.c_mcse_rel_sd(isP), ...
                T0.mcse_mean(isP) <= sdP .* T0.sd(isP), ...
                T0.mcse_mean(isP) == sdP .* T0.sd(isP),'passed','MCSE against the SD, positive');
            localVerifyOutcome(t,TA.c_mcse_rel_sd(isS), ...
                T0.mcse_mean(isS) <= sdS .* T0.sd(isS), ...
                T0.mcse_mean(isS) == sdS .* T0.sd(isS),'passed','MCSE against the SD, signed');
            %k strictly below: the row at the threshold fails.
            localVerifyOutcome(t,TA.c_khat(isP),T0.khat(isP) < khat,T0.khat(isP) == khat, ...
                'failed','tail k');
            %E-BFMI at least: the chain at the threshold passes.
            t.verifyEqual(A.strata(1).sampler.c_ebfmi,'passed');

            %--- (B) Every threshold one unit in the last place to the other
            %side: each row that stood at a threshold changes its outcome.
            P.gate.rhat_max = rhat + eps(rhat);
            P.gate.ess_bulk_min = bulk + eps(bulk);
            P.gate.ess_tail_min = tail + eps(tail);
            P.gate.bounded.mcse_abs_max = mabs - eps(mabs);
            P.gate.positive.khat_max = khat + eps(khat);
            P.gate.positive.ess_endpoint_min = endP + eps(endP);
            P.gate.signed.ess_endpoint_min = endS + eps(endS);
            P.gate.ebfmi_min = ebfmi + eps(ebfmi);
            P.gate.positive.mcse_rel_mean_max = meanPbelow;
            P.gate.positive.mcse_rel_sd_max = sdPbelow;
            P.gate.signed.mcse_rel_sd_max = sdSbelow;
            B = psyrat_gamma_difftrt_gate(REL,sel,P);
            TB = B.strata(1).quantities;
            localVerifyOutcome(t,TB.c_rhat(g),T0.rhat(g) < P.gate.rhat_max, ...
                T0.rhat(g) == rhat,'passed','R-hat, other side');
            localVerifyOutcome(t,TB.c_ess_bulk(g),T0.ess_bulk(g) >= P.gate.ess_bulk_min, ...
                T0.ess_bulk(g) == bulk,'failed','bulk ESS, other side');
            localVerifyOutcome(t,TB.c_ess_tail(g),T0.ess_tail(g) >= P.gate.ess_tail_min, ...
                T0.ess_tail(g) == tail,'failed','tail ESS, other side');
            localVerifyOutcome(t,TB.c_ess_lower(isP), ...
                T0.ess_lower(isP) >= P.gate.positive.ess_endpoint_min, ...
                T0.ess_lower(isP) == endP,'failed','endpoint ESS, positive, other side');
            localVerifyOutcome(t,TB.c_ess_upper(printedS), ...
                T0.ess_upper(printedS) >= P.gate.signed.ess_endpoint_min, ...
                T0.ess_upper(printedS) == endS,'failed','endpoint ESS, signed, other side');
            localVerifyOutcome(t,TB.c_mcse_abs(isB), ...
                T0.mcse_mean(isB) <= P.gate.bounded.mcse_abs_max, ...
                T0.mcse_mean(isB) == mabs,'failed','absolute MCSE, other side');
            localVerifyOutcome(t,TB.c_mcse_rel_mean(isP), ...
                T0.mcse_mean(isP) <= meanPbelow .* abs(T0.mean(isP)), ...
                T0.mcse_mean(isP) == meanP .* abs(T0.mean(isP)),'failed', ...
                'MCSE against the mean, other side');
            localVerifyOutcome(t,TB.c_mcse_rel_sd(isP), ...
                T0.mcse_mean(isP) <= sdPbelow .* T0.sd(isP), ...
                T0.mcse_mean(isP) == sdP .* T0.sd(isP),'failed', ...
                'MCSE against the SD, positive, other side');
            localVerifyOutcome(t,TB.c_mcse_rel_sd(isS), ...
                T0.mcse_mean(isS) <= sdSbelow .* T0.sd(isS), ...
                T0.mcse_mean(isS) == sdS .* T0.sd(isS),'failed', ...
                'MCSE against the SD, signed, other side');
            localVerifyOutcome(t,TB.c_khat(isP),T0.khat(isP) < P.gate.positive.khat_max, ...
                T0.khat(isP) == khat,'passed','tail k, other side');
            t.verifyEqual(B.strata(1).sampler.c_ebfmi,'failed');

            %--- (A2), (B2) THE ENDPOINT RULE IS TWO COMPARISONS, one for the
            %lower endpoint and one for the upper. In (A) and (B) the
            %threshold of the positive class stood on a lower-endpoint value
            %and that of the signed class on an upper-endpoint value. Here
            %each stands on the other endpoint, so that every one of the
            %four comparisons (two endpoints, two classes) has had a row
            %exactly at its threshold, at equality and one unit beyond.
            upperP = localMiddle(T0.ess_upper(isP));
            lowerS = localMiddle(T0.ess_lower(printedS));
            P = psyrat_gamma_difftrt_policy();
            P.gate.positive.ess_endpoint_min = upperP;
            P.gate.signed.ess_endpoint_min = lowerS;
            A2 = psyrat_gamma_difftrt_gate(REL,sel,P);
            TA2 = A2.strata(1).quantities;
            localVerifyOutcome(t,TA2.c_ess_upper(isP),T0.ess_upper(isP) >= upperP, ...
                T0.ess_upper(isP) == upperP,'passed','upper endpoint ESS, positive');
            localVerifyOutcome(t,TA2.c_ess_lower(printedS),T0.ess_lower(printedS) >= lowerS, ...
                T0.ess_lower(printedS) == lowerS,'passed','lower endpoint ESS, signed');
            P.gate.positive.ess_endpoint_min = upperP + eps(upperP);
            P.gate.signed.ess_endpoint_min = lowerS + eps(lowerS);
            B2 = psyrat_gamma_difftrt_gate(REL,sel,P);
            TB2 = B2.strata(1).quantities;
            localVerifyOutcome(t,TB2.c_ess_upper(isP), ...
                T0.ess_upper(isP) >= P.gate.positive.ess_endpoint_min, ...
                T0.ess_upper(isP) == upperP,'failed','upper endpoint ESS, positive, other side');
            localVerifyOutcome(t,TB2.c_ess_lower(printedS), ...
                T0.ess_lower(printedS) >= P.gate.signed.ess_endpoint_min, ...
                T0.ess_lower(printedS) == lowerS,'failed','lower endpoint ESS, signed, other side');

            %--- (C) The two counts are "at most": one divergence and one
            %saturated iteration pass when the maximum is one, and fail at
            %the policy's zero.
            R = REL;
            R.out.sampler_diag{1}.divergent(5,2) = 1;
            R.out.sampler_diag{1}.treedepth(7,3) = R.out.sampler_diag{1}.args.max_treedepth;
            P = psyrat_gamma_difftrt_policy();
            P.gate.divergent_max = 1;
            P.gate.treedepth_saturated_max = 1;
            C = psyrat_gamma_difftrt_gate(R,sel,P);
            t.verifyEqual(C.strata(1).sampler.c_divergent,'passed');
            t.verifyEqual(C.strata(1).sampler.c_treedepth,'passed');
            D = psyrat_gamma_difftrt_gate(R,sel);
            t.verifyEqual(D.strata(1).sampler.c_divergent,'failed');
            t.verifyEqual(D.strata(1).sampler.c_treedepth,'failed');
        end
    end

    % =====================================================================
    % Completeness of the gated set and the two lists of reasons
    % =====================================================================
    methods (Test)

        function testParticipantSideProblemsDoNotFailAnalysis15(t)
            %A problem that only the participant side can cause fails the
            %gate of analysis 16 and leaves the gate of analysis 15 alone.
            REL = localBuild(t,'h16_1');
            sel = localSel();

            %(a) The participant table lost a row after the fit: the design
            %count recorded by the capture says three participants, the
            %table holds two.
            R = REL;
            R.out.ssinfo{1} = R.out.ssinfo{1}(1:2,:);
            t.assertEqual(R.out.gamma_difftrt_design{1}.NSUB,3,'Fixture control.');
            G = psyrat_gamma_difftrt_gate(R,sel);
            t.verifyTrue(G.analysis15.passed,strjoin(G.analysis15.reasons,' | '));
            t.verifyTrue(G.analysis15.evaluable);
            t.verifyEmpty(G.strata(1).reasons);
            t.verifyEqual(G.strata(1).reasons16,{'gated_set_incomplete:participants'});
            t.verifyFalse(G.analysis16.passed);
            t.verifyFalse(G.analysis16.refit_allowed);
            t.verifyEqual(G.analysis16.codes,{'gated_set_incomplete'});
            t.verifyEqual(G.strata(1).gated_set.participants_expected,3);
            t.verifyEqual(G.strata(1).gated_set.participants_found,2);
            %Every participant row that exists still passed: the failure is
            %the missing participant, not a row.
            t.verifyEqual(G.strata(1).analysis16.counts.failed,0);

            %(a2) The same disagreement from the other side: the design count
            %says four participants and the table holds three.
            R = REL;
            R.out.gamma_difftrt_design{1}.NSUB = 4;
            G = psyrat_gamma_difftrt_gate(R,sel);
            t.verifyTrue(G.analysis15.passed,strjoin(G.analysis15.reasons,' | '));
            t.verifyEqual(G.strata(1).reasons16,{'gated_set_incomplete:participants'});
            t.verifyFalse(G.analysis16.passed);
            t.verifyEqual(G.strata(1).gated_set.participants_found,3);

            %(b) The design count itself is not on record.
            R = REL;
            R.out.gamma_difftrt_design{1}.available = false;
            G = psyrat_gamma_difftrt_gate(R,sel);
            t.verifyTrue(G.analysis15.passed,strjoin(G.analysis15.reasons,' | '));
            t.verifyEqual(G.strata(1).reasons16, ...
                {'gated_set_incomplete:participant_design_count_unavailable'});
            t.verifyFalse(G.analysis16.passed);

            %(c) The seam refuses in the SECOND coefficient-kind call, which
            %fetches nothing but a participant table. (Through the seam test
            %hook, so neither gate can pass; what is checked is where the
            %reason goes.)
            all3 = struct('ngrid',3);
            control = psyrat_gamma_difftrt_gate(REL,all3,[],@(R,s,q) localSeam(R,s,q,'identity',[]));
            t.verifyEqual(control.strata(1).reasons,{'seam_override'});
            t.verifyEmpty(control.strata(1).reasons16);
            t.verifyEqual(control.analysis16.codes,{'seam_override'});
            t.verifyEqual(control.seam_source,'test_seam_override');
            G = psyrat_gamma_difftrt_gate(REL,all3,[],@(R,s,q) localSeam(R,s,q,'fail_kind',2));
            t.verifyEqual(G.strata(1).reasons,{'seam_override'});
            t.verifyEqual(G.strata(1).reasons16,{'seam_not_ok:calculator_error'});
            t.verifyEqual(G.analysis15.codes,{'seam_override'}, ...
                'A failure of the second call leaked into the gate of analysis 15.');
            t.verifyEqual(sort(G.analysis16.codes),{'seam_not_ok','seam_override'});
            t.verifyEqual(G.strata(1).analysis15.counts.failed,0);
            t.verifyEqual(G.strata(1).analysis15.counts,control.strata(1).analysis15.counts);

            %(d) The seam throws in the THIRD call.
            G = psyrat_gamma_difftrt_gate(REL,all3,[],@(R,s,q) localSeam(R,s,q,'throw_kind',3));
            t.verifyEqual(G.strata(1).reasons,{'seam_override'});
            t.verifyEqual(G.strata(1).reasons16, ...
                {'building_block_error:seam:TestGammaDifftrtGate:plantedSeamError'});
            t.verifyEqual(G.analysis15.codes,{'seam_override'});

            %(e) The same refusal in the FIRST call concerns both gates.
            G = psyrat_gamma_difftrt_gate(REL,all3,[],@(R,s,q) localSeam(R,s,q,'fail_kind',1));
            t.verifyTrue(ismember('seam_not_ok:calculator_error',G.strata(1).reasons));
            t.verifyTrue(ismember('seam_not_ok',G.analysis15.codes));
        end

        function testIncompleteGatedSetIsRefused(t)
            %Spec 3.2: "every corner", "every reported variance component".
            %The seam's result is damaged through the seam test hook, and
            %each of the gate's own completeness checks must fire. With the
            %seam left as it is, none does.
            sel = localSel();
            for ndim = [1 2]
                REL = localBuild(t,sprintf('h15_%d',ndim));
                ctx = sprintf('%d moderator(s)',ndim);
                control = psyrat_gamma_difftrt_gate(REL,sel,[], ...
                    @(R,s,q) localSeam(R,s,q,'identity',[]));
                t.verifyEqual(control.strata(1).reasons,{'seam_override'},ctx);
                t.verifyTrue(control.strata(1).gated_set.checked,ctx);
                t.verifyEqual(control.strata(1).gated_set.ndim,ndim,ctx);
                t.verifyEmpty(control.strata(1).gated_set.surface_missing,ctx);
                t.verifyEmpty(control.strata(1).gated_set.varcomp_missing,ctx);
                t.verifyEmpty(control.strata(1).gated_set.varcomp_extra,ctx);

                %One corner of one coefficient kind is missing.
                if ndim == 1
                    corner = 'surface.CS.corner_2.ICCd';
                else
                    corner = 'surface.CS.corner_12.ICCd';
                end
                G = psyrat_gamma_difftrt_gate(REL,sel,[],@(R,s,q) localSeam(R,s,q,'drop',corner));
                t.verifyTrue(ismember('gated_set_incomplete:surface',G.strata(1).reasons),ctx);
                t.verifyEqual(G.strata(1).gated_set.surface_missing,{corner},ctx);
                t.verifyFalse(G.analysis15.evaluable,ctx);

                %The reference profile of one kind is missing.
                G = psyrat_gamma_difftrt_gate(REL,sel,[], ...
                    @(R,s,q) localSeam(R,s,q,'drop','surface.CE.reference.G'));
                t.verifyEqual(G.strata(1).gated_set.surface_missing, ...
                    {'surface.CE.reference.G'},ctx);

                %One row of the variance table is missing: the table the
                %summary returns has it, the gated set does not.
                G = psyrat_gamma_difftrt_gate(REL,sel,[], ...
                    @(R,s,q) localSeam(R,s,q,'drop','varcomp.sigma_p,12(0)'));
                t.verifyTrue(ismember('gated_set_incomplete:varcomp_rows',G.strata(1).reasons),ctx);
                t.verifyEqual(G.strata(1).gated_set.varcomp_missing,{'varcomp.sigma_p,12(0)'},ctx);
                t.verifyFalse(ismember('gated_set_incomplete:surface',G.strata(1).reasons),ctx);

                %A row the summary's table does not hold.
                G = psyrat_gamma_difftrt_gate(REL,sel,[], ...
                    @(R,s,q) localSeam(R,s,q,'extra','varcomp.sigma_p,12(0)'));
                t.verifyTrue(ismember('gated_set_incomplete:varcomp_rows',G.strata(1).reasons),ctx);
                t.verifyEqual(G.strata(1).gated_set.varcomp_extra,{'varcomp.planted_extra_row'},ctx);

                %The same row twice.
                G = psyrat_gamma_difftrt_gate(REL,sel,[], ...
                    @(R,s,q) localSeam(R,s,q,'duplicate','varcomp.sigma_p,12(0)'));
                t.verifyTrue(ismember('gated_set_incomplete:duplicate_row_name', ...
                    G.strata(1).reasons),ctx);

                %THE SUMMARY ITSELF STOPS PRINTING A ROW, and the seam, which
                %reads the same table, no longer returns it. The gated rows
                %then agree with the summary's table name for name, so that
                %comparison is silent; the row count the design implies is
                %what notices.
                hook = struct();
                hook.seam = @(R,s,q) localSeam(R,s,q,'drop','varcomp.sigma_p,12(0)');
                hook.summary = @(varargin) localSummaryWithout('sigma_p,12(0)',varargin{:});
                G = psyrat_gamma_difftrt_gate(REL,sel,[],hook);
                t.verifyTrue(ismember('gated_set_incomplete:varcomp_fewer_rows_than_design', ...
                    G.strata(1).reasons),[ctx ': ' strjoin(G.strata(1).reasons,' | ')]);
                t.verifyFalse(ismember('gated_set_incomplete:varcomp_rows',G.strata(1).reasons),ctx);
                t.verifyEmpty(G.strata(1).gated_set.varcomp_missing,ctx);
                t.verifyEqual(G.strata(1).gated_set.varcomp_rows_table, ...
                    G.strata(1).gated_set.varcomp_rows_min - 1,ctx);
                %Control: with the seam and the summary untouched the bound
                %is met exactly.
                t.verifyEqual(control.strata(1).gated_set.varcomp_rows_table, ...
                    control.strata(1).gated_set.varcomp_rows_min,ctx);
                t.verifyFalse(ismember('gated_set_incomplete:varcomp_fewer_rows_than_design', ...
                    control.strata(1).reasons),ctx);
            end
            %The lower bound from the design, 60 + 4 per moderator term + 1
            %for analysis 16, against the table each fixture really has:
            %64 and 72 rows for analysis 15, 65 and 73 for analysis 16.
            expectRows = [64 72; 65 73];
            for subject = [false true]
                for ndim = [1 2]
                    key = sprintf('h%d_%d',15 + subject,ndim);
                    ctx = key;
                    G = localGate(t,key,sel);
                    S = G.strata(1).gated_set;
                    t.verifyEqual(S.varcomp_rows_min,expectRows(1 + subject,ndim),ctx);
                    summ = psyrat_dynrel_summary(localBuild(t,key),'ngrid',3);
                    t.verifyEqual(height(summ.strata(1).varcomp),S.varcomp_rows_min,ctx);
                    t.verifyEqual(S.varcomp_rows_table,S.varcomp_rows_min,ctx);
                    T = G.strata(1).quantities;
                    t.verifyEqual(nnz(strcmp(T.role,'varcomp')),S.varcomp_rows_min,ctx);
                end
            end
            %The expected table rows come from the summary, so they are the
            %rows the summary prints for the result at hand.
            REL = localBuild(t,'h16_2');
            summ = psyrat_dynrel_summary(REL,'ngrid',3);
            G = localGate(t,'h16_2',sel);
            T = G.strata(1).quantities;
            t.verifyEqual(sort(T.name(strcmp(T.role,'varcomp'))), ...
                sort(strcat('varcomp.',summ.strata(1).varcomp.symbol)));
            t.verifyEqual(G.cost.table_summary_calls,1);
        end

        function testSeamVerdictIsHonoredByTheGate(t)
            %The gate must refuse a stratum on the SEAM'S OWN reasons. The
            %seam's test fault always adds a 'fault_injected' reason, so a
            %test through it would pass even if the gate ignored the reason
            %that matters. Here that tag is removed: what is left is what a
            %real misordered vector would produce.
            REL = localBuild(t,'h15_1');
            sel = localSel();
            G = psyrat_gamma_difftrt_gate(REL,sel,[],@(R,s,q) localSeam(R,s,q,'order_fault',[]));
            t.verifyTrue(ismember('seam_not_ok:draw_order_mismatch',G.strata(1).reasons), ...
                strjoin(G.strata(1).reasons,' | '));
            t.verifyFalse(ismember('seam_not_ok:fault_injected',G.strata(1).reasons));
            t.verifyFalse(G.analysis15.evaluable);
            %No diagnostic is computed from a seam that is not ok: only the
            %directly gated rows are in the table.
            T = G.strata(1).quantities;
            t.verifyFalse(any(strcmp(T.role,'surface')));
            t.verifyFalse(any(strcmp(T.role,'varcomp')));

            %The seam's reasons count even if its flag claims otherwise.
            G = psyrat_gamma_difftrt_gate(REL,sel,[], ...
                @(R,s,q) localSeam(R,s,q,'order_fault_claims_ok',[]));
            t.verifyTrue(ismember('seam_not_ok:draw_order_mismatch',G.strata(1).reasons));
            t.verifyFalse(any(strcmp(G.strata(1).quantities.role,'varcomp')));
            %A flag that is false with no reason given is still a refusal.
            G = psyrat_gamma_difftrt_gate(REL,sel,[],@(R,s,q) localSeam(R,s,q,'not_ok_silent',[]));
            t.verifyTrue(ismember('seam_not_ok:no_reason_given',G.strata(1).reasons));

            %Two strata handed back in the other order: each element says
            %which stratum it is, and the gate refuses both.
            two = PsyRATGammaGateFixture.build('NStrata',2);
            G = psyrat_gamma_difftrt_gate(two,sel,[],@(R,s,q) localSeam(R,s,q,'swap_strata',[]));
            for s = 1:2
                t.verifyTrue(ismember('seam_not_ok:stratum_mismatch',G.strata(s).reasons));
            end
            t.verifyEqual(G.analysis15.failing_strata,[1 2]);
            t.verifyFalse(G.analysis15.refit_allowed);
        end

        function testRowThatIsNotItsParameterIsRefused(t)
            %The element-for-element check of a hyperparameter row against
            %its stored field. The seam is made to return, for the row
            %s_p,1, the draws of that parameter in reverse order: same mean,
            %same quantiles, not the stored parameter.
            REL = localBuild(t,'h15_1');
            G = psyrat_gamma_difftrt_gate(REL,localSel(),[], ...
                @(R,s,q) localSeam(R,s,q,'reverse','varcomp.s_p,1'));
            t.verifyTrue(ismember('hyperparameter_row_mismatch:sd_id[1]',G.strata(1).reasons), ...
                strjoin(G.strata(1).reasons,' | '));
            t.verifyTrue(ismember('hyperparameter_row_mismatch',G.analysis15.codes));
            H = G.strata(1).hyperparameters;
            hit = strcmp({H.stan_name},'sd_id[1]');
            t.verifyFalse(H(hit).verified);
            t.verifyEqual(H(hit).check,'row_equals_stored_field');
            t.verifyEqual(nnz(~[H.verified]),1,'Only the damaged row may be unverified.');
            %The directly gated correlations say what their check is.
            direct = H(strcmp({H.via},'stored_draws'));
            t.verifyTrue(all(strcmp({direct.check},'stored_draws_read')));
            t.verifyTrue(all([direct.verified]));
            %A quantity whose class the gate does not know fails.
            G = psyrat_gamma_difftrt_gate(REL,localSel(),[], ...
                @(R,s,q) localSeam(R,s,q,'class','varcomp.sigma_p,12(0)'));
            row = localRow(t,G.strata(1).quantities,'varcomp.sigma_p,12(0)');
            t.verifyEqual(row.outcome{1},'failed');
            t.verifyEqual(row.reason{1},'class_unknown');
        end
    end

    % =====================================================================
    % Every documented reason code, reached from data or damage
    % =====================================================================
    methods (Test)

        function testEveryDocumentedReasonCodeIsReached(t)
            %Every code the gate documents is produced here, each by a
            %scenario built for it, in TWO SEPARATE BLOCKS.
            %  FROM DATA OR A DAMAGED RESULT, with no test hook: every code
            %  but five.
            %  THROUGH A TEST HOOK ONLY, because the gate's inputs cannot
            %  produce them:
            %    hyperparameter_row_mismatch  the seam returns a table row
            %                           that is not its stored parameter
            %    class_unknown          the seam returns a class the gate
            %                           does not know
            %    building_block_error   a function the gate calls raises an
            %                           error (here the seam)
            %    seam_override          the seam hook was used
            %    policy_override        the policy hook was used
            %  The first three are integrity guards against a seam that
            %  misbehaves; today's seam cannot be made to do so from a result.
            %No code is reached by a threshold override. A code no scenario
            %reaches fails the test, and so does a hook-only code that a data
            %scenario produces.
            sel = localSel();
            [REL,truth] = localBuild(t,'h15_1');
            di = REL.out.draw_index{1};
            chain_of_row = ceil(double(di.perm) / di.niter);
            reached = {};

            %Criterion failures from data. The two codes of the tail-k rule
            %are not failure codes (owner ruling 1 of 2026-11-20): they are
            %reached as MARKS, in the column not_certified, here and in the
            %three-valued scenario below, and must never be among a gate's
            %failure codes.
            G = localGate(t,'central',sel);
            reached = localExpectCodes(t,reached,G.analysis15.codes, ...
                {'mcse_rel_mean_high'},'heavy tail');
            t.verifyEmpty(intersect(G.analysis15.codes,{'khat_high','khat_unavailable'}));
            row = localRow(t,G.strata(1).quantities,'varcomp.s_o,1');
            reached = localExpectCodes(t,reached,row.not_certified, ...
                {'khat_high'},'tail-k crossing, as a mark');
            G = localGate(t,'specialB',localSelCI(0.95));
            row = localRow(t,G.strata(1).quantities,'varcomp.alpha_1(0)');
            reached = localExpectCodes(t,reached,strsplit(row.reason{1},';'), ...
                {'rhat_high','ess_bulk_low','ess_tail_low','mcse_rel_sd_high', ...
                'ess_endpoint_low'},'autocorrelated intercept');

            %The absolute rule of the bounded class: an autocorrelated
            %person SD with a wide spread drives the coefficients.
            ar = PsyRATGammaGateFixture.special('signed_ar1');
            w = (ar(:) - 1.2) / 0.05;
            R = PsyRATGammaGateFixture.build('Override',{'sd_id',1,0.25 * exp(0.6 * w)});
            G = psyrat_gamma_difftrt_gate(R,sel);
            localAssertEvaluated(t,G);
            row = localRow(t,G.strata(1).quantities,'surface.CES.reference.G');
            t.verifyEqual(row.c_mcse_abs{1},'failed');
            reached = localExpectCodes(t,reached,strsplit(row.reason{1},';'), ...
                {'mcse_abs_high'},'autocorrelated person SD');

            %Sampler failures, a nonfinite draw, a constant, a stuck chain
            %and the two contract codes, in one damaged result.
            R = REL;
            n = size(R.out.sampler_diag{1}.energy,1);
            R.out.sampler_diag{1}.divergent(5,2) = 1;
            R.out.sampler_diag{1}.treedepth(7,3) = R.out.sampler_diag{1}.args.max_treedepth;
            R.out.sampler_diag{1}.energy(:,4) = 5000 + (1:n)' / n;
            %A frozen stretch at the policy's length, in chain 2.
            cut = psyrat_gamma_difftrt_policy().gate.lp_frozen_run_min;
            R.out.sampler_diag{1}.lp(21:20 + cut,2) = R.out.sampler_diag{1}.lp(21,2);
            R.out.joint_log_lik{1}(17) = Inf;
            R.out.joint_log_lik_event{1}(:,1) = -1000;
            R.out.joint_log_lik_event{1}(chain_of_row == 3,2) = -1100;
            R.out.conv.data{1} = PsyRATGammaGateFixture.convTable( ...
                {'cor_id[1,4]','cor_id[2,3]'},{'cor_id[1,4]'});
            G = psyrat_gamma_difftrt_gate(R,sel);
            reached = localExpectCodes(t,reached,G.analysis15.codes, ...
                {'divergent_transitions','treedepth_saturated','ebfmi_low','frozen_chain', ...
                'nonfinite_draws','constant_not_in_contract','constant_chain', ...
                'structural_constant_value_mismatch', ...
                'structural_constant_value_unavailable'},'damaged result');

            %Unavailable k and an unavailable endpoint: three values only.
            x = truth(1).fields.sd_to(:,1);
            [~,order] = sort(x);
            level = zeros(numel(x),1);
            level(order) = floor((0:numel(x) - 1)' * 3 / numel(x));
            R = PsyRATGammaGateFixture.build('Override',{'sd_to',1,0.05 + 0.01 * level});
            G = psyrat_gamma_difftrt_gate(R,sel);
            row = localRow(t,G.strata(1).quantities,'varcomp.s_io,1');
            reached = localExpectCodes(t,reached,strsplit(row.reason{1},';'), ...
                {'ess_endpoint_unavailable','ess_tail_unavailable'}, ...
                'three-valued SD');
            reached = localExpectCodes(t,reached,row.not_certified, ...
                {'khat_unavailable'},'three-valued SD, tail k as a mark');

            %Unavailable R-hat, bulk ESS and standard error. These need the
            %one corner of the kernel in which the split halves are constant
            %while the draws are not: an odd number of iterations, every
            %draw equal except the middle draw of each chain.
            odd = PsyRATGammaGateFixture.build('NIter',13);
            di13 = odd.out.draw_index{1};
            t.assertEqual(di13.niter,13,'Fixture control.');
            position = double(di13.perm);
            chain13 = ceil(position / 13);
            iteration13 = position - (chain13 - 1) * 13;
            value = -1000 * ones(numel(position),1);
            value(iteration13 == 7) = -1000 + chain13(iteration13 == 7);
            odd.out.joint_log_lik_event{1}(:,1) = value;
            G = psyrat_gamma_difftrt_gate(odd,sel);
            row = localRow(t,G.strata(1).quantities,'loglik.event1');
            reached = localExpectCodes(t,reached,strsplit(row.reason{1},';'), ...
                {'rhat_unavailable','ess_bulk_unavailable','ess_tail_unavailable', ...
                'mcse_unavailable'},'odd chains, constant halves');

            %Too few iterations for any diagnostic.
            short = PsyRATGammaGateFixture.build('NIter',10);
            G = psyrat_gamma_difftrt_gate(short,sel);
            row = localRow(t,G.strata(1).quantities,'loglik.joint');
            reached = localExpectCodes(t,reached,strsplit(row.reason{1},';'), ...
                {'precision_unavailable'},'ten iterations per chain');
            t.verifyFalse(G.analysis15.passed);
            t.verifyFalse(G.analysis15.refit_allowed);

            %A quantity the program did not emit.
            R = PsyRATGammaGateFixture.build('Drop',{'joint_log_lik','joint_log_lik_event'});
            G = psyrat_gamma_difftrt_gate(R,sel);
            reached = localExpectCodes(t,reached,G.analysis15.codes, ...
                {'draws_unavailable'},'no joint log likelihood');

            %Building blocks unavailable.
            R = REL;
            R.out = rmfield(R.out,'sampler_diag');
            G = psyrat_gamma_difftrt_gate(R,sel);
            reached = localExpectCodes(t,reached,G.analysis15.codes, ...
                {'sampler_diag_unavailable'},'no sampler record');
            R = REL;
            R.out.draw_index{1}.verified = false;
            G = psyrat_gamma_difftrt_gate(R,sel);
            reached = localExpectCodes(t,reached,G.analysis15.codes, ...
                {'chain_order_unavailable'},'unverified index');
            t.verifyEqual(G.cost.seam_calls,0,'No seam call without chain order.');
            R = REL;
            R.out = rmfield(R.out,{'draw_index','sampler_diag'});
            G = psyrat_gamma_difftrt_gate(R,sel);
            reached = localExpectCodes(t,reached,G.analysis15.codes, ...
                {'legacy_no_capture'},'legacy result');
            G = psyrat_gamma_difftrt_gate(REL,struct('ngrid',3,'CIwidth',0.9));
            reached = localExpectCodes(t,reached,G.analysis15.codes, ...
                {'seam_not_ok'},'unknown setting');

            %An incomplete set.
            R16 = localBuild(t,'h16_1');
            R16.out.ssinfo{1} = R16.out.ssinfo{1}(1:2,:);
            G = psyrat_gamma_difftrt_gate(R16,sel);
            reached = localExpectCodes(t,reached,G.analysis16.codes, ...
                {'gated_set_incomplete'},'missing participant');

            %Refusals.
            R = REL;
            R.out = 5;
            G = psyrat_gamma_difftrt_gate(R,sel);
            t.verifyEqual(G.analysis15.reasons,{'malformed_result:no_strata'});
            reached = localExpectCodes(t,reached,G.analysis15.codes,{'malformed_result'},'no strata');
            G = psyrat_gamma_difftrt_gate(REL,5);
            reached = localExpectCodes(t,reached,G.analysis15.codes,{'bad_selection'},'bad selection');
            G = psyrat_gamma_difftrt_gate(42,sel);
            reached = localExpectCodes(t,reached,G.analysis15.codes,{'not_gamma_difftrt'},'other design');

            %--- END OF THE DATA BLOCK. None of the five hook-only codes may
            %have appeared in it.
            hook_only = {'hyperparameter_row_mismatch','class_unknown', ...
                'building_block_error','seam_override','policy_override'};
            t.verifyEmpty(intersect(reached,hook_only), ...
                'A code listed as hook-only was produced without a hook.');

            %--- THE HOOK BLOCK: a row that is not its parameter, an unknown
            %class, a building block that raises an error, and the two
            %hooks themselves.
            hooked = {};
            G = psyrat_gamma_difftrt_gate(REL,sel,[], ...
                @(R,s,q) localSeam(R,s,q,'reverse','varcomp.s_p,1'));
            hooked = localExpectCodes(t,hooked,G.analysis15.codes, ...
                {'hyperparameter_row_mismatch','seam_override'},'reversed row');
            G = psyrat_gamma_difftrt_gate(REL,sel,[], ...
                @(R,s,q) localSeam(R,s,q,'class','varcomp.sigma_p,12(0)'));
            hooked = localExpectCodes(t,hooked,G.analysis15.codes, ...
                {'class_unknown','seam_override'},'unknown class');
            G = psyrat_gamma_difftrt_gate(REL,sel,[], ...
                @(R,s,q) localSeam(R,s,q,'throw_kind',3));
            hooked = localExpectCodes(t,hooked,G.analysis15.codes, ...
                {'building_block_error','seam_override'},'seam error');
            t.verifyTrue(ismember( ...
                'building_block_error:seam:TestGammaDifftrtGate:plantedSeamError', ...
                G.analysis15.reasons));
            G = psyrat_gamma_difftrt_gate(REL,sel,psyrat_gamma_difftrt_policy());
            hooked = localExpectCodes(t,hooked,G.analysis15.codes,{'policy_override'},'policy hook');
            t.verifyEqual(sort(hooked),sort(hook_only), ...
                'The hook block must produce the hook-only codes and no other.');

            %Every code on one of the policy's three lists (the two refit
            %lists and the list of marks) was reached by one block or the
            %other, and nothing else was.
            P = psyrat_gamma_difftrt_policy();
            known = [P.refit.allowed_reasons P.refit.never_retried_reasons ...
                P.gate.mean_not_certified_reasons];
            t.verifyEmpty(setdiff(known,[reached hooked]),'Codes no scenario reached.');
            t.verifyEmpty(setdiff([reached hooked],known),'Codes on none of the three lists.');
            t.verifyEqual(sort(reached),sort(setdiff(known,hook_only)), ...
                'The data block must reach every code that is not hook-only.');
        end

        function testInternalErrorKeepsAnalysis16NotApplicableOnAnAnalysis15Result(t)
            %The catch-all: an error inside the gate itself (here a policy
            %struct without one of its fields) fails the gate with its
            %identifier, and on an analysis-15 result the gate of analysis
            %16 stays not applicable.
            P = psyrat_gamma_difftrt_policy();
            P.gate = rmfield(P.gate,'rhat_max');
            G = psyrat_gamma_difftrt_gate(localBuild(t,'h15_1'),localSel(),P);
            t.verifyFalse(G.analysis15.passed);
            t.verifyTrue(G.analysis15.applicable);
            t.verifyEqual(G.analysis15.codes,{'building_block_error'});
            t.verifyEqual(G.analysis16.status,'not_applicable');
            t.verifyFalse(G.analysis16.applicable);
            t.verifyEmpty(G.analysis16.reasons);
            t.verifyEqual(G.analysis,'ic_diff_dynrel_trt');
            G = psyrat_gamma_difftrt_gate(localBuild(t,'h16_1'),localSel(),P);
            t.verifyEqual(G.analysis16.status,'failed');
            t.verifyEqual(G.analysis16.codes,{'building_block_error'});
            t.verifyTrue(G.analysis16.applicable);
        end
    end

    % =====================================================================
    % Derived quantities against R
    % =====================================================================
    methods (Test)

        function testDerivedExponentialRowsAgreeWithPosterior(t)
            %A quantity the toolbox DERIVES from a stored parameter, against
            %R. The residual SD row sigma_k(0) is the exponential of the log
            %residual-SD intercept b_sigma[k]. Two special columns are
            %planted as b_sigma, and R computed the reference of their
            %exponentials (rows 'exp:<column>' of expected.csv). Also the
            %NUMBER check on chain order for a derived vector: the bulk
            %effective sample size of the derived row equals the kernel's
            %value on the exponential of the known per-chain draws.
            [REL,truth] = PsyRATGammaGateFixture.build('Plant', ...
                {'logsd_heavy','b_sigma',1; 'signed_ar1','b_sigma',2});
            G = psyrat_gamma_difftrt_gate(REL,localSel());
            localAssertEvaluated(t,G);
            T = G.strata(1).quantities;
            map = {'logsd_heavy','varcomp.logsigma_1(0)'; ...
                'exp:logsd_heavy','varcomp.sigma_1(0)'; ...
                'signed_ar1','varcomp.logsigma_2(0)'; ...
                'exp:signed_ar1','varcomp.sigma_2(0)'};
            for k = 1:size(map,1)
                E = PsyRATGammaGateFixture.expectedRow(map{k,1},0.95);
                tolerance = 1e-9;
                if strncmp(map{k,1},'exp:',4)
                    tolerance = 1e-4;   %computed on each side: see the function
                end
                localCompareWithReference(t,localRow(t,T,map{k,2}),E, ...
                    sprintf('%s as %s',map{k,1},map{k,2}),tolerance);
            end
            %The derived positive row misses the tail-k rule alone, so its
            %mean is not certified and it does not fail (owner ruling 1 of
            %2026-11-20); its log-scale parameter, a signed row, passes.
            heavy = localRow(t,T,'varcomp.sigma_1(0)');
            t.verifyEqual(heavy.outcome{1},'mean_not_certified');
            t.verifyEmpty(heavy.reason{1});
            t.verifyEqual(heavy.not_certified{1},'khat_high');
            t.verifyTrue(heavy.tail_only);
            t.verifyEqual(localRow(t,T,'varcomp.logsigma_1(0)').outcome{1},'passed');

            %Chain order of a derived vector, as a number. In chain order
            %the autocorrelated draws have a bulk effective sample size far
            %below the minimum; in any other order it would be near the
            %number of draws.
            derived = localRow(t,T,'varcomp.sigma_2(0)');
            known = exp(PsyRATGammaGateFixture.chainMatrix(truth,1,'b_sigma',2));
            d = psyrat_mcmc_precision(known);
            t.verifyEqual(derived.ess_bulk,d.ess_bulk);
            t.verifyEqual(derived.rhat,d.rhat,'AbsTol',1e-4);
            minimum = psyrat_gamma_difftrt_policy().gate.ess_bulk_min;
            t.verifyLessThan(derived.ess_bulk,minimum / 2);
            t.verifyEqual(derived.c_ess_bulk{1},'failed');
            stored = cell2mat(REL.out.b_sigma{1});
            shuffled = psyrat_mcmc_precision(exp(reshape(stored(:,2), ...
                truth(1).niter,truth(1).nchains)));
            t.verifyGreaterThan(shuffled.ess_bulk,10 * derived.ess_bulk, ...
                'Fixture control: the stored order is not the chain order.');

            %A DERIVED NONNEGATIVE ROW THAT PASSES EVERY CRITERION, against
            %R. The two rows above fail by design (one on k, one on the
            %effective sample sizes). Here a light-tailed, well-mixed column
            %is the log residual-SD intercept of event 1, and R's reference
            %for its exponential ('exp:signed_direct') passes all of Part 1,
            %both relative rules, both endpoints and the tail rule.
            REL = PsyRATGammaGateFixture.build('Plant',{'signed_direct','b_sigma',1});
            for ci = [0.90 0.95 0.99]
                G = psyrat_gamma_difftrt_gate(REL,localSelCI(ci));
                localAssertEvaluated(t,G);
                T = G.strata(1).quantities;
                ctx = sprintf('exp:signed_direct as varcomp.sigma_1(0) at %.2f',ci);
                E = PsyRATGammaGateFixture.expectedRow('exp:signed_direct',ci);
                row = localRow(t,T,'varcomp.sigma_1(0)');
                localCompareWithReference(t,row,E,ctx,1e-4);
                %Fixture control: R's reference passes every criterion.
                for c = {'d_rhat','d_ess_bulk','d_ess_tail','d_mcse_rel_mean', ...
                        'd_mcse_rel_sd','d_ess_lower','d_ess_upper','d_khat'}
                    t.assertEqual(E.(c{1}){1},'passed',[ctx ': ' c{1}]);
                end
                t.verifyEqual(row.class{1},'positive',ctx);
                t.verifyEqual(row.outcome{1},'passed',ctx);
                t.verifyEmpty(row.reason{1},ctx);
                for c = {'c_rhat','c_ess_bulk','c_ess_tail','c_mcse_rel_mean', ...
                        'c_mcse_rel_sd','c_ess_lower','c_ess_upper','c_khat'}
                    t.verifyEqual(row.(c{1}){1},'passed',[ctx ': ' c{1}]);
                end
                %Its log-scale parameter, a signed row, against R as well.
                localCompareWithReference(t,localRow(t,T,'varcomp.logsigma_1(0)'), ...
                    PsyRATGammaGateFixture.expectedRow('signed_direct',ci), ...
                    sprintf('signed_direct as varcomp.logsigma_1(0) at %.2f',ci));
            end
        end

        function testCalculatorDerivedVectorsAgreeWithPosterior(t)
            %Calculator-derived quantities of each class against R. Their
            %chain-ordered draws were exported once from MATLAB
            %(PsyRATGammaGateFixture.exportDerived) and R computed the
            %reference from that file (generate_derived_reference.R). The
            %test checks (1) that the vectors recomputed now are the exported
            %ones, so the reference is not stale, and (2) that the gate's
            %table holds R's numbers and decisions for them.
            %WHAT THIS VALIDATES: the gate's chain ordering of a derived
            %vector and the estimators and rules applied to it. It does not
            %validate the calculators, whose output R was handed.
            folder = PsyRATGammaGateFixture.fixtureFolder();
            needed = {'derived_draws.bin','derived_columns.csv','derived_expected.csv'};
            for k = 1:numel(needed)
                t.assertTrue(isfile(fullfile(folder,needed{k})),[needed{k} ' is missing. ' ...
                    'Run PsyRATGammaGateFixture.exportDerived() in MATLAB, then Rscript ' ...
                    'tests/fixtures/gamma_difftrt_gate/generate_derived_reference.R.']);
            end
            names = PsyRATGammaGateFixture.DerivedNames(:,1);
            classes = PsyRATGammaGateFixture.DerivedNames(:,2);
            sel = PsyRATGammaGateFixture.DerivedSel;
            REL = PsyRATGammaGateFixture.build('Plant',PsyRATGammaGateFixture.DerivedPlants);
            X = PsyRATGammaGateFixture.derivedVectors(REL,1,names,sel);
            stored = PsyRATGammaGateFixture.derivedStored();
            t.assertEqual(size(X),size(stored),'The export is stale: run exportDerived again.');
            t.assertEqual(X,stored,'RelTol',1e-12,'AbsTol',1e-300, ...
                'The export is stale: run exportDerived and the R script again.');
            E = PsyRATGammaGateFixture.derivedExpected();
            t.assertEqual(sort(E.name),sort(names),'The R reference does not cover the export.');

            G = psyrat_gamma_difftrt_gate(REL,sel);
            localAssertEvaluated(t,G);
            T = G.strata(1).quantities;
            for k = 1:numel(names)
                row = localRow(t,T,names{k});
                ref = E(strcmp(E.name,names{k}),:);
                t.assertEqual(height(ref),1,names{k});
                t.verifyEqual(row.class{1},classes{k},names{k});
                localCompareWithReference(t,row,ref,names{k},1e-4);
                %The gate diagnosed exactly the exported, chain-ordered
                %vector: the kernel on it gives the gate's number.
                d = psyrat_mcmc_precision(stored(:,:,k));
                t.verifyEqual(row.ess_bulk,d.ess_bulk,'RelTol',1e-9,names{k});
            end
            %Control on the fixture: every class is covered.
            t.verifyEqual(reshape(sort(unique(classes)),1,[]),{'bounded','positive','signed'});
        end
    end
end

% =========================================================================
% Local functions
% =========================================================================

function sel = localSel()
%The selection most tests use: the default width, a three-node grid (the
%corners do not depend on the grid), and one coefficient type for the
%participant table.
sel = struct('ngrid',3,'reltype',3);
end

function sel = localSelCI(ci)
sel = struct('ngrid',3,'reltype',3,'CI',ci);
end

function [REL,truth] = localBuild(t,key)
%A named fixture, built once per run of the class.
store = t.Store;
tag = ['fixture:' key];
if ~isKey(store,tag)
    switch key
        case 'h15_1'
            args = {};
        case 'h16_1'
            args = {'Subject',true};
        case 'h15_2'
            args = {'NDim',2};
        case 'h16_2'
            args = {'Subject',true,'NDim',2};
        case 'central'
            %The central case: a heavy-tailed occasion SD (event 2), and one
            %that fails the tail-k criterion alone (event 1).
            args = {'Plant',{'pos_heavy_mean','sd_occ',2; 'pos_konly','sd_occ',1}};
        case 'specialA'
            args = {'Plant',localHealthyPlants()};
        case 'specialB'
            args = {'Plant',[localHealthyPlants(); ...
                {'pos_heavy_mean','sd_occ',2; 'pos_konly','sd_occ',1; 'signed_ar1','b',1}]};
        case 'konly'
            %The special column that misses the tail-k rule alone, as the
            %event-1 occasion SD, and nothing else planted.
            args = {'Plant',{'pos_konly','sd_occ',1}};
        case 'crossing15'
            %ONE TAIL-K CROSSING AND NOTHING ELSE (owner ruling 1 of
            %2026-11-20): the trial-by-occasion SD of event 1 is the column
            %of PsyRATGammaGateFixture.crossingColumn.
            args = {'Override',{'sd_to',1,localPlanted('crossing',1,1)}};
        case 'crossing16'
            args = {'Subject',true,'Override',{'sd_to',1,localPlanted('crossing',1,1)}};
        case 'tied15'
            %ONE TAIL k THAT CANNOT BE ESTIMATED AND NOTHING ELSE: the same
            %parameter with the column of tiedTailColumn.
            args = {'Override',{'sd_to',1,localPlanted('tied',1,1)}};
        case 'crossing_ar1'
            %The crossing, and a real failure a refit may cure on other
            %quantities: an autocorrelated event-1 intercept.
            args = {'Plant',{'signed_ar1','b',1}, ...
                'Override',{'sd_to',1,localPlanted('crossing',1,1)}};
        case 'marks_2strata'
            %Two strata; the second has a crossing (event 1) and a k that
            %cannot be estimated (event 2), the first has neither.
            args = {'NStrata',2,'Stratum',2,'Override', ...
                {'sd_to',1,localPlanted('crossing',2,1); ...
                 'sd_to',2,localPlanted('tied',2,2)}};
        otherwise
            error('TestGammaDifftrtGate:fixture','Unknown fixture %s.',key);
    end
    [R,tr] = PsyRATGammaGateFixture.build(args{:});
    store(tag) = {R,tr}; %#ok<NASGU> containers.Map is a handle
end
pair = store(tag);
REL = pair{1};
truth = pair{2};
end

function v = localPlanted(kind,stratum,column)
%A planted column of the trial-by-occasion SD sd_to (event COLUMN) of one
%stratum, draws-by-1 in chain-major order: 'crossing' misses the tail-k rule
%and nothing else, 'tied' has a k that cannot be estimated and meets every
%other criterion (PsyRATGammaGateFixture.plantedSdTo).
v = PsyRATGammaGateFixture.plantedSdTo(kind,stratum,column);
end

function text = localListRows(T)
%Name, outcome, failure reason and mark of every row of a per-quantity
%table, for a diagnostic message; '(none)' for an empty table.
text = '(none)';
parts = cell(1,height(T));
for k = 1:height(T)
    parts{k} = sprintf('%s=%s[%s|%s]',T.name{k},T.outcome{k},T.reason{k},T.not_certified{k});
end
if ~isempty(parts)
    text = strjoin(parts,', ');
end
end

function localVerifyRuleFromTheTable(t,G)
%THE RULE OF OWNER RULING 1 OF 2026-11-20, RE-DERIVED FROM THE CRITERION
%COLUMNS of every stratum's table, whatever the fixture. It does not look at
%how the gate computed an outcome; it states what the outcome, the mark and
%the counts must be, given the nine criterion columns:
%  - a row is 'mean_not_certified' only if it is positive, meets Part 1 and
%    every other criterion, and misses the tail-k rule; it has no failure
%    reason and carries one of the policy's two marks;
%  - a 'passed' row meets everything and carries no mark;
%  - a 'failed' row has a failure reason, and never a tail-k code among them;
%  - no gated row that meets everything but the tail-k rule is failed for it;
%  - the column not_certified records every unmet tail-k criterion, of the
%    failed rows too, and nothing else;
%  - each analysis counts and lists exactly its own marked rows, never holds
%    a tail-k code among its failure codes, and passes if and only if it has
%    no failure reason.
P = psyrat_gamma_difftrt_policy();
marks = P.gate.mean_not_certified_reasons;
met = {'passed','not_applicable'};
for s = 1:numel(G.strata)
    T = G.strata(s).quantities;
    if height(T) == 0
        continue
    end
    ctx = sprintf('stratum %d',s);
    part1 = strcmp(T.c_rhat,'passed') & strcmp(T.c_ess_bulk,'passed') & ...
        strcmp(T.c_ess_tail,'passed');
    rest = true(height(T),1);
    for c = {'c_mcse_abs','c_mcse_rel_mean','c_mcse_rel_sd','c_ess_lower','c_ess_upper'}
        rest = rest & ismember(T.(c{1}),met);
    end
    kmet = ismember(T.c_khat,met);
    marked = strcmp(T.outcome,'mean_not_certified');
    passed = strcmp(T.outcome,'passed');
    failed = strcmp(T.outcome,'failed');
    live = T.gated & ~strcmp(T.outcome,'excluded');
    no_reason = cellfun(@isempty,T.reason);
    no_mark = cellfun(@isempty,T.not_certified);

    t.verifyTrue(all(part1(marked) & rest(marked) & ~kmet(marked)), ...
        [ctx ': a marked row misses a criterion other than the tail-k rule.']);
    t.verifyTrue(all(strcmp(T.class(marked),'positive')), ...
        [ctx ': a marked row is not of the positive class.']);
    t.verifyTrue(all(no_reason(marked)),[ctx ': a marked row has a failure reason.']);
    t.verifyTrue(all(ismember(T.not_certified(marked),marks)), ...
        [ctx ': a marked row without one of the policy''s marks.']);
    t.verifyTrue(all(T.gated(marked)),[ctx ': a marked row that is not gated.']);
    t.verifyTrue(all(part1(passed) & rest(passed) & kmet(passed) & no_mark(passed)), ...
        [ctx ': a passed row misses a criterion or carries a mark.']);
    t.verifyTrue(all(~no_reason(failed)),[ctx ': a failed row without a reason.']);
    for k = reshape(find(failed),1,[])
        t.verifyEmpty(intersect(strsplit(T.reason{k},';'),marks), ...
            sprintf('%s: a tail-k code among the failure reasons of %s.',ctx,T.name{k}));
    end
    candidate = live & part1 & rest & ~kmet;
    t.verifyTrue(all(marked(candidate) | ~no_reason(candidate)), ...
        [ctx ': a row that misses the tail-k rule alone is not marked.']);
    t.verifyTrue(all(strcmp(T.not_certified(live & strcmp(T.c_khat,'failed')),'khat_high')), ...
        [ctx ': a crossing that is not on record.']);
    t.verifyTrue(all(strcmp(T.not_certified(live & strcmp(T.c_khat,'unavailable')), ...
        'khat_unavailable')),[ctx ': an unavailable k that is not on record.']);
    t.verifyTrue(all(no_mark(~live | kmet)),[ctx ': a mark where the tail-k rule is met.']);
    t.verifyEqual(T.tail_only,marked & strcmp(T.not_certified,'khat_high'),ctx);

    for a = {'analysis15','analysis16'}
        A = G.strata(s).(a{1});
        if ~A.applicable
            continue
        end
        where = [ctx ', ' a{1}];
        inset = T.gated & T.in15;
        if strcmp(a{1},'analysis16')
            inset = T.gated & (T.in15 | T.in16);
        end
        M = A.mean_not_certified;
        t.verifyEqual(M.count,nnz(inset & marked),where);
        t.verifyEmpty(setxor(M.quantities,T.name(inset & marked)),where);
        t.verifyEqual(numel(M.khat),M.count,where);
        t.verifyEqual(numel(M.reasons),M.count,where);
        t.verifyEqual(M.n_khat_high + M.n_khat_unavailable,M.count,where);
        t.verifyEqual(A.counts.mean_not_certified,M.count,where);
        t.verifyEqual(A.counts.failed,nnz(inset & failed),where);
        t.verifyEqual(A.counts.gated,A.counts.passed + A.counts.failed + ...
            A.counts.excluded + A.counts.mean_not_certified,where);
        t.verifyEmpty(intersect(A.codes,marks),[where ': a tail-k code among the failure codes.']);
        t.verifyEqual(A.tail_only.passes_without_tail_only,A.passed,where);
        t.verifyEqual(A.passed,isempty(A.reasons),[where ': passed if and only if no failure reason.']);
        if A.passed
            t.verifyEqual(A.counts.failed,0,where);
            t.verifyFalse(A.refit_allowed,where);
        end
        if A.refit_allowed
            t.verifyTrue(all(ismember(A.codes,P.refit.allowed_reasons)),where);
        end
        %The count per coefficient kind: the marked rows that are not
        %participant rows, plus the marked participant rows of that kind;
        %NaN for a kind with no participant row in a set that has some.
        part = strcmp(T.role,'participant');
        for c = 1:3
            if ~any(inset & part) || any(inset & part & T.reltype == c)
                want = nnz(inset & marked & ~part) + nnz(inset & marked & part & T.reltype == c);
            else
                want = NaN;
            end
            t.verifyEqual(M.count_at_kind(c),want,sprintf('%s, kind %d',where,c));
        end
        t.verifyEqual(M.n_participant_rows,nnz(inset & marked & part),where);
        %THE DESCRIPTIVE WHAT-IF RECORD, recomputed from the table: the rows
        %that failed with no reason other than the two relative
        %standard-error rules while their tail-k rule is unmet, and the
        %verdict if those rows were marked instead. It must agree with the
        %table and must not have moved the verdict: passed was already
        %checked above against the failure reasons alone.
        concerned = false(height(T),1);
        for k = reshape(find(inset & failed & ~no_mark),1,[])
            concerned(k) = all(ismember(strsplit(T.reason{k},';'), ...
                {'mcse_rel_mean_high','mcse_rel_sd_high'}));
        end
        W = A.whatif_not_a_criterion;
        t.verifyEqual(W.count,nnz(concerned),where);
        t.verifyEmpty(setxor(W.quantities,T.name(concerned)),where);
        S = G.strata(s).sampler;
        stratum_reasons = G.strata(s).reasons;
        if strcmp(a{1},'analysis16')
            stratum_reasons = [stratum_reasons, G.strata(s).reasons16]; %#ok<AGROW>
        end
        sampler_passed = all(strcmp({S.c_divergent,S.c_treedepth,S.c_ebfmi,S.c_frozen},'passed'));
        admitted = passed | strcmp(T.outcome,'excluded') | marked | concerned;
        would = A.evaluable && sampler_passed && isempty(stratum_reasons) && ...
            any(inset & passed) && all(admitted(inset));
        t.verifyEqual(W.would_pass,would,[where ': would_pass']);
        t.verifyEqual(W.verdict_would_differ,W.would_pass ~= A.passed,where);
        t.verifyTrue(W.would_pass || ~A.passed,[where ': a passed gate would pass.']);
    end
end
end

function plants = localHealthyPlants()
%Special columns that pass every criterion at the 90% and 95% widths; the
%clustered correlation fails the endpoint rule at 99% and nothing else.
plants = {'pos_light','sd_id',1; 'signed_cluster','cor_id',[1 3]; ...
    'signed_zero','cor_t',1; 'signed_loglik','joint_log_lik_event',1; ...
    'signed_direct','cor_id',[1 4]};
end

function G = localGate(t,key,sel)
%The gate of a named fixture at a selection, computed once per run.
store = t.Store;
ci = 0.95;
if isfield(sel,'CI')
    ci = sel.CI;
end
tag = sprintf('gate:%s:ci%.2f:k%s',key,ci,sprintf('%d',sel.reltype));
if ~isKey(store,tag)
    REL = localBuild(t,key);
    store(tag) = psyrat_gamma_difftrt_gate(REL,sel); %#ok<NASGU>
end
G = store(tag);
end

function row = localRow(t,T,name)
%The one row of the per-quantity table with this name.
k = find(strcmp(T.name,name));
t.assertNumElements(k,1,['Rows named ' name]);
row = T(k,:);
end

function localAssertEvaluated(t,G)
%Precondition of a test about criteria: the building blocks were available,
%so a failure is a criterion failure and not a refusal.
t.assertTrue(G.analysis15.evaluable,strjoin(G.analysis15.reasons,' | '));
t.assertGreaterThan(height(G.strata(1).quantities),0);
end

function localVerifyUnqualified(t,G,reason)
%The gate did not pass, allows no refit, and carries this reason.
t.verifyFalse(G.analysis15.passed,reason);
t.verifyFalse(G.analysis15.refit_allowed,reason);
t.verifyEqual(G.analysis15.status,'failed',reason);
t.verifyTrue(ismember(reason,G.analysis15.reasons), ...
    sprintf('Expected reason %s; got: %s',reason,strjoin(G.analysis15.reasons,' | ')));
if ~isempty(G.strata)
    t.verifyFalse(G.strata(1).analysis15.passed,reason);
end
end

function localCompareWithReference(t,row,E,ctx,rhatTol)
%One row of the gate's table against one reference row computed by R
%package posterior: the numbers, and the decision of every criterion. E has
%the columns of expected.csv (or of derived_expected.csv, which adds
%d_mcse_abs for the bounded class). The endpoint decisions of E are those
%of a quantity whose interval is printed; for a quantity with no printed
%interval the gate must say 'not_applicable' and still record the numbers.
%rhatTol (default 1e-9) is the absolute tolerance on R-hat. A stored column
%is the same double in R and here, and R-hat then agrees to 1e-9. A vector
%that each side COMPUTES (an exponential, a calculator output) can differ in
%its last bit, and the folded R-hat ranks distances from the median, where
%the two middle draws tie in exact arithmetic: a last-bit change can swap
%them and move R-hat by about 1e-5. Such rows are compared to 1e-4, which
%is still a hundred times finer than the distance of 1.01 from 1.
if nargin < 5
    rhatTol = 1e-9;
end
t.verifyEqual(row.class{1},E.class{1},ctx);
t.verifyEqual(row.mean,E.draw_mean,'RelTol',1e-10,'AbsTol',1e-12,ctx);
t.verifyEqual(row.sd,E.draw_sd,'RelTol',1e-10,ctx);
t.verifyEqual(row.rhat,E.rhat,'AbsTol',rhatTol,ctx);
t.verifyEqual(row.ess_bulk,E.ess_bulk,'RelTol',1e-8,ctx);
t.verifyEqual(row.ess_tail,E.ess_tail,'RelTol',1e-8,ctx);
t.verifyEqual(row.ess_mean,E.ess_mean,'RelTol',1e-8,ctx);
t.verifyEqual(row.mcse_mean,E.mcse_mean,'RelTol',1e-8,ctx);
t.verifyEqual(row.thr_lower,E.thr_lower,'RelTol',1e-12,ctx);
t.verifyEqual(row.thr_upper,E.thr_upper,'RelTol',1e-12,ctx);
t.verifyEqual(row.ess_lower,E.ess_lower,'RelTol',1e-8,ctx);
t.verifyEqual(row.ess_upper,E.ess_upper,'RelTol',1e-8,ctx);
t.verifyEqual(row.c_rhat{1},E.d_rhat{1},ctx);
t.verifyEqual(row.c_ess_bulk{1},E.d_ess_bulk{1},ctx);
t.verifyEqual(row.c_ess_tail{1},E.d_ess_tail{1},ctx);
t.verifyEqual(row.c_mcse_rel_mean{1},E.d_mcse_rel_mean{1},ctx);
t.verifyEqual(row.c_mcse_rel_sd{1},E.d_mcse_rel_sd{1},ctx);
t.verifyEqual(row.c_khat{1},E.d_khat{1},ctx);
if ismember('d_mcse_abs',E.Properties.VariableNames)
    t.verifyEqual(row.c_mcse_abs{1},E.d_mcse_abs{1},ctx);
end
if strcmp(E.class{1},'positive')
    t.verifyEqual(row.khat,E.khat_right,'AbsTol',1e-8,ctx);
    t.verifyEqual(row.top1_share,E.top1_share,'RelTol',1e-10,ctx);
else
    t.verifyTrue(isnan(row.khat),ctx);
end
if row.printed_lower && row.printed_upper
    t.verifyEqual(row.c_ess_lower{1},E.d_ess_lower{1},ctx);
    t.verifyEqual(row.c_ess_upper{1},E.d_ess_upper{1},ctx);
else
    t.verifyEqual(row.c_ess_lower{1},'not_applicable',ctx);
    t.verifyEqual(row.c_ess_upper{1},'not_applicable',ctx);
end
end

function v = localMiddle(x)
%A middle observed value of x (an element of x, not an interpolation).
x = sort(x(isfinite(x)));
assert(numel(x) >= 3,'Too few values to stand between.');
v = x(ceil(numel(x) / 2));
end

function [tol,below] = localProductBoundary(t,mcse,base)
%For the product rule mcse <= tol * base: a tolerance at which the product
%EQUALS the standard error of some row exactly (so that "at most" and
%"below" give different answers for that row), and the largest tolerance
%under it at which the product is below that standard error. The quotient
%mcse / base need not have the property, so its neighbors are tried, row
%after row, until one has it.
tol = NaN;
below = NaN;
for k = 1:numel(mcse)
    if ~(isfinite(mcse(k)) && isfinite(base(k)) && base(k) > 0 && mcse(k) > 0)
        continue
    end
    q = mcse(k) / base(k);
    for step = -4:4
        candidate = q + step * eps(q);
        if candidate * base(k) == mcse(k)
            tol = candidate;
            below = candidate;
            while below * base(k) >= mcse(k)
                below = below - eps(below);
            end
            return
        end
    end
end
t.assertTrue(isfinite(tol),'No row offers an exact product boundary.');
end

function localVerifyOutcome(t,actual,satisfied,at_threshold,at_outcome,label)
%The outcome of one criterion for a set of rows against the stated
%comparison of each row's own number with the threshold (satisfied), with
%two controls: some row stands exactly at the threshold and has the stated
%outcome, and rows fall on both sides.
expected = repmat({'failed'},numel(satisfied),1);
expected(satisfied) = {'passed'};
t.verifyEqual(reshape(actual,[],1),expected,label);
t.verifyTrue(any(at_threshold),[label ': no row stands at the threshold']);
t.verifyTrue(all(strcmp(actual(at_threshold),at_outcome)), ...
    [label ': the row at the threshold must be ' at_outcome]);
end

function reached = localExpectCodes(t,reached,produced,expected,label)
%The scenario must have produced each expected code; everything it
%produced is added to the codes reached so far.
codes = cell(size(produced));
for k = 1:numel(produced)
    colon = find(produced{k} == ':',1);
    if isempty(colon)
        codes{k} = produced{k};
    else
        codes{k} = produced{k}(1:colon - 1);
    end
end
for k = 1:numel(expected)
    t.verifyTrue(ismember(expected{k},codes),sprintf('%s: expected %s; got %s', ...
        label,expected{k},strjoin(reshape(codes,1,[]),', ')));
end
reached = unique([reached, reshape(codes,1,[])]);
end

function S = localSummaryWithout(symbol,varargin)
%THE SUMMARY, DAMAGED ON PURPOSE: psyrat_dynrel_summary with the row SYMBOL
%removed from the variance-component table of every stratum, as a summary
%would return that had stopped printing that row. Called by the gate in
%place of the summary through the 'summary' field of its seam test hook.
S = psyrat_dynrel_summary(varargin{:});
for k = 1:numel(S.strata)
    T = S.strata(k).varcomp;
    keep = ~strcmp(T.symbol,symbol);
    assert(nnz(~keep) == 1,'Fixture control: no table row with symbol %s.',symbol);
    S.strata(k).varcomp = T(keep,:);
end
end

function Q = localSeam(REL,s,sel,action,arg)
%THE SEAM, DAMAGED ON PURPOSE. Called by the gate in place of
%psyrat_gamma_difftrt_reported_draws through its seam test hook. It calls
%the real seam and then changes the result as ACTION says, to show that the
%gate's own checks fire on a seam result that is wrong:
%  'identity'   nothing (the control)
%  'drop'       the record named ARG is removed
%  'extra'      a copy of the record named ARG under a name the summary's
%               table does not hold
%  'duplicate'  the record named ARG twice
%  'reverse'    the draws of the record named ARG in reverse order
%  'class'      the record named ARG with a class the gate does not know
%  'fail_kind'  the seam refuses when the selected coefficient kind is ARG
%  'throw_kind' the seam raises an error when the kind is ARG
%  'order_fault'            the seam's own reversed-vector fault, with its
%                           'fault_injected' reason removed, so that only
%                           the reasons a real misordering gives are left
%  'order_fault_claims_ok'  the same, and seam_ok forced to true
%  'not_ok_silent'          seam_ok false with no reason
%  'swap_strata'            the elements of two strata exchanged
switch action
    case 'throw_kind'
        if sel.reltype == arg
            error('TestGammaDifftrtGate:plantedSeamError','Planted seam error.');
        end
        Q = psyrat_gamma_difftrt_reported_draws(REL,s,sel);
        return
    case {'order_fault','order_fault_claims_ok'}
        faulty = sel;
        faulty.fault = 'permute_draws';
        Q = psyrat_gamma_difftrt_reported_draws(REL,s,faulty);
        for k = 1:numel(Q)
            keep = ~strncmp(Q(k).reasons,'fault_injected',numel('fault_injected'));
            Q(k).reasons = Q(k).reasons(keep);
            assert(any(strncmp(Q(k).reasons,'draw_order_mismatch',numel('draw_order_mismatch'))), ...
                'Fixture control: the seam did not report the reversed vector.');
            if strcmp(action,'order_fault_claims_ok')
                Q(k).seam_ok = true;
            end
        end
        return
end
Q = psyrat_gamma_difftrt_reported_draws(REL,s,sel);
for k = 1:numel(Q)
    names = {Q(k).quantities.name};
    hit = [];
    if ischar(arg)
        hit = find(strcmp(names,arg));
        assert(isscalar(hit),'Fixture control: no seam record named %s.',arg);
    end
    switch action
        case 'identity'
        case 'drop'
            Q(k).quantities(hit) = [];
        case 'extra'
            q = Q(k).quantities(hit);
            q.name = 'varcomp.planted_extra_row';
            Q(k).quantities(end+1) = q;
        case 'duplicate'
            Q(k).quantities(end+1) = Q(k).quantities(hit);
        case 'reverse'
            Q(k).quantities(hit).draws = flipud(Q(k).quantities(hit).draws(:));
        case 'class'
            Q(k).quantities(hit).class = 'unclassified';
        case 'fail_kind'
            if sel.reltype == arg
                Q(k).seam_ok = false;
                Q(k).reasons = {'calculator_error:planted:in the test'};
            end
        case 'not_ok_silent'
            Q(k).seam_ok = false;
            Q(k).reasons = {};
        case 'swap_strata'
        otherwise
            error('TestGammaDifftrtGate:action','Unknown action %s.',action);
    end
end
if strcmp(action,'swap_strata')
    assert(numel(Q) == 2,'Fixture control: two strata are needed.');
    Q = Q([2 1]);
end
end

function tf = localTruthy(v)
%A TRUE/FALSE cell of a CSV as a logical, whatever type readtable gave it.
if iscell(v)
    v = v{1};
end
if ischar(v) || isstring(v)
    tf = strcmpi(char(v),'TRUE');
else
    tf = logical(v);
end
end

function [names,classes,in16only,ungated] = localExpectedSet(ndim,subject,kinds)
%THE GATED SET, WRITTEN OUT. Names and classes of every gated quantity of
%one stratum, for analysis 15 (subject false) or 16 (subject true), one or
%two moderators, three participants (ids 30, 10, 20), and the participant
%table at the coefficient types in KINDS. in16only marks the rows that
%belong to the gate of analysis 16 alone. ungated lists the rows the table
%holds without gating them.
S = struct('names',{{}},'classes',{{}},'in16only',false(1,0));

%(1) Group surface: three coefficient types, the reference profile and the
%grid corners, G, D and the two ICCs. Bounded.
if ndim == 1
    profiles = {'reference','corner_1','corner_2'};
else
    profiles = {'reference','corner_11','corner_12','corner_21','corner_22'};
end
surface = {};
for type = {'CE','CS','CES'}
    for profile = profiles
        for quantity = {'G','D','ICCg','ICCd'}
            surface{end+1} = ['surface.' type{1} '.' profile{1} '.' quantity{1}]; %#ok<AGROW>
        end
    end
end
S = localAdd(S,surface,'bounded',false);

%(2) Variance-component table. Positive (nonnegative support): 41 rows.
positive = {'sigma^2_p_delta(0)','sigma^2_p,1(0)','sigma^2_p,2(0)', ...
    'sigma^2_i_delta(0)','sigma^2_i,1(0)','sigma^2_i,2(0)', ...
    'sigma^2_o_delta(0)','sigma^2_o,1(0)','sigma^2_o,2(0)', ...
    'sigma^2_pt_delta(0)','sigma^2_pt,1(0)','sigma^2_pt,2(0)', ...
    'sigma^2_po_delta(0)','sigma^2_po,1(0)','sigma^2_po,2(0)', ...
    'sigma^2_io_delta(0)','sigma^2_io,1(0)','sigma^2_io,2(0)', ...
    'R_1(0)','R_2(0)','Q_1(0)','Q_2(0)', ...
    'sigma^2_pto,e,1(0)','sigma^2_pto,e,2(0)','sigma^2_pto,e_delta(0)', ...
    'sigma_1(0)','sigma_2(0)', ...
    's_p,1','s_p,2','s_sigma,1','s_sigma,2','s_i,1','s_i,2','s_o,1','s_o,2', ...
    's_pt,1','s_pt,2','s_po,1','s_po,2','s_io,1','s_io,2'};
assert(numel(positive) == 41);
S = localAdd(S,strcat('varcomp.',positive),'positive',false);
%Signed: 23 rows with one moderator, 31 with two, one more for analysis 16.
signed = {'sigma_p,12(0)','sigma_i,12(0)','sigma_o,12(0)','sigma_pt,12(0)', ...
    'sigma_po,12(0)','sigma_io,12(0)','sigma_pto,12(0)', ...
    'alpha_1(0)','alpha_2(0)','logsigma_1(0)','logsigma_2(0)', ...
    'rho_p','rho_ps,1','rho_ps,2','rho_i','rho_o','rho_pt','rho_po','rho_io', ...
    'b_dim,1_1','b_dim,2_1','b_sigma_dim,1_1','b_sigma_dim,2_1'};
if ndim == 2
    signed = [signed, {'b_dim,1_2','b_dim,2_2','b_dim,1_3','b_dim,2_3', ...
        'b_sigma_dim,1_2','b_sigma_dim,2_2','b_sigma_dim,1_3','b_sigma_dim,2_3'}];
end
if subject
    signed = [signed, {'rho_sigma1,sigma2'}];
end
S = localAdd(S,strcat('varcomp.',signed),'signed',false);

%(3) Sampled correlations of the person block that no table row prints.
direct = {'hyper.cor_id[1,4]','hyper.cor_id[2,3]'};
if ~subject
    direct = [direct, {'hyper.cor_id[3,4]'}];
end
S = localAdd(S,direct,'signed',false);

%(4) The three joint log-likelihood scalars.
S = localAdd(S,{'loglik.joint','loglik.event1','loglik.event2'},'signed',false);

%(5) Analysis 16: the participant table, per coefficient type.
if subject
    for type = kinds
        for id = {'30','10','20'}
            stem = ['participant.' type{1} '.' id{1} '.'];
            S = localAdd(S,strcat(stem,{'G','D','ICCg','ICCd'}),'bounded',true);
            S = localAdd(S,strcat(stem,{'SEMg','SEMd'}),'positive',true);
        end
    end
end

%Recorded and not gated: the residual contrast SD, which nothing prints.
ungated = strcat('surface.',profiles,'.sige');
names = S.names;
classes = S.classes;
in16only = S.in16only;
end

function S = localAdd(S,list,class,only16)
%Append names with one class and one membership to the enumeration.
S.names = [S.names, reshape(list,1,[])];
S.classes = [S.classes, repmat({class},1,numel(list))];
S.in16only = [S.in16only, repmat(only16,1,numel(list))];
end

function [sampled,others] = localProgramHyperparameters(t,text)
%The sampled hyperparameters of an emitted program, named as the program
%reports them, read from its parameters block. SDs: 'vector<lower=0>[n]
%sd_X_unit' gives sd_X[1..n]. Correlations: 'cholesky_factor_corr[n] L_X'
%gives the n(n-1)/2 correlations of the matrix the program forms from it;
%for a 2-by-2 factor the program names the single correlation with a scalar
%alias, which is looked up in the generated quantities. others lists every
%other declared parameter.
first = regexp(text,'(?m)^parameters \{','once');
last = regexp(text,'(?m)^transformed parameters \{','once');
t.assertNotEmpty(first);
t.assertNotEmpty(last);
block = text(first:last - 1);
decl = regexp(block,'(?m)^\s*([^/\n;]+?)\s+(\w+);','tokens');
t.assertNotEmpty(decl);
sampled = {};
others = {};
for k = 1:numel(decl)
    type = decl{k}{1};
    name = decl{k}{2};
    sd = regexp(type,'^vector<lower=0>\[(\d+)\]$','tokens','once');
    chol = regexp(type,'^cholesky_factor_corr\[(\d+)\]$','tokens','once');
    if ~isempty(sd) && numel(name) > 5 && strcmp(name(end-4:end),'_unit')
        for j = 1:str2double(sd{1})
            sampled{end+1} = sprintf('%s[%d]',name(1:end-5),j); %#ok<AGROW>
        end
    elseif ~isempty(chol)
        n = str2double(chol{1});
        matrix = regexp(text,['corr_matrix\[' chol{1} '\] (\w+) = ' ...
            'multiply_lower_tri_self_transpose\(' name '\);'],'tokens','once');
        t.assertNotEmpty(matrix,['No correlation matrix is formed from ' name]);
        if n == 2
            alias = regexp(text,['real (\w+) = ' matrix{1} '\[1, 2\];'],'tokens','once');
            t.assertNotEmpty(alias,['No scalar alias for ' matrix{1}]);
            sampled{end+1} = alias{1}; %#ok<AGROW>
        else
            for i = 1:n
                for j = i + 1:n
                    sampled{end+1} = sprintf('%s[%d,%d]',matrix{1},i,j); %#ok<AGROW>
                end
            end
        end
    else
        others{end+1} = name; %#ok<AGROW>
    end
end
%The coefficients are computed from the sampled coordinates, or drawn given
%them; their declarations must be there.
for d = {'vector[2] b;','vector[2] b_sigma;','vector[KDIM] b_dim = ','vector[KDIM] b_sigma_dim = '}
    t.assertNotEmpty(strfind(text,d{1}),['Not declared in the program: ' d{1}]);
end
sampled = sort(sampled);
others = sort(others);
end

function [field,column] = localParseStanName(name)
%'sd_id[3]' -> sd_id, 3; 'cor_id[1,4]' -> cor_id, [1 4]; 'cor_t' -> cor_t, 1.
%Written without optional regular-expression tokens: the first version used
%them, and MATLAB did not return the index tokens, so every name was read
%as column 1.
open = find(name == '[',1);
if isempty(open)
    field = name;
    column = 1;
    return
end
assert(name(end) == ']','Unexpected Stan name: %s',name);
field = name(1:open - 1);
column = sscanf(name(open + 1:end - 1),'%d,').';
assert(~isempty(column) && numel(column) <= 2 && all(column >= 1), ...
    'Unexpected index in Stan name: %s',name);
end

function code = localCodeWithoutComments(text)
%Source text with line comments removed. A percent sign starts a comment
%when an even number of single quotes precedes it on the line, so a percent
%sign inside a character vector is kept. The two scanned files use no
%transpose operator and no block comments, which makes this rule sufficient
%for them (the same rule as in tests/TestMcmcPrecision.m).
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

function P = localPinnedPolicy()
%The policy, written out value by value (see testPolicyIsPinnedValueByValue).
P = struct();
%Version 4 (owner rulings of 2026-11-20): the frozen-run length, the list of
%codes that mark a quantity instead of failing the gate, 'khat_high' and
%'khat_unavailable' off the refit lists, and 'frozen_chain' never retried.
P.version = 4;
P.date = '2026-11-20';
P.specification = ['R4_SPEC_CONSOLIDATED.md (revision of 2026-11-19), sections 3.2, ' ...
    '3.3 and 6 (P5); RULINGS_20261119.md; RULINGS_20261120.md; ' ...
    'ADOPTED_INSTRUCTION_20261118.md, section 2'];
P.gate = struct('divergent_max',0,'treedepth_saturated_max',0,'ebfmi_min',0.3, ...
    'lp_frozen_run_min',10, ...
    'rhat_max',1.01,'ess_bulk_min',400,'ess_tail_min',400);
P.gate.bounded = struct('mcse_abs_max',0.005);
P.gate.positive = struct('mcse_rel_mean_max',0.05,'mcse_rel_sd_max',0.05, ...
    'ess_endpoint_min',1000,'khat_max',0.5,'khat_tail','right');
P.gate.signed = struct('mcse_rel_sd_max',0.05,'ess_endpoint_min',1000);
P.gate.mean_not_certified_reasons = {'khat_high','khat_unavailable'};
P.efficiency_notice = struct('fraction_min',0.10,'ess_kind','bulk');
P.sampler = struct('nchains',4,'num_warmup',1000,'num_samples',2000, ...
    'adapt_delta',0.95,'max_treedepth',12,'init_radius',0.1,'withinchain',1);
P.refit = struct('max_doublings',2,'iteration_factor',2, ...
    'iteration_ladder',[1000 2000; 2000 4000; 4000 8000],'same_seed',true);
P.refit.allowed_reasons = {'rhat_high','ess_bulk_low','ess_tail_low', ...
    'ess_endpoint_low','mcse_abs_high','mcse_rel_mean_high','mcse_rel_sd_high'};
P.refit.never_retried_reasons = {'divergent_transitions','treedepth_saturated', ...
    'ebfmi_low','frozen_chain','sampler_diag_unavailable','rhat_unavailable', ...
    'ess_bulk_unavailable','ess_tail_unavailable','ess_endpoint_unavailable', ...
    'mcse_unavailable','precision_unavailable', ...
    'nonfinite_draws','draws_unavailable','constant_chain', ...
    'constant_not_in_contract','structural_constant_value_mismatch', ...
    'structural_constant_value_unavailable','chain_order_unavailable', ...
    'legacy_no_capture','seam_not_ok','gated_set_incomplete', ...
    'hyperparameter_row_mismatch','class_unknown','building_block_error', ...
    'malformed_result','bad_selection','not_gamma_difftrt','policy_override', ...
    'seam_override'};
P.sensitivity = struct();
P.sensitivity.alternative_priors = struct( ...
    'family',{'half_t','half_t','half_t','half_normal','half_normal','half_normal'}, ...
    'df',{3,3,3,NaN,NaN,NaN}, ...
    'scale',{0.50,0.35,0.10,0.25,0.10,0.05});
P.sensitivity.profile = 'reference';
P.sensitivity.projection = 'default';
P.sensitivity.quantities = struct( ...
    'name',{'G.CE','D.CE','G.CS','D.CS','G.CES','D.CES', ...
        'occasion.event1','occasion.event2','occasion.difference', ...
        'SEMg.CE','SEMd.CE','SEMg.CS','SEMd.CS','SEMg.CES','SEMd.CES'}, ...
    'class',{'bounded','bounded','bounded','bounded','bounded','bounded', ...
        'positive','positive','positive', ...
        'positive','positive','positive','positive','positive','positive'}, ...
    'reltype',{1,1,2,2,3,3,NaN,NaN,NaN,1,1,2,2,3,3}, ...
    'gated_name',{'surface.CE.reference.G','surface.CE.reference.D', ...
        'surface.CS.reference.G','surface.CS.reference.D', ...
        'surface.CES.reference.G','surface.CES.reference.D', ...
        'varcomp.sigma^2_o,1(0)','varcomp.sigma^2_o,2(0)', ...
        'varcomp.sigma^2_o_delta(0)','','','','','',''});
P.sensitivity.kish_fraction_min = 0.10;
P.sensitivity.weight_khat_max = 0.7;
P.sensitivity.ess_endpoint_min = 1000;
P.sensitivity.influence_khat_max = 0.5;
P.sensitivity.validation_influence_khat_max = 0.25;
P.sensitivity.quadrature_shell_max = 1e-6;
P.sensitivity.quadrature_logweight_change_max = 1e-3;
P.default_selection = struct('CI',0.95,'obs',[],'nocc',[]);
P.participant_table = struct('reltype',[1 2 3]);
end
