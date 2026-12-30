classdef TestGammaDifftrtRefitPolicy < PsyRATTestBase
    %TESTGAMMADIFFTRTREFITPOLICY Shipped sampler setting, bounded refit and stored
    %qualification of the Gamma analyses 15/16 (release specification
    %R4_SPEC_CONSOLIDATED.md, sections 3.1 items 7-8, 3.2 and 3.3).
    %
    % No CmdStan. The REAL psyrat_computevarcompwarp runs; the engine is a stub
    % that returns synthetic results (tests/helpers/PsyRATGammaRefitHarness, in
    % the convention of TestWarpNonConvergenceMessage). Two kinds of results:
    %  - production-format results from PsyRATGammaGateFixture (real draw
    %    index, sampler arrays and joint log likelihoods), judged by the REAL
    %    gate. These rows show that the whole chain, gate included, takes the
    %    decision the specification requires.
    %  - minimal results judged by a SCRIPTED gate (a stub that returns a gate
    %    record of a chosen category and counts its calls). These rows cover
    %    the combinations a fixture cannot produce on demand (an early check
    %    that fails while the gate passes, an interactive answer) and count
    %    the gate calls independently of the code under test.
    %
    % HOW THE GATE CALLS ARE COUNTED (the brief's "exactly once per fit").
    % With the scripted gate the stub counts its own calls and tags each record
    % with its call number and the result's test token; the tests compare the
    % count with the engine's call count and check that the stored record is
    % the one the LAST call returned. That counter is independent of the
    % functions under test. With the real gate, the run record's own counter
    % (refit history, gate_calls) is compared with the engine's call count; it
    % is a timing-free counter but it is kept by postfit itself, so the
    % independent evidence is the scripted case.
    %
    % "OTHER DESIGNS ARE UNCHANGED": WHICH EVIDENCE IS ANCHORED TO THE BASE
    % COMMIT. Only evidence that was written against the wrapper before this
    % change can show that the wrapper itself did not change for other
    % designs:
    %   - the existing classes TestWarpNonConvergenceMessage (five engine
    %     calls, the batch error and its message, nothing saved),
    %     TestRerunDialogDismissal and TestCliEntryPoint, run unchanged
    %     against the new wrapper;
    %   - the recorded five-call trace of the failing one-facet run, pinned
    %     here as literal numbers in
    %     testFailingOneFacetRunKeepsTheGenericFiveCallTrace
    %     ([50 500 1000 2000 4000]).
    % testOtherDesignsBehaveExactlyAsBeforeTheChange is NOT anchored to the
    % base commit. It compares the new wrapper with the new functions against
    % the SAME new wrapper with the four new functions replaced by identity
    % stubs. Every edit to the wrapper itself (the moved interactive block,
    % the gamma_rerun branch, the batch-error suffix, the sidecar block) is
    % present in both arms, so that test shows only that the new functions
    % act as identities on those inputs.
    %
    % WHAT THESE TESTS DO NOT ESTABLISH: anything about a real CmdStan fit, the
    % gate's false-fail rate, or a GUI click-through of the interactive path
    % (the dialog is a stub that answers on its own).

    properties
        Store   %fixtures built once per run of the class
        Save    %a fresh output folder for each test
    end

    methods (TestClassSetup)
        function createStore(t)
            t.Store = containers.Map('KeyType','char','ValueType','any');
        end
    end

    methods (TestMethodSetup)
        function setUpEach(t)
            %Fixture builds need the bundled MatlabStan (mcmc). PsyRATTestBase
            %restores the path afterward.
            addpath(genpath(fullfile(t.projectRoot(),'bundled_dependents', ...
                'MatlabStan-2.15.1.0')));
            %Development-only and test-only environment variables start unset
            %and are restored afterward.
            for name = {'PSYRAT_GAMMA_DIFFTRT_WALLCAP_SECONDS','PSYRAT_GAMMA_DIFFTRT_RECORD_DIR', ...
                    'PSYRAT_EMIT_MODEL_FILE','PSYRAT_EMIT_DATA_FILE','PSYRAT_EMIT_NATIVE_FILE'}
                old = getenv(name{1});
                t.addTeardown(@() setenv(name{1},old));
                setenv(name{1},'');
            end
            t.Save = tempname;
            mkdir(t.Save);
            t.addTeardown(@() PsyRATGammaRefitHarness.removeDir(t.Save));
        end
    end

    % =====================================================================
    % The decision table, headless, with the REAL gate on fixture results
    % =====================================================================
    methods (Test)
        function testHealthyFirstFitIsSavedAndQualified(t)
            %Row "gate passed, early check passed": one engine call, the
            %shipped counts, saved, qualified, not refitted. Guards against a
            %refit of a fit that passed, and against counts other than the
            %shipped ones.
            out = localRun(t,15,{localFixture(t,'healthy')});
            t.verifyEmpty(out.err,localErr(out));
            t.verifyEqual(out.calls,1,'a passing fit must not be refitted');
            t.verifyEqual(PsyRATGammaRefitHarness.argList(out,'warmup'),1000);
            t.verifyEqual(PsyRATGammaRefitHarness.argList(out,'sampling'),2000);
            t.assertTrue(out.saved,'the result must be saved');
            Q = out.rel.out.conv.gamma_difftrt_qualification;
            H = out.rel.out.conv.gamma_difftrt_refit;
            t.verifyTrue(Q.qualified,strjoin(Q.analysis15.reasons,' | '));
            t.verifyTrue(Q.analysis15.gate_passed);
            t.verifyFalse(Q.analysis16.applicable,'analysis 16 does not apply to a 15 result');
            t.verifyFalse(Q.refitted);
            t.verifyEqual(Q.n_refits,0);
            t.verifyEqual(H.gate_calls,1,'one gate evaluation per fit');
            t.verifyEqual(H.attempts(1).decision,'accept');
            %The stored gate record is the real gate's record of this fit,
            %kept in the history; gamma_difftrt_gate points to it.
            R = out.rel.out.conv.gamma_difftrt_gate;
            t.verifyEqual(R.attempt,1);
            t.verifyTrue(R.found);
            t.verifyEmpty(R.record,'the final record must not be stored twice');
            G = H.attempts(R.attempt).gate;
            t.verifyEqual(G.policy_source,'psyrat_gamma_difftrt_policy');
            t.verifyEqual(G.selection.CI,0.95);
            t.verifyEqual(G.selection.reltype,[1 2 3]);
            t.verifyTrue(G.analysis15.passed);
        end

        function testPrecisionFailureCuredByOneDoublingIsSavedAndMarkedRefitted(t)
            %Row "failed only through allowed criteria, cured by the first
            %doubling": two calls, 1,000 + 2,000 then 2,000 + 4,000, the same
            %seed, saved, qualified and marked refitted once. Guards the
            %doubling of BOTH counts, the seed, and the refit mark.
            %The failing fit has a strongly autocorrelated intercept (low
            %effective sample sizes). Until policy version 4 this row used a
            %tail-k crossing, which no longer fails the gate (owner ruling 1
            %of 2026-11-20; testTailKCrossingAloneIsAcceptedWithoutARefit).
            out = localRun(t,15,{localFixture(t,'ar1'),localFixture(t,'healthy')});
            t.verifyEmpty(out.err,localErr(out));
            t.verifyEqual(out.calls,2);
            t.verifyEqual(PsyRATGammaRefitHarness.argList(out,'warmup'),[1000 2000]);
            t.verifyEqual(PsyRATGammaRefitHarness.argList(out,'sampling'),[2000 4000]);
            seeds = PsyRATGammaRefitHarness.argList(out,'seed');
            t.verifyEqual(seeds(2),seeds(1),'a refit keeps the seed');
            t.assertTrue(out.saved);
            Q = out.rel.out.conv.gamma_difftrt_qualification;
            H = out.rel.out.conv.gamma_difftrt_refit;
            t.verifyTrue(Q.refitted);
            t.verifyEqual(Q.n_refits,1);
            t.verifyTrue(Q.qualified,strjoin(Q.analysis15.reasons,' | '));
            t.verifyEqual(H.attempts(1).gate_category,'failed_allowed');
            t.verifyTrue(ismember('ess_bulk_low',H.attempts(1).gate15.codes));
            t.verifyEqual(H.attempts(1).decision,'refit');
            t.verifyEqual(H.attempts(2).decision,'accept');
            t.verifyEqual(H.gate_calls,2);
            %Specification 3.2, "What is retained": the full gate record of
            %EACH fit, per-quantity tables included, not only the last one.
            for k = 1:2
                G = H.attempts(k).gate;
                t.assertTrue(isstruct(G) && isfield(G,'strata'),sprintf('fit %d: full record',k));
                t.verifyGreaterThan(height(G.strata(1).quantities),0,sprintf('fit %d: table',k));
            end
            t.verifyFalse(H.attempts(1).gate.analysis15.passed,'fit 1 is the failing fit');
            t.verifyTrue(H.attempts(2).gate.analysis15.passed,'fit 2 is the passing fit');
            T1 = H.attempts(1).gate.strata(1).quantities;
            t.verifyTrue(any(strcmp(T1.c_ess_bulk,'failed')), ...
                'the superseded fit keeps the per-quantity outcome that failed it');
            t.verifyEqual(out.rel.out.conv.gamma_difftrt_gate.attempt,2);
        end

        function testAllowedFailureNeverCuredStopsAfterTwoDoublings(t)
            %Row "failed only through allowed criteria, never cured": exactly
            %three calls, never a fourth (the generic headless cap would make
            %five), saved and unqualified with its reasons.
            out = localRun(t,15,{localFixture(t,'ar1')});
            t.verifyEmpty(out.err,localErr(out));
            t.verifyEqual(out.calls,3,'at most two doublings, so at most three fits');
            t.verifyEqual(PsyRATGammaRefitHarness.argList(out,'warmup'),[1000 2000 4000]);
            t.verifyEqual(PsyRATGammaRefitHarness.argList(out,'sampling'),[2000 4000 8000]);
            t.assertTrue(out.saved,'an early-check pass is saved whatever the gate says');
            Q = out.rel.out.conv.gamma_difftrt_qualification;
            t.verifyFalse(Q.qualified);
            t.verifyTrue(ismember('ess_bulk_low',Q.analysis15.codes));
            t.verifyNotEmpty(Q.analysis15.reasons);
            t.verifyEqual(Q.n_refits,2);
            t.verifyEqual(Q.final_decision_reason,'refit_limit_reached');
            t.verifyEqual(out.rel.out.conv.gamma_difftrt_refit.gate_calls,3);
            t.verifyEqual(PsyRATGammaRefitHarness.countText(out.console, ...
                'Estimation diagnostic check failed; non-interactive run'),0, ...
                'the generic rerun branch must not run for 15/16');
        end

        function testDivergenceIsNeverRefitted(t)
            %Row "failed through a never-retried criterion": one call, no
            %refit, saved, unqualified.
            out = localRun(t,15,{localFixture(t,'divergent')});
            t.verifyEmpty(out.err,localErr(out));
            t.verifyEqual(out.calls,1,'a divergence is never retried by more iterations');
            t.assertTrue(out.saved);
            Q = out.rel.out.conv.gamma_difftrt_qualification;
            t.verifyFalse(Q.qualified);
            t.verifyTrue(ismember('divergent_transitions',Q.analysis15.codes));
            t.verifyEqual(Q.final_decision_reason,'never_retried');
        end

        function testTailKCrossingAloneIsAcceptedWithoutARefit(t)
            %OWNER RULING 1 OF 2026-11-20, through the whole chain (the real
            %wrapper, the REAL gate, postfit and finalize). A fit whose only
            %item that does not pass is one tail-k crossing: ONE engine call,
            %no refit, saved, QUALIFIED, and the stored qualification says
            %that one mean is not certified. The same for a k that cannot be
            %estimated. Under policy version 3 the first was refitted twice
            %and ended unqualified, and the second was stopped as never
            %retried.
            %FAILURE MODES: a crossing that still fails the fit; a crossing
            %that triggers a refit; a crossing that is silently counted as
            %fully passed (no mark in the stored verdict or on the console).
            marks = {'crossing','khat_high'; 'tied','khat_unavailable'};
            for k = 1:size(marks,1)
                key = marks{k,1};
                out = localRun(t,15,{localFixture(t,key)});
                t.verifyEmpty(out.err,[key ': ' localErr(out)]);
                t.verifyEqual(out.calls,1,[key ': a tail-k item alone must not be refitted']);
                t.assertTrue(out.saved,key);
                Q = out.rel.out.conv.gamma_difftrt_qualification;
                H = out.rel.out.conv.gamma_difftrt_refit;
                t.verifyTrue(Q.qualified,[key ': ' strjoin(Q.analysis15.reasons,' | ')]);
                t.verifyTrue(Q.analysis15.gate_passed,key);
                t.verifyEmpty(Q.analysis15.codes,key);
                t.verifyFalse(Q.refitted,key);
                t.verifyEqual(Q.n_refits,0,key);
                t.verifyEqual(Q.final_decision_reason,'gate_passed',key);
                t.verifyEqual(H.attempts(1).gate_category,'passed',key);
                t.verifyEqual(H.attempts(1).decision,'accept',key);
                t.verifyEqual(H.gate_calls,1,key);
                %The mark travels with the verdict: in the stored
                %qualification, in the per-fit summary, in the full record,
                %and on the console.
                t.verifyEqual(Q.analysis15.mean_not_certified.count,1,key);
                t.verifyEqual(Q.analysis15.mean_not_certified.quantities, ...
                    {'stratum 1: varcomp.s_io,1'},key);
                t.verifyEqual(H.attempts(1).gate15.mean_not_certified.count,1,key);
                G = H.attempts(1).gate;
                t.verifyTrue(G.analysis15.passed,key);
                t.verifyEqual(G.strata(1).analysis15.mean_not_certified.reasons,{marks{k,2}},key);
                row = G.strata(1).quantities(strcmp(G.strata(1).quantities.name,'varcomp.s_io,1'),:);
                t.assertEqual(height(row),1,key);
                t.verifyEqual(row.outcome{1},'mean_not_certified',key);
                t.verifyEqual(row.not_certified{1},marks{k,2},key);
                t.verifyEqual(Q.analysis15.mean_not_certified.count_at_kind,[1 1 1],key);
                t.verifyTrue(contains(out.console, ['Gamma analysis 15: qualified, with the mean ' ...
                    'of 1 gated row marked not certified (tail k) at the default selection']), ...
                    [key ': the console line must state the mark']);
                t.verifyEqual(PsyRATGammaRefitHarness.countText(out.console,'More iterations'),0, ...
                    [key ': no refit may be announced']);
                PsyRATGammaRefitHarness.clearOutputs(t.Save);
            end
        end

        function testAnalysis16RunCarriesItsMarkedRowsThroughTheWholeChain(t)
            %Statistical review of 2026-11-20, Minors 4 and 5: the
            %analysis-16 branch of the stored count and of the console line.
            %(a) THE REAL GATE. An analysis-16 fit whose only item that does
            %not pass is one tail-k crossing, in a row both gates hold (the
            %trial-by-occasion SD): one engine call, qualified, and the
            %stored record of each analysis says one row. That row does not
            %depend on the coefficient kind, so every kind holds it.
            out = localRun(t,16,{localFixture(t,'crossing16')});
            t.verifyEmpty(out.err,localErr(out));
            t.verifyEqual(out.calls,1);
            t.assertTrue(out.saved);
            Q = out.rel.out.conv.gamma_difftrt_qualification;
            t.verifyEqual(Q.driving_analysis,16);
            t.verifyTrue(Q.qualified,strjoin(Q.analysis16.reasons,' | '));
            for name = {'analysis15','analysis16'}
                M = Q.(name{1}).mean_not_certified;
                t.verifyEqual(M.count,1,name{1});
                t.verifyEqual(M.count_at_kind,[1 1 1],name{1});
                t.verifyEqual(M.quantities,{'stratum 1: varcomp.s_io,1'},name{1});
            end
            t.verifyTrue(contains(out.console,['Gamma analysis 16: qualified, with the mean of 1 ' ...
                'gated row marked not certified (tail k; 1/1/1 by coefficient kind CE/CS/CES) ' ...
                'at the default selection']), ...
                'the line of an analysis-16 run gives the count of rows and the count per kind');
            PsyRATGammaRefitHarness.clearOutputs(t.Save);

            %(b) A MARKED PARTICIPANT QUANTITY, with a scripted gate (no
            %fixture produces one on demand). One participant's
            %absolute-error standard error of measurement is marked at all
            %three coefficient kinds: three table rows, one quantity per
            %kind. The stored record keeps both numbers, analysis 15 holds
            %none of them, and the console line gives both, so that "3"
            %cannot be read as three quantities of one table.
            G = PsyRATGammaRefitHarness.scriptedGate('passed',16);
            G.analysis16.mean_not_certified = struct('count',3,'quantities', ...
                {{'stratum 1: participant.CE.30.SEMd','stratum 1: participant.CS.30.SEMd', ...
                'stratum 1: participant.CES.30.SEMd'}},'khat',[0.6 0.6 0.6], ...
                'reasons',{{'khat_high','khat_high','khat_high'}},'n_khat_high',3, ...
                'n_khat_unavailable',0,'count_at_kind',[1 1 1],'n_participant_rows',3);
            out = localScripted(t,16,{G},true);
            t.verifyEqual(out.calls,1);
            t.assertTrue(out.saved,localErr(out));
            Q = out.rel.out.conv.gamma_difftrt_qualification;
            t.verifyTrue(Q.qualified);
            t.verifyEqual(Q.analysis16.mean_not_certified.count,3);
            t.verifyEqual(Q.analysis16.mean_not_certified.count_at_kind,[1 1 1]);
            t.verifyNumElements(Q.analysis16.mean_not_certified.quantities,3);
            t.verifyEqual(Q.analysis15.mean_not_certified.count,0);
            t.verifyTrue(contains(out.console,['Gamma analysis 16: qualified, with the mean of 3 ' ...
                'gated rows marked not certified (tail k; 1/1/1 by coefficient kind CE/CS/CES) ' ...
                'at the default selection']));
        end

        function testQualifiedLineSaysWhenTheNumberOfMarkedMeansIsUnknown(t)
            %Statistical review of 2026-11-20, Minor 1. A gate record that
            %passed but holds no record of marked quantities (one that is
            %not this gate's) leaves the stored count as NaN, "unknown".
            %The console line must say so: a plain "qualified" would read
            %as "no mean is marked".
            G = PsyRATGammaRefitHarness.scriptedGate('passed',15);
            G.analysis15 = rmfield(G.analysis15,'mean_not_certified');
            G.analysis16 = rmfield(G.analysis16,'mean_not_certified');
            out = localScripted(t,15,{G},true);
            t.assertTrue(out.saved,localErr(out));
            Q = out.rel.out.conv.gamma_difftrt_qualification;
            t.verifyTrue(Q.qualified,'an unknown count does not change the verdict');
            t.verifyTrue(isnan(Q.analysis15.mean_not_certified.count));
            t.verifyTrue(all(isnan(Q.analysis15.mean_not_certified.count_at_kind)));
            t.verifyTrue(contains(out.console,['Gamma analysis 15: qualified (the number of ' ...
                'means not certified is unknown) at the default selection']));
            PsyRATGammaRefitHarness.clearOutputs(t.Save);
            %Control: a known count of zero prints the plain verdict.
            out = localScripted(t,15,{'passed'},true);
            t.verifyTrue(contains(out.console,'Gamma analysis 15: qualified at the default selection'));
            t.verifyFalse(contains(out.console,'unknown'));
        end

        function testWhatIfRecordChangesNoDecision(t)
            %The gate's descriptive record whatif_not_a_criterion says
            %whether a verdict WOULD differ under another reading of the
            %tail-k ruling. It is not a criterion. Whatever it holds, the
            %refit decision and the stored qualification must be the ones
            %the verdict itself gives. Each scripted record below claims
            %"would pass" for a gate that did not; the run must go as it
            %goes without the claim.
            claim = struct('question','descriptive only','count',1, ...
                'quantities',{{'stratum 1: varcomp.s_o,2'}},'khat',0.9, ...
                'reasons',{{'mcse_rel_mean_high'}},'would_pass',true, ...
                'verdict_would_differ',true);
            runs = {'failed_allowed', 3, 'refit_limit_reached'; ...
                    'failed_never',   1, 'never_retried'; ...
                    'failed_frozen',  1, 'frozen_chain'; ...
                    'unevaluable',    1, 'never_retried'};
            for k = 1:size(runs,1)
                G = PsyRATGammaRefitHarness.scriptedGate(runs{k,1},15);
                plain = localScripted(t,15,{G},true);
                PsyRATGammaRefitHarness.clearOutputs(t.Save);
                G.analysis15.whatif_not_a_criterion = claim;
                out = localScripted(t,15,{G},true);
                t.verifyEqual(out.calls,runs{k,2},runs{k,1});
                t.verifyEqual(out.calls,plain.calls,[runs{k,1} ': the record changed the number of fits']);
                t.assertTrue(out.saved,localErr(out));
                Q = out.rel.out.conv.gamma_difftrt_qualification;
                Q0 = plain.rel.out.conv.gamma_difftrt_qualification;
                t.verifyFalse(Q.qualified,[runs{k,1} ': a what-if pass is not a pass']);
                t.verifyEqual(Q.final_decision_reason,runs{k,3},runs{k,1});
                t.verifyTrue(isequaln(Q,Q0),[runs{k,1} ': the record changed the stored qualification']);
                H = out.rel.out.conv.gamma_difftrt_refit;
                H0 = plain.rel.out.conv.gamma_difftrt_refit;
                t.verifyEqual({H.attempts.decision},{H0.attempts.decision},runs{k,1});
                t.verifyEqual({H.attempts.gate_category},{H0.attempts.gate_category},runs{k,1});
                PsyRATGammaRefitHarness.clearOutputs(t.Save);
            end
            %And nothing that decides, stores or displays a verdict reads it.
            for f = {'psyrat_gamma_difftrt_postfit','psyrat_gamma_difftrt_finalize', ...
                    'psyrat_gamma_difftrt_qualification'}
                t.verifyEmpty(strfind(fileread(which(f{1})),'whatif'), ...
                    [f{1} ' mentions the descriptive what-if record.']);
            end
        end

        function testCrossingBesideAPrecisionFailureIsRefittedForThePrecisionFailure(t)
            %A crossing together with a real failure on other quantities (an
            %autocorrelated intercept): the refit decision follows the real
            %failure, so the fit is refitted; the crossing is not among the
            %failure codes of the first fit; and when the refit cures the
            %real failure the run ends qualified, with the mean still marked.
            out = localRun(t,15,{localFixture(t,'crossing_ar1'),localFixture(t,'crossing')});
            t.verifyEmpty(out.err,localErr(out));
            t.verifyEqual(out.calls,2);
            t.assertTrue(out.saved);
            H = out.rel.out.conv.gamma_difftrt_refit;
            Q = out.rel.out.conv.gamma_difftrt_qualification;
            P = psyrat_gamma_difftrt_policy();
            t.verifyEqual(H.attempts(1).gate_category,'failed_allowed');
            t.verifyEqual(H.attempts(1).decision,'refit');
            t.verifyTrue(ismember('ess_bulk_low',H.attempts(1).gate15.codes));
            t.verifyEmpty(intersect(H.attempts(1).gate15.codes,P.gate.mean_not_certified_reasons), ...
                'a tail-k code among the failure codes that drive the refit');
            t.verifyGreaterThanOrEqual(H.attempts(1).gate15.mean_not_certified.count,1, ...
                'the crossing of the superseded fit stays on record');
            t.verifyEqual(H.attempts(2).gate_category,'passed');
            t.verifyEqual(H.attempts(2).decision,'accept');
            t.verifyTrue(Q.qualified,strjoin(Q.analysis15.reasons,' | '));
            t.verifyTrue(Q.refitted);
            t.verifyEqual(Q.analysis15.mean_not_certified.count,1);
        end

        function testFrozenChainStopsTheRunWithItsOwnReason(t)
            %OWNER RULING 2 OF 2026-11-20, through the whole chain with the
            %REAL gate: one chain of the fit repeats one log-density value
            %for a run of the policy's length. One engine call, no refit,
            %saved (the early check passed), unqualified, and the decision
            %reason is 'frozen_chain', not the general 'never_retried'.
            %FAILURE MODE: a frozen chain that gets refitted.
            out = localRun(t,15,{localFixture(t,'frozen')});
            t.verifyEmpty(out.err,localErr(out));
            t.verifyEqual(out.calls,1,'a frozen chain is never retried by more iterations');
            t.assertTrue(out.saved);
            Q = out.rel.out.conv.gamma_difftrt_qualification;
            H = out.rel.out.conv.gamma_difftrt_refit;
            t.verifyFalse(Q.qualified);
            t.verifyEqual(Q.analysis15.codes,{'frozen_chain'});
            t.verifyEqual(Q.final_decision_reason,'frozen_chain');
            t.verifyEqual(H.attempts(1).gate_category,'failed_frozen');
            t.verifyEqual(H.attempts(1).decision,'stop');
            t.verifyEqual(H.attempts(1).decision_reason,'frozen_chain');
            t.verifyFalse(H.attempts(1).asked);
            %The record holds the longest run of every chain.
            S = H.attempts(1).gate.strata(1).sampler;
            cut = psyrat_gamma_difftrt_policy().gate.lp_frozen_run_min;
            t.verifyEqual(S.c_frozen,'failed');
            t.verifyEqual(S.lp_longest_repeat_run,[1 cut 1 1]);
            t.verifyTrue(contains(out.console,'frozen_chain'),'the console line names the reason');
            t.verifyTrue(contains(out.console,'no refit is made'));
            t.verifyEqual(PsyRATGammaRefitHarness.countText(out.console,'More iterations may cure'),0);
        end

        function testFrozenChainWithAPrecisionFailureIsNotRefitted(t)
            %The same fit also fails through criteria on the allowed list
            %(low effective sample sizes). Alone those would be refitted
            %(testPrecisionFailureCuredByOneDoublingIsSavedAndMarkedRefitted);
            %with a frozen chain the run stops at the first fit.
            out = localRun(t,15,{localFixture(t,'frozen_ar1'),localFixture(t,'healthy')});
            t.verifyEmpty(out.err,localErr(out));
            t.verifyEqual(out.calls,1,'a frozen chain forbids the refit a precision failure would allow');
            t.assertTrue(out.saved);
            H = out.rel.out.conv.gamma_difftrt_refit;
            Q = out.rel.out.conv.gamma_difftrt_qualification;
            t.verifyEqual(H.attempts(1).gate_category,'failed_frozen');
            t.verifyEqual(H.attempts(1).decision_reason,'frozen_chain');
            t.verifyTrue(all(ismember({'frozen_chain','ess_bulk_low'},Q.analysis15.codes)), ...
                strjoin(Q.analysis15.codes,', '));
            t.verifyFalse(Q.qualified);
            t.verifyFalse(Q.refitted);
        end

        function testMissingSamplerDiagnosticsAreNeverRefitted(t)
            %Rows "gate unevaluable" (the capture found no energy column) and
            %"an unavailable diagnostic" (the energy array emptied after the
            %capture): one call each, saved, unqualified.
            for key = {'energy_dropped','energy_empty'}
                out = localRun(t,15,{localFixture(t,key{1})});
                t.verifyEmpty(out.err,[key{1} ': ' localErr(out)]);
                t.verifyEqual(out.calls,1,key{1});
                t.assertTrue(out.saved,key{1});
                Q = out.rel.out.conv.gamma_difftrt_qualification;
                t.verifyFalse(Q.qualified,key{1});
                P = psyrat_gamma_difftrt_policy();
                t.verifyTrue(any(ismember(Q.analysis15.codes,P.refit.never_retried_reasons)), ...
                    [key{1} ': ' strjoin(Q.analysis15.codes,', ')]);
                PsyRATGammaRefitHarness.clearOutputs(t.Save);
            end
        end

        function testEarlyCheckFailureInBatchModeMakesAtMostThreeFitsAndSavesNothing(t)
            %Early check failed at every fit, gate failed only through allowed
            %criteria: the 15/16 budget applies (three calls, not the generic
            %five) and the wrapper's batch-mode exit saves nothing.
            out = localRun(t,15,{localFixture(t,'early_fail_ar1')});
            t.verifyEqual(out.calls,3,'the generic cap of four reruns must not apply');
            t.assertNotEmpty(out.err);
            t.verifyEqual(out.err.identifier,'psyrat:modelDidNotConverge');
            t.verifyFalse(out.saved);
            t.verifyFalse(out.has_sidecar);
        end

        function testRealGateRecordIsAnalysis16DrivenForAnAnalysis16Run(t)
            %An analysis-16 run is decided by the gate of analysis 16 and
            %records both gates.
            out = localRun(t,16,{localFixture(t,'healthy16')});
            t.verifyEmpty(out.err,localErr(out));
            t.verifyEqual(out.calls,1);
            t.assertTrue(out.saved);
            Q = out.rel.out.conv.gamma_difftrt_qualification;
            t.verifyEqual(Q.driving_analysis,16);
            t.verifyTrue(Q.analysis16.applicable);
            t.verifyTrue(Q.analysis15.applicable);
            t.verifyTrue(Q.qualified,strjoin(Q.analysis16.reasons,' | '));
        end
    end

    % =====================================================================
    % The decision table with the scripted gate
    % =====================================================================
    methods (Test)
        function testDecisionTableIsTheDocumentedOne(t)
            %Pins the table in postfit's header as data. The decision code
            %does not read this table; testEveryObservedDecisionIsItsTableCell
            %ties it to the code by comparing every observed decision with
            %its cell, so the table cannot drift from the behavior unseen.
            T = psyrat_gamma_difftrt_postfit('decision_table');
            t.verifyEqual(T(2:end,:), { ...
                'passed',         'pass', 'accept',             'accept'; ...
                'passed',         'fail', 'refit_eligible',     'stop:refit_limit_reached'; ...
                'passed',         'unavailable', 'stop:early_check_unavailable', 'stop:early_check_unavailable'; ...
                'failed_allowed', 'pass_or_fail', 'refit_eligible', 'stop:refit_limit_reached'; ...
                'failed_allowed', 'unavailable', 'stop:early_check_unavailable', 'stop:early_check_unavailable'; ...
                'failed_never',   'any',  'stop:never_retried', 'stop:never_retried'; ...
                'failed_frozen',  'any',  'stop:frozen_chain',  'stop:frozen_chain'; ...
                'unevaluable',    'any',  'stop:never_retried', 'stop:never_retried'});
        end

        function testEveryHeadlessCellOfTheTable(t)
            %Every cell of the table for a headless batch run, with the gate
            %count checked independently. Columns: gate categories of the
            %successive fits, early checks of the successive fits, expected
            %engine calls, expected outcome ('saved' or the error id),
            %expected qualified, expected final decision reason.
            rows = localTableRows();
            for r = 1:size(rows,1)
                [cats,early,ncalls,outcome,qual,why] = rows{r,:};
                ctx = sprintf('row %d (%s; early %s)',r,strjoin(cats,','),localEarlyText(early));
                out = localScripted(t,15,cats,early);
                t.verifyEqual(out.calls,ncalls,[ctx ': engine calls']);
                t.verifyEqual(out.gate_calls,out.calls,[ctx ': one gate call per fit']);
                if strcmp(outcome,'saved')
                    t.verifyEmpty(out.err,[ctx ': ' localErr(out)]);
                    t.verifyTrue(out.saved,[ctx ': saved']);
                    if out.saved
                        Q = out.rel.out.conv.gamma_difftrt_qualification;
                        t.verifyEqual(Q.qualified,qual,ctx);
                        t.verifyEqual(Q.final_decision_reason,why,ctx);
                        H = out.rel.out.conv.gamma_difftrt_refit;
                        t.verifyEqual(H.n_fits,ncalls,ctx);
                        %Each fit keeps the record of ITS gate call: call k
                        %for fit k, so nothing was recomputed or dropped.
                        t.verifyEqual(arrayfun(@(a) a.gate.test_call,H.attempts), ...
                            1:ncalls,[ctx ': one stored gate record per fit, in order']);
                        R = out.rel.out.conv.gamma_difftrt_gate;
                        t.verifyEqual(R.attempt,ncalls,[ctx ': reference to the last fit']);
                        t.verifyTrue(R.found,ctx);
                        t.verifyEmpty(R.record,[ctx ': the last record is not stored twice']);
                    end
                else
                    t.verifyNotEmpty(out.err,ctx);
                    if ~isempty(out.err)
                        t.verifyEqual(out.err.identifier,outcome,ctx);
                    end
                    t.verifyFalse(out.saved,[ctx ': nothing saved in batch mode']);
                end
                t.verifyLessThanOrEqual(out.calls,3,[ctx ': never a fourth fit']);
                PsyRATGammaRefitHarness.clearOutputs(t.Save);
            end
        end

        function testEveryObservedDecisionIsItsTableCell(t)
            %The documented table asserted by behavior. Every row of
            %localTableRows is run headless WITHOUT batch mode, so every
            %result is saved with its history; for every fit of every run the
            %observed decision ('accept', 'refit' read as 'refit_eligible',
            %or 'stop:<reason>') must equal the table's cell for the observed
            %gate category, early check, and doublings already made. Every
            %cell of the table must be reached at least once.
            T = psyrat_gamma_difftrt_postfit('decision_table');
            T = T(2:end,:);
            reached = false(size(T,1),2);
            rows = localTableRows();
            for r = 1:size(rows,1)
                [cats,early] = rows{r,1:2};
                ctx = sprintf('row %d (%s; early %s)',r,strjoin(cats,','),localEarlyText(early));
                out = localScripted(t,15,cats,early,'Batch',false);
                t.assertTrue(out.saved,[ctx ': ' localErr(out)]);
                H = out.rel.out.conv.gamma_difftrt_refit;
                for k = 1:numel(H.attempts)
                    a = H.attempts(k);
                    t.verifyEqual(a.gate_category,cats{min(k,numel(cats))}, ...
                        sprintf('%s, fit %d: the category the gate was scripted to give',ctx,k));
                    %The early check has three states (postfit header).
                    state = 'fail';
                    if a.early_check_passed
                        state = 'pass';
                    elseif a.early_check_unavailable
                        state = 'unavailable';
                    end
                    [cell_value,i,j] = localTableCell(T,a.gate_category,state,k - 1);
                    reached(i,j) = true;
                    switch a.decision
                        case 'accept'
                            observed = 'accept';
                        case 'refit'
                            observed = 'refit_eligible';
                        otherwise
                            observed = ['stop:' a.decision_reason];
                    end
                    t.verifyEqual(observed,cell_value,sprintf('%s, fit %d',ctx,k));
                end
                PsyRATGammaRefitHarness.clearOutputs(t.Save);
            end
            t.verifyTrue(all(reached(:)),'every cell of the table is reached by some fit');
        end

        function testPassWithoutEvaluationIsNotTrusted(t)
            %A record that says passed but was not evaluable is unevaluable
            %(3.2, "Nothing unavailable counts as a pass"): no refit, saved,
            %unqualified, in postfit and in finalize alike.
            G = PsyRATGammaRefitHarness.scriptedGate('passed',15);
            G.analysis15.evaluable = false;
            out = localScripted(t,15,{G},true);
            t.verifyEqual(out.calls,1);
            t.assertTrue(out.saved,localErr(out));
            H = out.rel.out.conv.gamma_difftrt_refit;
            t.verifyEqual(H.attempts(1).gate_category,'unevaluable');
            t.verifyEqual(H.attempts(1).decision_reason,'never_retried');
            Q = out.rel.out.conv.gamma_difftrt_qualification;
            t.verifyFalse(Q.qualified);
            t.verifyFalse(Q.analysis15.gate_passed);
            t.verifyTrue(ismember('gate_not_evaluable',Q.analysis15.codes));
        end

        function testAnalysis16PassWithAFailedAnalysis15GateIsInconsistent(t)
            %The 16 set contains the 15 set, so a record whose 16 gate passed
            %while its 15 gate did not is inconsistent: postfit treats it as
            %unevaluable, and finalize does not mark analysis 16 qualified.
            G = PsyRATGammaRefitHarness.scriptedGate('passed',16);
            failed15 = PsyRATGammaRefitHarness.scriptedGate('failed_allowed',15);
            G.analysis15 = failed15.analysis15;
            out = localScripted(t,16,{G},true);
            t.verifyEqual(out.calls,1,'never refitted on an inconsistent record');
            t.assertTrue(out.saved,localErr(out));
            H = out.rel.out.conv.gamma_difftrt_refit;
            t.verifyEqual(H.attempts(1).gate_category,'unevaluable');
            t.verifyTrue(contains(out.console, ...
                'gate_record_inconsistent:analysis16_passed_analysis15_not'), ...
                'the console line names the inconsistency');
            Q = out.rel.out.conv.gamma_difftrt_qualification;
            t.verifyFalse(Q.qualified);
            t.verifyFalse(Q.analysis16.qualified);
            t.verifyTrue(ismember('analysis15_gate_not_passed',Q.analysis16.codes));
        end

        function testHeadlessNonBatchEarlyFailureIsSavedUnqualified(t)
            %A headless call without batch mode (the wrapper called directly)
            %saves a result whose early check failed; the record says so.
            out = localScripted(t,15,{'failed_allowed'},false,'Batch',false);
            t.verifyEqual(out.calls,3);
            t.verifyEmpty(out.err,localErr(out));
            t.assertTrue(out.saved);
            Q = out.rel.out.conv.gamma_difftrt_qualification;
            t.verifyFalse(Q.qualified);
            t.verifyFalse(Q.early_check_passed);
            t.verifyTrue(ismember('early_check_failed',Q.analysis15.reasons));
        end

        function testUnavailableEarlyDiagnosticIsNeverRetried(t)
            %SECOND REVIEWER, FINDING u06-2. The early check (psyrat_checkconv)
            %monitors program columns the gate does not gate, such as the
            %person and cell coordinates. When it fails because a diagnostic
            %is UNAVAILABLE or not finite, more iterations cannot help, and
            %the run must stop at once with a reason that says so, in BOTH
            %refit-eligible branches: a gate that passed, and a gate that
            %failed only through criteria on the allowed list. Before the
            %fix each case below was refitted twice (three engine calls)
            %and ended as 'refit_limit_reached'.
            %Each case is one way psyrat_checkconv can fail without a
            %measured value. The run is headless and not in batch mode, so
            %that the result is saved and its record can be read.
            header = {'name','n_eff','r_hat'};
            meta = PsyRATGammaGateFixture.convTable({},{});   %a table with a metadata record
            meta{1,8}.expected_names = {'lp__','u_po[2,1]'};  %the second has no row
            constants = PsyRATGammaGateFixture.convTable({'L_id[1,2]'},{});
            constants(2,1:3) = {'L_id[1,2]',NaN,NaN};         %only a permitted constant
            cases = { ...
                'R-hat is NaN',                 {[header; {'u_po[1,1]',4000,NaN}]}; ...
                'effective sample size is Inf', {[header; {'u_po[1,1]',Inf,1.0}]}; ...
                'both are NaN, not in the contract', {[header; {'u_po[1,1]',NaN,NaN}]}; ...
                'R-hat is complex',             {[header; {'u_po[1,1]',4000,1 + 2i}]}; ...
                'a malformed row',              {[header; {'u_po[1,1]','many',1.0}]}; ...
                'a table that is not a cell',   'no table'; ...
                'R-hat is finite and not positive', {[header; {'u_po[1,1]',4000,-1}]}; ...
                'effective sample size is negative', {[header; {'u_po[1,1]',-5,1.0}]}; ...
                'unavailable in one stratum, measured failure in the other', ...
                    {[header; {'sig_id',23.5,1.37}], [header; {'u_po[1,1]',4000,NaN}]}; ...
                'a table with no parameter row',{header}; ...
                'no table at all (nothing listed)', {}; ...
                'nothing assessed (nothing listed)', {constants}; ...
                'an expected name without a row', {meta}; ...
                'a measured failure beside an unavailable row', ...
                    {[header; {'sig_id',23.5,1.37}; {'u_po[1,1]',4000,NaN}]}};
            for gate = {'passed','failed_allowed'}
                for c = 1:size(cases,1)
                    ctx = sprintf('%s gate, %s',gate{1},cases{c,1});
                    %One fitted stratum per convergence table (one when
                    %the case holds no usable list of tables).
                    nstrata = 1;
                    if iscell(cases{c,2}) && numel(cases{c,2}) > 1 && ...
                            all(cellfun(@iscell,cases{c,2}))
                        nstrata = numel(cases{c,2});
                    end
                    R = PsyRATGammaRefitHarness.rel(15,'Token',1,'Strata',nstrata);
                    R.out.conv.data = cases{c,2};
                    out = localScripted(t,15,gate,true,'Rels',{R},'Batch',false);
                    t.verifyEqual(out.calls,1,[ctx ': an unavailable early diagnostic must not be refitted']);
                    t.assertTrue(out.saved,[ctx ': ' localErr(out)]);
                    H = out.rel.out.conv.gamma_difftrt_refit;
                    Q = out.rel.out.conv.gamma_difftrt_qualification;
                    t.verifyFalse(H.attempts(1).early_check_passed,ctx);
                    t.verifyTrue(H.attempts(1).early_check_unavailable,ctx);
                    t.verifyEqual(H.attempts(1).gate_category,gate{1},ctx);
                    t.verifyEqual(H.attempts(1).decision,'stop',ctx);
                    t.verifyEqual(H.attempts(1).decision_reason,'early_check_unavailable',ctx);
                    t.verifyEqual(Q.final_decision_reason,'early_check_unavailable',ctx);
                    t.verifyFalse(Q.qualified,ctx);
                    t.verifyTrue(contains(out.console,'unavailable or not finite'), ...
                        [ctx ': the console line says why']);
                    t.verifyTrue(contains(out.console,'no refit is made'),ctx);
                    PsyRATGammaRefitHarness.clearOutputs(t.Save);
                end
            end
        end

        function testMeasuredEarlyFailureIsStillRefittedAndNamedConstantsStayExcluded(t)
            %The other side of u06-2. A MEASURED failure (a finite R-hat or
            %effective sample size on the wrong side of its threshold) is
            %the kind more iterations can cure and stays refit-eligible. A
            %constant the model contract names (NaN in both columns, listed
            %among the table's permitted constants) is excluded by
            %psyrat_checkconv and must not be read as an unavailable
            %diagnostic: beside a measured failure the run is still
            %refitted, and beside passing rows the early check passes.
            T = PsyRATGammaGateFixture.convTable({'L_id[1,2]'},{});
            T(end + 1,1:3) = {'L_id[1,2]',NaN,NaN};
            failing = T;
            failing(end + 1,1:3) = {'sig_id',23.5,1.37};
            %(a) measured failure beside a named constant: refitted to the limit
            R = PsyRATGammaRefitHarness.rel(15,'Token',1);
            R.out.conv.data = {failing};
            out = localScripted(t,15,{'passed'},true,'Rels',{R},'Batch',false);
            t.verifyEqual(out.calls,3,'a measured early failure is refit-eligible');
            t.assertTrue(out.saved,localErr(out));
            H = out.rel.out.conv.gamma_difftrt_refit;
            t.verifyEqual([H.attempts.early_check_unavailable],[false false false]);
            t.verifyEqual({H.attempts.decision_reason}, ...
                {'early_check_failed','early_check_failed','refit_limit_reached'});
            t.verifyEqual(reshape(out.rel.out.conv.excluded,1,[]),{'L_id[1,2]'}, ...
                'Fixture control: psyrat_checkconv excluded the named constant.');
            PsyRATGammaRefitHarness.clearOutputs(t.Save);
            %(b) the same constant under two strata, measured failure in one:
            %the constant of the OTHER table must not count as unavailable
            R = PsyRATGammaRefitHarness.rel(15,'Token',1,'Strata',2);
            R.out.conv.data = {failing,T};
            out = localScripted(t,15,{'failed_allowed'},true,'Rels',{R},'Batch',false);
            t.verifyEqual(out.calls,3);
            PsyRATGammaRefitHarness.clearOutputs(t.Save);
            %(c) a named constant beside passing rows: the early check passes
            R = PsyRATGammaRefitHarness.rel(15,'Token',1);
            R.out.conv.data = {T};
            out = localScripted(t,15,{'passed'},true,'Rels',{R});
            t.verifyEqual(out.calls,1);
            t.assertTrue(out.saved,localErr(out));
            t.verifyTrue(out.rel.out.conv.gamma_difftrt_qualification.qualified);
            PsyRATGammaRefitHarness.clearOutputs(t.Save);
            %(d) the gate's own stops come first and keep their reasons,
            %whatever the early check says
            stops = {'failed_never','never_retried'; 'failed_frozen','frozen_chain'; ...
                'unevaluable','never_retried'};
            for k = 1:size(stops,1)
                R = PsyRATGammaRefitHarness.rel(15,'Early','unavailable','Token',1);
                out = localScripted(t,15,stops(k,1),true,'Rels',{R},'Batch',false);
                t.verifyEqual(out.calls,1,stops{k,1});
                H = out.rel.out.conv.gamma_difftrt_refit;
                t.verifyEqual(H.attempts(1).decision_reason,stops{k,2},stops{k,1});
                t.verifyTrue(H.attempts(1).early_check_unavailable,stops{k,1});
                PsyRATGammaRefitHarness.clearOutputs(t.Save);
            end
        end

        function testGateClaimingRefitForANeverRetriedCodeIsNotRefitted(t)
            %The policy, not the gate's flag, decides: a record that says
            %refit_allowed while listing a never-retried code is stopped.
            G = PsyRATGammaRefitHarness.scriptedGate('failed_allowed',15, ...
                {'mcse_rel_mean_high','divergent_transitions'});
            out = localScripted(t,15,{G},true);
            t.verifyEqual(out.calls,1);
            H = out.rel.out.conv.gamma_difftrt_refit;
            t.verifyEqual(H.attempts(1).gate_category,'failed_never');
            t.verifyEqual(H.attempts(1).decision,'stop');
        end

        function testRecordListingATailKCodeAsAFailureIsNotRefitted(t)
            %FAILURE MODE: a crossing that triggers a refit. A gate record as
            %policy version 3 made it, failed through 'khat_high' alone and
            %claiming refit_allowed, must not be refitted: the code is on no
            %refit list of the policy any more (owner ruling 1 of
            %2026-11-20), and the policy, not the record's flag, decides.
            P = psyrat_gamma_difftrt_policy();
            t.verifyFalse(ismember('khat_high',P.refit.allowed_reasons));
            G = PsyRATGammaRefitHarness.scriptedGate('failed_allowed',15,{'khat_high'});
            out = localScripted(t,15,{G},true);
            t.verifyEqual(out.calls,1,'a tail-k code must never drive a refit');
            t.assertTrue(out.saved,localErr(out));
            H = out.rel.out.conv.gamma_difftrt_refit;
            t.verifyEqual(H.attempts(1).gate_category,'failed_never');
            t.verifyEqual(H.attempts(1).decision,'stop');
            t.verifyTrue(contains(out.console,'postfit_codes_not_on_allowed_list'));
        end

        function testGateClaimingRefitForAFrozenChainIsNotRefitted(t)
            %FAILURE MODE: a frozen chain that gets refitted. A record that
            %says refit_allowed while listing 'frozen_chain' beside an
            %allowed code is stopped, with the frozen chain's own reason.
            G = PsyRATGammaRefitHarness.scriptedGate('failed_allowed',15, ...
                {'ess_bulk_low','frozen_chain'});
            out = localScripted(t,15,{G},true);
            t.verifyEqual(out.calls,1);
            t.assertTrue(out.saved,localErr(out));
            H = out.rel.out.conv.gamma_difftrt_refit;
            t.verifyEqual(H.attempts(1).gate_category,'failed_frozen');
            t.verifyEqual(H.attempts(1).decision,'stop');
            t.verifyEqual(H.attempts(1).decision_reason,'frozen_chain');
            %An interactive run is not asked either.
            PsyRATGammaRefitHarness.clearOutputs(t.Save);
            out = localScripted(t,15,{'failed_frozen'},true, ...
                'Interactive',true,'Batch',false,'Answers',{1});
            t.verifyEqual(out.calls,1);
            t.verifyEqual(out.asks,0,'no question when no refit is possible');
        end

        function testAnUnevaluableRecordWithAFrozenChainStopsAsFrozen(t)
            %PRE-FREEZE REVIEW, A2. The header of psyrat_gamma_difftrt_postfit
            %says a fit with a frozen chain is in the frozen category
            %"whatever else failed". A record that is ALSO unevaluable (here
            %sampler diagnostics unavailable beside 'frozen_chain') was classed
            %'unevaluable' before the frozen chain was named, so its decision
            %reason was 'never_retried'. The decision itself is the same stop
            %either way: one fit, no refit, no question, saved unqualified.
            %FAILS WITHOUT THE FIX: gate_category is 'unevaluable' and
            %decision_reason 'never_retried'.
            G = PsyRATGammaRefitHarness.scriptedGate('unevaluable',15, ...
                {'sampler_diag_unavailable','frozen_chain'});
            t.assertFalse(G.analysis15.evaluable,'premise: the record is unevaluable');
            out = localScripted(t,15,{G},true);
            t.verifyEqual(out.calls,1,'a frozen chain is never retried by more iterations');
            t.assertTrue(out.saved,localErr(out));
            H = out.rel.out.conv.gamma_difftrt_refit;
            Q = out.rel.out.conv.gamma_difftrt_qualification;
            t.verifyEqual(H.attempts(1).gate_category,'failed_frozen');
            t.verifyEqual(H.attempts(1).decision,'stop');
            t.verifyEqual(H.attempts(1).decision_reason,'frozen_chain');
            t.verifyEqual(Q.final_decision_reason,'frozen_chain');
            t.verifyFalse(Q.qualified);
            t.verifyFalse(Q.refitted);
            %An interactive run is not asked either: the decision is unchanged.
            PsyRATGammaRefitHarness.clearOutputs(t.Save);
            out = localScripted(t,15,{G},true, ...
                'Interactive',true,'Batch',false,'Answers',{1});
            t.verifyEqual(out.calls,1);
            t.verifyEqual(out.asks,0,'no question when no refit is possible');
        end

        function testAnalysis16RunIsDrivenByTheAnalysis16Gate(t)
            %The analysis-16 gate fails (participant rows, allowed) while the
            %analysis-15 gate passes: the run is refitted, because the 16 gate
            %drives an analysis-16 run.
            G1 = PsyRATGammaRefitHarness.scriptedGate('failed_allowed',16,{'mcse_rel_mean_high'});
            passed15 = PsyRATGammaRefitHarness.scriptedGate('passed',15);
            G1.analysis15 = passed15.analysis15;
            G2 = PsyRATGammaRefitHarness.scriptedGate('passed',16);
            out = localScripted(t,16,{G1,G2},true);
            t.verifyEqual(out.calls,2);
            Q = out.rel.out.conv.gamma_difftrt_qualification;
            t.verifyEqual(Q.driving_analysis,16);
            t.verifyTrue(Q.qualified);
        end
    end

    % =====================================================================
    % Interactive path
    % =====================================================================
    methods (Test)
        function testInteractiveAsksBeforeEveryRefitAndStatesTheReason(t)
            %Two "Rerun" answers: a question before each of the two refits,
            %none after the second refit (no third doubling), and the console
            %line with the actual reason printed before each question.
            out = localScripted(t,15,{'failed_allowed'},true, ...
                'Interactive',true,'Batch',false,'Answers',{1});
            t.verifyEqual(out.calls,3);
            t.verifyEqual(out.asks,2,'asked before each refit, never when none is left');
            reason = strfind(out.console,'More iterations may cure this');
            asked = [strfind(out.console,'[[test: rerun dialog 1]]') ...
                strfind(out.console,'[[test: rerun dialog 2]]')];
            t.assertNumElements(reason,2);
            t.assertNumElements(asked,2);
            t.verifyLessThan(reason(1),asked(1),'reason before the first dialog');
            t.verifyLessThan(asked(1),reason(2));
            t.verifyLessThan(reason(2),asked(2),'reason before the second dialog');
            t.verifyEqual(PsyRATGammaRefitHarness.countText(out.console,'mcse_rel_mean_high') >= 2,true, ...
                'the line names the failing criterion');
            t.assertTrue(out.saved);
            Q = out.rel.out.conv.gamma_difftrt_qualification;
            t.verifyFalse(Q.qualified);
            H = out.rel.out.conv.gamma_difftrt_refit;
            t.verifyEqual([H.attempts.asked],[true true false]);
        end

        function testInteractiveNoStopsAndSavesUnqualified(t)
            out = localScripted(t,15,{'failed_allowed'},true, ...
                'Interactive',true,'Batch',false,'Answers',{0});
            t.verifyEqual(out.calls,1);
            t.verifyEqual(out.asks,1);
            t.assertTrue(out.saved);
            Q = out.rel.out.conv.gamma_difftrt_qualification;
            t.verifyFalse(Q.qualified);
            t.verifyEqual(Q.final_decision_reason,'declined_by_user');
            H = out.rel.out.conv.gamma_difftrt_refit;
            t.verifyEqual(H.attempts(1).answer,0);
        end

        function testDismissedDialogIsNo(t)
            %A dialog that is gone when the answer is read counts as "Do Not
            %Rerun" (council G13), and the fit is kept.
            out = localScripted(t,15,{'failed_allowed'},true, ...
                'Interactive',true,'Batch',false,'Answers',{'gone'});
            t.verifyEqual(out.calls,1);
            t.verifyEqual(out.asks,1);
            t.verifyEmpty(out.err,localErr(out));
            t.assertTrue(out.saved);
            Q = out.rel.out.conv.gamma_difftrt_qualification;
            t.verifyEqual(Q.final_decision_reason,'dialog_dismissed');
            t.verifyFalse(Q.qualified);
        end

        function testInteractiveNeverRetriedFailureDoesNotAsk(t)
            out = localScripted(t,15,{'failed_never'},true, ...
                'Interactive',true,'Batch',false,'Answers',{1});
            t.verifyEqual(out.calls,1);
            t.verifyEqual(out.asks,0,'no question when no refit is possible');
            t.assertTrue(out.saved);
        end

        function testInteractiveEarlyFailureDeclinedIsSavedWithTheGenericNotice(t)
            out = localScripted(t,15,{'failed_allowed'},false, ...
                'Interactive',true,'Batch',false,'Answers',{0});
            t.verifyEqual(out.calls,1);
            t.verifyEqual(out.asks,1);
            t.assertTrue(out.saved);
            %The wrapper's 15/16 wording names the recorded reason, not
            %"because rerun was declined" for every stop.
            t.verifyTrue(contains(out.console, ['Saving the current non-converged ' ...
                'result of Gamma analysis 15; the run stopped (declined_by_user).']), ...
                'the saved-non-converged line names the analysis and the reason');
            t.verifyFalse(contains(out.console,'because rerun was declined'));
        end
    end

    % =====================================================================
    % Wait errors
    % =====================================================================
    methods (Test)
        function testWaitErrorsSaveNothingAndPropagate(t)
            %A failed chain or the wall-clock cap raises inside the engine
            %(psyrat_gamma_difftrt_wait); the wrapper saves nothing and the
            %error reaches the caller, on the first fit and on a refit.
            for id = {'psyrat:gammaDiffTrt:chainFailed','psyrat:gammaDiffTrt:wallCap'}
                for when = 1:2
                    if when == 1
                        rels = {id{1}};
                    else
                        rels = {PsyRATGammaRefitHarness.rel(15),id{1}};
                    end
                    out = localScripted(t,15,{'failed_allowed'},true,'Rels',rels);
                    ctx = sprintf('%s on fit %d',id{1},when);
                    t.verifyEqual(out.calls,when,ctx);
                    t.assertNotEmpty(out.err,ctx);
                    t.verifyEqual(out.err.identifier,id{1},ctx);
                    t.verifyFalse(out.saved,[ctx ': nothing saved']);
                    t.verifyFalse(out.has_sidecar,[ctx ': no sidecar']);
                    t.verifyTrue(out.pwd_restored,ctx);
                    PsyRATGammaRefitHarness.clearOutputs(t.Save);
                end
            end
        end
    end

    % =====================================================================
    % Other designs: unchanged
    % =====================================================================
    methods (Test)
        function testOtherDesignsBehaveExactlyAsBeforeTheChange(t)
            %The reference run replaces the four new functions by identities
            %in the SAME new wrapper. This shows that the new functions act
            %as identities for these designs (the engine-call trace with
            %every argument, the console text, the error and the saved
            %result agree). It is NOT evidence against the base commit: the
            %wrapper's own edits are in both arms (see the class header for
            %the base-anchored evidence).
            cases = localOtherDesigns(t);
            for c = 1:size(cases,1)
                [label,prefs,data,rel,ncalls] = cases{c,:};
                t.verifyFalse(psyrat_gamma_difftrt_selected(prefs,data), ...
                    [label ': the predicate must be false']);
                ref = localReferenceRun(t,prefs,data,rel);
                PsyRATGammaRefitHarness.clearOutputs(t.Save);
                PsyRATGammaRefitHarness.reset({rel});
                new = PsyRATGammaRefitHarness.runWarp(prefs,data);
                t.verifyEqual(new.calls,ncalls,[label ': engine calls']);
                t.verifyEqual(new.calls,ref.calls,[label ': engine calls against the reference']);
                t.verifyTrue(isequal(localNoFolder(new.args),localNoFolder(ref.args)), ...
                    [label ': every engine argument but the run''s own CmdStan folder']);
                t.verifyEqual(new.console,ref.console,[label ': console text']);
                t.verifyEqual(isempty(new.err),isempty(ref.err),[label ': error']);
                if ~isempty(new.err) && ~isempty(ref.err)
                    t.verifyEqual(new.err.identifier,ref.err.identifier,label);
                    t.verifyEqual(new.err.message,ref.err.message,label);
                end
                t.verifyEqual(new.saved,ref.saved,[label ': saved']);
                t.verifyEqual(new.has_sidecar,ref.has_sidecar,[label ': sidecar']);
                if new.saved && ref.saved
                    t.verifyTrue(isequaln(new.rel,ref.rel),[label ': saved result']);
                    t.verifyEqual(fieldnames(new.rel.out.conv),fieldnames(ref.rel.out.conv), ...
                        [label ': saved convergence fields']);
                end
                t.verifyFalse(contains(new.console,'Gamma analysis'),[label ': no Gamma 15/16 text']);
                PsyRATGammaRefitHarness.clearOutputs(t.Save);
            end
        end

        function testFailingOneFacetRunKeepsTheGenericFiveCallTrace(t)
            %The explicit pre-change trace of TestWarpNonConvergenceMessage:
            %five calls, doubled counts with the 1,000-iteration floor.
            cases = localOtherDesigns(t);
            [~,prefs,data,rel,~] = cases{1,:};
            PsyRATGammaRefitHarness.installStubs(t,{'engine'});
            PsyRATGammaRefitHarness.reset({rel});
            out = PsyRATGammaRefitHarness.runWarp(prefs,data);
            t.verifyEqual(out.calls,5);
            t.verifyEqual(PsyRATGammaRefitHarness.argList(out,'warmup'),[50 500 1000 2000 4000]);
            t.verifyEqual(out.err.identifier,'psyrat:modelDidNotConverge');
        end
    end

    % =====================================================================
    % The predicate against the engine
    % =====================================================================
    methods (Test)
        function testPredicateAgreesWithTheEngineResolution(t)
            %Every configuration that reaches 15 or 16 and each one-setting
            %neighbor that does not. The engine's answer is read without a
            %fit: the REAL wrapper and engine run with the snapshot hook,
            %which writes the program and stops before CmdStan; the program
            %text (the Gamma 15/16 golden) and the case of the call site name
            %the analysis. The prefit notice must appear exactly when the
            %predicate fires.
            grid = localPredicateGrid(t);
            emitted_neighbors = 0;
            for g = 1:size(grid,1)
                [label,prefs,data,expected,an] = grid{g,:};
                data.proc.savename = sprintf('grid%02d.psyrat',g);
                [tf,analysis] = psyrat_gamma_difftrt_selected(localCanonical(prefs),data);
                C = PsyRATGammaRefitHarness.engineResolution(prefs,data);
                ctx = sprintf('%s (engine: %s %s)',label,C.outcome,C.id);
                t.verifyEqual(C.gamma1516,expected,[ctx ': the grid''s expectation']);
                t.verifyEqual(tf,C.gamma1516,[ctx ': predicate against engine']);
                if expected
                    t.verifyEqual(C.analysis,an,ctx);
                    t.verifyEqual(analysis,C.analysis,ctx);
                elseif strcmp(C.outcome,'emitted')
                    emitted_neighbors = emitted_neighbors + 1;
                end
                t.verifyEqual(contains(C.console,'using the shipped sampler setting'),tf, ...
                    [ctx ': the prefit notice']);
            end
            t.verifyGreaterThanOrEqual(emitted_neighbors,3, ...
                'some neighbors must reach the engine''s program, or the comparison is vacuous');
        end

        function testPredicateNeverThrowsOnGarbage(t)
            [prefs,data] = PsyRATGammaRefitHarness.gammaRun(15,t.Save);
            inputs = {{[],[]},{struct(),data},{prefs,[]},{prefs,struct('proc',5)}, ...
                {setfield(prefs,'proc',5),data},{prefs,setfield(data,'proc', ...
                setfield(data.proc,'data',table()))}}; %#ok<SFLD>
            for k = 1:numel(inputs)
                tf = psyrat_gamma_difftrt_selected(inputs{k}{:});
                t.verifyFalse(tf,sprintf('input %d',k));
            end
            t.verifyTrue(psyrat_gamma_difftrt_selected(prefs,data.proc.data), ...
                'a table may be passed directly');
        end
    end

    % =====================================================================
    % The predicate checked against the fit, both directions
    % =====================================================================
    methods (Test)
        function testSelectedRunWhoseFitIsAnotherDesignRaisesBeforeSaving(t)
            others = {PsyRATGammaRefitHarness.rel(15,'Family','gaussian'), ...
                PsyRATGammaRefitHarness.rel(16), ...
                PsyRATGammaRefitHarness.rel('ic','Family','')};
            for k = 1:numel(others)
                out = localScripted(t,15,{'passed'},true,'Rels',others(k));
                t.assertNotEmpty(out.err,sprintf('case %d',k));
                t.verifyEqual(out.err.identifier,'psyrat:gammaDiffTrt:predicateMismatch');
                t.verifyEqual(out.calls,1);
                t.verifyEqual(out.gate_calls,0,'no gate before the assertion');
                t.verifyFalse(out.saved);
                t.verifyFalse(out.has_sidecar);
                PsyRATGammaRefitHarness.clearOutputs(t.Save);
            end
        end

        function testUnselectedRunWhoseFitIsGamma1516RaisesBeforeSaving(t)
            [prefs,data] = PsyRATGammaRefitHarness.gammaRun(15,t.Save);
            prefs.proc.diffest = 1;   %predicate false (analysis 14 settings)
            PsyRATGammaRefitHarness.installStubs(t,{'engine','gate'});
            PsyRATGammaRefitHarness.reset({PsyRATGammaRefitHarness.rel(15)}, ...
                {PsyRATGammaRefitHarness.scriptedGate('passed',15)});
            out = PsyRATGammaRefitHarness.runWarp(prefs,data);
            t.assertNotEmpty(out.err);
            t.verifyEqual(out.err.identifier,'psyrat:gammaDiffTrt:predicateMismatch');
            t.verifyFalse(out.saved);
            t.verifyFalse(out.has_sidecar);
        end

        function testPostfitIsAnIdentityForOtherDesigns(t)
            R = struct('analysis','ic','out',struct('conv',struct('converged',1)));
            [R2,g,rr] = psyrat_gamma_difftrt_postfit(R,[],false);
            t.verifyEqual(R2,R);
            t.verifyEmpty(g);
            t.verifyEmpty(rr);
            t.verifyEqual(psyrat_gamma_difftrt_finalize(R,[]),R);
        end
    end

    % =====================================================================
    % Iteration counts and the shipped setting
    % =====================================================================
    methods (Test)
        function testUntouchedDefaultsAreReplacedAndAnnounced(t)
            out = localScripted(t,15,{'passed'},true);
            t.verifyEqual(PsyRATGammaRefitHarness.argList(out,'warmup'),1000);
            t.verifyEqual(PsyRATGammaRefitHarness.argList(out,'sampling'),2000);
            t.verifyEqual(PsyRATGammaRefitHarness.argList(out,'chains'),4);
            t.verifyEqual(PsyRATGammaRefitHarness.countText(out.console, ...
                'using the shipped sampler setting'),1,'announced once');
            Q = out.rel.out.conv.gamma_difftrt_qualification;
            t.verifyEqual(Q.setting_source,'shipped');
            t.verifyTrue(Q.sampler_matches_shipped,strjoin(Q.sampler_mismatches,', '));
            t.verifyTrue(Q.label_preconditions_met,strjoin(Q.label_precluded_by,', '));
            t.verifyEqual(out.rel.out.conv.gamma_difftrt_refit.explicit_rule, ...
                'equal_to_psyrat_defaults');
        end

        function testExplicitCountsAreHonoredAndRecordedAsNotShipped(t)
            %iter_explicit true (psyrat_run's record): 5,000 + 5,000 and
            %800 + 1,600 are fitted as requested and are not the shipped
            %setting; iter_explicit false with untouched counts is replaced.
            counts = {[5000 5000], true, false; [800 1600], true, false; ...
                [5000 5000], false, true};
            for k = 1:size(counts,1)
                [c,flag,shipped] = counts{k,:};
                out = localScripted(t,15,{'passed'},true,'Prefs', ...
                    @(p) localSetCounts(p,c,flag));
                ctx = sprintf('%d + %d, iter_explicit %d',c(1),c(2),flag);
                if shipped
                    want = [1000 2000];
                else
                    want = c;
                end
                t.verifyEqual(PsyRATGammaRefitHarness.argList(out,'warmup'),want(1),ctx);
                t.verifyEqual(PsyRATGammaRefitHarness.argList(out,'sampling'),want(2),ctx);
                Q = out.rel.out.conv.gamma_difftrt_qualification;
                t.verifyEqual(Q.sampler_matches_shipped,shipped,ctx);
                t.verifyEqual(ismember('sampler_setting_not_shipped',Q.label_precluded_by), ...
                    ~shipped,ctx);
                t.verifyEqual(Q.setting_source,localChoose(shipped,'shipped','user'),ctx);
                t.verifyEqual(contains(out.console,'using the shipped sampler setting'),shipped,ctx);
                PsyRATGammaRefitHarness.clearOutputs(t.Save);
            end
        end

        function testRefitLineStatesTheCountsTheNextFitUses(t)
            %The refit console line must name the counts the wrapper's
            %doubling block then gives the engine.
            %SECOND REVIEWER, FINDING u06-3. A Gamma 15/16 refit doubles both
            %counts and does nothing else (policy refit.iteration_factor;
            %specification 3.3). The wrapper's generic floor (a doubled
            %total below 1,000 becomes 500 + 500) is for other designs and
            %must not touch a 15/16 refit: 50 + 50 refits at 100 + 100 and
            %then 200 + 200, and 100 + 200 keeps its ratio (200 + 400, then
            %400 + 800). Before the fix the first case ran 50, 500, 1,000.
            %THIS TEST NEEDS THE ONE-CONDITION CHANGE IN
            %psyrat_computevarcompwarp.m (the floor skipped when the run has
            %a Gamma 15/16 record); until it is applied the first two cases
            %fail. That other designs keep the floor is pinned by
            %testFailingOneFacetRunKeepsTheGenericFiveCallTrace.
            %Both the wrapper and the expected values below double. The
            %policy must say the same, or one of the three is wrong.
            t.assertEqual(psyrat_gamma_difftrt_policy().refit.iteration_factor,2, ...
                ['The wrapper''s doubling block multiplies by a literal 2; the policy''s ' ...
                'refit.iteration_factor must be 2 as well.']);
            pattern = 'with ([\d,]+) warmup and ([\d,]+) sampling iterations';
            cases = {[50 50], {'failed_allowed','failed_allowed','passed'}, [50 100 200], [50 100 200]; ...
                [100 200], {'failed_allowed','failed_allowed','passed'}, [100 200 400], [200 400 800]; ...
                [], {'failed_allowed','passed'}, [1000 2000], [2000 4000]};
            for c = 1:size(cases,1)
                [counts,cats,wantw,wants] = cases{c,:};
                if isempty(counts)
                    out = localScripted(t,15,cats,true);
                else
                    out = localScripted(t,15,cats,true,'Prefs',@(p) localSetCounts(p,counts,true));
                end
                w = PsyRATGammaRefitHarness.argList(out,'warmup');
                s = PsyRATGammaRefitHarness.argList(out,'sampling');
                tok = regexp(out.console,pattern,'tokens');
                t.assertNumElements(tok,numel(w) - 1,'one refit line per refit');
                for k = 1:numel(tok)
                    t.verifyEqual(str2double(strrep(tok{k}{1},',','')),w(k + 1), ...
                        sprintf('case %d, refit %d: warmup stated equals warmup used',c,k));
                    t.verifyEqual(str2double(strrep(tok{k}{2},',','')),s(k + 1), ...
                        sprintf('case %d, refit %d: sampling stated equals sampling used',c,k));
                end
                t.verifyEqual(w,wantw,sprintf('case %d: warmup doubles and nothing else',c));
                t.verifyEqual(s,wants,sprintf('case %d: sampling doubles and nothing else',c));
                t.verifyFalse(contains(out.console,'500 + 500'), ...
                    sprintf('case %d: the generic floor must not be applied or announced',c));
                PsyRATGammaRefitHarness.clearOutputs(t.Save);
            end
        end

        function testSeedIsJudgedFromTheCapturedArguments(t)
            %"The same seed is used for every fit of a run" (3.3) is judged
            %from the seed the capture recorded for each fit and stratum, not
            %only from the stamped request; a missing captured seed is a
            %mismatch.
            R = PsyRATGammaRefitHarness.rel(15);
            R.out.conv.converged = 1;
            G = PsyRATGammaRefitHarness.scriptedGate('passed',15);
            %{captured seed of fit 2, expected mismatch ('' = none)}
            variants = {12345, ''; 999, 'seed_changed_between_fits:captured'; ...
                [], 'seed_unavailable:fit2:stratum1'};
            for v = 1:size(variants,1)
                atts = [localAttempt(1,[1000 2000],12345,12345,G), ...
                    localAttempt(2,[2000 4000],12345,variants{v,1},G)];
                g = struct('schema',1,'analysis',15,'analysis_name','ic_diff_dynrel_trt', ...
                    'final_gate',G,'attempts',atts,'gate_calls',2);
                R2 = psyrat_gamma_difftrt_finalize(R,g);
                Q = R2.out.conv.gamma_difftrt_qualification;
                want = variants{v,2};
                if isempty(want)
                    t.verifyTrue(Q.sampler_matches_shipped,strjoin(Q.sampler_mismatches,', '));
                else
                    t.verifyTrue(ismember(want,Q.sampler_mismatches), ...
                        sprintf('%s expected; got: %s',want,strjoin(Q.sampler_mismatches,', ')));
                    t.verifyFalse(ismember('seed_changed_between_fits:requested',Q.sampler_mismatches), ...
                        'the stamped requests agree; only the evidence differs');
                end
            end
        end

        function testStratumMissingFromTheCaptureIsAMismatch(t)
            %Every fitted stratum must have captured sampler arguments. A
            %two-stratum fit whose capture holds only the first stratum is
            %not the shipped setting (nothing unavailable counts as shipped);
            %the gate verdict is untouched.
            full = PsyRATGammaRefitHarness.rel(15,'Strata',2);
            out = localScripted(t,15,{'passed'},true,'Rels',{full});
            Q = out.rel.out.conv.gamma_difftrt_qualification;
            t.verifyTrue(Q.sampler_matches_shipped, ...
                ['control, both strata captured: ' strjoin(Q.sampler_mismatches,', ')]);
            t.verifyEqual(out.rel.out.conv.gamma_difftrt_refit.attempts(1).nstrata,2);
            PsyRATGammaRefitHarness.clearOutputs(t.Save);
            part = full;
            part.out.sampler_diag = part.out.sampler_diag(1);
            out = localScripted(t,15,{'passed'},true,'Rels',{part});
            Q = out.rel.out.conv.gamma_difftrt_qualification;
            t.verifyFalse(Q.sampler_matches_shipped);
            t.verifyTrue(ismember('sampler_args_unavailable:fit1:stratum2',Q.sampler_mismatches), ...
                strjoin(Q.sampler_mismatches,', '));
            t.verifyTrue(ismember('sampler_setting_not_shipped',Q.label_precluded_by));
            t.verifyTrue(Q.qualified,'a label preclusion, not a numerical one');
        end

        function testArgumentEchoMustBeCheckedToBeClean(t)
            %Only an echo checked for every chain with no disagreement is
            %clean. {label, change to args_echo of stratum 1, expected code}
            cases = { ...
                'checked for every chain, no mismatch', @(e) e, ''; ...
                'checked false for every chain', @(e) setfield(e,'checked',false(1,4)), ...
                    'sampler_args_echo_unchecked:stratum1'; ...
                'one chain unchecked', @(e) setfield(e,'checked',[true true false true]), ...
                    'sampler_args_echo_unchecked:stratum1'; ...
                'checked field absent', @(e) rmfield(e,'checked'), ...
                    'sampler_args_echo_unchecked:stratum1'; ...
                'checked, one mismatch', @(e) setfield(e,'mismatches',{'seed:chain2'}), ...
                    'sampler_args_echo_mismatch:stratum1'}; %#ok<SFLD>
            for c = 1:size(cases,1)
                [label,change,code] = cases{c,:};
                R = PsyRATGammaRefitHarness.rel(15);
                R.out.sampler_diag{1}.args_echo = change(R.out.sampler_diag{1}.args_echo);
                out = localScripted(t,15,{'passed'},true,'Rels',{R});
                Q = out.rel.out.conv.gamma_difftrt_qualification;
                if isempty(code)
                    t.verifyTrue(Q.sampler_matches_shipped,[label ': ' strjoin(Q.sampler_mismatches,', ')]);
                    t.verifyTrue(Q.label_preconditions_met,label);
                else
                    t.verifyTrue(ismember(code,Q.sampler_mismatches), ...
                        [label ': ' strjoin(Q.sampler_mismatches,', ')]);
                    t.verifyFalse(Q.sampler_matches_shipped,label);
                    t.verifyFalse(Q.label_preconditions_met,label);
                end
                PsyRATGammaRefitHarness.clearOutputs(t.Save);
            end
        end

        function testQualifiedRequiresThePassedCategoryOfTheFinalFit(t)
            %finalize marks the driving analysis qualified only when postfit
            %categorized the final fit as 'passed'. On the decision table's
            %paths this changes nothing (testEveryHeadlessCellOfTheTable keeps
            %its qualified column); a record in which the two disagree, such
            %as a postfit error after a passing gate, is unqualified; and the
            %non-driving analysis 15 of a 16 run is not affected.
            G = PsyRATGammaRefitHarness.scriptedGate('passed',15);
            R = PsyRATGammaRefitHarness.rel(15);
            R.out.conv.converged = 1;
            ok = localAttempt(1,[1000 2000],12345,12345,G);
            Q = localFinalizeOne(R,15,G,ok);
            t.verifyTrue(Q.qualified,'control: the category is passed');
            bad = ok;
            bad.gate_category = 'unevaluable';
            bad.decision = 'stop';
            bad.decision_reason = 'postfit_error:test';
            Q = localFinalizeOne(R,15,G,bad);
            t.verifyFalse(Q.qualified);
            t.verifyTrue(ismember('final_fit_category_not_passed',Q.analysis15.codes));
            t.verifyTrue(ismember('final_fit_category_not_passed:unevaluable',Q.analysis15.reasons));
            %An analysis-16 run whose driving gate failed while its 15 gate
            %passed: 16 unqualified by its gate, 15 still qualified.
            G16 = PsyRATGammaRefitHarness.scriptedGate('failed_allowed',16);
            passed15 = PsyRATGammaRefitHarness.scriptedGate('passed',15);
            G16.analysis15 = passed15.analysis15;
            R16 = PsyRATGammaRefitHarness.rel(16);
            R16.out.conv.converged = 1;
            a16 = localAttempt(1,[1000 2000],12345,12345,G16);
            a16.gate_category = 'failed_allowed';
            Q = localFinalizeOne(R16,16,G16,a16);
            t.verifyFalse(Q.qualified);
            t.verifyFalse(Q.analysis16.qualified);
            t.verifyTrue(Q.analysis15.qualified, ...
                'the hardening must not mark the non-driving analysis unqualified');
            t.verifyFalse(any(contains(Q.analysis15.reasons,'final_fit_category')));
        end

        function testGuiPreferencesFollowTheComparisonRule(t)
            %No iter_explicit field: counts equal to psyrat_defaults are not
            %chosen (replaced); any other counts are chosen (honored).
            out = localScripted(t,15,{'passed'},true,'Prefs',@(p) localSetCounts(p,[3000 3000],[]));
            t.verifyEqual(PsyRATGammaRefitHarness.argList(out,'warmup'),3000);
            t.verifyEqual(out.rel.out.conv.gamma_difftrt_qualification.setting_source,'user');
        end

        function testUserChainsAndSamplerOverridesAreHonoredAndNotShipped(t)
            mods = {@(p) setfield(p,'proc',setfield(p.proc,'nchains',3)), 'nchains:fit1:stratum1'; ...
                @(p) setfield(p,'proc',setfield(p.proc,'adapt_delta',0.9)), 'adapt_delta:fit1:stratum1'; ...
                @(p) setfield(p,'proc',setfield(p.proc,'max_treedepth',10)), 'max_treedepth:fit1:stratum1'}; %#ok<SFLD>
            for k = 1:size(mods,1)
                out = localScripted(t,15,{'passed'},true,'Prefs',mods{k,1});
                Q = out.rel.out.conv.gamma_difftrt_qualification;
                t.verifyFalse(Q.sampler_matches_shipped,mods{k,2});
                t.verifyTrue(ismember(mods{k,2},Q.sampler_mismatches),strjoin(Q.sampler_mismatches,', '));
                t.verifyTrue(Q.qualified,'the setting does not change the gate verdict');
                PsyRATGammaRefitHarness.clearOutputs(t.Save);
            end
        end

        function testPsyratRunRecordsWhoChoseTheCounts(t)
            PsyRATGammaRefitHarness.installStubs(t,{'engine','gate'});
            PsyRATGammaRefitHarness.reset({PsyRATGammaRefitHarness.rel(15)}, ...
                {PsyRATGammaRefitHarness.scriptedGate('passed',15)});
            a = localPsyratRun(t,{'savename','a.psyrat'});
            t.verifyEmpty(a.err,localErr(a));
            t.verifyEqual(PsyRATGammaRefitHarness.argList(a,'warmup'),1000);
            H = a.rel.out.conv.gamma_difftrt_refit;
            t.verifyEqual(H.explicit_rule,'iter_explicit');
            t.verifyEqual(H.setting_source,'shipped');
            PsyRATGammaRefitHarness.reset({PsyRATGammaRefitHarness.rel(15)}, ...
                {PsyRATGammaRefitHarness.scriptedGate('passed',15)});
            b = localPsyratRun(t,{'savename','b.psyrat','warmup',5000,'sampling',5000});
            t.verifyEmpty(b.err,localErr(b));
            t.verifyEqual(PsyRATGammaRefitHarness.argList(b,'warmup'),5000);
            t.verifyEqual(b.rel.out.conv.gamma_difftrt_refit.setting_source,'user');
            t.verifyFalse(b.rel.out.conv.gamma_difftrt_qualification.sampler_matches_shipped);
        end

        function testReplayOfAShippedRunHasTheShippedSetting(t)
            %The sidecar of a run that was not refitted records 1,000 +
            %2,000; its replay passes them explicitly (psyrat_run's
            %cfgfilled), so the source is 'user', and the VALUE comparison
            %still finds the shipped setting.
            PsyRATGammaRefitHarness.installStubs(t,{'engine','gate'});
            PsyRATGammaRefitHarness.reset({PsyRATGammaRefitHarness.rel(15)}, ...
                {PsyRATGammaRefitHarness.scriptedGate('passed',15)});
            a = localPsyratRun(t,{'savename','orig.psyrat'});
            t.assertTrue(a.has_sidecar,localErr(a));
            PsyRATGammaRefitHarness.reset({PsyRATGammaRefitHarness.rel(15)}, ...
                {PsyRATGammaRefitHarness.scriptedGate('passed',15)});
            b = localPsyratRun(t,{'config',a.sidecar,'savename','replay.psyrat'},true);
            t.verifyEmpty(b.err,localErr(b));
            t.verifyEqual(PsyRATGammaRefitHarness.argList(b,'warmup'),1000);
            t.verifyEqual(PsyRATGammaRefitHarness.argList(b,'sampling'),2000);
            t.verifyEqual(b.args{1}.seed,a.args{1}.seed);
            Q = b.rel.out.conv.gamma_difftrt_qualification;
            t.verifyEqual(Q.setting_source,'user');
            t.verifyTrue(Q.sampler_matches_shipped,strjoin(Q.sampler_mismatches,', '));
            t.verifyTrue(Q.label_preconditions_met,strjoin(Q.label_precluded_by,', '));
        end

        function testReplayOfARunThatDoubledOnceRepeatsTheWholeRunFromTheShippedStart(t)
            %The wrapper writes the counts the run STARTED from into the
            %sidecar of a 15/16 run (1,000 + 2,000), while the saved result's
            %history holds the counts of every fit (1,000 + 2,000, then
            %2,000 + 4,000). A replay therefore repeats the first fit and the
            %one doubling with the same seed, and its setting is the shipped
            %ladder. The scripted gate gives the replay the outcomes the
            %original had, which is what the same draws give the real gate.
            %Fails if the sidecar records the last fit's counts (the
            %wrapper's behavior before diff C), if the history loses a fit's
            %counts, or if the replay does not start at row 1 of the ladder.
            PsyRATGammaRefitHarness.installStubs(t,{'engine','gate'});
            gates = {PsyRATGammaRefitHarness.scriptedGate('failed_allowed',15), ...
                PsyRATGammaRefitHarness.scriptedGate('passed',15)};
            PsyRATGammaRefitHarness.reset({PsyRATGammaRefitHarness.rel(15)},gates);
            a = localPsyratRun(t,{'savename','orig.psyrat'});
            t.assertEqual(a.calls,2,localErr(a));
            t.assertTrue(a.has_sidecar);
            %The sidecar: the starting counts.
            cfg = jsondecode(fileread(a.sidecar));
            t.verifyEqual([cfg.estimation.nwarmup cfg.estimation.nsampling cfg.estimation.niter], ...
                [1000 2000 3000],'the sidecar of a 15/16 run records the starting counts');
            %The saved result: the counts of every fit.
            H = a.rel.out.conv.gamma_difftrt_refit;
            t.verifyEqual([H.attempts.num_warmup],[1000 2000]);
            t.verifyEqual([H.attempts.num_samples],[2000 4000]);
            %The replay repeats the whole run.
            PsyRATGammaRefitHarness.reset({PsyRATGammaRefitHarness.rel(15)},gates);
            b = localPsyratRun(t,{'config',a.sidecar,'savename','replay.psyrat'},true);
            t.verifyEmpty(b.err,localErr(b));
            t.verifyEqual(b.calls,2,'first fit plus one doubling');
            for k = 1:2
                for f = {'warmup','sampling','seed','chains'}
                    t.verifyEqual(b.args{k}.(f{1}),a.args{k}.(f{1}), ...
                        sprintf('fit %d of the replay equals fit %d of the run: %s',k,k,f{1}));
                end
            end
            Q = b.rel.out.conv.gamma_difftrt_qualification;
            t.verifyTrue(Q.sampler_matches_shipped,strjoin(Q.sampler_mismatches,', '));
            t.verifyTrue(Q.label_preconditions_met,strjoin(Q.label_precluded_by,', '));
            t.verifyEqual(Q.n_refits,1);
            t.verifyEqual(Q.setting_source,'user','a replay passes its counts explicitly');
        end

        function testRecordedStopEndsAHeadlessRunWhereTheUserStopped(t)
            %SECOND REVIEWER, FINDING u06-1, the decision itself (prefit and
            %postfit; psyrat_run is not involved). proc.gamma_stop_after_fit
            %is what a replay hands the wrapper: the fit after which the
            %recorded run's user declined a refit. A headless run that would
            %otherwise refit stops there, with its own reason, and without a
            %dialog. Before the fix the first case made two fits.
            stopAt = @(n) @(p) setfield(p,'proc',setfield(p.proc,'gamma_stop_after_fit',n)); %#ok<SFLD>
            %(a) stopped after fit 1: one fit, although a refit would cure it
            out = localScripted(t,15,{'failed_allowed','passed'},true,'Prefs',stopAt(1));
            t.verifyEqual(out.calls,1,'the replay must stop where the recorded run was stopped');
            t.assertTrue(out.saved,localErr(out));
            H = out.rel.out.conv.gamma_difftrt_refit;
            Q = out.rel.out.conv.gamma_difftrt_qualification;
            t.verifyEqual(H.attempts(1).decision,'stop');
            t.verifyEqual(H.attempts(1).decision_reason,'stopped_as_recorded');
            t.verifyFalse(H.attempts(1).asked);
            t.verifyEqual(Q.final_decision_reason,'stopped_as_recorded');
            t.verifyFalse(Q.qualified);
            t.verifyTrue(contains(out.console,'replays a recorded run whose user stopped it after fit 1'));
            PsyRATGammaRefitHarness.clearOutputs(t.Save);
            %(b) stopped after fit 2: the first refit is made, the second is not
            out = localScripted(t,15,{'failed_allowed','failed_allowed','passed'},true, ...
                'Prefs',stopAt(2));
            t.verifyEqual(out.calls,2);
            H = out.rel.out.conv.gamma_difftrt_refit;
            t.verifyEqual({H.attempts.decision_reason},{'refit_allowed_reasons','stopped_as_recorded'});
            PsyRATGammaRefitHarness.clearOutputs(t.Save);
            %(c) a passed gate with a failed early check is refit-eligible too
            out = localScripted(t,15,{'passed'},false,'Prefs',stopAt(1),'Batch',false);
            t.verifyEqual(out.calls,1);
            H = out.rel.out.conv.gamma_difftrt_refit;
            t.verifyEqual(H.attempts(1).decision_reason,'stopped_as_recorded');
            PsyRATGammaRefitHarness.clearOutputs(t.Save);
            %(d) EVERY RULE THAT STOPS OR ACCEPTS A RUN EARLIER APPLIES FIRST
            %and keeps its own reason: the recorded stop is looked at only
            %for a fit that would otherwise be refitted.
            first = {{'passed'},         true,          1, 'gate_passed'; ...
                     {'failed_never'},   true,          1, 'never_retried'; ...
                     {'failed_frozen'},  true,          1, 'frozen_chain'; ...
                     {'unevaluable'},    true,          1, 'never_retried'; ...
                     {'failed_allowed'}, {'unavailable'}, 1, 'early_check_unavailable'};
            for k = 1:size(first,1)
                out = localScripted(t,15,first{k,1},first{k,2},'Prefs',stopAt(1),'Batch',false);
                ctx = first{k,1}{1};
                t.verifyEqual(out.calls,first{k,3},ctx);
                H = out.rel.out.conv.gamma_difftrt_refit;
                t.verifyEqual(H.attempts(end).decision_reason,first{k,4},ctx);
                PsyRATGammaRefitHarness.clearOutputs(t.Save);
            end
            %AN INTERACTIVE REPLAY IS NOT ASKED: the question was answered in
            %the recorded run, so the dialog is not shown and the answer the
            %stub would give ("Rerun") is never read.
            out = localScripted(t,15,{'failed_allowed','passed'},true,'Prefs',stopAt(1), ...
                'Interactive',true,'Batch',false,'Answers',{1});
            t.verifyEqual(out.calls,1);
            t.verifyEqual(out.asks,0,'a recorded stop is applied without a dialog');
            H = out.rel.out.conv.gamma_difftrt_refit;
            t.verifyEqual(H.attempts(1).decision_reason,'stopped_as_recorded');
            t.verifyFalse(H.attempts(1).asked);
            PsyRATGammaRefitHarness.clearOutputs(t.Save);
            %(e) the two-doubling limit comes first as well: a stop recorded
            %after fit 3 is never reached, because fit 3 ends the run anyway
            out = localScripted(t,15,{'failed_allowed'},true,'Prefs',stopAt(3));
            t.verifyEqual(out.calls,3);
            Q = out.rel.out.conv.gamma_difftrt_qualification;
            t.verifyEqual(Q.final_decision_reason,'refit_limit_reached');
            PsyRATGammaRefitHarness.clearOutputs(t.Save);
            %(f) anything that is not a positive whole number is no recorded stop
            for bad = {0, -1, 1.5, NaN, 'one', [1 2], []}
                out = localScripted(t,15,{'failed_allowed','passed'},true,'Prefs',stopAt(bad{1}));
                t.verifyEqual(out.calls,2,'an unusable stop point must be ignored');
                PsyRATGammaRefitHarness.clearOutputs(t.Save);
            end
        end

        function testHeadlessReplayOfARecordedStopAfterAFailedEarlyCheckIsSaved(t)
            %SECOND REVIEW OF 999267d, FINDING 1. An interactive run whose
            %user declined a refit after a fit whose early convergence check
            %failed was saved at that fit (the wrapper saves a non-converged
            %result when batchmode is off). Its replay through psyrat_run
            %runs headless with batchmode on by default, stops at the same
            %fit ('stopped_as_recorded'), and must be saved too, unqualified,
            %or the replay discards the very fit it was meant to reproduce.
            %Here 'Batch' keeps its default (true), which is what a default
            %psyrat_run replay hands the wrapper. WITHOUT THE FIX (the
            %post-loop check in psyrat_computevarcompwarp) both cases raise
            %psyrat:modelDidNotConverge, nothing is saved, and no sidecar is
            %written.
            stopAt = @(n) @(p) setfield(p,'proc',setfield(p.proc,'gamma_stop_after_fit',n)); %#ok<SFLD>
            %(a) a passed gate with a failed early check, and (b) a gate that
            %failed only through allowed criteria with a failed early check.
            %Both are refit-eligible, so the recorded stop is what ends them.
            cases = {{'passed'}, {'failed_allowed','passed'}};
            for k = 1:numel(cases)
                ctx = sprintf('case %d (%s)',k,strjoin(cases{k},', '));
                out = localScripted(t,15,cases{k},false,'Prefs',stopAt(1));
                t.verifyEmpty(out.err,[ctx ': ' localErr(out)]);
                t.verifyEqual(out.calls,1,[ctx ': the replay must stop where the recorded run stopped']);
                t.assertTrue(out.saved,[ctx ': a headless replay of a recorded stop must be saved']);
                t.verifyEqual(out.rel.out.conv.converged,0, ...
                    [ctx ': the early check failed, and the saved result says so']);
                H = out.rel.out.conv.gamma_difftrt_refit;
                Q = out.rel.out.conv.gamma_difftrt_qualification;
                t.verifyEqual(H.attempts(1).decision,'stop',ctx);
                t.verifyEqual(H.attempts(1).decision_reason,'stopped_as_recorded',ctx);
                t.verifyFalse(H.attempts(1).asked,ctx);
                t.verifyEqual(Q.final_decision_reason,'stopped_as_recorded',ctx);
                t.verifyFalse(Q.qualified,[ctx ': a fit whose early check failed is unqualified']);
                t.verifyFalse(Q.early_check_passed,ctx);
                %The sidecar records the same stop, so a replay of this
                %replay stops at the same fit again.
                t.assertTrue(out.has_sidecar,[ctx ': the saved replay must write its sidecar']);
                cfg = jsondecode(fileread(out.sidecar));
                t.assertTrue(isfield(cfg.estimation,'gamma_difftrt_stop_after_fit'),ctx);
                t.verifyEqual(cfg.estimation.gamma_difftrt_stop_after_fit,1,ctx);
                PsyRATGammaRefitHarness.clearOutputs(t.Save);
            end
            %CONTROL 1: the same headless run WITHOUT a recorded stop is not a
            %replay of a saved run. It refits within the two-doubling budget
            %and, with the early check still failing, raises as before and
            %saves nothing. This shows the exception is the recorded stop
            %and nothing broader.
            out = localScripted(t,15,{'passed'},false);
            t.verifyEqual(out.calls,3,'Control: the policy refits twice without a recorded stop');
            t.assertNotEmpty(out.err,'Control: a headless batch run whose early check failed must raise');
            t.verifyEqual(out.err.identifier,'psyrat:modelDidNotConverge');
            t.verifyFalse(out.saved);
            t.verifyFalse(out.has_sidecar);
            PsyRATGammaRefitHarness.clearOutputs(t.Save);
            %CONTROL 2: a recorded stop is present, but the fit ends for a
            %never-retried reason, which comes first (the recorded stop is
            %looked at only for a fit that would otherwise be refitted). The
            %reason is 'never_retried', not 'stopped_as_recorded', so the
            %batch-mode exit still raises and saves nothing.
            out = localScripted(t,15,{'failed_never'},false,'Prefs',stopAt(1));
            t.verifyEqual(out.calls,1,'Control: a never-retried failure is not refitted');
            t.assertNotEmpty(out.err,'Control: only a recorded stop is saved in batch mode');
            t.verifyEqual(out.err.identifier,'psyrat:modelDidNotConverge');
            t.verifyFalse(out.saved);
            t.verifyFalse(out.has_sidecar);
        end

        function testPostfitItselfIgnoresAnUnusableRecordedStop(t)
            %psyrat_gamma_difftrt_prefit filters the stop value before
            %postfit sees it, so a run through the wrapper never shows what
            %postfit does with a value that is not a positive whole number.
            %Here postfit is called directly with a run record that holds
            %one: it must take the policy's decision (refit), and stop only
            %for a usable value that the fit has reached.
            PsyRATGammaRefitHarness.installStubs(t,{'gate'});
            R = psyrat_checkconv(PsyRATGammaRefitHarness.rel(15)); %#ok<NASGU> read inside evalc
            g0 = struct('analysis',15,'analysis_name','ic_diff_dynrel_trt', ...
                'gate_calls',0);
            g0.attempts = [];
            values = {0, -1, 1.5, NaN, Inf, 'one', [1 2], true, 1 + 2i, {1}, [], 2, 1};
            expect = [1 1 1 1 1 1 1 1 1 1 1 1 0];   %gamma_rerun: 1 refit, 0 stop
            for k = 1:numel(values)
                PsyRATGammaRefitHarness.reset({}, ...
                    {PsyRATGammaRefitHarness.scriptedGate('failed_allowed',15)});
                g = g0;
                g.stop_after_fit = values{k}; %#ok<STRNU> read inside evalc
                g2 = [];
                rerun = [];
                evalc('[~,g2,rerun] = psyrat_gamma_difftrt_postfit(R,g,false);');
                ctx = sprintf('value %d of the list',k);
                t.verifyEqual(rerun,expect(k),ctx);
                if expect(k) == 1
                    t.verifyEqual(g2.attempts(1).decision,'refit',ctx);
                else
                    t.verifyEqual(g2.attempts(1).decision_reason,'stopped_as_recorded',ctx);
                end
            end
        end

        function testSidecarRecordsTheFitAfterWhichTheUserStopped(t)
            %u06-1, the sidecar. An interactive run whose user declines the
            %refit offered after fit 1 (or whose dialog is gone) writes
            %estimation.gamma_difftrt_stop_after_fit = 1 into its sidecar.
            %Before the fix the sidecar recorded nothing of the stop.
            for answer = {0,'gone'}
                out = localScripted(t,15,{'failed_allowed','passed'},true, ...
                    'Interactive',true,'Batch',false,'Answers',answer);
                t.assertEqual(out.calls,1,'Fixture control: the user stopped after fit 1.');
                t.assertTrue(out.has_sidecar,localErr(out));
                cfg = jsondecode(fileread(out.sidecar));
                t.assertTrue(isfield(cfg.estimation,'gamma_difftrt_stop_after_fit'), ...
                    'the sidecar of a run its user stopped must record where');
                t.verifyEqual(cfg.estimation.gamma_difftrt_stop_after_fit,1);
                PsyRATGammaRefitHarness.clearOutputs(t.Save);
            end
            %Declined after the first refit: fit 2.
            out = localScripted(t,15,{'failed_allowed'},true, ...
                'Interactive',true,'Batch',false,'Answers',{1,0});
            t.assertEqual(out.calls,2,'Fixture control: one refit, then declined.');
            cfg = jsondecode(fileread(out.sidecar));
            t.verifyEqual(cfg.estimation.gamma_difftrt_stop_after_fit,2);
            PsyRATGammaRefitHarness.clearOutputs(t.Save);
            %A run the POLICY ended, and a run that passed, record no stop:
            %the field is absent, and the rest of the sidecar is as before.
            ended = {{'failed_allowed'}, {'failed_never'}, {'passed'}, {'failed_allowed','passed'}};
            for k = 1:numel(ended)
                out = localScripted(t,15,ended{k},true);
                t.assertTrue(out.has_sidecar,localErr(out));
                cfg = jsondecode(fileread(out.sidecar));
                t.verifyFalse(isfield(cfg.estimation,'gamma_difftrt_stop_after_fit'), ...
                    sprintf('case %d: only a stop by the user is recorded',k));
                PsyRATGammaRefitHarness.clearOutputs(t.Save);
            end
            %A run that stopped as recorded records the same fit, so a
            %replay of a replay stops there too.
            out = localScripted(t,15,{'failed_allowed','passed'},true,'Prefs', ...
                @(p) setfield(p,'proc',setfield(p.proc,'gamma_stop_after_fit',1))); %#ok<SFLD>
            cfg = jsondecode(fileread(out.sidecar));
            t.verifyEqual(cfg.estimation.gamma_difftrt_stop_after_fit,1);
        end

        function testReplayThroughPsyratRunStopsWhereTheRecordedRunWasStopped(t)
            %u06-1, end to end through psyrat_run('config',...). THIS TEST
            %NEEDS THE CHANGE IN psyrat_run.m (the sidecar's
            %estimation.gamma_difftrt_stop_after_fit handed on as
            %proc.gamma_stop_after_fit, and only for a run that IS the
            %recorded run: local_recorded_stop). Without any hand-over the
            %true replay makes two fits; with the first version of the
            %hand-over, which looked only at warmup, sampling and seed, the
            %redirected-data and changed-option cases below stop after one
            %fit although nobody stopped those runs (statistical review of
            %2026-11-20, follow-up, finding F1).
            %The recorded run: fit 1 fails only through an allowed criterion
            %and a refit would cure it. Its sidecar is written by a headless
            %psyrat_run (two fits) and is then given the one entry an
            %interactive run writes when its user declines after fit 1
            %(testSidecarRecordsTheFitAfterWhichTheUserStopped shows the
            %writer producing exactly this entry). The harness cannot script
            %a dialog answer through psyrat_run, which is why the entry is
            %added to the text and the original is not run interactively.
            PsyRATGammaRefitHarness.installStubs(t,{'engine','gate'});
            gates = {PsyRATGammaRefitHarness.scriptedGate('failed_allowed',15), ...
                PsyRATGammaRefitHarness.scriptedGate('passed',15)};
            PsyRATGammaRefitHarness.reset({PsyRATGammaRefitHarness.rel(15)},gates);
            a = localPsyratRun(t,{'savename','orig.psyrat'});
            t.assertEqual(a.calls,2,localErr(a));
            t.assertTrue(a.has_sidecar);
            txt = fileread(a.sidecar);
            t.assertFalse(contains(txt,'gamma_difftrt_stop_after_fit'), ...
                'Fixture control: a run the policy ended records no stop.');
            marker = '("estimation"\s*:\s*\{)';
            t.assertNumElements(regexp(txt,marker,'match'),1,'Fixture control: one estimation block.');
            stopped = fullfile(t.Save,'stopped_runconfig.json');
            fid = fopen(stopped,'w');
            fwrite(fid,regexprep(txt,marker,'$1"gamma_difftrt_stop_after_fit":1,','once'));
            fclose(fid);
            cfg = jsondecode(fileread(stopped));
            t.assertEqual(cfg.estimation.gamma_difftrt_stop_after_fit,1,'Fixture control.');
            t.assertEqual(cfg.estimation.nwarmup,1000,'Fixture control: the rest is untouched.');

            %The replay: headless, and it stops after fit 1.
            PsyRATGammaRefitHarness.reset({PsyRATGammaRefitHarness.rel(15)},gates);
            b = localPsyratRun(t,{'config',stopped,'savename','replay.psyrat'},true);
            t.verifyEmpty(b.err,localErr(b));
            t.verifyEqual(b.calls,1,'a replay must reproduce the user''s stop');
            t.assertTrue(b.saved,localErr(b));
            for f = {'warmup','sampling','seed','chains'}
                t.verifyEqual(b.args{1}.(f{1}),a.args{1}.(f{1}),f{1});
            end
            Q = b.rel.out.conv.gamma_difftrt_qualification;
            t.verifyEqual(Q.final_decision_reason,'stopped_as_recorded');
            t.verifyEqual(Q.n_refits,0);
            t.verifyFalse(Q.qualified);
            %The replay's own sidecar records the stop again.
            cfgb = jsondecode(fileread(b.sidecar));
            t.verifyEqual(cfgb.estimation.gamma_difftrt_stop_after_fit,1);

            t.verifyFalse(contains(b.console,'That stop is not applied to this run'), ...
                'the true replay must apply the stop without a notice');

            %SECOND REVIEW OF 999267d, FINDING 1, end to end. The same true
            %replay, but its fit 1 also fails the early convergence check
            %(a measured R-hat and effective sample size failure), as in an
            %interactive original whose user declined the refit after such a
            %fit and saved it. psyrat_run's default (interactive false) runs
            %the wrapper with batchmode on. The replay must still stop after
            %fit 1 and be saved, unqualified. Without the fix in
            %psyrat_computevarcompwarp it raises psyrat:modelDidNotConverge
            %and saves nothing.
            PsyRATGammaRefitHarness.reset({PsyRATGammaRefitHarness.rel(15,'Early',false)},gates);
            e = localPsyratRun(t,{'config',stopped,'savename','replay_early.psyrat'},true);
            t.verifyEmpty(e.err,localErr(e));
            t.verifyEqual(e.calls,1,'the replay must stop where the recorded run was stopped');
            t.assertTrue(e.saved,'a headless replay of a recorded stop must be saved');
            Qe = e.rel.out.conv.gamma_difftrt_qualification;
            t.verifyEqual(Qe.final_decision_reason,'stopped_as_recorded');
            t.verifyFalse(Qe.early_check_passed);
            t.verifyFalse(Qe.qualified);
            t.assertTrue(e.has_sidecar);
            cfge = jsondecode(fileread(e.sidecar));
            t.verifyEqual(cfge.estimation.gamma_difftrt_stop_after_fit,1);

            %NOT THE RECORDED RUN. The stop says that the user of the
            %recorded run declined a refit. A configuration redirected to
            %other data (a documented use of 'config'), or used with any
            %option changed that can change the fit, is another run: the
            %stop must not be applied, one console line must say why, and
            %the policy alone decides (here: one refit, which cures the
            %failure). Passing the recorded seed again counts as passing it:
            %the rule is read off the call, not off the values.
            other = PsyRATGammaRefitHarness.diffTrtTable('NSub',13);
            same = PsyRATGammaRefitHarness.diffTrtTable();
            cases = { ...
                'data redirected to another table', other, {}, 'are not the recorded data'; ...
                'a sampler option changed', same, {'adapt_delta',0.99}, 'this call passes adapt_delta'; ...
                'a design option passed', same, {'diffest',2}, 'this call passes diffest'; ...
                'the recorded seed passed again', same, {'seed',a.args{1}.seed}, 'this call passes seed'; ...
                'iteration counts passed', same, {'warmup',1000,'sampling',2000}, ...
                    'this call passes sampling, warmup'};
            for k = 1:size(cases,1)
                [label,T,extra,why] = cases{k,:};
                PsyRATGammaRefitHarness.reset({PsyRATGammaRefitHarness.rel(15)},gates);
                c = localPsyratRun(t,[{'config',stopped,'savename',sprintf('other%d.psyrat',k)}, ...
                    extra],true,T);
                t.verifyEmpty(c.err,[label ': ' localErr(c)]);
                t.verifyEqual(c.calls,2,[label ': a recorded stop was applied to a run that ' ...
                    'is not the recorded run']);
                t.verifyTrue(contains(c.console,'That stop is not applied to this run'), ...
                    [label ': the console must say that the stop was not applied']);
                t.verifyTrue(contains(c.console,why),[label ': and why']);
                if c.saved
                    Qc = c.rel.out.conv.gamma_difftrt_qualification;
                    t.verifyEqual(Qc.final_decision_reason,'gate_passed',label);
                    t.verifyEqual(Qc.n_refits,1,label);
                    cfgc = jsondecode(fileread(c.sidecar));
                    t.verifyFalse(isfield(cfgc.estimation,'gamma_difftrt_stop_after_fit'), ...
                        [label ': a run nobody stopped records no stop']);
                end
            end
        end

        function testRecordedStopNeedsTheExactTableHash(t)
            %SECOND REVIEW OF 999267d, FINDING 2, and the independent review of
            %the fix, m2. psyrat_run applies a recorded stop only when the
            %loaded table is the recorded table. Its first hash,
            %data.table_sha256 (psyrat_hash_struct), hashes the JSON text of
            %the table cast to uint8, which does not tell every pair of
            %different tables apart. Run-config schema 1.4.0 adds the exact
            %data.table_columns_digest (psyrat_write_runconfig): the variable
            %names and each column's value through psyrat_canonical_digest.
            %psyrat_run requires it present and equal (local_recorded_stop,
            %condition 2b). WITHOUT THE FIX the replay on the exchanged table
            %makes one fit (the stop is applied to other data), and the
            %sidecar has no exact hash. The computation is repeated here
            %(localColumnsDigest) and tied to the writer's below.
            PsyRATGammaRefitHarness.installStubs(t,{'engine','gate'});
            gates = {PsyRATGammaRefitHarness.scriptedGate('failed_allowed',15), ...
                PsyRATGammaRefitHarness.scriptedGate('passed',15)};

            %FIXTURE CONTROLS AT THE LEVEL OF THE TWO HASH FUNCTIONS. Each pair
            %is two different tables; the JSON hash cannot tell the pair apart
            %and the exact digest can. The harness table has no numeric column
            %that a 15/16 fit does not read, so the NaN and last-bit pairs are
            %shown on the hash functions only, not through a replay.
            base = PsyRATGammaRefitHarness.diffTrtTable();
            %(i) NaN against Inf in one cell of a numeric column: jsonencode
            %writes both as null, so psyrat_hash_struct gives one digest. This
            %proves that the JSON hash loses non-finite values and that the
            %exact digest keeps them (bit patterns).
            TN = base;
            TN.dim1(1) = NaN;
            TI = base;
            TI.dim1(1) = Inf;
            t.assertEqual(psyrat_hash_struct(TN),psyrat_hash_struct(TI), ...
                'Fixture control: the JSON hash writes NaN and Inf alike.');
            t.verifyNotEqual(localColumnsDigest(TN),localColumnsDigest(TI), ...
                'the exact digest must tell NaN from Inf');
            %(ii) a double changed in its last bit. The exact digest must tell
            %the two apart (it hashes bit patterns). Whether the JSON hash can
            %depends on how many digits jsonencode writes on this MATLAB
            %release, which is not documented; the outcome is logged, not
            %asserted, so this control proves only the exact digest's side.
            TB = base;
            TB.meas(1) = base.meas(1) + eps(base.meas(1));
            t.assertNotEqual(TB.meas(1),base.meas(1),'Fixture control: one bit changed.');
            t.verifyNotEqual(localColumnsDigest(TB),localColumnsDigest(base), ...
                'the exact digest must tell a last-bit change apart');
            t.log(1,sprintf('psyrat_hash_struct tells a last-bit change apart: %d', ...
                ~strcmp(psyrat_hash_struct(TB),psyrat_hash_struct(base))));

            %T1: participants s01 and s02 renamed to IDs that differ only in a
            %character above 255 (U+0100 and U+0101). T2: T1 with those two
            %IDs exchanged, so that each ID now labels the other
            %participant's scores and moderator value. (Whole participants
            %are exchanged, not single trials, because the moderator must
            %stay constant within a participant.)
            idA = [char(256) 'x'];
            idB = [char(257) 'x'];
            is1 = strcmp(base.id,'s01');
            is2 = strcmp(base.id,'s02');
            T1 = base;
            T1.id(is1) = {idA};
            T1.id(is2) = {idB};
            T2 = T1;
            T2.id(is1) = {idB};
            T2.id(is2) = {idA};
            %(iii) FIXTURE CONTROL, the premise of finding 2: the JSON hash
            %cannot tell the two tables apart (the uint8 cast maps both
            %characters to 255), although they are not equal; the exact digest
            %(UTF-16 code units) can. If jsonencode ever wrote these characters
            %as \u escapes, the JSON part fails and the premise is gone.
            t.assertFalse(isequal(T1,T2),'Fixture control: the two tables differ.');
            t.assertEqual(psyrat_hash_struct(T1),psyrat_hash_struct(T2), ...
                'Fixture control: psyrat_hash_struct collapses characters above 255.');
            t.assertNotEqual(localColumnsDigest(T1),localColumnsDigest(T2), ...
                'Fixture control: the exact digest tells the two tables apart.');

            %The recorded run on T1 (two fits under the policy), then the
            %entry an interactive run writes when its user declines after
            %fit 1, as in testReplayThroughPsyratRunStopsWhereTheRecordedRunWasStopped.
            PsyRATGammaRefitHarness.reset({PsyRATGammaRefitHarness.rel(15)},gates);
            a = localPsyratRun(t,{'savename','orig.psyrat'},false,T1);
            t.assertEmpty(a.err,localErr(a));
            t.assertEqual(a.calls,2,localErr(a));
            t.assertTrue(a.has_sidecar);
            txt = fileread(a.sidecar);
            cfga = jsondecode(txt);
            t.verifyEqual(cfga.schema,'psyrat_runconfig/1.4.0');
            t.assertTrue(isfield(cfga.data,'table_columns_digest'), ...
                'a Gamma 15/16 sidecar must record the exact table hash');
            t.verifyTrue(ischar(cfga.data.table_columns_digest) && ...
                ~isempty(regexp(cfga.data.table_columns_digest,'^[0-9a-f]{64}$','once')), ...
                'the exact hash is 64 lowercase hex characters');
            t.verifyEqual(cfga.data.table_columns_digest,localColumnsDigest(T1), ...
                'the writer must compute the hash as psyrat_run does (localColumnsDigest)');
            marker = '("estimation"\s*:\s*\{)';
            t.assertNumElements(regexp(txt,marker,'match'),1,'Fixture control: one estimation block.');
            stoptxt = regexprep(txt,marker,'$1"gamma_difftrt_stop_after_fit":1,','once');
            stopped = fullfile(t.Save,'stopped_runconfig.json');
            PsyRATGammaRefitHarness.writeText(stopped,stoptxt);

            %(a) THE EXCHANGED TABLE is not the recorded data: the stop is not
            %applied, the console says why (the exact hash, since the JSON
            %one matches), and the policy refits once.
            PsyRATGammaRefitHarness.reset({PsyRATGammaRefitHarness.rel(15)},gates);
            c = localPsyratRun(t,{'config',stopped,'savename','exchanged.psyrat'},true,T2);
            t.verifyEmpty(c.err,localErr(c));
            t.verifyEqual(c.calls,2,'a recorded stop was applied to a table with exchanged IDs');
            t.verifyTrue(contains(c.console,'That stop is not applied to this run'));
            t.verifyTrue(contains(c.console,['the exact content hash of the loaded table ' ...
                'differs from the recorded one, or the loaded table could not be hashed']), ...
                'the refusal must come from the exact hash');

            %(b) CONTROL: the same table as recorded applies the stop.
            PsyRATGammaRefitHarness.reset({PsyRATGammaRefitHarness.rel(15)},gates);
            b = localPsyratRun(t,{'config',stopped,'savename','same.psyrat'},true,T1);
            t.verifyEmpty(b.err,localErr(b));
            t.verifyEqual(b.calls,1,'the true replay must still stop where the user stopped');
            t.verifyFalse(contains(b.console,'That stop is not applied to this run'));

            %(c) A SIDECAR WITHOUT THE EXACT HASH (a 1.3.0 sidecar, made here
            %by renaming the key so that the JSON stays valid and the reader
            %skips the unknown field) applies no stop, even on the recorded
            %table: an unknown is not a match.
            t.assertNumElements(strfind(stoptxt,'"table_columns_digest"'),1, ...
                'Fixture control: one exact hash entry.');
            oldtxt = strrep(stoptxt,'"table_columns_digest"','"table_columns_digest_absent"');
            old = fullfile(t.Save,'old_runconfig.json');
            PsyRATGammaRefitHarness.writeText(old,oldtxt);
            cfgo = jsondecode(fileread(old));
            t.assertFalse(isfield(cfgo.data,'table_columns_digest'),'Fixture control.');
            t.assertEqual(cfgo.estimation.gamma_difftrt_stop_after_fit,1,'Fixture control.');
            PsyRATGammaRefitHarness.reset({PsyRATGammaRefitHarness.rel(15)},gates);
            d = localPsyratRun(t,{'config',old,'savename','old.psyrat'},true,T1);
            t.verifyEmpty(d.err,localErr(d));
            t.verifyEqual(d.calls,2,'a sidecar without the exact hash must apply no stop');
            t.verifyTrue(contains(d.console,['the run-config records no exact content hash ' ...
                'of its data (it was written before run-config schema 1.4.0, or its table ' ...
                'could not be hashed)']));
        end

        function testSidecarOfOtherDesignsStillRecordsTheLastFitsCounts(t)
            %Diff C applies to 15/16 only: for every other design the sidecar
            %records the counts of the last fit, as before, and agrees with
            %the wrapper in its pre-change form. A failing one-facet run
            %without batch mode makes five fits and is saved.
            cases = localOtherDesigns(t);
            [~,prefs,data,rel,~] = cases{1,:};
            data.proc.batchmode = false;
            ref = localReferenceRun(t,prefs,data,rel);
            cref = jsondecode(fileread(ref.sidecar));
            PsyRATGammaRefitHarness.clearOutputs(t.Save);
            PsyRATGammaRefitHarness.reset({rel});
            new = PsyRATGammaRefitHarness.runWarp(prefs,data);
            t.assertTrue(new.has_sidecar,localErr(new));
            cnew = jsondecode(fileread(new.sidecar));
            t.verifyEqual(new.calls,5);
            t.verifyEqual([cnew.estimation.nwarmup cnew.estimation.nsampling], ...
                [new.args{end}.warmup new.args{end}.sampling],'the last fit''s counts');
            t.verifyEqual([cnew.estimation.nwarmup cnew.estimation.nsampling cnew.estimation.niter], ...
                [cref.estimation.nwarmup cref.estimation.nsampling cref.estimation.niter], ...
                'unchanged from the pre-change wrapper');
        end
    end

    % =====================================================================
    % finalize
    % =====================================================================
    methods (Test)
        function testFinalizeNeverThrowsAndNeverDropsTheResult(t)
            R = PsyRATGammaRefitHarness.rel(15);
            R.out.conv.converged = 1;
            bad = {struct(), struct('final_gate','garbage','attempts',5), ...
                struct('analysis',15,'analysis_name','ic_diff_dynrel_trt','final_gate',struct('analysis15',7)), ...
                struct('dev_inputs','x','attempts',struct('decision_reason',{1,2}))};
            for k = 1:numel(bad)
                ctx = sprintf('damaged run record %d',k);
                R2 = [];
                try
                    R2 = psyrat_gamma_difftrt_finalize(R,bad{k});
                catch err
                    t.verifyFail([ctx ': finalize threw ' err.identifier]);
                end
                t.assertNotEmpty(R2,ctx);
                Q = R2.out.conv.gamma_difftrt_qualification;
                t.verifyFalse(Q.qualified,ctx);
                t.verifyFalse(Q.analysis15.qualified,ctx);
                t.verifyNotEmpty(Q.analysis15.reasons,ctx);
                %Nothing that was there is lost or changed.
                kept = rmfield(R2.out.conv,{'gamma_difftrt_gate','gamma_difftrt_refit', ...
                    'gamma_difftrt_qualification'});
                t.verifyEqual(kept,R.out.conv,ctx);
                t.verifyEqual(rmfield(R2,'out'),rmfield(R,'out'),ctx);
            end
            %Not a result: returned as received.
            t.verifyEqual(psyrat_gamma_difftrt_finalize(5,struct()),5);
            S = struct('analysis','x');
            t.verifyEqual(psyrat_gamma_difftrt_finalize(S,struct()),S);
        end

        function testFinalizeReusesTheGateRecordAndNeverCallsTheGate(t)
            PsyRATGammaRefitHarness.installStubs(t,{'gate'});
            PsyRATGammaRefitHarness.reset({}, {PsyRATGammaRefitHarness.scriptedGate('passed',15)});
            R = PsyRATGammaRefitHarness.rel(15);
            R.out.conv.converged = 1;
            G = PsyRATGammaRefitHarness.scriptedGate('passed',15);
            G.marker = 'from postfit';
            %A run record as postfit leaves it: the record in the history
            %and the same record as final_gate.
            att = struct('attempt',1,'gate',G,'gate_category','passed','decision','accept', ...
                'decision_reason','gate_passed','wall_cap_value','');
            g = struct('schema',1,'analysis',15,'analysis_name','ic_diff_dynrel_trt', ...
                'final_gate',G,'attempts',att,'gate_calls',1);
            R2 = psyrat_gamma_difftrt_finalize(R,g);
            S = PsyRATGammaRefitHarness.state();
            t.verifyEqual(S.gate_calls,0,'finalize must not evaluate the gate');
            t.verifyEqual(R2.out.conv.gamma_difftrt_refit.attempts(1).gate,G, ...
                'the history keeps the record postfit computed');
            Ref = R2.out.conv.gamma_difftrt_gate;
            t.verifyEqual(Ref.attempt,1);
            t.verifyTrue(Ref.found);
            t.verifyEmpty(Ref.record,'not stored a second time');
            t.verifyTrue(R2.out.conv.gamma_difftrt_qualification.qualified, ...
                'the qualification is built from the record postfit kept');
            %A damaged run record whose history lacks the final record: the
            %record postfit kept is stored in the reference, never lost.
            g.attempts = [];
            R3 = psyrat_gamma_difftrt_finalize(R,g);
            S = PsyRATGammaRefitHarness.state();
            t.verifyEqual(S.gate_calls,0);
            t.verifyFalse(R3.out.conv.gamma_difftrt_gate.found);
            t.verifyEqual(R3.out.conv.gamma_difftrt_gate.record,G);
        end
    end

    % =====================================================================
    % Development-only inputs
    % =====================================================================
    methods (Test)
        function testFixedCentersAreRefusedInAnInteractiveRun(t)
            out = localScripted(t,15,{'passed'},true,'Interactive',true,'Batch',false, ...
                'Prefs',@localWithFixedCenters);
            t.assertNotEmpty(out.err);
            t.verifyEqual(out.err.identifier,'psyrat:gammaDiffTrt:devInputInteractive');
            t.verifyEqual(out.calls,0,'refused before any fit');
            t.verifyFalse(out.saved);
            %The refusal comes before the wrapper creates its scratch folder
            %(diff A), so nothing at all is left in the save folder.
            t.verifyEmpty(localScratchFolders(t),'a refused run leaves no psyrat_stan_* folder');
            listing = dir(t.Save);
            t.verifyEmpty(setdiff({listing.name},{'.','..'}), ...
                'a refused run leaves nothing in the save folder');
            %Positive control: an error raised inside estimation, after the
            %scratch folder exists, does leave it (documented in the
            %wrapper's header), so the check above can see such a folder.
            PsyRATGammaRefitHarness.clearOutputs(t.Save);
            out = localScripted(t,15,{'passed'},true, ...
                'Rels',{'psyrat:gammaDiffTrt:chainFailed'});
            t.assertEqual(out.err.identifier,'psyrat:gammaDiffTrt:chainFailed');
            t.verifyNotEmpty(localScratchFolders(t), ...
                'control: an estimation error leaves the scratch folder');
        end

        function testFixedCentersAreHonoredHeadlessAndRecorded(t)
            out = localScripted(t,15,{'passed'},true,'Prefs',@localWithFixedCenters);
            t.verifyEmpty(out.err,localErr(out));
            %The wrapper forwards the priors because they differ from the
            %defaults; the engine receives the field.
            t.verifyEqual(out.args{1}.priors.gamma.dynamic_trt_fixed_centers,localFixedCenters());
            t.assertTrue(out.saved);
            Q = out.rel.out.conv.gamma_difftrt_qualification;
            t.verifyTrue(Q.dev_inputs.fixed_centers);
            t.verifyEqual(Q.dev_inputs.fixed_centers_value,localFixedCenters());
            %Qualification is numerical only: a fixed-center fit whose gate
            %and early check pass is qualified (every calibration fit uses
            %fixed centers and must be able to be gate-qualified). The input
            %precludes a validated label instead.
            t.verifyTrue(Q.qualified,'fixed centers do not change the numerical qualification');
            t.verifyFalse(any(contains(Q.analysis15.reasons,'fixed_centers')), ...
                'fixed centers are not a reason of the qualification');
            t.verifyTrue(ismember('development_only_input:fixed_centers',Q.label_precluded_by));
            t.verifyFalse(Q.label_preconditions_met);
            %No analysis of this release can carry a validated label, so the
            %console does not speak of one. The record keeps the reasons.
            t.verifyFalse(contains(out.console,'validated label'));
            t.verifyTrue(contains(out.console,': qualified at the default selection'));
            t.verifyFalse(ismember('user_supplied_priors',Q.label_precluded_by), ...
                'the development-only field is recorded once, not also as a custom prior');
            t.verifyTrue(contains(out.console,'development-only input in use'));
        end

        function testCentersFunctionHonorsTheFixedCenters(t)
            [meas,a,b] = localScores();
            gp = psyrat_default_priors().gamma;
            t.verifyFalse(isfield(gp,'dynamic_trt_fixed_centers'), ...
                'the field must never be a default prior');
            base = psyrat_gamma_difftrt_centers(meas,a,b,gp);
            gp.dynamic_trt_fixed_centers = localFixedCenters();
            c = psyrat_gamma_difftrt_centers(meas,a,b,gp);
            t.verifyEqual(c.mu,[1.70475; 1.70475]);
            t.verifyEqual(c.log_sigma,[0.606136; 0.606136]);
            t.verifyNotEqual(c.mu,base.mu,'the fixture must have other data-derived centers');
            gp.dynamic_trt_fixed_centers = [];
            t.verifyEqual(psyrat_gamma_difftrt_centers(meas,a,b,gp),base, ...
                'an empty field is the default');
            for badv = {[1 2 3],[1 2 3 NaN],'abcd',[1 2 3 4i]}
                gp.dynamic_trt_fixed_centers = badv{1};
                t.verifyError(@() psyrat_gamma_difftrt_centers(meas,a,b,gp), ...
                    'varargin:gammaDiffTrtCenter');
            end
        end

        function testFixedCentersChangeOnlyTheTwoCentersOfTheStanData(t)
            %The REAL engine with the snapshot hooks: the Stan data of a
            %default run against a fixed-center run. Only the two center
            %fields differ; the default run's centers follow the documented
            %rule computed here from the emitted data; the program text is
            %the same. (Byte identity with the code before this change is
            %shown by running the default arm on the earlier commit; see the
            %delivery report.)
            [d0,txt0] = localEmitData(t,[]);
            [d1,txt1] = localEmitData(t,localFixedCenters());
            t.verifyEqual(txt1,txt0,'fixed centers do not change the program');
            t.verifyEqual(rmfield(d1,{'mu_prior_center','log_sigma_prior_center'}), ...
                rmfield(d0,{'mu_prior_center','log_sigma_prior_center'}));
            t.verifyEqual(d1.mu_prior_center(:),[1.70475; 1.70475]);
            t.verifyEqual(d1.log_sigma_prior_center(:),[0.606136; 0.606136]);
            nu = psyrat_default_priors().gamma.nu_center;
            for e = 1:2
                rows = d0.(sprintf('meas%d',e)) == 1;
                mu = log(mean(d0.meas(rows)));
                t.verifyEqual(d0.mu_prior_center(e),localAsWritten(mu));
                t.verifyEqual(d0.log_sigma_prior_center(e),localAsWritten(mu + 0.5 * (log(2) - nu)));
            end
        end

        function testWallCapIsRecordedAndRefusedInteractive(t)
            setenv('PSYRAT_GAMMA_DIFFTRT_WALLCAP_SECONDS','7200');
            out = localScripted(t,15,{'passed'},true);
            t.verifyEmpty(out.err,localErr(out));
            Q = out.rel.out.conv.gamma_difftrt_qualification;
            t.verifyTrue(Q.dev_inputs.wall_cap_set);
            t.verifyEqual(Q.dev_inputs.wall_cap_values,{'7200'});
            t.verifyTrue(ismember('development_only_input:wall_cap',Q.label_precluded_by));
            t.verifyTrue(Q.qualified,'the cap does not change the draws of a finished fit');
            PsyRATGammaRefitHarness.clearOutputs(t.Save);
            out = localScripted(t,15,{'passed'},true,'Interactive',true,'Batch',false);
            t.assertNotEmpty(out.err);
            t.verifyEqual(out.err.identifier,'psyrat:gammaDiffTrt:devInputInteractive');
            t.verifyEqual(out.calls,0);
            t.verifyEmpty(localScratchFolders(t),'a refused run leaves no psyrat_stan_* folder');
        end
    end
end

function rows = localTableRows()
%The headless rows of the decision table: gate categories of the successive
%fits (the last repeats), early checks of the successive fits (a scalar
%repeats), engine calls, outcome in batch mode ('saved' or the error id),
%qualified, final decision reason.
%F is a frozen stretch of a chain (owner ruling 2 of 2026-11-20): stopped at
%once whatever the early check and the doublings already made, with the
%decision reason 'frozen_chain'.
%X in the early column is an early check that failed through an UNAVAILABLE
%diagnostic (second reviewer, finding u06-2): never retried, in a passed gate
%and in a gate that failed only through allowed criteria, at any number of
%doublings. An early column that holds X is a cell, one entry per fit.
A = 'failed_allowed'; N = 'failed_never'; U = 'unevaluable'; Pp = 'passed';
F = 'failed_frozen'; X = 'unavailable';
rows = { ...
    {Pp},        true,          1, 'saved', true,  'gate_passed'; ...
    {A, Pp},     true,          2, 'saved', true,  'gate_passed'; ...
    {A, A, Pp},  true,          3, 'saved', true,  'gate_passed'; ...
    {A},         true,          3, 'saved', false, 'refit_limit_reached'; ...
    {N},         true,          1, 'saved', false, 'never_retried'; ...
    {A, N},      true,          2, 'saved', false, 'never_retried'; ...
    {A, A, N},   true,          3, 'saved', false, 'never_retried'; ...
    {F},         true,          1, 'saved', false, 'frozen_chain'; ...
    {A, F},      true,          2, 'saved', false, 'frozen_chain'; ...
    {A, A, F},   true,          3, 'saved', false, 'frozen_chain'; ...
    {U},         true,          1, 'saved', false, 'never_retried'; ...
    {A, A, U},   true,          3, 'saved', false, 'never_retried'; ...
    {Pp},        {X},           1, 'psyrat:modelDidNotConverge', NaN, ''; ...
    {A},         {X},           1, 'psyrat:modelDidNotConverge', NaN, ''; ...
    ... %The next two rows reach the cells "unavailable early check, no doubling
    ... %left" for testEveryObservedDecisionIsItsTableCell, which reads the
    ... %recorded reason. In batch mode they cannot tell the unavailable-early-check
    ... %rule from the two-doubling limit: three fits and the same error either way.
    ... %The two rows above them can (one fit instead of three).
    {A, A, Pp},  {true,true,X}, 3, 'psyrat:modelDidNotConverge', NaN, ''; ...
    {A, A, A},   {false,false,X}, 3, 'psyrat:modelDidNotConverge', NaN, ''; ...
    {Pp, Pp},    [false true],  2, 'saved', true,  'gate_passed'; ...
    {Pp},        false,         3, 'psyrat:modelDidNotConverge', NaN, ''; ...
    {A},         false,         3, 'psyrat:modelDidNotConverge', NaN, ''; ...
    {N},         false,         1, 'psyrat:modelDidNotConverge', NaN, ''; ...
    {F},         false,         1, 'psyrat:modelDidNotConverge', NaN, ''; ...
    {U},         false,         1, 'psyrat:modelDidNotConverge', NaN, ''};
end

function [value,i,j] = localTableCell(T,category,e,doublings)
%The cell of the documented table for one fit: the row of its gate
%category and early check E ('pass', 'fail' or 'unavailable'; in the table
%'any' matches all three and 'pass_or_fail' the first two), the column of
%the doublings already made (below the limit of 2, or at it).
match = strcmp(T(:,2),'any') | strcmp(T(:,2),e) | ...
    (strcmp(T(:,2),'pass_or_fail') & any(strcmp(e,{'pass','fail'})));
i = find(strcmp(T(:,1),category) & match);
assert(isscalar(i),'No unique table row for %s / %s.',category,e);
j = 1 + (doublings >= psyrat_gamma_difftrt_policy().refit.max_doublings);
value = T{i,2 + j};
end

function txt = localEarlyText(early)
%The early checks of the successive fits as text, for a message: a logical
%vector, or a cell with true, false or 'unavailable' per fit.
if ~iscell(early)
    early = num2cell(early);
end
parts = cell(1,numel(early));
for k = 1:numel(early)
    if ischar(early{k})
        parts{k} = early{k};
    elseif early{k}
        parts{k} = 'pass';
    else
        parts{k} = 'fail';
    end
end
txt = strjoin(parts,',');
end

function a = localAttempt(k,counts,stamped_seed,captured_seed,G)
%One element of a run record as postfit builds it, with the shipped sampler
%arguments as the capture would record them for one stratum.
args = struct('adapt_delta',0.95,'max_treedepth',12,'num_warmup',counts(1), ...
    'num_samples',counts(2),'thin',1,'seed',captured_seed,'init',0.1,'nchains',4, ...
    'num_threads',[],'threads_per_chain_requested',1,'metric','diag_e');
a = struct('attempt',k,'num_warmup',counts(1),'num_samples',counts(2), ...
    'seed',stamped_seed,'sampler_args',{{args}},'nstrata',1,'gate',G, ...
    'gate_category','passed','decision','accept', ...
    'decision_reason','gate_passed','wall_cap_value','');
end

function Q = localFinalizeOne(R,analysis,G,attempt)
%The qualification finalize builds from a one-fit run record.
g = struct('schema',1,'analysis',analysis, ...
    'analysis_name',PsyRATGammaRefitHarness.analysisName(analysis), ...
    'final_gate',G,'attempts',attempt,'gate_calls',1);
R2 = psyrat_gamma_difftrt_finalize(R,g);
Q = R2.out.conv.gamma_difftrt_qualification;
end

function d = localScratchFolders(t)
%The wrapper's scratch folders (psyrat_stan_<name>) in the save folder.
d = dir(fullfile(t.Save,'psyrat_stan_*'));
d = d([d.isdir]);
end

% =========================================================================
% Runs
% =========================================================================

function out = localRun(t,analysis,rels)
%The REAL gate, the stub engine, a headless batch run.
PsyRATGammaRefitHarness.installStubs(t,{'engine'});
PsyRATGammaRefitHarness.reset(rels);
[prefs,data] = PsyRATGammaRefitHarness.gammaRun(analysis,t.Save);
out = PsyRATGammaRefitHarness.runWarp(prefs,data);
end

function out = localScripted(t,analysis,cats,early,varargin)
%The scripted gate. CATS: gate categories (or gate records) of the
%successive fits, the last one repeating. EARLY: the early check of the
%successive fits (a scalar repeats): a logical vector, or a cell whose
%entries are true, false or 'unavailable'. Options: 'Interactive', 'Batch',
%'Answers', 'Rels' (replaces the generated results), 'Prefs' (a function
%applied to the preferences).
p = inputParser;
p.addParameter('Interactive',false);
p.addParameter('Batch',true);
p.addParameter('Answers',{1});
p.addParameter('Rels',[]);
p.addParameter('Prefs',[]);
p.parse(varargin{:});
o = p.Results;
gates = cell(1,numel(cats));
for k = 1:numel(cats)
    if ischar(cats{k})
        gates{k} = PsyRATGammaRefitHarness.scriptedGate(cats{k},analysis);
    else
        gates{k} = cats{k};
    end
end
rels = o.Rels;
if isempty(rels)
    n = max(numel(cats),numel(early));
    rels = cell(1,n);
    for k = 1:n
        if iscell(early)
            e = early{min(k,numel(early))};
        else
            e = early(min(k,numel(early)));
        end
        rels{k} = PsyRATGammaRefitHarness.rel(analysis,'Early',e,'Token',k);
    end
end
names = {'engine','gate'};
if o.Interactive
    names{end+1} = 'reruncheck';
end
PsyRATGammaRefitHarness.installStubs(t,names);
PsyRATGammaRefitHarness.reset(rels,gates,o.Answers);
[prefs,data] = PsyRATGammaRefitHarness.gammaRun(analysis,t.Save, ...
    'Interactive',o.Interactive,'Batch',o.Batch);
if ~isempty(o.Prefs)
    prefs = o.Prefs(prefs);
end
out = PsyRATGammaRefitHarness.runWarp(prefs,data);
end

function ref = localReferenceRun(t,prefs,data,rel)
%The wrapper in its pre-change form: the four new functions are identities.
PsyRATGammaRefitHarness.installStubs(t,{'engine'});
folder = tempname;
mkdir(folder);
files = PsyRATGammaRefitHarness.stubFiles({'identity'});
for k = 1:size(files,1)
    PsyRATGammaRefitHarness.writeText(fullfile(folder,files{k,1}),files{k,2});
end
addpath(folder,'-begin');
PsyRATGammaRefitHarness.clearStubbed();
PsyRATGammaRefitHarness.reset({rel});
try
    ref = PsyRATGammaRefitHarness.runWarp(prefs,data);
catch err
    rmpath(folder);
    PsyRATGammaRefitHarness.removeDir(folder);
    PsyRATGammaRefitHarness.clearStubbed();
    rethrow(err);
end
rmpath(folder);
PsyRATGammaRefitHarness.removeDir(folder);
PsyRATGammaRefitHarness.clearStubbed();
end

function out = localPsyratRun(t,extra,replay,T)
%psyrat_run end to end on a Gamma 15 table. A replay passes 'config' and
%names no columns or design (the sidecar restores them). T is the data
%table; the default is the harness's table, and another one makes a replay
%that is redirected to other data.
if nargin < 3
    replay = false;
end
if nargin < 4
    T = PsyRATGammaRefitHarness.diffTrtTable();
end
if replay
    call = [{'data',T,'savepath',t.Save},extra];
else
    call = [{'data',T,'eventcol','event','timecol','time','dim1col','dim1', ...
        'family','gamma','diffest',2,'savepath',t.Save},extra];
end
err = [];
console = evalc('try, psyrat_run(call{:}); catch caughtErr, err = caughtErr; end');
S = PsyRATGammaRefitHarness.state();
out = struct('console',console,'err',err,'calls',S.calls,'args',{S.args}, ...
    'gate_calls',S.gate_calls);
k = find(strcmp(call,'savename'),1,'last');
name = call{k+1};
f = fullfile(t.Save,name);
out.saved = isfile(f);
[~,base] = fileparts(name);
out.sidecar = fullfile(t.Save,[base '_runconfig.json']);
out.has_sidecar = isfile(out.sidecar);
out.rel = [];
if out.saved
    L = load(f,'-mat');
    out.rel = L.psyrat_data.rel;
end
end

% =========================================================================
% Fixtures
% =========================================================================

function R = localFixture(t,key)
%Production-format results, built once per run of the class.
store = t.Store;
if ~isKey(store,key)
    switch key
        case 'healthy'
            R = PsyRATGammaRefitHarness.fixtureRel();
        case 'healthy16'
            R = PsyRATGammaRefitHarness.fixtureRel('Subject',true);
        case 'ar1'
            %A failure through criteria on the allowed list: the event-1
            %intercept is strongly autocorrelated (special column
            %signed_ar1), so its effective sample sizes are low
            %(TestGammaDifftrtGate, testEveryDocumentedReasonCodeIsReached,
            %"autocorrelated intercept").
            R = PsyRATGammaRefitHarness.fixtureRel('Plant',{'signed_ar1','b',1});
        case 'crossing'
            %One tail-k crossing and nothing else (owner ruling 1 of
            %2026-11-20; TestGammaDifftrtGate,
            %testOneTailKCrossingMarksTheQuantityAndPassesTheGate).
            R = PsyRATGammaRefitHarness.fixtureRel('Override', ...
                {'sd_to',1,PsyRATGammaGateFixture.plantedSdTo('crossing',1,1)});
        case 'tied'
            %One tail k that cannot be estimated and nothing else.
            R = PsyRATGammaRefitHarness.fixtureRel('Override', ...
                {'sd_to',1,PsyRATGammaGateFixture.plantedSdTo('tied',1,1)});
        case 'crossing16'
            %The same crossing in an analysis-16 result.
            R = PsyRATGammaRefitHarness.fixtureRel('Subject',true,'Override', ...
                {'sd_to',1,PsyRATGammaGateFixture.plantedSdTo('crossing',1,1)});
        case 'crossing_ar1'
            %The crossing beside the allowed failure of 'ar1'.
            R = PsyRATGammaRefitHarness.fixtureRel('Plant',{'signed_ar1','b',1}, ...
                'Override',{'sd_to',1,PsyRATGammaGateFixture.plantedSdTo('crossing',1,1)});
        case 'frozen'
            %A frozen stretch of the policy's length in chain 2 of a healthy
            %fit (owner ruling 2 of 2026-11-20).
            R = localFreeze(localFixture(t,'healthy'));
        case 'frozen_ar1'
            R = localFreeze(localFixture(t,'ar1'));
        case 'divergent'
            R = localFixture(t,'healthy');
            R.out.sampler_diag{1}.divergent(5,2) = 1;
        case 'energy_dropped'
            R = PsyRATGammaRefitHarness.fixtureRel('Drop',{'energy__'});
        case 'energy_empty'
            R = localFixture(t,'healthy');
            R.out.sampler_diag{1}.energy = [];
        case 'early_fail_ar1'
            R = localFixture(t,'ar1');
            R.out.conv.data{1}{2,3} = 1.5;   %R-hat of lp__ above 1.1
        otherwise
            error('test:unknownFixture','%s',key);
    end
    store(key) = R; %#ok<NASGU>
end
R = store(key);
end

function R = localFreeze(R)
%The stored log density of chain 2 repeats one value for a run of exactly
%the policy's length, from iteration 301: the shortest run that fails the
%frozen-stretch criterion. The length is read from the policy.
cut = psyrat_gamma_difftrt_policy().gate.lp_frozen_run_min;
R.out.sampler_diag{1}.lp(301:300 + cut,2) = R.out.sampler_diag{1}.lp(301,2);
end

function cases = localOtherDesigns(t)
%{label, prefs, data, engine result, expected engine calls}
cases = cell(0,5);
%(1) the failing one-facet run of TestWarpNonConvergenceMessage
prefs = psyrat_defaults();
prefs.proc.nchains = 4; prefs.proc.nwarmup = 50; prefs.proc.nsampling = 50;
prefs.proc.niter = 100; prefs.proc.diffest = 1; prefs.proc.dynrel = 1;
prefs.proc.traceplots = 1;
data = struct('proc',struct('data',PsyRATGammaRefitHarness.oneFacetTable(), ...
    'savepath',t.Save,'savename','other.psyrat','measheader','meas', ...
    'interactive',false,'batchmode',true));
fail = struct('analysis','ic','nchains',4,'out',struct('conv',struct('data', ...
    {{{'name','n_eff','r_hat'; 'mu',812,1.002; 'sig_id',23.5,1.37}}})));
cases(end+1,:) = {'one-facet, failing, batch',prefs,data,fail,5};
%(2) the same design converging
ok = fail;
ok.out.conv.data = {{'name','n_eff','r_hat'; 'mu',812,1.002}};
cases(end+1,:) = {'one-facet, converging',prefs,data,ok,1};
%(3) Gaussian analysis 15, converging
[gp,gd] = PsyRATGammaRefitHarness.gammaRun(15,t.Save,'Family','gaussian','Savename','other.psyrat');
g15 = PsyRATGammaRefitHarness.rel(15,'Family','gaussian','StampArgs',false);
g15 = rmfield(g15,{'stub_stamp_args','test_token'});
cases(end+1,:) = {'Gaussian 15, converging',gp,gd,g15,1};
%(4) Gaussian analysis 16, failing in batch mode
[gp16,gd16] = PsyRATGammaRefitHarness.gammaRun(16,t.Save,'Family','gaussian','Savename','other.psyrat');
g16 = PsyRATGammaRefitHarness.rel(16,'Family','gaussian','Early',false,'StampArgs',false);
g16 = rmfield(g16,{'stub_stamp_args','test_token'});
cases(end+1,:) = {'Gaussian 16, failing, batch',gp16,gd16,g16,5};
%(5) Gamma analysis 14 (no difference score), converging
[p14,d14] = PsyRATGammaRefitHarness.gammaRun(15,t.Save,'Savename','other.psyrat');
p14.proc.diffest = 1;
g14 = PsyRATGammaRefitHarness.rel('ic_dynrel_trt','StampArgs',false);
g14 = rmfield(g14,{'stub_stamp_args','test_token'});
cases(end+1,:) = {'Gamma 14, converging',p14,d14,g14,1};
end

function grid = localPredicateGrid(t)
%{label, prefs, data, engine resolves to Gamma 15/16, analysis}
grid = cell(0,5);
[p,d] = PsyRATGammaRefitHarness.gammaRun(15,t.Save,'Batch',true);
grid(end+1,:) = {'gamma 15',p,d,true,15};
q = p; q.proc.ssubjrel = 2; q.proc.sserrvar = 2;
grid(end+1,:) = {'gamma 16',q,d,true,16};
d2 = d; d2.proc.data = PsyRATGammaRefitHarness.diffTrtTable('NDim',2);
grid(end+1,:) = {'gamma 15, two moderators',p,d2,true,15};
grid(end+1,:) = {'gamma 16, two moderators',q,d2,true,16};
dg = d; dg.proc.data = PsyRATGammaRefitHarness.diffTrtTable('Group',true);
grid(end+1,:) = {'gamma 15, two groups',p,dg,true,15};
r = p; r.proc.gammascale = 2;
grid(end+1,:) = {'gamma 15, explicit gammascale 2',r,d,true,15};
%one-setting neighbors
r = p; r.proc.family = 'gaussian';
grid(end+1,:) = {'Gaussian family (15 settings)',r,d,false,NaN};
r = q; r.proc.family = 'gaussian';
grid(end+1,:) = {'Gaussian family (16 settings)',r,d,false,NaN};
r = p; r.proc.diffest = 1;
grid(end+1,:) = {'diffest 1 (analysis 14)',r,d,false,NaN};
r = p; r.proc.diffest = 3;
grid(end+1,:) = {'diffest 3 (difference of differences)',r,d,false,NaN};
dn = d; dn.proc.data = PsyRATGammaRefitHarness.diffTrtTable('Time',false);
grid(end+1,:) = {'no time column (analysis 12)',p,dn,false,NaN};
r = p; r.proc.diffwpcov = 2; r.proc.diffrescor = 2;
grid(end+1,:) = {'concurrent residual correlation (analysis 18)',r,d,false,NaN};
r = q; r.proc.diffwpcov = 2; r.proc.diffrescor = 2;
grid(end+1,:) = {'subject-level concurrent (analysis 20)',r,d,false,NaN};
r = p; r.proc.splits = 2;
grid(end+1,:) = {'splits 2',r,d,false,NaN};
r = p; r.proc.dynrel = 1;
grid(end+1,:) = {'dynrel 1 (analysis 10)',r,d,false,NaN};
r = p; r.proc.gammascale = 1;
grid(end+1,:) = {'explicit gammascale 1',r,d,false,NaN};
end

function [d,txt] = localEmitData(t,fixed)
%Stan data and program of a Gamma 15 run through the REAL engine with the
%snapshot hooks (no CmdStan).
T = PsyRATGammaRefitHarness.diffTrtTable();
args = {'data',T,'chains',1,'warmup',1,'sampling',1,'seed',12345,'showgui',0, ...
    'verbose',1,'sserrvar',1,'diffest',2,'diffwpcov',1,'diffrescor',1, ...
    'family','gamma','dynrel',2};
if ~isempty(fixed)
    pr = psyrat_default_priors();
    pr.gamma.dynamic_trt_fixed_centers = fixed;
    args = [args {'priors',pr}];
end
modelFile = [tempname '.stan'];
dataFile = [tempname '.mat'];
t.addTeardown(@() PsyRATGammaRefitHarness.deleteIfExists(modelFile));
t.addTeardown(@() PsyRATGammaRefitHarness.deleteIfExists(dataFile));
setenv('PSYRAT_EMIT_MODEL_FILE',modelFile);
setenv('PSYRAT_EMIT_DATA_FILE',dataFile);
t.verifyError(@() psyrat_computevarcomp(args{:}),'PsyRAT:emitModelOnly');
setenv('PSYRAT_EMIT_MODEL_FILE','');
setenv('PSYRAT_EMIT_DATA_FILE','');
L = load(dataFile);
d = L.stan_data;
txt = fileread(modelFile);
end

% =========================================================================
% Small helpers
% =========================================================================

function p = localCanonical(p)
%The preferences as the wrapper hands them to the prefit function.
%psyrat_canonicalize_proc is a file on the path. The wrapper also calls
%psyrat_sync_samplingprefs, but that is a local function of the wrapper and
%cannot be called here; it touches only the iteration counts, which the
%predicate does not read.
p.proc = psyrat_canonicalize_proc(p.proc,'quiet',true);
end

function p = localSetCounts(p,c,flag)
p.proc.nwarmup = c(1);
p.proc.nsampling = c(2);
p.proc.niter = sum(c);
if ~isempty(flag)
    p.proc.iter_explicit = flag;
end
end

function p = localWithFixedCenters(p)
p.proc.priors = psyrat_default_priors();
p.proc.priors.gamma.dynamic_trt_fixed_centers = localFixedCenters();
end

function c = localFixedCenters()
%The constants production used before ruling R2
%(PsyRATGamma1516Prior.fixedCenters).
c = [1.70475 1.70475 0.606136 0.606136];
end

function [meas,a,b] = localScores()
%Two events of positive scores whose means are far from exp(1.70475).
meas = [2; 3; 4; 5; 20; 30; 40; 50];
a = logical([1; 1; 1; 1; 0; 0; 0; 0]);
b = ~a;
end

function v = localAsWritten(v)
%The bundled data writer's seven significant digits (as in
%psyrat_gamma_difftrt_centers).
v = str2double(sprintf('%d',v));
end

function txt = localErr(out)
txt = '';
if ~isempty(out.err)
    txt = sprintf('%s: %s',out.err.identifier,out.err.message);
end
end

function v = localChoose(tf,a,b)
if tf
    v = a;
else
    v = b;
end
end

function hex = localColumnsDigest(T)
%The exact table digest of run-config schema 1.4.0, written out here from
%its definition (psyrat_run, local_table_columns_digest;
%psyrat_write_runconfig, local_gamma_difftrt_table_digest): psyrat_canonical_
%digest of the variable names in their order and each column's value.
names = T.Properties.VariableNames;
cols = cell(1,numel(names));
for k = 1:numel(names)
    cols{k} = T.(names{k});
end
hex = psyrat_canonical_digest(struct('variables',{names},'columns',{cols}));
end

function calls = localNoFolder(calls)
%The recorded calls without the run's own CmdStan folder, whose name is random.
for k = 1:numel(calls)
    if isfield(calls{k},'cmdstanoutdir')
        calls{k} = rmfield(calls{k},'cmdstanoutdir');
    end
end
end
