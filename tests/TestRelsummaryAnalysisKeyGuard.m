classdef TestRelsummaryAnalysisKeyGuard < PsyRATTestBase
    %Audit 2026-09-05: psyrat_relsummary's 'analysis' argument is a dispatch
    %key ('sing', 'trt', ...), not the stored rel.analysis string ('ic',
    %'trt_diff', ...), and neither dispatch switch has an otherwise arm. An
    %unknown key, including the stored value the manual calls the most common
    %scripted mistake, fell through both switches: relerr was never assigned,
    %so the documented two-output call failed with MATLAB's generic
    %output-argument error. The key is now validated with varargin:analysis.
    %
    %RED against the pre-fix code: both rejection tests (the pre-fix failure
    %is a different, unnamed error). The accepted-key test is the positive
    %control and passes on both builds.

    methods (Test)

        function testStoredRelAnalysisValueIsRejectedWithTheMapping(testCase)
            pd = PsyRATTestDataFactory.makeICRelDataMultiGroupEvent();
            pd.proc = struct('interactive', false);
            testCase.verifyError(@() psyrat_relsummary('psyrat_data', pd, ...
                'analysis', 'ic', 'depcutoff', 0.80, 'meascutoff', 2, 'depcentmeas', 1), ...
                'varargin:analysis');
            %the message check cannot pass vacuously: a call that does not
            %throw fails the assertion below
            threw = false;
            try
                psyrat_relsummary('psyrat_data', pd, 'analysis', 'ic', ...
                    'depcutoff', 0.80, 'meascutoff', 2, 'depcentmeas', 1);
            catch err
                threw = true;
                testCase.verifyEqual(err.identifier, 'varargin:analysis');
                testCase.verifyTrue(contains(err.message, '''sing'''), ...
                    'the message must name the dispatch key to use');
            end
            testCase.assertTrue(threw, 'the stored rel.analysis value must be rejected');
        end

        function testNonTextKeyIsRejected(testCase)
            pd = PsyRATTestDataFactory.makeICRelDataMultiGroupEvent();
            pd.proc = struct('interactive', false);
            testCase.verifyError(@() psyrat_relsummary('psyrat_data', pd, ...
                'analysis', 1, 'depcutoff', 0.80, 'meascutoff', 2, 'depcentmeas', 1), ...
                'varargin:analysis');
        end

        function testAcceptedKeyStillRuns(testCase)
            pd = PsyRATTestDataFactory.makeICRelDataMultiGroupEvent();
            pd.proc = struct('interactive', false);
            [out, relerr] = psyrat_relsummary('psyrat_data', pd, 'analysis', 'sing', ...
                'depcutoff', 0.30, 'meascutoff', 2, 'depcentmeas', 1, 'CI', 0.95);
            testCase.verifyTrue(isfield(out, 'relsummary'));
            testCase.verifyTrue(isfield(relerr, 'nogooddata'));
        end

        %------------------------------------------------------------------
        %G135: a VALID key that does not match the stored design.
        %
        %The whitelist above only asks whether the key is one of the seven.
        %It did not ask whether the key matches the stored rel.analysis
        %label, so a key from the wrong branch was dispatched and that branch
        %read whatever stored components it found. The check added for G135
        %compares the key with the label (through psyrat_analysis_key and
        %psyrat_analysis_family) and stops with relsummary:analysisMismatch,
        %naming both.
        %
        %Each pair test first records what the call does, then asserts the
        %new identifier. The record line starts with ZZPAIR so the outcome
        %before the fix can be read straight out of a run log: either the
        %call RETURNED a summary (the serious case: numbers for the wrong
        %design with no error), or it died on some other error (named in
        %the line).
        %------------------------------------------------------------------

        function testPairA_SingSserrKeyOnStoredTrtSserrvarIsRefused(testCase)
            %Pair A: the one-facet subject-level key on a subject-level
            %test-retest result. The one-facet branch would count trials by
            %participant alone and never read the occasion components.
            pd = PsyRATTestDataFactory.makeTRTSSErrRelDataWithIndBs();
            pd.proc = struct('interactive', false);
            call = @() psyrat_relsummary('psyrat_data', pd, ...
                'analysis', 'sing_sserr', 'depcutoff', 0.50, 'meascutoff', 2, ...
                'depcentmeas', 1, 'CI', 0.95);
            localRecordAndVerifyMismatch(testCase, 'A', call, ...
                'sing_sserr', 'trt_sserrvar');
        end

        function testPairB_SingDiffKeyOnStoredIcDiffSserrvarIsRefused(testCase)
            %Pair B: the plain difference key on a subject-level difference
            %result. Both sit in the one-facet family, so only the
            %label-to-key comparison (not a family check) can stop it.
            pd = PsyRATTestDataFactory.makeICDiffSSErrRelDataWithEventScores();
            pd.proc = struct('interactive', false);
            call = @() psyrat_relsummary('psyrat_data', pd, ...
                'analysis', 'sing_diff', 'depcutoff', 0.50, 'meascutoff', 2, ...
                'depcentmeas', 1, 'diffgcoeff', 1, 'CI', 0.95);
            localRecordAndVerifyMismatch(testCase, 'B', call, ...
                'sing_diff', 'ic_diff_sserrvar');
        end

        function testPairC_TrtKeyOnStoredTrtSplitsIsRefused(testCase)
            %Pair C: the test-retest key on a nonparallel test-retest splits
            %result. The splits family has no psyrat_relsummary route at all
            %(psyrat_report reads it through psyrat_splits_summary), so every
            %key is refused, and the message points to psyrat_report.
            pd = PsyRATTestDataFactory.makeSplitsTRTRelDataWithDraws();
            pd.proc.interactive = false;
            call = @() psyrat_relsummary('psyrat_data', pd, ...
                'analysis', 'trt', 'gcoeff', 1, 'reltype', 3, ...
                'relcutoff', 0.50, 'meascutoff', 2, 'relcentmeas', 1, 'CI', 0.95);
            err = localRecordAndVerifyMismatch(testCase, 'C', call, ...
                'trt', 'trt_splits');
            testCase.verifyTrue(contains(err.message, 'psyrat_report'), ...
                'the refusal for a splits result must point to psyrat_report');
        end

        function testNoRouteFamiliesAreRefusedForEveryKey(testCase)
            %The owner's ruling: a stored label whose family does not use
            %psyrat_relsummary is refused for EVERY key, not only for the
            %one a caller would guess. Swept here over all seven keys on one
            %label from each such family. The calls stop at the check, which
            %runs before any branch-specific argument is read, so the
            %argument list does not need to suit each key.
            labels = {'trt_splits', 'ic_splits', 'ic_dynrel', 'ic_dodiff'};
            keys = {'sing', 'sing_sserr', 'sing_diff', 'sing_diff_sserr', ...
                'trt', 'trt_sserr', 'trt_diff'};
            pd = PsyRATTestDataFactory.makeICRelDataMultiGroupEvent();
            pd.proc = struct('interactive', false);
            for li = 1:numel(labels)
                pd.rel.analysis = labels{li};
                for ki = 1:numel(keys)
                    testCase.verifyError(@() psyrat_relsummary('psyrat_data', pd, ...
                        'analysis', keys{ki}), 'relsummary:analysisMismatch', ...
                        sprintf('label %s with key %s must be refused', ...
                        labels{li}, keys{ki}));
                end
            end
        end

        function testEveryWrongKeyOnAOneFacetOrTrtLabelIsRefused(testCase)
            %For each of the seven labels that do have a route, every key
            %but its own is refused (42 pairs). The calls stop at the check
            %before any branch reads its arguments.
            labels = {'ic', 'ic_sserrvar', 'ic_diff', 'ic_diff_sserrvar', ...
                'trt', 'trt_sserrvar', 'trt_diff'};
            keys = {'sing', 'sing_sserr', 'sing_diff', 'sing_diff_sserr', ...
                'trt', 'trt_sserr', 'trt_diff'};
            pd = PsyRATTestDataFactory.makeICRelDataMultiGroupEvent();
            pd.proc = struct('interactive', false);
            for li = 1:numel(labels)
                pd.rel.analysis = labels{li};
                for ki = 1:numel(keys)
                    if ki == li
                        continue   %the matched pair; covered by the controls
                    end
                    testCase.verifyError(@() psyrat_relsummary('psyrat_data', pd, ...
                        'analysis', keys{ki}), 'relsummary:analysisMismatch', ...
                        sprintf('label %s with key %s must be refused', ...
                        labels{li}, keys{ki}));
                end
            end
        end

        %---- controls: what the check must NOT stop -----------------------

        function testMatchedPairsStillRun(testCase)
            %Matched label and key on the factory fixtures that carry the
            %components each branch reads. The trt and trt_diff matched pairs
            %are exercised by TestUnreachableCutoffSentinel and
            %TestTrtDiffRelsummary, whose local fixtures store rel.analysis
            %'trt' and 'trt_diff'; sing_diff by TestSingDiffCutoffRow.
            cases = { ...
                PsyRATTestDataFactory.makeICRelDataMultiGroupEvent(), 'ic', 'sing', ...
                    {'depcutoff', 0.30, 'meascutoff', 2, 'depcentmeas', 1}; ...
                PsyRATTestDataFactory.makeICSSErrRelDataMultiGroup(), 'ic_sserrvar', 'sing_sserr', ...
                    {'depcutoff', 0.50, 'meascutoff', 2, 'depcentmeas', 1}; ...
                PsyRATTestDataFactory.makeICDiffSSErrRelData(), 'ic_diff_sserrvar', 'sing_diff_sserr', ...
                    {'depcutoff', 0.50, 'meascutoff', 2, 'depcentmeas', 1, 'diffgcoeff', 1}; ...
                PsyRATTestDataFactory.makeTRTSSErrRelData(), 'trt_sserrvar', 'trt_sserr', ...
                    {'gcoeff', 1, 'reltype', 3, 'depcutoff', 0.50, 'meascutoff', 2, ...
                    'depcentmeas', 1}};
            for k = 1:size(cases, 1)
                pd = cases{k, 1};
                pd.proc = struct('interactive', false);
                testCase.assertEqual(pd.rel.analysis, cases{k, 2}, ...
                    'fixture precondition broken: unexpected stored label');
                [out, relerr] = psyrat_relsummary('psyrat_data', pd, ...
                    'analysis', cases{k, 3}, cases{k, 4}{:}, 'CI', 0.95);
                testCase.verifyTrue(isfield(out, 'relsummary'), ...
                    sprintf('matched key %s must still produce a summary', cases{k, 3}));
                testCase.verifyTrue(isfield(relerr, 'nogooddata'));
            end
        end

        function testLabelFreeLegacyResultSkipsTheCheck(testCase)
            %A result saved before rel.analysis existed carries no label. The
            %owner's ruling: skip the check, so the call behaves exactly as
            %before. The test therefore asserts only that the NEW check never
            %fires on a label-free struct, for a matched-looking key ('sing')
            %and a mismatched one ('trt'). Whether the call then completes is
            %not this test's question: before G135 this group-and-event
            %fixture with its label removed already stopped on a raw missing
            %field (REL.analysis, read by local_observed_trial_info), and the
            %check leaves that unchanged.
            pd = PsyRATTestDataFactory.makeICRelDataMultiGroupEvent();
            pd.rel = rmfield(pd.rel, 'analysis');
            pd.proc = struct('interactive', false);
            calls = { ...
                {'analysis', 'sing', 'depcutoff', 0.30, 'meascutoff', 2, ...
                'depcentmeas', 1, 'CI', 0.95}, ...
                {'analysis', 'trt', 'gcoeff', 1, 'reltype', 3, 'relcutoff', 0.50, ...
                'meascutoff', 2, 'relcentmeas', 1, 'CI', 0.95}};
            for c = 1:numel(calls)
                err = [];
                try
                    psyrat_relsummary('psyrat_data', pd, calls{c}{:});
                catch err
                end
                if ~isempty(err)
                    testCase.verifyNotEqual(err.identifier, 'relsummary:analysisMismatch', ...
                        sprintf('a label-free result must not be stopped by the new check (key %s)', ...
                        calls{c}{2}));
                end
            end

            %the same with the label present but empty, which is read the
            %same way (no label to compare against)
            pd.rel.analysis = '';
            err = [];
            try
                psyrat_relsummary('psyrat_data', pd, calls{2}{:});
            catch err
            end
            if ~isempty(err)
                testCase.verifyNotEqual(err.identifier, 'relsummary:analysisMismatch', ...
                    'an empty label must not be stopped by the new check');
            end
        end

        function testParallelSplitsResultsStillRun(testCase)
            %Parallel splits are stored under the plain labels 'ic' and 'trt'
            %with rel.splits = 2, and must keep their routes.
            pd = PsyRATTestDataFactory.makeICRelDataMultiGroupEvent();
            pd.rel.splits = 2;
            pd.proc = struct('interactive', false);
            [out, ~] = psyrat_relsummary('psyrat_data', pd, 'analysis', 'sing', ...
                'depcutoff', 0.30, 'meascutoff', 2, 'depcentmeas', 1, 'CI', 0.95);
            testCase.verifyTrue(isfield(out, 'relsummary'), ...
                'a parallel-splits ic result must still summarize with sing');

            %the test-retest twin: the splits fixture relabeled as a parallel
            %run ('trt', rel.splits = 2), which is how the engine stores one
            pd = PsyRATTestDataFactory.makeSplitsTRTRelDataWithDraws();
            pd.rel.analysis = 'trt';
            pd.rel.splits = 2;
            pd.proc.interactive = false;
            [out, ~] = psyrat_relsummary('psyrat_data', pd, 'analysis', 'trt', ...
                'gcoeff', 1, 'reltype', 3, 'relcutoff', 0.50, 'meascutoff', 2, ...
                'relcentmeas', 1, 'CI', 0.95);
            testCase.verifyTrue(isfield(out, 'relsummary'), ...
                'a parallel-splits trt result must still summarize with trt');
        end

        function testUnrecognizedLabelSkipsTheCheck(testCase)
            %A label PsyRAT does not recognize (no engine case writes one;
            %some test fixtures do) is not refused: the check acts only on
            %labels it can place. The call behaves as before the check.
            pd = PsyRATTestDataFactory.makeICRelDataMultiGroupEvent();
            pd.rel.analysis = 'ic_notarealvariant';
            pd.proc = struct('interactive', false);
            [out, ~] = psyrat_relsummary('psyrat_data', pd, 'analysis', 'sing', ...
                'depcutoff', 0.30, 'meascutoff', 2, 'depcentmeas', 1, 'CI', 0.95);
            testCase.verifyTrue(isfield(out, 'relsummary'));
        end

    end
end

function err = localRecordAndVerifyMismatch(testCase, pairname, call, key, label)
%Run the wrong-key call once and record how it ended, then assert the G135
%identifier and that the message names both the key and the stored label.
%Returns the caught error (the test stops here if the call returned).
err = [];
try
    call();
catch err
end
if isempty(err)
    %the serious outcome: a summary came back for the wrong design
    fprintf('ZZPAIR %s key=%s label=%s outcome=RETURNED a summary\n', ...
        pairname, key, label);
else
    %one line: collapse the message's line breaks and keep its start
    msg = regexprep(err.message, '\s+', ' ');
    fprintf('ZZPAIR %s key=%s label=%s outcome=ERROR id=%s msg=%s\n', ...
        pairname, key, label, err.identifier, msg(1:min(end, 220)));
end
testCase.assertNotEmpty(err, sprintf( ...
    'pair %s: key %s on stored %s RETURNED a summary instead of being refused', ...
    pairname, key, label));
testCase.verifyEqual(err.identifier, 'relsummary:analysisMismatch', ...
    sprintf('pair %s: wrong identifier', pairname));
testCase.verifyTrue(contains(err.message, ['''' key '''']), ...
    sprintf('pair %s: the message must name the supplied key', pairname));
testCase.verifyTrue(contains(err.message, ['''' label '''']), ...
    sprintf('pair %s: the message must name the stored label', pairname));
end
