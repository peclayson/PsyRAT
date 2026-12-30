classdef TestRelsummaryUnknownOption < PsyRATTestBase
    %G132: psyrat_relsummary looks each option up by name with
    %find(strcmpi('<name>',varargin),1) and, before this fix, never checked
    %the names it did NOT look up. A misspelled OPTIONAL name was therefore
    %ignored without a word and its default used: 'gcoef',2 on a one-facet key
    %returned the dependability coefficient (gcoeff default 1), a different
    %number from the one the caller asked for. The owner's ruling is to stop,
    %not warn. The fix is one block, after the analysis-key checks and before
    %any branch reads its arguments, that refuses any name outside the 14 the
    %function reads, with error id varargin:unknownOption.
    %
    %The fixtures are the PsyRATTestDataFactory structs that
    %TestRelsummaryAnalysisKeyGuard already runs through psyrat_relsummary
    %without CmdStan (stored posterior draws, no fit).
    %
    %RED against the pre-fix code: the refusal tests and the
    %misspelled-required-name test (case a). Each of those calls RETURNED a
    %summary, or stopped with a different identifier, before the fix. The
    %mixed-case, diffgcoeff-on-sing and required-name cases (b) and (c) are
    %positive controls: they pass on both builds and fail only if the new
    %check refuses a name it must accept or runs ahead of an existing check.

    methods (Test)

        %---- refusals: RED on the pre-fix code ------------------------------

        function testMisspelledGcoeffIsRefused(testCase)
            %The case the ticket names. On the old code this call returned
            %a dependability summary (relsummary.gcoeff = 1) with no error.
            pd = localSingData();
            call = @() psyrat_relsummary('psyrat_data', pd, 'analysis', 'sing', ...
                'depcutoff', 0.30, 'meascutoff', 2, 'depcentmeas', 1, ...
                'gcoef', 2, 'CI', 0.95);
            err = localCatch(call);
            %assert, not verify: the message checks below need an error
            testCase.assertNotEmpty(err, ...
                '''gcoef'' was ignored and a summary returned instead of an error');
            testCase.verifyEqual(err.identifier, 'varargin:unknownOption');
            testCase.verifyTrue(contains(err.message, '''gcoef'''), ...
                'the message must name the offending option');
            %the message lists the accepted names. Each is matched with its
            %list separator, because 'nocc' is inside 'noccmode' and 'gcoeff'
            %inside 'diffgcoeff', so a bare substring check could not fail.
            for name = {'psyrat_data, ', ', gcoeff, ', ', diffgcoeff, ', ', noccmode, nocc'}
                testCase.verifyTrue(contains(err.message, name{1}), ...
                    sprintf('the message must list the accepted name in "%s"', name{1}));
            end
        end

        function testMisspelledCIIsRefused(testCase)
            %'CIs' was ignored on the old code and the default .95 used.
            pd = localSingData();
            testCase.verifyError(@() psyrat_relsummary('psyrat_data', pd, ...
                'analysis', 'sing', 'depcutoff', 0.30, 'meascutoff', 2, ...
                'depcentmeas', 1, 'CIs', 0.90), 'varargin:unknownOption');
        end

        function testCutoffOutsideZeroToOneIsRefused(testCase)
            %G227: a percentage was accepted, no coefficient reached it, and
            %every participant was excluded. All four routes that read a cutoff.
            routes = { ...
                'makeICRelDataMultiGroupEvent', 'sing', 'depcutoff', 'depcentmeas', {}; ...
                'makeTRTSSErrRelData', 'trt_sserr', 'depcutoff', 'depcentmeas', {'reltype',3}; ...
                '', 'trt', 'relcutoff', 'relcentmeas', {'reltype',3}; ...
                '', 'trt_diff', 'relcutoff', 'relcentmeas', {'reltype',3}};
            for r = 1:size(routes, 1)
                %the check runs before any data are read, so a label is enough
                %for the refusals of the last two routes
                pd = struct('rel', struct('analysis', routes{r,2}));
                if ~isempty(routes{r,1}); pd = PsyRATTestDataFactory.(routes{r,1})(); end
                pd.proc = struct('interactive', false);
                call = @(c) psyrat_relsummary('psyrat_data', pd, 'analysis', routes{r,2}, ...
                    routes{r,3}, c, 'meascutoff', 2, routes{r,4}, 1, 'gcoeff', 1, routes{r,5}{:});
                for bad = {80, -.1, NaN, [.7 .8]}
                    testCase.verifyError(@() call(bad{1}), 'varargin:cutoffrange', routes{r,2});
                end
                if isempty(routes{r,1}); continue; end
                err = localCatch(@() call(.3));
                testCase.verifyEmpty(err, [routes{r,2} ': control']);
            end
        end

        function testNonTextNameIsRefused(testCase)
            %A value in a name position (here a stray number pair) cannot
            %name an option. The old code skipped it silently.
            pd = localSingData();
            testCase.verifyError(@() psyrat_relsummary('psyrat_data', pd, ...
                'analysis', 'sing', 'depcutoff', 0.30, 'meascutoff', 2, ...
                'depcentmeas', 1, 5, 2), 'varargin:unknownOption');
        end

        %---- which identifier a misspelled REQUIRED name raises ------------

        function testMisspelledRequiredNameIdentifierFollowsCodeOrder(testCase)
            %Which error a misspelled required name raises depends on where
            %that name is read, relative to the new block:
            %  (a) a name read INSIDE a branch (depcutoff on 'sing') is read
            %      after the new block, so the new check stops the call first
            %      and names the misspelling. The old code reached the branch
            %      and stopped with varargin:depvalue ("not specified"). RED
            %      on the old code.
            %  (b) psyrat_data and (c) analysis are read BEFORE the new block,
            %      so their own missing-argument identifiers still fire first,
            %      as before. Positive controls on both builds.
            pd = localSingData();
            testCase.verifyError(@() psyrat_relsummary('psyrat_data', pd, ...
                'analysis', 'sing', 'depcutof', 0.30, 'meascutoff', 2, ...
                'depcentmeas', 1), 'varargin:unknownOption', ...
                '(a) a misspelled branch-level required name');
            testCase.verifyError(@() psyrat_relsummary('psyrat_dat', pd, ...
                'analysis', 'sing', 'depcutoff', 0.30, 'meascutoff', 2, ...
                'depcentmeas', 1), 'varargin:psyrat_data', ...
                '(b) a misspelled psyrat_data');
            testCase.verifyError(@() psyrat_relsummary('psyrat_data', pd, ...
                'analysys', 'sing', 'depcutoff', 0.30, 'meascutoff', 2, ...
                'depcentmeas', 1), 'varargin:noanalysistype', ...
                '(c) a misspelled analysis');
        end

        %---- positive controls: what the check must NOT stop ---------------

        function testStringScalarNameIsRefused(testCase)
            %A name written in double quotes is a string scalar. The lookups
            %compare char with the cells of varargin, which does not match a
            %string, so such a name was ignored and the default used. It must
            %be refused like a misspelling.
            pd = PsyRATTestDataFactory.makeICRelDataMultiGroupEvent();
            testCase.verifyError(@() psyrat_relsummary('psyrat_data', pd, ...
                'analysis', 'sing', 'depcutoff', .8, 'meascutoff', 2, ...
                'depcentmeas', 1, "gcoeff", 2), 'varargin:unknownOption');
        end

        function testMixedCaseNamesRunAndMatchLowerCase(testCase)
            %Option names are matched without regard to case, as the lookups
            %themselves are, so every one of the 14 names spelled correctly
            %in mixed case must run and give exactly the lower-case result.
            %LIMIT: several of the names are passed at their default value,
            %so for those equality shows only that the name is not refused;
            %the GCOEFF check below is the one that shows a value is read.
            %The three calls between them use all 14 names; 'analysis'
            %stays lower case because its lookup is case-sensitive.

            %one-facet: psyrat_data, interactive, depcutoff, meascutoff,
            %depcentmeas, gcoeff, diffgcoeff, CI
            pd = localSingData();
            lower1 = psyrat_relsummary('psyrat_data', pd, 'analysis', 'sing', ...
                'depcutoff', 0.30, 'meascutoff', 2, 'depcentmeas', 1, ...
                'gcoeff', 2, 'diffgcoeff', 1, 'CI', 0.90, 'interactive', false);
            mixed1 = psyrat_relsummary('PSYRAT_DATA', pd, 'analysis', 'sing', ...
                'DEPCUTOFF', 0.30, 'MeasCutoff', 2, 'DepCentMeas', 1, ...
                'GCOEFF', 2, 'DiffGcoeff', 1, 'ci', 0.90, 'Interactive', false);
            %GCOEFF was read: the summary is the generalizability one
            testCase.verifyEqual(mixed1.relsummary.gcoeff, 2);
            testCase.verifyEqual(mixed1.relsummary, lower1.relsummary);

            %fixture sensitivity: on this fixture gcoeff changes the
            %published numbers, so the silent default that 'gcoef' used to
            %produce was a wrong number, not merely a wrong label
            dep1 = psyrat_relsummary('psyrat_data', pd, 'analysis', 'sing', ...
                'depcutoff', 0.30, 'meascutoff', 2, 'depcentmeas', 1, ...
                'gcoeff', 1, 'CI', 0.90, 'interactive', false);
            testCase.verifyNotEqual(lower1.relsummary.group(1).event(1).dep.m, ...
                dep1.relsummary.group(1).event(1).dep.m, ...
                'fixture: gcoeff 1 and 2 must give different coefficients');

            %subject-level test-retest: reltype, noccmode, nocc (the call
            %TestSummaryAndPresentationFunctions runs with the same fixture)
            pd = PsyRATTestDataFactory.makeTRTSSErrRelData();
            pd.proc = struct('interactive', false);
            lower2 = psyrat_relsummary('psyrat_data', pd, 'analysis', 'trt_sserr', ...
                'gcoeff', 1, 'reltype', 3, 'depcutoff', 0.01, 'meascutoff', 2, ...
                'CI', 0.95, 'noccmode', 2, 'nocc', 2);
            mixed2 = psyrat_relsummary('psyrat_data', pd, 'analysis', 'trt_sserr', ...
                'Gcoeff', 1, 'RELTYPE', 3, 'DepCutoff', 0.01, 'MEASCUTOFF', 2, ...
                'Ci', 0.95, 'NoccMode', 2, 'NOCC', 2);
            testCase.verifyEqual(mixed2.relsummary, lower2.relsummary);

            %test-retest: relcutoff, relcentmeas (a parallel-splits result
            %stored as 'trt', the fixture TestRelsummaryAnalysisKeyGuard
            %runs on this route)
            pd = PsyRATTestDataFactory.makeSplitsTRTRelDataWithDraws();
            pd.rel.analysis = 'trt';
            pd.rel.splits = 2;
            pd.proc.interactive = false;
            lower3 = psyrat_relsummary('psyrat_data', pd, 'analysis', 'trt', ...
                'gcoeff', 1, 'reltype', 3, 'relcutoff', 0.50, 'meascutoff', 2, ...
                'relcentmeas', 1, 'CI', 0.95);
            mixed3 = psyrat_relsummary('psyrat_data', pd, 'analysis', 'trt', ...
                'gcoeff', 1, 'Reltype', 3, 'RelCutoff', 0.50, 'meascutoff', 2, ...
                'RELCENTMEAS', 1, 'CI', 0.95);
            testCase.verifyEqual(mixed3.relsummary, lower3.relsummary);
        end

        function testDiffgcoeffOnSingKeyIsAccepted(testCase)
            %The accepted list is global, not per key: psyrat_relfigures and
            %psyrat_criterionfigures pass 'diffgcoeff' on the 'sing' key,
            %where it is validated but not used. That call must still run,
            %and the summary must equal the one without diffgcoeff.
            pd = localSingData();
            with = psyrat_relsummary('psyrat_data', pd, 'analysis', 'sing', ...
                'depcutoff', 0.30, 'meascutoff', 2, 'depcentmeas', 1, ...
                'diffgcoeff', 1, 'CI', 0.95);
            without = psyrat_relsummary('psyrat_data', pd, 'analysis', 'sing', ...
                'depcutoff', 0.30, 'meascutoff', 2, 'depcentmeas', 1, ...
                'CI', 0.95);
            testCase.verifyEqual(with.relsummary, without.relsummary);
        end

    end
end

function pd = localSingData()
%The plain one-facet group-and-event fixture, run headless.
pd = PsyRATTestDataFactory.makeICRelDataMultiGroupEvent();
pd.proc = struct('interactive', false);
end

function err = localCatch(call)
%Run the call and return the error it raised, or [] if it returned.
err = [];
try
    call();
catch err
end
end
