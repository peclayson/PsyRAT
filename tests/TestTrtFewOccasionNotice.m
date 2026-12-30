classdef TestTrtFewOccasionNotice < PsyRATTestBase
    %G154: the Gaussian test-retest paths print one notice when a run
    %has fewer than five occasions. The occasion SD (sig_occ) has as many
    %levels as there are occasions, so with few occasions its posterior can
    %depend strongly on its priors.trt scale. The trial x occasion SD has many
    %more levels and is not named. The native fitlme engine already warns in this situation
    %(PsyRAT:fitlmeTrtFewOccasions); before this ticket the CmdStan paths
    %printed nothing comparable.
    %
    %The notice sits in three case blocks of psyrat_computevarcomp that take
    %the occasion prior from priors.trt (the dynamic test-retest designs take
    %it too and do not print the notice; that is a scope choice): the static test-retest model (analysis
    %5), the subject-level test-retest model (25) and the nonparallel splits
    %test-retest model (24). It is a console line (fprintf), not a warning.
    %
    %How the code is reached without CmdStan: the PSYRAT_EMIT_MODEL_FILE hook
    %in psyrat_run_stan (the one TestStanModelSnapshots uses) writes the model
    %text and stops with PsyRAT:emitModelOnly before any CmdStan call. The
    %notice is printed before the event/group loop, so it is in the captured
    %console output by the time the hook stops the run. PSYRAT_EMIT_NATIVE_FILE
    %is set as well, so the native design key the case site passed is recorded
    %and each test can confirm which case block it reached.
    %
    %Limit: the hook stops the run inside the first event/group chunk, so these
    %tests cannot observe a second chunk. "Once per run" across several chunks
    %rests on the block's position before the loop, not on an execution here.
    %
    %RED on the old code: the tests that expect the notice find it zero times.
    %The five-occasion and gamma tests are controls that held before the fix
    %and must still hold.

    methods (Test)
        function testTwoOccasionsPrintsNoticeOnce(testCase)
            % Static test-retest model (analysis 5), default priors.
            [console, key] = localRunToSampler(testCase, ...
                localTrtTable(2, false), {'sserrvar', 1});
            testCase.verifyEqual(key, 'trt', ...
                'harness: the run did not reach the static test-retest case');
            localVerifyNotice(testCase, console, 2, 5, 1);
        end

        function testFiveOccasionsPrintsNoNotice(testCase)
            % Control: five occasions is at the threshold, so no notice.
            [console, key] = localRunToSampler(testCase, ...
                localTrtTable(5, false), {'sserrvar', 1});
            testCase.verifyEqual(key, 'trt', ...
                'harness: the run did not reach the static test-retest case');
            testCase.verifyEqual(localNoticeCount(console), 0, ...
                'the notice was printed for a run with five occasions');
        end

        function testNoticeReportsThePriorsInUse(testCase)
            % The scales are read from the priors struct the run uses, not
            % written into the message, so a custom prior set shows its own
            % values.
            pr = psyrat_default_priors;
            pr.trt.sig_occ = 2.5;
            pr.trt.sig_trlxocc = 0.5;
            [console, key] = localRunToSampler(testCase, ...
                localTrtTable(2, false), {'sserrvar', 1, 'priors', pr});
            testCase.verifyEqual(key, 'trt', ...
                'harness: the run did not reach the static test-retest case');
            localVerifyNotice(testCase, console, 2, 2.5, 0.5);
        end

        function testSubjectLevelTwoOccasionsPrintsNoticeOnce(testCase)
            % Subject-level test-retest model (analysis 25). Its case site
            % passes an empty native key (CmdStan only).
            [console, key] = localRunToSampler(testCase, ...
                localTrtTable(2, false), {'sserrvar', 2});
            testCase.verifyEqual(key, '', ...
                'harness: the run did not reach the subject-level test-retest case');
            localVerifyNotice(testCase, console, 2, 5, 1);
        end

        function testNonparallelSplitsTwoOccasionsPrintsNoticeOnce(testCase)
            % Nonparallel splits test-retest model (analysis 24).
            [console, key] = localRunToSampler(testCase, ...
                localTrtTable(2, true), {'sserrvar', 1, 'splits', 3});
            testCase.verifyEqual(key, 'splits_trt', ...
                'harness: the run did not reach the splits test-retest case');
            localVerifyNotice(testCase, console, 2, 5, 1);
        end

        function testGammaTwoOccasionsPrintsNoNotice(testCase)
            % Control: the gamma test-retest builder takes its SD priors from
            % priors.gamma, so the notice, which names priors.trt values, is
            % not printed for the gamma family.
            [console, key] = localRunToSampler(testCase, ...
                localTrtTable(2, false), {'sserrvar', 1, 'family', 'gamma'});
            testCase.verifyEqual(key, 'trt', ...
                'harness: the run did not reach the static test-retest case');
            testCase.verifyEqual(localNoticeCount(console), 0, ...
                'the notice was printed for a gamma-family run');
        end
    end
end

function [console, key] = localRunToSampler(testCase, tbl, extra)
% Run psyrat_computevarcomp up to the sampler call and return the console
% output and the native design key the case site passed. The emit hook stops
% the run with PsyRAT:emitModelOnly before any CmdStan call; that identifier
% is asserted, so a run that failed earlier cannot pass as "no notice".
modelFile = [tempname '.stan'];
nativeFile = [tempname '.nativekey'];
outdir = tempname;
mkdir(outdir);
setenv('PSYRAT_EMIT_MODEL_FILE', modelFile);
setenv('PSYRAT_EMIT_NATIVE_FILE', nativeFile);
testCase.addTeardown(@() setenv('PSYRAT_EMIT_MODEL_FILE', ''));
testCase.addTeardown(@() setenv('PSYRAT_EMIT_NATIVE_FILE', ''));
testCase.addTeardown(@() localDeleteIfExists(modelFile));
testCase.addTeardown(@() localDeleteIfExists(nativeFile));
testCase.addTeardown(@() rmdir(outdir, 's'));

% cmdstanoutdir points at a scratch folder so nothing is written to the
% default CmdStan output folder.
args = [{'data', tbl, 'chains', 1, 'warmup', 1, 'sampling', 1, ...
    'seed', 12345, 'showgui', 0, 'verbose', 1, 'cmdstanoutdir', outdir, ...
    'diffest', 1, 'diffwpcov', 1, 'diffrescor', 1}, extra];
callEngine = @() localCallEngine(args); %#ok<NASGU> used inside evalc
[console, errId] = evalc('callEngine()');

testCase.assertEqual(errId, 'PsyRAT:emitModelOnly', ...
    'harness: the run did not reach the sampler call');
testCase.assertTrue(isfile(nativeFile), ...
    'harness: the native-key file was not written');
key = fileread(nativeFile);
if isempty(key)
    key = '';   % normalize 1x0 vs 0x0 char
end
end

function errId = localCallEngine(args)
% Call the engine and return the identifier of the error that stopped it
% ('' if it returned, which the emit hook should make impossible).
errId = '';
try
    psyrat_computevarcomp(args{:});
catch err
    errId = err.identifier;
end
end

function localVerifyNotice(testCase, console, nocc, sigOcc, ~)
% The notice appears exactly once and names the occasion count, the sig_occ
% prior with the scale in use, and the documentation file. It must not name
% the trial x occasion prior, whose SD is not limited by the occasion count.
testCase.verifyEqual(localNoticeCount(console), 1, ...
    'expected the few-occasion notice exactly once');
testCase.verifyTrue(contains(console, ...
    sprintf('this test-retest run has %d occasion level(s)', nocc)), ...
    'the notice does not state the number of occasions');
testCase.verifyTrue(contains(console, ...
    sprintf('sig_occ ~ cauchy(0, %g)', sigOcc)), ...
    'the notice does not name the sig_occ prior in use');
testCase.verifyFalse(contains(console, 'sig_trlxocc'), ...
    'the notice must not name the trial x occasion prior');
testCase.verifyTrue(contains(console, ...
    'documentation/priors_and_sensitivity.md'), ...
    'the notice does not point to the priors documentation');
end

function n = localNoticeCount(console)
% Number of times the notice's opening phrase appears in the console output.
n = numel(strfind(console, 'Note: this test-retest run has'));
end

function tbl = localTrtTable(nocc, withWeight)
% Deterministic long-format test-retest table: 6 participants x nocc
% occasions x 4 rows each, with strictly positive scores so the same table
% serves the gamma control. withWeight adds an items-per-split (n_i) column,
% named weight as the engine expects, with varying values for the
% nonparallel splits design. The values are arbitrary: the run stops before
% estimation.
nsub = 6; nrow = 4;
ids = {}; meas = []; tm = {}; weight = []; w = 0;
for s = 1:nsub
    for o = 1:nocc
        for k = 1:nrow
            ids{end+1, 1} = sprintf('s%d', s); %#ok<AGROW>
            tm{end+1, 1} = sprintf('t%d', o); %#ok<AGROW>
            meas(end+1, 1) = 1 + 0.1 * k + 0.3 * o + 0.5 * s; %#ok<AGROW>
            weight(end+1, 1) = 8 + 4 * mod(w, 7); %#ok<AGROW>
            w = w + 1;
        end
    end
end
tbl = table(ids, meas, tm, 'VariableNames', {'id', 'meas', 'time'});
if withWeight
    tbl.weight = weight;
end
end

function localDeleteIfExists(f)
if isfile(f)
    delete(f);
end
end
