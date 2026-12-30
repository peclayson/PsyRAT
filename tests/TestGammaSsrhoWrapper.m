classdef TestGammaSsrhoWrapper < PsyRATTestBase
    % How the estimation wrapper ends a Gamma design 21 run.
    %
    % WHAT IS PINNED
    % Gamma design 21 has a frozen estimator with one numerical retry of its
    % own, which the engine applies (psyrat_gamma_ssrho_fit). The wrapper
    % (psyrat_computevarcompwarp) must therefore
    %   1. never refit a Gamma 21 result, whatever the early-workflow
    %      R-hat/ESS check says (other designs are refitted up to four times
    %      in a scripted run);
    %   2. decide whether there is a result to keep from the design's own
    %      stage record (REL.out.ssrho{k}.status) and not from the
    %      early-workflow check;
    %   3. leave the verdict of the early-workflow check as psyrat_checkconv
    %      stored it, so that the saved result shows both;
    %   4. when the stages failed, raise 'psyrat:modelDidNotConverge' in batch
    %      mode with the stage rule's reason, and otherwise save the record
    %      with a notice that does not speak of a declined rerun.
    % The first three tests call psyrat_gamma_ssrho_norerun directly. The
    % others run the REAL wrapper.
    %
    % HOW THE WRAPPER TESTS AVOID A REAL FIT
    % As in TestWarpNonConvergenceMessage: a stub psyrat_computevarcomp is
    % written to a temporary folder placed first on the path. It returns a
    % fixed result and counts its calls in the base workspace. The REAL
    % psyrat_checkconv judges the result's convergence table. No CmdStan and
    % no sampling; every file lives under folders this class creates and
    % removes. The stored stage records are stand-ins with only the fields
    % the wrapper reads (status and message), so these tests say nothing
    % about the estimator. They say which path the wrapper took.
    %
    % SPDX-License-Identifier: GPL-3.0-or-later

    methods (Test)

        function testOtherDesignsAreReturnedUntouched(t)
            % A result without out.ssrho: the refit decision made so far
            % comes back as it went in, there is no Gamma 21 record, and
            % nothing is printed.
            rel = localRel('pass');
            for incoming = {[], 0, 1}
                [text, rerun, g21] = evalc('psyrat_gamma_ssrho_norerun(rel, incoming{1})');
                t.verifyEqual(rerun, incoming{1});
                t.verifyEmpty(g21);
                t.verifyEmpty(text, 'nothing is printed for another design');
            end
            % Carriers that are not a result at all.
            for other = {[], 'text', struct('out', 5), struct('analysis', 'ic')}
                [~, rerun, g21] = evalc('psyrat_gamma_ssrho_norerun(other{1}, 1)');
                t.verifyEqual(rerun, 1);
                t.verifyEmpty(g21);
            end
        end

        function testACompleteResultIsNeverRefitted(t)
            % Whatever decision came in, and whatever the early-workflow
            % check said, a complete Gamma 21 result is not refitted and is
            % not marked as failed.
            for check = {'pass', 'fail'}
                rel = psyrat_checkconv(localGamma21(check{1}, 'complete'));
                for incoming = {[], 1}
                    [text, rerun, g21] = evalc('psyrat_gamma_ssrho_norerun(rel, incoming{1})');
                    t.verifyEqual(rerun, 0, 'the wrapper''s do-not-refit value');
                    t.verifyFalse(g21.failed);
                    t.verifyEmpty(g21.message);
                    t.verifySubstring(text, 'all three stages completed');
                end
            end
            % Both verdicts are printed as they are.
            rel = psyrat_checkconv(localGamma21('pass', 'complete'));
            text = evalc('psyrat_gamma_ssrho_norerun(rel, [])');
            t.verifySubstring(text, 'Early-workflow Rhat/ESS check: passed');
            rel = psyrat_checkconv(localGamma21('fail', 'complete'));
            text = evalc('psyrat_gamma_ssrho_norerun(rel, [])');
            t.verifySubstring(text, 'Early-workflow Rhat/ESS check: failed');
        end

        function testAFailedStageCarriesItsReason(t)
            % The reason comes from the stored stage record.
            rel = psyrat_checkconv(localGamma21('pass', 'margins_failed'));
            [text, rerun, g21] = evalc('psyrat_gamma_ssrho_norerun(rel, [])');
            t.verifyEqual(rerun, 0, 'a failed Gamma 21 run is not refitted either');
            t.verifyTrue(g21.failed);
            t.verifySubstring(g21.message, 'Gamma analysis 21 produced no result.');
            t.verifySubstring(g21.message, 'REASON-margins_failed');
            t.verifySubstring(g21.advice, 'never refitted automatically');
            t.verifySubstring(text, 'REASON-margins_failed');
            t.verifySubstring(text, 'Early-workflow Rhat/ESS check: passed', ...
                'the early-workflow verdict is reported as it is, also beside a failed stage');

            % A record without a status is not complete.
            rel.out.ssrho = {struct('message', '')};
            [~, ~, g21] = evalc('psyrat_gamma_ssrho_norerun(rel, [])');
            t.verifyTrue(g21.failed);
            t.verifySubstring(g21.message, 'could not be read');

            % No record at all is not complete.
            rel.out.ssrho = {};
            [~, ~, g21] = evalc('psyrat_gamma_ssrho_norerun(rel, [])');
            t.verifyTrue(g21.failed);
            t.verifySubstring(g21.message, 'No stage record was stored');

            % Every stratum must be complete; one failed stratum fails the run.
            rel.out.ssrho = {localRecord('complete'), localRecord('conditional_failed')};
            [~, ~, g21] = evalc('psyrat_gamma_ssrho_norerun(rel, [])');
            t.verifyTrue(g21.failed);
            t.verifySubstring(g21.message, 'REASON-conditional_failed');
            rel.out.ssrho = {localRecord('complete'), localRecord('complete')};
            [~, ~, g21] = evalc('psyrat_gamma_ssrho_norerun(rel, [])');
            t.verifyFalse(g21.failed);

            % The same reason in two strata is said once; different reasons
            % are all said, in the order of the strata.
            rel.out.ssrho = {localRecord('margins_failed'), localRecord('margins_failed')};
            [~, ~, g21] = evalc('psyrat_gamma_ssrho_norerun(rel, [])');
            t.verifyEqual(numel(strfind(g21.message, 'REASON-margins_failed')), 1);
            rel.out.ssrho = {localRecord('conditional_failed'), localRecord('margins_failed')};
            [~, ~, g21] = evalc('psyrat_gamma_ssrho_norerun(rel, [])');
            t.verifySubstring(g21.message, 'REASON-conditional_failed. REASON-margins_failed.');

            % A record stored as a struct (not in a cell) is read the same way.
            rel.out.ssrho = localRecord('margins_failed');
            [~, ~, g21] = evalc('psyrat_gamma_ssrho_norerun(rel, [])');
            t.verifyTrue(g21.failed);
        end

        function testTheHelperDrivesTheRerunLoopOfAnotherDesign(t)
            % Positive control of the stub engine used below: a design
            % without a Gamma 21 record that fails the early-workflow check
            % is still fitted five times and then raises.
            out = localRunWrapper(t, localRel('fail'), true, 1);
            t.assertNotEmpty(out.ME);
            t.verifyEqual(out.ME.identifier, 'psyrat:modelDidNotConverge');
            t.verifyEqual(out.ncalls, 5, 'one fit plus four automatic reruns');
            t.verifySubstring(out.ME.message, 'increase warmup/sampling iterations');
            t.verifyEmpty(out.saved);
        end

        function testWrapperKeepsACompleteResultAfterOneFit(t)
            out = localRunWrapper(t, localGamma21('pass', 'complete'), true, 1);
            t.verifyEmpty(out.ME, 'a complete Gamma 21 result is saved');
            t.verifyEqual(out.ncalls, 1);
            t.assertNotEmpty(out.saved, 'the result file exists');
            t.verifyEqual(out.saved.rel.out.conv.converged, 1);
            t.verifyEqual(out.saved.rel.out.ssrho{1}.status, 'complete');
        end

        function testWrapperKeepsACompleteResultWhoseEarlyCheckFailed(t)
            % The stage rule decides. The early-workflow check failed, and
            % for another design that means four reruns and an error.
            out = localRunWrapper(t, localGamma21('fail', 'complete'), true, 1);
            t.verifyEmpty(out.ME, 'the stage rule decides whether a Gamma 21 result exists');
            t.verifyEqual(out.ncalls, 1, 'Gamma 21 is never refitted by the wrapper');
            t.assertNotEmpty(out.saved);
            t.verifyEqual(out.saved.rel.out.conv.converged, 0, ...
                'the early-workflow verdict is saved as psyrat_checkconv set it');
            t.verifyEqual(out.saved.rel.out.conv.invalid, {'sig_id'});
            t.verifySubstring(out.text, 'Early-workflow Rhat/ESS check: failed');
            t.verifyFalse(contains(out.text, 'rerun was declined'));
            t.verifyFalse(contains(out.text, 'automatically rerunning'));
        end

        function testWrapperRaisesForAFailedStageInBatchMode(t)
            % Also when the early-workflow check passed: there is no result.
            for check = {'pass', 'fail'}
                out = localRunWrapper(t, localGamma21(check{1}, 'margins_failed'), true, 1);
                t.assertNotEmpty(out.ME, 'a failed stage raises in batch mode');
                t.verifyEqual(out.ME.identifier, 'psyrat:modelDidNotConverge');
                t.verifyEqual(out.ncalls, 1, 'a failed Gamma 21 run is not refitted');
                t.verifyEmpty(out.saved, 'nothing is saved on this path');
                msg = out.ME.message;
                t.verifySubstring(msg, 'Estimation diagnostic check failed for measurement ''meas''.');
                t.verifySubstring(msg, 'Gamma analysis 21 produced no result.');
                t.verifySubstring(msg, 'REASON-margins_failed');
                t.verifySubstring(msg, 'never refitted automatically');
                t.verifyFalse(contains(msg, 'increase warmup/sampling iterations and'), ...
                    'the generic advice does not apply to this design');
                t.verifyFalse(contains(msg, 'no individual parameter was listed'), ...
                    'the message gives the stage rule''s reason, not the early-workflow list');
                t.verifyFalse(contains(msg, 'sig_id'));
            end
        end

        function testWrapperSavesTheRecordOfAFailedStageOutsideBatchMode(t)
            out = localRunWrapper(t, localGamma21('pass', 'conditional_failed'), false, 1);
            t.verifyEmpty(out.ME);
            t.verifyEqual(out.ncalls, 1);
            t.assertNotEmpty(out.saved, 'the record of the attempts is saved');
            t.verifyEqual(out.saved.rel.out.ssrho{1}.status, 'conditional_failed');
            t.verifyEqual(out.saved.rel.out.conv.converged, 1, ...
                'the early-workflow verdict is not rewritten to match the stage rule');
            t.verifySubstring(out.text, 'REASON-conditional_failed');
            t.verifySubstring(out.text, 'holds no participant G or D');
            t.verifyFalse(contains(out.text, 'rerun was declined'), ...
                'no rerun was offered for this design');
        end

        function testTracePlotNoteDoesNotClaimARerunLoop(t)
            % With trace plots requested, the note for the dynamic family
            % says that the run loop reruns until the check passes. That is
            % not true of Gamma 21, complete or not.
            out = localRunWrapper(t, localGamma21('fail', 'complete'), true, 2);
            t.verifyEmpty(out.ME);
            t.verifySubstring(out.text, 'Trace plots are not currently rendered');
            t.verifyFalse(contains(out.text, 'the run loop reruns'));
            t.verifyFalse(contains(out.text, 'early-workflow check passed'));
        end

        function testDivergenceAdviceNamesOnlySettingsTheAnalysisAccepts(t)
            % Gamma 21 refuses an Adapt delta, so neither the console warning nor
            % the notice of the results window may suggest one. For another design
            % both still do.
            rels = {localRel('pass'), localGamma21('pass', 'complete')};
            for k = 1:2
                rels{k}.out.conv.data{1}{1, 4} = 3;   % the fit's divergent transitions
                out = localRunWrapper(t, rels{k}, true, 1);
                t.assertEmpty(out.ME);
                notice = psyrat_convergence_notice(out.saved.rel);
                for text = {out.text, notice}
                    t.verifySubstring(text{1}, '3 divergent transition(s)');
                    t.verifySubstring(text{1}, 'more warmup iterations');
                    t.verifyEqual(contains(text{1}, 'Adapt delta'), k == 1, text{1});
                end
            end
        end

    end
end

%--------------------------------------------------------------------------
function rel = localRel(check)
%The smallest engine result the wrapper and the real psyrat_checkconv read.
%check 'pass': every row passes the early-workflow check. 'fail': 'sig_id'
%fails it on R-hat (1.37 is not below 1.1) and ESS (23.5 is below 40).
tbl = {'name', 'n_eff', 'r_hat'; 'mu', 812, 1.002};
if strcmp(check, 'fail')
    tbl(end + 1, :) = {'sig_id', 23.5, 1.37};
end
rel = struct();
rel.analysis = 'ic';
rel.nchains = 4;
rel.out = struct();
rel.out.conv = struct();
rel.out.conv.data = {tbl};
end

function rel = localGamma21(check, status)
%A stand-in Gamma 21 result: the convergence table of localRel and one
%stage record with the given status.
rel = localRel(check);
rel.analysis = 'ic_diff_dynrel_sserrvar_rho';
rel.family = 'gamma';
rel.out.ssrho = {localRecord(status)};
end

function r = localRecord(status)
r = struct('status', status, 'message', '');
if ~strcmp(status, 'complete')
    r.message = ['REASON-' status '.'];
end
end

function out = localRunWrapper(testCase, rel, batchmode, traceplots)
%Runs the REAL wrapper against the stub engine. Returns the error it raised
%([] when none), the number of engine calls, what it printed, and the saved
%psyrat_data ([] when no result file was written).
mockDir = tempname;
mkdir(mockDir);
fid = fopen(fullfile(mockDir, 'psyrat_computevarcomp.m'), 'w');
fprintf(fid, [ ...
    'function REL = psyrat_computevarcomp(varargin)\n' ...
    'n = evalin(''base'', ''PSYRAT_TEST_G21_CALLS'');\n' ...
    'assignin(''base'', ''PSYRAT_TEST_G21_CALLS'', n + 1);\n' ...
    'REL = evalin(''base'', ''PSYRAT_TEST_G21_REL'');\n' ...
    'end\n']);
fclose(fid);
%Teardowns run last-in first-out: clear the base variables, take the stub
%off the path, then delete the folders.
testCase.addTeardown(@() localRemoveDir(mockDir));
testCase.addTeardown(@() rmpath(mockDir));
testCase.addTeardown(@() evalin('base', 'clear PSYRAT_TEST_G21_CALLS PSYRAT_TEST_G21_REL'));
addpath(mockDir, '-begin');
clear psyrat_computevarcomp;

saveDir = tempname;
mkdir(saveDir);
testCase.addTeardown(@() localRemoveDir(saveDir));

assignin('base', 'PSYRAT_TEST_G21_CALLS', 0);
assignin('base', 'PSYRAT_TEST_G21_REL', rel);

prefs = psyrat_defaults();
prefs.proc.nchains = 4;
prefs.proc.nwarmup = 50;
prefs.proc.nsampling = 50;
prefs.proc.niter = 100;
prefs.proc.diffest = 1;
prefs.proc.dynrel = 1;
prefs.proc.traceplots = traceplots;

data = struct();
data.proc = struct();
data.proc.data = localOneFacetTable();
data.proc.savepath = saveDir;
data.proc.savename = 'gamma21.psyrat';
data.proc.measheader = 'meas';
data.proc.interactive = false;   %headless: never a dialog
data.proc.batchmode = batchmode;

out = struct('ME', [], 'ncalls', NaN, 'text', '', 'saved', []);
startdir = pwd;
try
    out.text = evalc('psyrat_computevarcompwarp(''psyrat_prefs'', prefs, ''psyrat_data'', data);');
catch caught
    out.ME = caught;
end
out.ncalls = evalin('base', 'PSYRAT_TEST_G21_CALLS');
testCase.verifyEqual(pwd, startdir, 'the working directory is restored');
file = fullfile(saveDir, 'gamma21.psyrat');
if exist(file, 'file') == 2
    loaded = load(file, '-mat');
    out.saved = loaded.psyrat_data;
end
end

function tbl = localOneFacetTable()
%Deterministic one-facet long table: 20 participants x 8 trials, enough for
%the shared preflight to pass. The stub engine never reads it.
ids = cell(160, 1);
meas = zeros(160, 1);
k = 0;
for s = 1:20
    for trial = 1:8
        k = k + 1;
        ids{k} = sprintf('s%02d', s);
        meas(k) = 5 + 0.1 * trial + 0.05 * s;
    end
end
tbl = table(ids, meas, 'VariableNames', {'id', 'meas'});
end

function localRemoveDir(d)
if exist(d, 'dir') == 7
    try, rmdir(d, 's'); catch, end
end
end
