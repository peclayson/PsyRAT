classdef TestGammaSsrhoWait < matlab.unittest.TestCase
    % Tests of psyrat_gamma_ssrho_wait, the wait for the CmdStan chains of
    % one marginal fit of Gamma design 21.
    %
    % No CmdStan runs. A real StanFit (constructed with no arguments) holds
    % fake chain processes (PsyRATFakeChainProcess), and a scripted clock
    % (PsyRATFakeWaitScript) decides when each chain exits, with which code,
    % and when MatlabStan's callback loads its draws. No real time passes.
    %
    % The rules under test follow the frozen worker
    % (worker.py of the frozen specification gamma21-freeze-v1, function margins): every
    % chain runs to completion; an exit code from 1 to 128 is a failed
    % attempt that the caller may retry; a chain ended from outside raises.
    %
    % SPDX-License-Identifier: GPL-3.0-or-later

    methods (Test)
        function testChainsThatFinishReturnTheirCodes(t)
            [fit, procs, script, opts] = localWaitFit(2);
            script.at(2, 'exit', 1, 0);
            script.at(3, 'load', 1);
            script.at(4, 'exit', 2, 0);
            script.at(5, 'load', 2);
            [exits, failure] = psyrat_gamma_ssrho_wait(fit, opts);
            t.verifyEqual(exits, [0 0]);
            t.verifyEqual(failure, '');
            t.verifyEqual([procs.StopCalls], [0 0]);
            % StanFit.block() tests this condition and returns at once.
            t.verifyEqual(sum(fit.loaded, 'omitnan'), numel(fit.loaded));
        end

        function testAnErrorExitIsReturnedOnceTheOtherChainsHaveFinished(t)
            % The failed chain is never loaded. The others run to the end
            % and are loaded before the function returns, so no load
            % callback of this fit can run after a retry has started.
            [fit, procs, script, opts] = localWaitFit(3);
            script.at(2, 'exit', 2, 1, {'Rejecting initial value:', 'Initialization failed.'});
            script.at(6, 'exit', 1, 0);
            script.at(7, 'load', 1);
            script.at(9, 'exit', 3, 0);
            script.at(10, 'load', 3);
            [exits, failure] = psyrat_gamma_ssrho_wait(fit, opts);
            t.verifyEqual(exits, [0 1 0]);
            t.verifyEqual([procs.StopCalls], [0 0 0], 'No chain was stopped.');
            t.verifyGreaterThanOrEqual(script.T, 10, 'The wait lasted until every chain had finished.');
            t.verifyEqual(fit.loaded([1 3]), [1 1]);
            t.verifySubstring(failure, 'chain 2');
            t.verifySubstring(failure, 'exited with code 1');
            t.verifySubstring(failure, 'Initialization failed.');
            t.verifyFalse(contains(failure, 'chain 1 '), 'Only the failed chain is named.');
        end

        function testEveryChainFailingIsReturnedWithEachCode(t)
            % 128 is the highest code that is the chain's own failure; 129
            % is the lowest signal code (the next test).
            [fit, ~, script, opts] = localWaitFit(3);
            script.at(2, 'exit', 1, 1);
            script.at(3, 'exit', 2, 70);
            script.at(4, 'exit', 3, 128);
            [exits, failure] = psyrat_gamma_ssrho_wait(fit, opts);
            t.verifyEqual(exits, [1 70 128]);
            t.verifySubstring(failure, 'chain 1 of the Gamma 21 marginal fit exited with code 1');
            t.verifySubstring(failure, 'chain 2 of the Gamma 21 marginal fit exited with code 70');
            t.verifySubstring(failure, 'chain 3 of the Gamma 21 marginal fit exited with code 128');
        end

        function testAChainEndedFromOutsideStopsTheRun(t)
            % 143 (SIGTERM), 137 (SIGKILL), 129 (the lowest signal code),
            % a negative code reported by the operating system, and a code
            % that is not a whole number (no process exits with one; it is
            % read as an interruption, not as the chain's own failure).
            for code = [143 137 129 -1073741819 1.5]
                label = sprintf('exit code %d', code);
                [fit, procs, script, opts] = localWaitFit(2);
                script.at(2, 'exit', 1, code, {'Iteration: 100 / 1250'});
                err = localCatch(@() psyrat_gamma_ssrho_wait(fit, opts));
                t.assertClass(err, 'MException', label);
                t.verifyEqual(err.identifier, 'psyrat_gamma_ssrho:chainInterrupted', label);
                t.verifySubstring(err.message, sprintf('exit code %d', code), label);
                t.verifySubstring(err.message, 'Iteration: 100 / 1250', label);
                t.verifyGreaterThan(procs(2).StopCalls, 0, [label ': the other chain was stopped']);
                t.verifyFalse(procs(2).running, label);
            end
        end

        function testALoadedChainThatWasStoppedIsStillAnInterruption(t)
            % MatlabStan loads a chain that exited with 143 as if it had
            % finished, although its file holds fewer draws than requested.
            [fit, ~, script, opts] = localWaitFit(2);
            script.at(2, 'exit', 1, 143);
            script.at(2, 'load', 1);
            script.at(4, 'exit', 2, 0);
            script.at(5, 'load', 2);
            t.verifyError(@() psyrat_gamma_ssrho_wait(fit, opts), 'psyrat_gamma_ssrho:chainInterrupted');
        end

        function testAFinishedChainThatIsNeverLoadedIsRaisedAfterTheGrace(t)
            % Chain 2 is still running when the grace of chain 1 runs out,
            % so it is stopped. (StanFit.stop() stops nothing when every
            % process has already stopped, StanFit.m:110-118.)
            [fit, procs, script, opts] = localWaitFit(2);
            script.at(2, 'exit', 1, 0);           % never loaded
            script.at(20, 'exit', 2, 0);
            err = localCatch(@() psyrat_gamma_ssrho_wait(fit, opts));
            t.assertClass(err, 'MException');
            t.verifyEqual(err.identifier, 'psyrat_gamma_ssrho:chainNotLoaded');
            t.verifySubstring(err.message, 'chain 1 ');
            t.verifyGreaterThan(script.T, 2 + opts.grace_seconds);
            t.verifyLessThan(script.T, 20);
            t.verifyEqual(procs(2).StopCalls, 1);
            t.verifyEqual(procs(2).exitValue, 143, 'chain 2 was stopped');
        end

        function testTheGraceRestartsWhileAnotherChainLoads(t)
            % Chain 1 stops at 2 s and loads at 7 s, more than the 3 s grace
            % after it stopped, but chain 2 loaded at 4 s, and loading
            % progress restarts the grace clock.
            [fit, ~, script, opts] = localWaitFit(2);
            script.at(2, 'exit', 1, 0);
            script.at(2, 'exit', 2, 0);
            script.at(4, 'load', 2);
            script.at(7, 'load', 1);
            [exits, failure] = psyrat_gamma_ssrho_wait(fit, opts);
            t.verifyEqual(exits, [0 0]);
            t.verifyEqual(failure, '');
        end

        function testARunningChainIsWaitedForWithoutALimit(t)
            [fit, ~, script, opts] = localWaitFit(2);
            script.at(1, 'exit', 1, 0);
            script.at(1, 'load', 1);
            script.at(40, 'exit', 2, 0);     % long after the 3 s grace
            script.at(41, 'load', 2);
            [exits, failure] = psyrat_gamma_ssrho_wait(fit, opts);
            t.verifyEqual(exits, [0 0]);
            t.verifyEqual(failure, '');
            t.verifyGreaterThanOrEqual(script.T, 41);
        end

        function testAnythingButAStanFitReturnsAtOnce(t)
            [exits, failure] = psyrat_gamma_ssrho_wait(struct('loaded', NaN, 'processes', []));
            t.verifyEqual(exits, []);
            t.verifyEqual(failure, '');
        end

        function testABadGraceIsRefused(t)
            [fit, ~, ~, opts] = localWaitFit(1);
            opts.grace_seconds = 0;
            t.verifyError(@() psyrat_gamma_ssrho_wait(fit, opts), 'psyrat_gamma_ssrho:waitOption');
        end
    end
end

function [fit, procs, script, opts] = localWaitFit(C)
%A real StanFit (no CmdStan: constructed with no arguments) whose public
%processes and loaded properties hold C fake running chains.
saved = rng;
fit = StanFit();
rng(saved);
procs = PsyRATFakeChainProcess.make(C);
fit.processes = procs;
fit.loaded = nan(1, C);
fit.output_file = arrayfun(@(k) sprintf('output-%d.csv', k), 1:C, 'UniformOutput', false);
script = PsyRATFakeWaitScript(fit, procs);
opts = struct('grace_seconds', 3, 'sleep_fcn', @() script.tick(), ...
    'now_fcn', @() script.clockSeconds());
end

function err = localCatch(fn)
%Run fn and return the MException it raised, or [] if none.
err = [];
try
    fn();
catch err
end
end
