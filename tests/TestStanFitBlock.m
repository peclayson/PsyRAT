classdef TestStanFitBlock < PsyRATTestBase
    % The wait of the bundled MatlabStan for its chains (StanFit.block, G211).
    %
    % Before patch level 10 the wait ended only when the draws of every chain
    % were loaded. It never looked at the chain processes. A chain that crashed
    % is never loaded, so the wait had no end, and a chain that was ended by
    % hand (exit code 143) was loaded with the draws it had by then.
    %
    % No CmdStan is needed. The chains are the fake processes of the other wait
    % tests, and one test starts two small shell processes. In every test a
    % timer marks all chains as loaded after 20 seconds, so that code that
    % would wait without end fails the test and does not hang it.

    methods (Test)

        function testAChainThatEndsWithACodeOtherThanZeroStopsTheFit(testCase)
            for code = [1 137 143 -1 -1073741515]   % the last: a missing DLL on Windows
                [fit, procs] = localFit(3);
                localEnd(procs(1), 0); fit.loaded(1) = 1;
                localEnd(procs(2), code);
                procs(2).stdout = {'Iteration:    1 / 3000'; ''; 'Iteration:  100 / 3000'};
                err = localCaught(fit);
                testCase.assertNotEmpty(err, sprintf('code %d was not noticed', code));
                testCase.verifyEqual(err.identifier, 'StanFit:chainFailed');
                hints = {'operating system', 'job scheduler'};
                testCase.verifyEqual([contains(err.message, hints{1}), ...
                    contains(err.message, hints{2})], code == [137 143], err.message);
                for part = {'chain 2 of 3', sprintf('exit code %d', code), 'Iteration:  100 / 3000'}
                    testCase.verifySubstring(err.message, part{1});
                end
                testCase.verifyFalse(any([procs.running]), 'the other chains must be stopped');
            end
        end

        function testTheDrawsOfAChainEndedByHandAreNotUsed(testCase)
            % MatlabStan loads the partial draws of a chain that ended with 143,
            % so every chain counts as loaded here.
            [fit, procs] = localFit(3);
            localEnd(procs, [0 143 0]);
            fit.loaded(:) = 1;
            err = localCaught(fit);
            testCase.assertNotEmpty(err, 'partial draws were accepted');
            testCase.verifyEqual(err.identifier, 'StanFit:chainFailed');
            testCase.verifySubstring(err.message, 'ended from outside');
        end

        function testAChainThatIsNeverLoadedStopsTheFit(testCase)
            % A chain can end well and still not be loaded, for instance when
            % its draw file cannot be read. The limit is 300 s; .3 s here.
            [fit, procs] = localFit(2);
            localEnd(procs(1), 0);
            err = localCaught(fit, 0.3);
            testCase.assertNotEmpty(err);
            testCase.verifyEqual(err.identifier, 'StanFit:chainFailed');
            testCase.verifySubstring(err.message, 'chain 1 of 2');
            testCase.verifySubstring(err.message, 'not loaded');
            testCase.verifyFalse(any([procs.running]));
        end

        function testHealthyChainsAreWaitedFor(testCase)
            % Three chains end and load one after the other. In all this takes
            % longer than the limit for loading, which starts anew at each step.
            [fit, procs] = localFit(3);
            steps = {@() localEnd(procs(2),0), @() localLoad(fit,2), @() localEnd(procs(1),0), ...
                @() localLoad(fit,1), @() localEnd(procs(3),0), @() localLoad(fit,3)};
            clock = timer('ExecutionMode', 'fixedRate', 'Period', 0.2, 'StartDelay', 0.2, ...
                'TasksToExecute', numel(steps), 'TimerFcn', @(t,~) steps{t.TasksExecuted}());
            tidy = onCleanup(@() delete(clock));
            start(clock); started = tic;
            err = localCaught(fit, 0.6);
            testCase.verifyEmpty(err);
            testCase.verifyGreaterThan(toc(started), 1.1, 'the wait must last until the last chain is loaded');
            testCase.verifyEqual([procs.StopCalls], [0 0 0], 'a healthy fit must not be stopped');
        end

        function testRealProcesses(testCase)
            % The exit code and the last lines come from real processes, and
            % nothing is read for a chain that the wait itself has stopped.
            testCase.assumeFalse(ispc, 'uses the shell of macOS and Linux');
            folder = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
            commands = {'sleep 30', 'echo last words; exit 3'};
            for k = 1:2
                procs(k) = processManager('id', sprintf('output-%d.csv', k), ...
                    'command', {'sh', '-c', commands{k}}, 'workingDir', folder, ...
                    'printStdout', false, 'keepStdout', true, 'pollInterval', 0.2, ...
                    'autoStart', false); %#ok<AGROW>
            end
            fit = StanFit('processes', procs, 'output_file', ...
                fullfile(folder, {'output-1.csv', 'output-2.csv'}));
            fit.model = struct('working_dir', folder, 'method', 'sample', 'inc_warmup', false);
            procs.start();
            [shown, err] = localShown(fit);
            testCase.assertNotEmpty(err);
            testCase.verifyEqual(err.identifier, 'StanFit:chainFailed', err.message);
            testCase.verifySubstring(err.message, 'chain 2 of 2');
            testCase.verifySubstring(err.message, 'exit code 3');
            testCase.verifySubstring(err.message, 'last words');
            testCase.verifyFalse(any([procs.running]));
            testCase.verifyFalse(contains(shown, 'Error'), shown);
        end
    end
end

function [fit, procs] = localFit(n)
%A real StanFit with n fake chain processes that are running.
saved = rng;             %the constructor of StanFit seeds the random stream
fit = StanFit();
rng(saved);
procs = PsyRATFakeChainProcess.make(n);
fit.processes = procs;
fit.output_file = {procs.id};
fit.loaded = nan(1, n);
end

function localEnd(procs, codes)
for k = 1:numel(procs)
    procs(k).running = false;
    procs(k).exitValue = codes(k);
end
end

function localLoad(fit, k)
fit.loaded(k) = 1;
end

function err = localCaught(fit, varargin)
%The error of fit.block, or empty when it returns.
rescue = timer('StartDelay', 20, 'TimerFcn', @(~,~) localLoad(fit, 1:numel(fit.loaded)));
tidy = onCleanup(@() delete(rescue));
start(rescue);
err = [];
try
    fit.block(varargin{:});
catch err
end
end

function [shown, err] = localShown(fit) %#ok<INUSD>
%The error of fit.block and what is printed in the second after it, while the
%callbacks of the stopped processes run.
err = []; %#ok<NASGU>
shown = evalc('err = localCaught(fit); pause(1);');
end
