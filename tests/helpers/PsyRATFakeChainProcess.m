classdef PsyRATFakeChainProcess < handle
    %PSYRATFAKECHAINPROCESS Test double for one MatlabStan chain process (processManager).
    %
    % psyrat_gamma_difftrt_wait reads, per chain, exactly the processManager
    % members below, and stops chains only through StanFit.stop(), which calls
    % stop() on the whole process array (StanFit.m:110-118). This double
    % implements that set and nothing else:
    %
    %   running    logical; processManager.get.running (processManager.m:424-430)
    %   exitValue  double, NaN while running; get.exitValue (processManager.m:432-438)
    %   stdout     cellstr of console lines; get.stdout (processManager.m:299-305)
    %   stop()     on an array: every element counts the call, and a running
    %              element stops with exit code 143 (SIGTERM), as a destroyed
    %              Java process would (processManager.m:411-422)
    %
    % A real StanFit (constructed with no arguments, so no CmdStan is needed)
    % holds an array of these in its public 'processes' property in the tests.

    properties
        id = ''
        running = true
        exitValue = NaN
        stdout = {}
        StopCalls = 0
    end

    methods (Static)
        function procs = make(n)
            %An array of N running chain processes named like MatlabStan's
            %chain CSVs (output-1.csv, output-2.csv, ...).
            procs = PsyRATFakeChainProcess.empty(1,0);
            for k = 1:n
                procs(k) = PsyRATFakeChainProcess();
                procs(k).id = sprintf('output-%d.csv',k);
            end
        end
    end

    methods
        function stop(self)
            for k = 1:numel(self)
                self(k).StopCalls = self(k).StopCalls + 1;
                if self(k).running
                    self(k).running = false;
                    self(k).exitValue = 143;
                end
            end
        end
    end
end
