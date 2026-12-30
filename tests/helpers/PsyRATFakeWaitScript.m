classdef PsyRATFakeWaitScript < handle
    %PSYRATFAKEWAITSCRIPT Scripted clock and sleep for psyrat_gamma_difftrt_wait tests.
    %
    % psyrat_gamma_difftrt_wait accepts opts.sleep_fcn and opts.now_fcn. This
    % object supplies both:
    %
    %   opts.sleep_fcn = @() script.tick();
    %   opts.now_fcn   = @() script.clockSeconds();
    %
    % Each tick advances a fake clock by Dt seconds and then applies every
    % scheduled event whose time has arrived, mutating the (real) StanFit and
    % the fake chain processes the way MatlabStan's timer callbacks and the
    % operating system would:
    %
    %   'load'  fit.loaded(chain) = 1     (StanFit.process_exit_success, StanFit.m:271)
    %   'exit'  process stops with the given exit code and console lines
    %
    % No real time passes, so a test of a 300-second grace period or a wall
    % cap runs in milliseconds. MaxTicks stops a broken wait from looping
    % forever inside the test runner.

    properties
        Fit                 % real StanFit whose 'loaded' the script sets
        Procs               % PsyRATFakeChainProcess array (same handles as Fit.processes)
        T = 0               % fake clock, seconds
        Dt = 1              % seconds per tick
        Ticks = 0           % number of sleeps the wait performed
        MaxTicks = 1000
        Events = struct('at',{},'type',{},'chain',{},'code',{},'stdout',{},'done',{})
        ClockReads = 0      % number of times the wait read the clock
        ClockEvents = struct('nth',{},'jump',{},'chain',{})
    end

    methods
        function self = PsyRATFakeWaitScript(fit,procs)
            self.Fit = fit;
            self.Procs = procs;
        end

        function at(self,when,type,chain,code,stdout)
            %Schedule an event. type is 'load' or 'exit'.
            if nargin < 5
                code = NaN;
            end
            if nargin < 6
                stdout = {};
            end
            self.Events(end+1) = struct('at',when,'type',type,'chain',chain, ...
                'code',code,'stdout',{stdout},'done',false);
        end

        function tick(self)
            self.Ticks = self.Ticks + 1;
            if self.Ticks > self.MaxTicks
                error('PsyRATFakeWaitScript:runaway', ...
                    'The wait slept %d times without returning or raising.',self.MaxTicks);
            end
            self.T = self.T + self.Dt;
            for k = 1:numel(self.Events)
                e = self.Events(k);
                if e.done || e.at > self.T
                    continue;
                end
                switch e.type
                    case 'load'
                        self.Fit.loaded(e.chain) = 1;
                    case 'exit'
                        self.Procs(e.chain).running = false;
                        self.Procs(e.chain).exitValue = e.code;
                        self.Procs(e.chain).stdout = e.stdout;
                    otherwise
                        error('PsyRATFakeWaitScript:badEvent','Unknown event type %s.',e.type);
                end
                self.Events(k).done = true;
            end
        end

        function onClockRead(self,nth,jump,chain)
            %On the NTH call of clockSeconds, first advance the clock by JUMP
            %seconds and mark CHAIN loaded, then return the new time. This
            %models a long chain-load callback that runs and completes
            %during the clock read, i.e. between the wait's clock read and
            %its read of fit.loaded only if the wait reads them in that order.
            self.ClockEvents(end+1) = struct('nth',nth,'jump',jump,'chain',chain);
        end

        function t = clockSeconds(self)
            self.ClockReads = self.ClockReads + 1;
            for k = 1:numel(self.ClockEvents)
                e = self.ClockEvents(k);
                if e.nth == self.ClockReads
                    self.T = self.T + e.jump;
                    self.Fit.loaded(e.chain) = 1;
                end
            end
            t = self.T;
        end
    end
end
