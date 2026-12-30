function psyrat_gamma_difftrt_wait(fit,opts)
%PSYRAT_GAMMA_DIFFTRT_WAIT Bounded wait for the CmdStan chains of a Gamma 15/16 fit.
%   PSYRAT_GAMMA_DIFFTRT_WAIT(FIT) waits until every chain of the MatlabStan
%   fit FIT has been loaded into memory, and returns. It is called just before
%   fit.block() in analyses 15 and 16 (Gamma family only); after a normal
%   return, fit.block() finds every chain loaded and only checks the exit
%   codes (it refuses 143, which this function accepts as loaded).
%
%   WHY IT EXISTS. In the bundled MatlabStan, a chain process that exits with
%   a code other than 0 or 143 reaches StanFit.process_exit_failure
%   (StanFit.m:293-303), which only prints a warning and never sets fit.loaded
%   for the chain. Up to patch level 9, StanFit.block() then waited forever.
%   Since level 10 it stops by itself (StanFit:chainFailed). This function
%   stays for the error names and texts of analyses 15 and 16 and for the
%   wall-clock cap. It also covers a chain that exits cleanly while the CSV
%   read inside the chain-load callback throws.
%
%   WHAT IT DOES, EACH PASS (one pass per 50 ms sleep):
%     1. If every chain is loaded (the exact condition block() tests:
%        sum(fit.loaded,'omitnan') == numel(fit.loaded)), return.
%     2. For each chain not yet loaded, read the chain process state
%        (fit.processes(c).running and .exitValue; processManager.m:424-438).
%        - A stopped process with an exit code other than 0 or 143 raises
%          psyrat:gammaDiffTrt:chainFailed at once. (0 is success; 143 is
%          SIGTERM, which StanFit itself treats as success, StanFit.m:166-168.
%          137 = 128 + 9 is SIGKILL; it can indicate an out-of-memory kill
%          by the operating system, among other causes, and it is a failure.)
%        - A stopped process with exit 0 or 143 that stays unloaded past a
%          grace period also raises psyrat:gammaDiffTrt:chainFailed. The
%          grace clock for a chain starts when this function first sees the
%          chain stopped-but-unloaded and restarts whenever the number of
%          loaded chains changes. The restart matters because a chain-load
%          callback reads a whole chain CSV (hundreds of MB at the reference
%          size), and while it runs this loop is not running; the change in
%          the loaded count is the evidence that loading is progressing.
%          Before raising, the chain's loaded flag is read once more.
%     3. If the development-only wall-clock cap has elapsed (counted from
%        the start of this call), raise psyrat:gammaDiffTrt:wallCap.
%     4. Sleep 50 ms with java.lang.Thread.sleep, the same primitive and
%        interval StanFit.block() uses, because chain loading
%        happens in timer callbacks and block() is the proven way to let
%        them run. (Whether a different primitive would service timers the
%        same way was not verified, so none is used.)
%
%   BEFORE ANY ERROR, the remaining chain processes are stopped with
%   fit.stop() (StanFit.m:110-118), which calls processManager.stop
%   (processManager.m:411-422) on every process. The error message names the
%   chain, its exit code, and the last lines of that chain's console output
%   (fit.processes(c).stdout; MatlabStan starts every sampling process with
%   keepStdout true, StanModel.m:787). The error propagates to the caller, so
%   a failed or capped run leaves nothing to save.
%     AFTER THE ERROR, MatlabStan's own callbacks keep running. Each stopped
%   process exits with 143, which StanFit treats as success, so its timer
%   callback reads that chain's partial CSV (StanFit.process_exit_success).
%   No result is written from this, but it is not free: at the reference
%   size a read can keep MATLAB busy for a long time after the error; on an
%   empty or very short file read_stan_csv can throw inside the callback
%   (fgetl returns -1 and l(1) fails, read_stan_csv.m:18-20), which MATLAB
%   reports as a timer-callback error; and if a new run is started at once
%   in the same CmdStan folder, a late callback could read that run's
%   output-<k>.csv. Wait until MATLAB is idle before starting another fit.
%
%   WALL-CLOCK CAP (development only). The environment variable
%   PSYRAT_GAMMA_DIFFTRT_WALLCAP_SECONDS, when set to a positive finite
%   number, is the cap in seconds. It applies PER STRATUM: it is measured
%   from the start of this call, which psyrat_computevarcomp makes once per
%   stratum right after the chains are launched (StanModel.sampling starts
%   the processes as its last action, StanModel.m:795-799), so compile time
%   is not counted and S strata can run for up to S times the cap. The
%   variable is read again for each stratum, so changing it mid-run takes
%   effect at the next stratum, and an invalid value set mid-run discards
%   the strata already fitted (the error ends the whole call). Unset or
%   empty (after trimming blanks) means no cap. Any other value
%   (nonnumeric, zero, negative, Inf, NaN, complex) raises
%   psyrat:gammaDiffTrt:badWallCap rather than silently running without a
%   cap; the chain processes are stopped first. With no cap, a chain that
%   stays alive but never finishes is waited for without end, exactly as
%   block() does today; only dead chains are bounded.
%
%   NOT A STANFIT. Anything that is not a StanFit with chain processes (for
%   example a PsyRATNativeFit from a native engine) returns at once without
%   reading the environment. Gamma 15/16 never reaches a native engine
%   (native_key is '' for the Gamma arm), so this is a guard, not a path.
%
%   PSYRAT_GAMMA_DIFFTRT_WAIT(FIT,OPTS) is the test seam. OPTS is a struct
%   whose optional fields replace the defaults:
%     grace_seconds - positive finite scalar, default 300.
%     sleep_fcn     - function handle called with no arguments in place of
%                     the 50 ms Java sleep.
%     now_fcn       - function handle returning elapsed seconds as a
%                     double, in place of the tic/toc clock started here.
%   Production code passes FIT only.
%
%   The caller's random stream is never touched. No state survives the call.
%
%   See also STANFIT, PSYRAT_GAMMA_DIFFTRT_CAPTURE.

% Copyright (C) 2016-2026 Peter E. Clayson
% SPDX-License-Identifier: GPL-3.0-or-later

%--- 0. Anything other than a StanFit with chain processes: nothing to wait for.
if ~isa(fit,'StanFit')
    return;
end
procs = fit.processes;
if isempty(procs)
    return;
end

%--- 1. Options (test seam) and the clock. --------------------------------
if nargin < 2 || isempty(opts)
    opts = struct();
end
grace = 300;   %seconds; see the header for why it is generous
if isfield(opts,'grace_seconds') && ~isempty(opts.grace_seconds)
    grace = opts.grace_seconds;
    if ~(isnumeric(grace) && isscalar(grace) && isreal(grace) && ...
            isfinite(grace) && grace > 0)
        error('psyrat:gammaDiffTrt:badOption', ...
            'opts.grace_seconds must be a positive finite scalar.');
    end
end
sleep_fcn = [];   %empty means the production Java sleep, called inline below
if isfield(opts,'sleep_fcn') && ~isempty(opts.sleep_fcn)
    sleep_fcn = opts.sleep_fcn;
end
if isfield(opts,'now_fcn') && ~isempty(opts.now_fcn)
    now_fcn = opts.now_fcn;
else
    t0 = tic;                    %private timer id; does not disturb other tic calls
    now_fcn = @() toc(t0);
end

%--- 2. Read and validate the development wall-clock cap. -----------------
%Validated before the first pass so a misconfiguration is reported the same
%way whether or not the chains happen to have finished already.
[cap,cap_text,cap_ok] = local_read_cap();
if ~cap_ok
    msg = sprintf(['The environment variable PSYRAT_GAMMA_DIFFTRT_WALLCAP_SECONDS ' ...
        'is set to ''%s'', which is not a positive finite number of seconds. ' ...
        'Unset it (or set it to empty) for no cap. The chain processes were ' ...
        'stopped; nothing from this fit is saved.'],cap_text);
    local_stop_and_throw(fit,'psyrat:gammaDiffTrt:badWallCap',msg);
end

%--- 3. The wait loop. -----------------------------------------------------
nproc = numel(procs);
stopped_since = nan(1,nproc);  %time this call first saw chain c stopped but unloaded
last_count = NaN;              %number of loaded chains seen on the previous pass
last_change = NaN;             %time the loaded count last changed

while true
    %Take the time BEFORE reading the loaded flags. A chain-load callback
    %can run between any two statements; reading the clock first means a
    %callback that runs after it can only make elapsed times look shorter,
    %never longer, so a slow load cannot be mistaken for a dead chain.
    t = now_fcn();
    loaded = fit.loaded;

    %(1) Exactly block()'s exit test, so block() returns at once after us.
    if sum(loaded,'omitnan') == numel(loaded)
        return;
    end

    isloaded = ~isnan(loaded) & loaded ~= 0;
    count = sum(isloaded);
    if ~isequal(count,last_count)
        last_count = count;
        last_change = t;   %loading progressed: every grace clock restarts
    end

    %(2) Examine each chain that is not loaded yet.
    for c = find(~isloaded(:)')
        if c > nproc
            continue;      %no process to examine (constructor forbids this)
        end
        [running,exitcode,status_ok] = local_status(procs(c));
        if ~status_ok || running
            %Running, or its state could not be read this pass: keep waiting.
            stopped_since(c) = NaN;
            continue;
        end
        if isfinite(exitcode) && exitcode ~= 0 && exitcode ~= 143
            msg = local_chain_message(procs(c),c,exitcode, ...
                sprintf('exited with code %g before its draws were loaded',exitcode));
            local_stop_and_throw(fit,'psyrat:gammaDiffTrt:chainFailed',msg);
        end
        %Stopped with 0 or 143 (or an unknown code): the load callback should
        %follow. Start or continue this chain's grace clock.
        if isnan(stopped_since(c))
            stopped_since(c) = t;
        end
        started = max(stopped_since(c),last_change);
        if t - started > grace
            %One fresh look, in case the callback finished just now.
            fresh = fit.loaded;
            if c <= numel(fresh) && ~isnan(fresh(c)) && fresh(c) ~= 0
                continue;
            end
            msg = local_chain_message(procs(c),c,exitcode,sprintf( ...
                ['stopped (exit code %g) but its draws were not loaded within ' ...
                '%g s while no other chain finished loading. The chain-load ' ...
                'callback probably failed while reading the chain CSV; look ' ...
                'for a MATLAB warning above'],exitcode,grace));
            local_stop_and_throw(fit,'psyrat:gammaDiffTrt:chainFailed',msg);
        end
    end

    %(3) Development wall-clock cap.
    if ~isempty(cap) && t > cap
        parts = {};
        for c = find(~isloaded(:)')
            if c <= nproc
                [running,exitcode] = local_status(procs(c));
                if running
                    state = 'still running';
                else
                    state = sprintf('stopped with exit code %g, not loaded',exitcode);
                end
                parts{end+1} = sprintf('Chain %d: %s. Last console lines:\n%s', ...
                    c,state,local_last_lines(procs(c))); %#ok<AGROW>
            end
        end
        msg = sprintf(['The Gamma 15/16 fit exceeded the development wall-clock ' ...
            'cap of %g s (PSYRAT_GAMMA_DIFFTRT_WALLCAP_SECONDS) with %d of %d ' ...
            'chains loaded. The chain processes were stopped; nothing from this ' ...
            'fit is saved.\n%s'],cap,count,numel(loaded),strjoin(parts,newline));
        local_stop_and_throw(fit,'psyrat:gammaDiffTrt:wallCap',msg);
    end

    %(4) Sleep. Production: the same call StanFit.block() makes.
    if isempty(sleep_fcn)
        java.lang.Thread.sleep(50);
    else
        sleep_fcn();
    end
end
end

% =========================================================================
% Local functions
% =========================================================================

function [cap,text,ok] = local_read_cap()
%Read PSYRAT_GAMMA_DIFFTRT_WALLCAP_SECONDS. cap = [] means no cap.
text = getenv('PSYRAT_GAMMA_DIFFTRT_WALLCAP_SECONDS');
cap = [];
ok = true;
if isempty(strtrim(text))
    return;
end
value = str2double(strtrim(text));   %NaN for anything nonnumeric
if isreal(value) && isfinite(value) && value > 0
    cap = value;
else
    ok = false;
end
end

function [running,exitcode,ok] = local_status(proc)
%Read one chain process's state. processManager reads both from the Java
%process (processManager.m:424-438, via isRunning at 601-616), which rethrows
%unexpected Java errors; such an error is treated as "state unknown" for this
%pass rather than as a failure, so a transient read problem cannot kill a run.
running = true;
exitcode = NaN;
ok = false;
try
    running = logical(proc.running);
    exitcode = double(proc.exitValue);
    if isempty(exitcode)
        exitcode = NaN;
    end
    ok = true;
catch
    running = true;
    exitcode = NaN;
end
end

function msg = local_chain_message(proc,c,exitcode,what)
%Compose the chainFailed message: chain number, exit code, last console lines.
hint = '';
if exitcode == 137
    hint = [' Exit code 137 is 128 + 9: the process received SIGKILL, which ' ...
        'can indicate that the operating system ran out of memory.'];
end
msg = sprintf(['CmdStan chain %d of the Gamma 15/16 fit %s.%s The remaining ' ...
    'chain processes were stopped; nothing from this fit is saved. Last ' ...
    'standard-output lines of chain %d:\n%s\nCmdStan writes fatal errors to ' ...
    'standard error, which is printed to the MATLAB console above but not ' ...
    'kept, so the cause may appear there rather than in these lines.'], ...
    c,what,hint,c,local_last_lines(proc));
end

function text = local_last_lines(proc)
%Up to the last 8 non-empty lines a chain printed to standard output.
%MatlabStan keeps stdout for every sampling process (keepStdout true,
%StanModel.m:787) but not stderr (processManager default keepStderr false,
%processManager.m:156; printStderr true prints it to the console). CmdStan
%routes its error and fatal log levels to stderr (CmdStan 2.38.0
%src/cmdstan/command.hpp:86-88), so a fatal message cannot be quoted here.
try
    lines = proc.stdout;
    if ischar(lines)
        lines = cellstr(lines);
    end
    lines = lines(:);
    lines = lines(~cellfun(@(s) isempty(strtrim(s)),lines));
    if isempty(lines)
        text = '  (no console output was kept)';
        return;
    end
    lines = lines(max(1,end-7):end);
    text = strjoin(cellfun(@(s) ['  ' s],lines','UniformOutput',false),newline);
catch
    text = '  (console output unavailable)';
end
end

function local_stop_and_throw(fit,id,msg)
%Stop every chain process, then raise. A failure while stopping must not
%mask the real error, so it is appended to the message instead.
try
    fit.stop();   %StanFit.m:110-118 -> processManager.stop, processManager.m:411-422
catch stop_err
    msg = sprintf('%s\n(Stopping the chain processes also failed: %s)', ...
        msg,stop_err.message);
end
throw(MException(id,'%s',msg));
end
