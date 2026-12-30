function [exits, failure] = psyrat_gamma_ssrho_wait(fit, opts)
%PSYRAT_GAMMA_SSRHO_WAIT Wait for the CmdStan chains of one Gamma 21 marginal fit.
%
%   [exits, failure] = psyrat_gamma_ssrho_wait(fit)
%   [exits, failure] = psyrat_gamma_ssrho_wait(fit, opts)
%
%The run function of Gamma design 21 calls this just after the chains are
%started and before fit.block(). It waits until every chain process of the
%MatlabStan fit has stopped and every chain that finished has been loaded,
%and it reports how each chain ended.
%
%WHY IT EXISTS. In the bundled MatlabStan, a chain process that exits with a
%code other than 0 or 143 is only warned about (StanFit.process_exit_failure,
%StanFit.m:293-303) and its draws are never loaded. StanFit.block() stops the
%whole run with an error in that case (patch level 10; before, it waited
%forever). The frozen method instead needs to know how each chain ended,
%because the frozen worker
%(worker.py of the frozen specification gamma21-freeze-v1, function margins) runs every
%chain to completion and then reads the exit codes:
%  - An exit code from 1 to 128 is the chain's own failure. CmdStan exits
%    with 1 when it cannot sample, for example when no initial value is
%    accepted. The frozen worker counts any positive code as a failed
%    marginal attempt, which spends the single retry. This function
%    therefore does not raise for it: the other chains run to completion and
%    the codes are returned with a failure text. Because every process has
%    stopped and every finished chain has been loaded when this function
%    returns, its completed draws are ready for the estimator to read from
%    this attempt's private directory.
%  - Any other nonzero code is an interruption from outside the chain. On
%    Linux and macOS a process ended by signal N exits with 128 + N (143 is
%    SIGTERM; 137 is SIGKILL, which can indicate that the operating system
%    ran out of memory), and a negative code is an abnormal end reported by
%    the operating system. The frozen worker raises an error for a chain
%    ended by a signal ("chain interrupted"); this function raises
%    psyrat_gamma_ssrho:chainInterrupted after stopping the other chains.
%    MatlabStan loads a chain that exited with 143 as if it had finished
%    (StanFit.m:166-168), so the exit code of every chain is read, loaded or
%    not. Windows has no such signal codes: a process stopped from outside
%    exits with whatever code the stopping program sets, and a code from 1
%    to 128 is read as the chain's own failure and spends the single retry.
%    This case has not been tested on Windows.
%  - A chain that exited with 0, or whose code cannot be read, should be
%    loaded by MatlabStan's callback. If it is not loaded within a grace
%    period, psyrat_gamma_ssrho:chainNotLoaded is raised after the other
%    chains are stopped. The grace clock of a chain starts when this function
%    first sees it stopped but unloaded, and it restarts whenever the number
%    of loaded chains changes: loading a chain file keeps MATLAB busy, and a
%    change in the count shows that loading is progressing. A chain that
%    finished but was not loaded points to a fault outside the chain, not to
%    a failed marginal attempt, so this error does not spend the single
%    retry; it stops the run with its identifier.
%A chain that is still running is waited for without a limit, as
%StanFit.block() does.
%
%Outputs
% exits   - 1-by-C exit codes of the chain processes, in chain order (NaN
%           where a code could not be read). Empty, with no wait, for
%           anything that is not a StanFit with chain processes.
% failure - '' when no chain exited with a code from 1 to 128; otherwise a
%           text that names each such chain, its exit code and its last
%           console lines.
%
%OPTS is the test seam, a struct whose optional fields replace the defaults:
% grace_seconds - positive finite scalar, default 300
% sleep_fcn     - handle called with no arguments in place of the 50 ms sleep
% now_fcn       - handle returning elapsed seconds, in place of tic/toc
%Production code passes FIT only.
%
%See also PSYRAT_GAMMA_SSRHO_FIT, PSYRAT_GAMMA_DIFFTRT_WAIT, STANFIT.

% SPDX-License-Identifier: GPL-3.0-or-later

exits = [];
failure = '';

%--- Anything other than a StanFit with chain processes: nothing to wait for.
if ~isa(fit, 'StanFit')
    return
end
procs = fit.processes;
if isempty(procs)
    return
end

%--- Options (test seam) and the clock.
if nargin < 2 || isempty(opts)
    opts = struct();
end
grace = 300;    % seconds; a chain file of the evaluated size loads in far less
if isfield(opts, 'grace_seconds') && ~isempty(opts.grace_seconds)
    grace = opts.grace_seconds;
    if ~(isnumeric(grace) && isscalar(grace) && isreal(grace) && isfinite(grace) && grace > 0)
        error('psyrat_gamma_ssrho:waitOption', 'opts.grace_seconds must be a positive finite scalar.');
    end
end
sleep_fcn = [];   % empty: the 50 ms Java sleep below
if isfield(opts, 'sleep_fcn') && ~isempty(opts.sleep_fcn)
    sleep_fcn = opts.sleep_fcn;
end
if isfield(opts, 'now_fcn') && ~isempty(opts.now_fcn)
    now_fcn = opts.now_fcn;
else
    t0 = tic;
    now_fcn = @() toc(t0);
end

%--- The wait loop.
C = numel(procs);
exits = nan(1, C);
stopped_since = nan(1, C);   % when chain c was first seen stopped but unloaded
last_count = NaN;            % loaded chains on the previous pass
last_change = NaN;           % when that count last changed
while true
    %The clock is read before the loaded flags, so a load callback that runs
    %in between can only make an elapsed time look shorter.
    t = now_fcn();
    loaded = fit.loaded;
    isloaded = false(1, C);
    n = min(C, numel(loaded));
    isloaded(1:n) = ~isnan(loaded(1:n)) & loaded(1:n) ~= 0;
    count = sum(isloaded);
    if ~isequal(count, last_count)
        last_count = count;
        last_change = t;
    end

    pending = false;
    for c = 1:C
        [running, code, readable] = local_status(procs(c));
        if ~readable || running
            %Running, or its state could not be read on this pass.
            stopped_since(c) = NaN;
            pending = true;
            continue
        end
        exits(c) = code;
        if local_interrupted(code)
            local_stop_and_throw(fit, 'psyrat_gamma_ssrho:chainInterrupted', sprintf( ...
                ['CmdStan chain %d of the Gamma 21 marginal fit was stopped from outside the ' ...
                'chain (exit code %d).%s The other chain processes were stopped, and no ' ...
                'retry is made for an interrupted fit. Last console lines of chain %d:\n%s'], ...
                c, code, local_hint(code), c, local_last_lines(procs(c))));
        end
        if isfinite(code) && code ~= 0
            continue    % its own failure (1 to 128): it will never be loaded
        end
        if isloaded(c)
            continue
        end
        %Stopped with 0 (or an unreadable code): the load callback should follow.
        pending = true;
        if isnan(stopped_since(c))
            stopped_since(c) = t;
        end
        if t - max(stopped_since(c), last_change) > grace
            fresh = fit.loaded;    % one more look, in case it loaded just now
            if c <= numel(fresh) && ~isnan(fresh(c)) && fresh(c) ~= 0
                continue
            end
            local_stop_and_throw(fit, 'psyrat_gamma_ssrho:chainNotLoaded', sprintf( ...
                ['CmdStan chain %d of the Gamma 21 marginal fit stopped (exit code %d), but its ' ...
                'draws were not loaded within %g s while no other chain finished loading. ' ...
                'Reading its output file probably failed; look for a MATLAB warning above. ' ...
                'The other chain processes were stopped. Last console lines of chain %d:\n%s'], ...
                c, code, grace, c, local_last_lines(procs(c))));
        end
    end
    if ~pending
        break
    end
    if isempty(sleep_fcn)
        java.lang.Thread.sleep(50);    % the call StanFit.block() makes
    else
        sleep_fcn();
    end
end

%--- The chains that failed on their own.
bad = find(isfinite(exits) & exits ~= 0);
if isempty(bad)
    return
end
parts = cell(1, numel(bad));
for k = 1:numel(bad)
    c = bad(k);
    parts{k} = sprintf('CmdStan chain %d of the Gamma 21 marginal fit exited with code %d. Last console lines of chain %d:\n%s', ...
        c, exits(c), c, local_last_lines(procs(c)));
end
failure = strjoin(parts, newline);
end

%==============================================================================
function tf = local_interrupted(code)
%An exit code that is not the chain's own result: 129 or more (128 + signal
%number on Linux and macOS), negative, or not a whole number.
tf = isfinite(code) && code ~= 0 && (code > 128 || code < 0 || code ~= fix(code));
end

function text = local_hint(code)
text = '';
if code == 137
    text = [' Exit code 137 is 128 + 9: the process received SIGKILL, which can ' ...
        'indicate that the operating system ran out of memory.'];
elseif code == 143
    text = ' Exit code 143 is 128 + 15: the process received SIGTERM.';
end
end

function [running, code, readable] = local_status(proc)
%One chain process's state (processManager.running and .exitValue). An error
%while reading is treated as "state unknown" for this pass.
running = true;
code = NaN;
readable = false;
try
    running = logical(proc.running);
    code = double(proc.exitValue);
    if isempty(code)
        code = NaN;
    end
    readable = true;
catch
    running = true;
    code = NaN;
end
end

function text = local_last_lines(proc)
%Up to the last 8 non-empty lines the chain printed to standard output.
%MatlabStan keeps standard output for every sampling process but not
%standard error, where CmdStan writes its error messages; those are printed
%to the MATLAB console and are not kept.
try
    lines = proc.stdout;
    if ischar(lines)
        lines = cellstr(lines);
    end
    lines = lines(:);
    lines = lines(~cellfun(@(s) isempty(strtrim(s)), lines));
    if isempty(lines)
        text = '  (no console output was kept)';
        return
    end
    lines = lines(max(1, end - 7):end);
    text = strjoin(cellfun(@(s) ['  ' s], lines', 'UniformOutput', false), newline);
catch
    text = '  (console output unavailable)';
end
end

function local_stop_and_throw(fit, id, msg)
%Stop every chain process, then raise. A failure while stopping must not hide
%the error, so it is added to the message.
try
    fit.stop();
catch stop_err
    msg = sprintf('%s\n(Stopping the chain processes also failed: %s)', msg, stop_err.message);
end
throw(MException(id, '%s', msg));
end
