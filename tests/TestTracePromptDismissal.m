classdef TestTracePromptDismissal < matlab.unittest.TestCase
    %TESTTRACEPROMPTDISMISSAL Closing the trace-plot "rerun with more
    %iterations?" prompt with the window's close box must count as "Do Not
    %Rerun", not become an error after a finished fit.
    %
    % Tracker G149 (council ARCH-3, the trace-plot twin of G13): the prompt
    % psyrat_checktraceplots builds after an interactive run with trace plots
    % requested had no CloseRequestFcn, so the window's close box ran MATLAB's
    % default closereq, deleted the figure and released uiwait;
    % psyrat_computevarcompwarp then called guidata on the empty handle
    % findobj returned and errored before the finished fit was saved, which
    % also skipped its close of the trace-plot window. The fix mirrors G13:
    % a close handler that stores the "do not rerun" answer (0) and resumes,
    % leaving the figure for the warp to close and delete, plus an isempty
    % guard at the warp's read site.
    %
    % HOW THE CLOSE BOX IS EXERCISED
    % As in TestRerunDialogDismissal: close(h) runs the figure's
    % CloseRequestFcn, exactly as a click on the close box does. A polling
    % timer fires it once the prompt exists, while psyrat_checktraceplots is
    % blocked in uiwait (uiwait keeps processing timer callbacks). A second,
    % later timer force-deletes any new figure so a handler that fails to
    % resume cannot hang the test runner; the first timer to act records in application
    % data on groot that it acted. In the direct test a handler that fails to
    % resume is caught, because the prompt must survive with the answer 0.
    % The warp-level test does NOT catch it: there the poll timer marks first
    % and the guard's later deletion still lets the run finish.
    %
    % WHAT THIS DOES NOT COVER
    % - It is not a mouse click-through of the live GUI. close() reaches the
    %   same CloseRequestFcn the close box does, but window-manager behavior
    %   is not exercised.
    % - testWarpReadSiteSurvivesClosedPrompt reaches the read site in
    %   psyrat_computevarcompwarp without a fit, through a stub
    %   psyrat_computevarcomp that returns a fixed, converged one-facet result
    %   (the approach of TestWarpNonConvergenceMessage). No CmdStan run is
    %   involved, so a real engine result's trace-plot data are not exercised.
    %   Because the prompt's close handler keeps the figure alive, that test
    %   drives the handler path; the warp's isempty branch itself (prompt
    %   already deleted) is covered only by code reading.
    %
    % RED/GREEN
    % testCloseBoxAnswersDoNotRerunAndKeepsThePrompt fails before G149 on its
    % second assertion: the default closereq deleted the prompt, so no figure
    % tagged psyrat_gui survives. testWarpReadSiteSurvivesClosedPrompt fails
    % before G149 because the warp raised in guidata on the empty handle (the
    % G13 premise), so no result was saved and the trace-plot window was
    % left open. testRerunButtonStillAnswersOne is a positive control that
    % held before and after the fix.

    methods (Test)
        function testCloseBoxAnswersDoNotRerunAndKeepsThePrompt(testCase)
            before = findall(groot, 'Type', 'figure');
            localResetMarker();
            [t, guard] = localArmTimers(@() localCloseNewPrompt(before), before, 10);
            cleanupTimers = onCleanup(@() localStopTimers(t, guard)); %#ok<NASGU>
            REL = localBuildTraceREL();
            % blocks in uiwait until the timer closes the prompt
            psyrat_checktraceplots(REL, 'askuser', 1);
            figs = setdiff(findall(groot, 'Type', 'figure'), before);
            cleanupFigs = onCleanup(@() localDeleteFigs(figs)); %#ok<NASGU>
            testCase.assertEqual(localMarker(), 'action', ...
                ['control must return because the close request released ', ...
                'uiwait, not because the guard timer deleted the figures']);
            h = findobj(figs, 'Tag', 'psyrat_gui');
            testCase.assertNotEmpty(h, ...
                ['the prompt must survive its close request so the warp can ', ...
                'read the answer (it was deleted outright before G149)']);
            testCase.verifyEqual(guidata(h(1)), 0, ...
                'closing the prompt with the close box must answer "Do Not Rerun" (0)');
        end

        function testRerunButtonStillAnswersOne(testCase)
            %positive control: the Rerun button's answer is unchanged
            before = findall(groot, 'Type', 'figure');
            localResetMarker();
            [t, guard] = localArmTimers(@() localPressButton(before, 'Rerun'), before, 10);
            cleanupTimers = onCleanup(@() localStopTimers(t, guard)); %#ok<NASGU>
            psyrat_checktraceplots(localBuildTraceREL(), 'askuser', 1);
            figs = setdiff(findall(groot, 'Type', 'figure'), before);
            cleanupFigs = onCleanup(@() localDeleteFigs(figs)); %#ok<NASGU>
            testCase.assertEqual(localMarker(), 'action', ...
                'the Rerun button, not the guard timer, must release uiwait');
            h = findobj(figs, 'Tag', 'psyrat_gui');
            testCase.assertNotEmpty(h, 'the prompt must survive the Rerun button');
            testCase.verifyEqual(guidata(h(1)), 1, 'the Rerun button must answer 1');
        end

        function testWarpReadSiteSurvivesClosedPrompt(testCase)
            %An interactive, converged one-facet run with trace plots
            %requested, against a stub engine: the warp shows the trace plots
            %and the prompt, the timer closes the prompt with its close
            %request, and the warp must then save the result without a
            %rerun and close the trace-plot window.
            before = findall(groot, 'Type', 'figure');
            localResetMarker();
            saveDir = localStubEngine(testCase, localBuildTraceREL());

            prefs = psyrat_defaults();
            prefs.proc.nchains = 2;
            prefs.proc.nwarmup = 50;
            prefs.proc.nsampling = 50;
            prefs.proc.niter = 100;
            prefs.proc.diffest = 1;
            prefs.proc.dynrel = 1;
            prefs.proc.traceplots = 2;   %offer trace plots after the run

            data = struct();
            data.proc = struct();
            data.proc.data = localOneFacetTable();
            data.proc.savepath = saveDir;
            data.proc.savename = 'traceprompt.psyrat';
            data.proc.measheader = 'meas';
            data.proc.interactive = true;   %the trace-plot prompt is interactive only
            data.proc.batchmode = false;

            [t, guard] = localArmTimers(@() localCloseNewPrompt(before), before, 20);
            cleanupTimers = onCleanup(@() localStopTimers(t, guard)); %#ok<NASGU>
            ME = [];
            startdir = pwd;
            try
                psyrat_computevarcompwarp('psyrat_prefs', prefs, 'psyrat_data', data);
            catch caught
                ME = caught;
            end
            figs = setdiff(findall(groot, 'Type', 'figure'), before);
            cleanupFigs = onCleanup(@() localDeleteFigs(figs)); %#ok<NASGU>
            ncalls = evalin('base', 'PSYRAT_TEST_TRACE_CALLS');

            testCase.verifyEqual(pwd, startdir, 'the working directory is restored');
            testCase.assertEqual(localMarker(), 'action', ...
                'the close request, not the guard timer, must release the prompt');
            if ~isempty(ME)
                testCase.log(1, ME.message);
            end
            testCase.verifyEmpty(ME, ...
                ['closing the trace-plot prompt must not raise after a finished ', ...
                'fit (before G149 guidata errored on the empty handle)']);
            testCase.verifyEqual(ncalls, 1, ...
                'closing the prompt answers "Do Not Rerun": one engine call');
            testCase.verifyEqual(exist(fullfile(saveDir, 'traceprompt.psyrat'), 'file'), 2, ...
                'the finished result must be saved');
            testCase.verifyEmpty(findobj(figs, 'Tag', 'psyrat_tplots'), ...
                'the warp''s trace-plot cleanup must still close the trace-plot window');
            testCase.verifyEmpty(findobj(figs, 'Tag', 'psyrat_gui'), ...
                'the warp must close and delete the prompt after reading it');
        end
    end
end

%--------------------------------------------------------------------------
function REL = localBuildTraceREL()
%Minimal one-facet REL for psyrat_checktraceplots' 'ic' branch, modeled on
%localBuildTraceREL in TestPlotLabelInterpreter: per-chain draw blocks stacked
%down the rows (nsampling rows per chain), one column for the single
%group x event cell, labeled event_;_group. A passing convergence table is
%added so the same struct can stand in for a converged engine result.
nsampling = 5;
nchains = 2;
REL = struct();
REL.analysis = 'ic';
REL.groups = {'g1'};
REL.events = {'e1'};
REL.nchains = nchains;
REL.niter = 2 * nsampling;
REL.nsampling = nsampling;
REL.out = struct();
%fixed values rather than rand, so the test leaves the random-number state
%alone (this class does not restore it)
draws = (1:nsampling * nchains)' / 10;
REL.out.mu = draws;
REL.out.sig_u = draws + 1;
REL.out.sig_e = draws + 2;
REL.out.labels = {'e1_;_g1'};
%R-hat 1.002 is below 1.1 and ESS 812 is at least 10 x 2 chains, so the
%real psyrat_checkconv passes it
REL.out.conv = struct();
REL.out.conv.data = {{'name', 'n_eff', 'r_hat'; 'mu', 812, 1.002}};
end

function saveDir = localStubEngine(testCase, rel)
%Place a stub psyrat_computevarcomp first on the path that counts its calls
%in the base workspace and returns REL, as TestWarpNonConvergenceMessage does.
mockDir = tempname;
mkdir(mockDir);
fid = fopen(fullfile(mockDir, 'psyrat_computevarcomp.m'), 'w');
fprintf(fid, [ ...
    'function REL = psyrat_computevarcomp(varargin)\n' ...
    'n = evalin(''base'', ''PSYRAT_TEST_TRACE_CALLS'');\n' ...
    'assignin(''base'', ''PSYRAT_TEST_TRACE_CALLS'', n + 1);\n' ...
    'REL = evalin(''base'', ''PSYRAT_TEST_TRACE_REL'');\n' ...
    'end\n']);
fclose(fid);
%teardowns run last-in first-out: clear the base variables, then remove the
%stub from the path, then delete the folders
testCase.addTeardown(@() localRemoveDir(mockDir));
testCase.addTeardown(@() rmpath(mockDir));
testCase.addTeardown(@() evalin('base', ...
    'clear PSYRAT_TEST_TRACE_CALLS PSYRAT_TEST_TRACE_REL'));
addpath(mockDir, '-begin');
clear psyrat_computevarcomp;

saveDir = tempname;
mkdir(saveDir);
testCase.addTeardown(@() localRemoveDir(saveDir));

assignin('base', 'PSYRAT_TEST_TRACE_CALLS', 0);
assignin('base', 'PSYRAT_TEST_TRACE_REL', rel);
end

function tbl = localOneFacetTable()
%Deterministic one-facet long table: 20 participants x 8 trials, enough for
%the shared preflight to pass (same as TestWarpNonConvergenceMessage).
ids = {}; meas = [];
for s = 1:20
    for t = 1:8
        ids{end+1, 1} = sprintf('s%02d', s); %#ok<AGROW>
        meas(end+1, 1) = 5 + 0.1 * t + 0.05 * s; %#ok<AGROW>
    end
end
tbl = table(ids, meas, 'VariableNames', {'id', 'meas'});
end

function [t, guard] = localArmTimers(action, before, guardDelay)
%ACTION is polled every quarter second from one second in, until it reports
%that it acted (the prompt is built only after the trace plots are drawn, and
%in the warp test only after the run reaches it). GUARD force-deletes any new
%figure GUARDDELAY seconds in so uiwait can never hang the run.
t = timer('StartDelay', 1, 'Period', 0.25, 'ExecutionMode', 'fixedSpacing', ...
    'TimerFcn', @(tobj, ~) localPoll(tobj, action));
guard = timer('StartDelay', guardDelay, ...
    'TimerFcn', @(~, ~) localForceDelete(before));
start(guard);
start(t);
end

function localPoll(tobj, action)
%Run ACTION; once it has acted, record that and stop polling.
if action()
    localSetMarker('action');
    stop(tobj);
end
end

function acted = localCloseNewPrompt(before)
%Close every new figure tagged psyrat_gui (the prompt), and only those, so
%the trace-plot window is left for the code under test to close.
figs = setdiff(findall(groot, 'Type', 'figure'), before);
h = findobj(figs, 'flat', 'Tag', 'psyrat_gui');
acted = ~isempty(h);
for k = 1:numel(h)
    close(h(k));   % runs the CloseRequestFcn, exactly as the close box does
end
end

function acted = localPressButton(before, label)
figs = setdiff(findall(groot, 'Type', 'figure'), before);
prompt = findobj(figs, 'flat', 'Tag', 'psyrat_gui');
acted = false;
if isempty(prompt); return; end
btns = findall(prompt, 'Style', 'pushbutton');
for k = 1:numel(btns)
    s = btns(k).String;
    if iscell(s); s = strjoin(s, ' '); end
    if strcmp(strtrim(s), label)
        cb = btns(k).Callback;
        feval(cb{1}, btns(k), [], cb{2:end});
        acted = true;
        return;
    end
end
error('test:buttonNotFound', 'button "%s" not found', label);
end

function localForceDelete(before)
localSetMarker('guard');
figs = setdiff(findall(groot, 'Type', 'figure'), before);
localDeleteFigs(figs);
end

function localDeleteFigs(figs)
if ~isempty(figs)
    delete(figs(isvalid(figs)));
end
end

function localStopTimers(varargin)
for k = 1:numel(varargin)
    t = varargin{k};
    if isvalid(t)
        stop(t);
        delete(t);
    end
end
if isappdata(groot, 'psyrat_test_traceprompt')
    rmappdata(groot, 'psyrat_test_traceprompt');
end
end

function localResetMarker()
setappdata(groot, 'psyrat_test_traceprompt', '');
end

function localSetMarker(who)
%the first timer to act wins; a later guard firing does not overwrite it
if isempty(getappdata(groot, 'psyrat_test_traceprompt'))
    setappdata(groot, 'psyrat_test_traceprompt', who);
end
end

function m = localMarker()
m = getappdata(groot, 'psyrat_test_traceprompt');
end

function localRemoveDir(d)
if exist(d, 'dir') == 7
    try, rmdir(d, 's'); catch, end
end
end
