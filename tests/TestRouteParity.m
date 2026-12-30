classdef TestRouteParity < PsyRATTestBase
    %Do the GUI and psyrat_run ask for the same model?
    %
    %Both routes end in one call to psyrat_computevarcomp. For the design of
    %each fitted tutorial this class
    %  1. enters the chapter's settings through the real GUI controls
    %     (Specify Inputs, Preferences, Select Events) and runs Analyze,
    %  2. makes the psyrat_run call that runManualTutorialCheck uses for that
    %     fit, without the settings that are psyrat_run's defaults, so that a
    %     change in the defaults of either route shows up here, and
    %  3. replays the run-config file the GUI run wrote.
    %The three calls must carry the same arguments, data table included, with
    %two exceptions: a run records the dispersion and gammascale it resolved,
    %and a replay passes those two on; and every run has a CmdStan folder of
    %its own (TestRunCmdstanFolder). The real psyrat_computevarcomp then
    %builds its first Stan program from each call, and the program, its data
    %and its sampler settings must match, for the replay as well.
    %
    %NO MODEL IS FITTED. A shadow of psyrat_computevarcomp records each call,
    %and the PSYRAT_EMIT_* hooks stop the real function before CmdStan. The
    %result is about inputs only. It does not show that two fits return the
    %same draws, and it does not cover reruns, saved results, tables or the
    %environment (such as STAN_NUM_THREADS or which CmdStan is used). The test
    %invokes the callbacks itself, so it is not a click-through either.
    %
    %The column choices are set explicitly on both routes, because the GUI
    %guesses columns from their names and psyrat_run does not.

    properties (TestParameter)
        %the fits runManualTutorialCheck makes for chapters 2, 10 to 13 and
        %15 (qs and t1 to t5), and one run with every sampler setting typed
        %in. The tutorial fits use equal warmup and sampling counts, so only
        %the last can expose a swap.
        Design = {'quickstart', 'single_session', 'test_retest', ...
            'difference', 'splits', 'subject_difference', 'typed_settings'};
    end

    properties (Access = private)
        Ctx
    end

    methods (TestMethodSetup)
        function installRecorder(testCase)
            root = tempname;
            mkdir(root);
            testCase.addTeardown(@() rmdir(root, 's'));
            root = char(java.io.File(root).getCanonicalPath());
            testCase.Ctx = OutputNameFixture.install(testCase, root);
            localWriteRecorder(testCase.Ctx.shadow);
            testCase.addTeardown(@() clear('global', 'PSYRAT_PARITY_CALLS'));
        end
    end

    methods (Test)
        function testRoutesSendTheSameModel(testCase, Design)
            d = localDesign(testCase, Design);
            gui = localGuiCall(testCase, d, 'gui.psyrat');
            script = localScriptCall(testCase, d.script, 'script.psyrat');
            replay = localScriptCall(testCase, {'config', ...
                fullfile(testCase.Ctx.save, 'gui_runconfig.json'), 'file', d.file}, ...
                'replay.psyrat');

            %the settings that define this design must have arrived; otherwise
            %two routes that both dropped a setting would still agree
            for k = 1:2:numel(d.expected)
                testCase.verifyEqual(localArgument(gui.args, d.expected{k}), ...
                    d.expected{k + 1}, d.expected{k});
            end
            testCase.verifyEqual(height(localArgument(gui.args, 'data')), d.rows, ...
                'rows sent to the estimation function');
            testCase.verifySubstring(gui.stan.program, 'model {');
            testCase.verifyNotEmpty(fieldnames(gui.stan.data));

            testCase.verifyEmpty(localDifferences(gui, script), ...
                'psyrat_run does not ask for the model the GUI asks for');
            for name = {'dispersion', 'gammascale'}
                testCase.verifyEqual(localArgument(replay.args, name{1}), 1, name{1});
                replay.args = localWithout(replay.args, name);
            end
            testCase.verifyEmpty(localDifferences(gui, replay), ...
                'the GUI run-config does not replay the model the GUI asked for');
        end

        function testComparisonReportsAChangedSetting(testCase)
            %control: one changed sampler setting must be named, in the call
            %and in the Stan input built from it
            d = localDesign(testCase, 'quickstart');
            gui = localGuiCall(testCase, d, 'gui.psyrat');
            script = localScriptCall(testCase, [d.script, {'seed', 54321}], 'script.psyrat');
            testCase.verifyEqual(localDifferences(gui, script), ...
                {'argument seed', 'Stan sampler settings'});
        end

        function testComparisonReportsADroppedFacet(testCase)
            %control: psyrat_run pools a facet the caller does not name, so
            %leaving out the event column must change the data and the program input
            d = localDesign(testCase, 'quickstart');
            gui = localGuiCall(testCase, d, 'gui.psyrat');
            script = localScriptCall(testCase, ...
                localWithout(d.script, {'eventcol', 'whichevents'}), 'script.psyrat');
            testCase.verifyEqual(localDifferences(gui, script), ...
                {'argument data', 'Stan data'});
        end
    end
end

% ---- designs ------------------------------------------------------------

function d = localDesign(testCase, name)
%One tutorial design. SCRIPT is the psyrat_run call, naming only what differs
%from psyrat_run's defaults. COLUMNS, EVENTS and PREFERENCES are the same
%choices as GUI entries. EXPECTED lists the arguments that define the design,
%and ROWS the trials it should send.
single = 'manual_ern_singlesession.csv';
roles = {'idcol', 'id', 'meascol', 'meas', 'eventcol', 'event', 'groupcol', 'group'};
columns = struct('id', 'id', 'meas', 'meas', 'event', 'event', 'group', 'group');
both = {'inc_err', 'inc_cor'};
d = struct('file', '', 'columns', columns, 'events', {both}, 'preferences', struct(), ...
    'nonparallel', false, 'script', {{}}, 'expected', {{}}, 'rows', 1887 + 2540);
switch name
    case 'quickstart'
        d.events = {'inc_err'};
        d.rows = 1887;
        d.script = [roles, {'whichevents', {'inc_err'}}];
        d.expected = {'diffest', 1, 'sserrvar', 1, 'splits', 1, 'chains', 4, ...
            'warmup', 5000, 'sampling', 5000, 'seed', 12345};
    case 'single_session'
        d.script = [roles, {'whichevents', both}];
        d.expected = {'diffest', 1, 'sserrvar', 1, 'splits', 1, 'warmup', 5000};
    case 'test_retest'
        single = 'manual_ern_testretest.csv';
        d.columns = struct('id', 'id', 'meas', 'meas', 'event', 'event', 'time', 'time');
        d.events = {};
        d.rows = 3840;
        d.preferences = struct('nwarmup', '10000', 'nsampling', '10000');
        d.script = {'idcol', 'id', 'meascol', 'meas', 'timecol', 'time', 'eventcol', 'event', ...
            'warmup', 10000, 'sampling', 10000};
        d.expected = {'diffest', 1, 'sserrvar', 1, 'warmup', 10000, 'sampling', 10000};
    case 'difference'
        d.preferences = struct('diffest', 2);
        d.script = [roles, {'whichevents', both, 'diffest', 2}];
        d.expected = {'diffest', 2, 'sserrvar', 1};
    case 'splits'
        single = 'manual_ern_splits.csv';
        d.columns = struct('id', 'id', 'meas', 'meas', 'weight', 'weight');
        d.events = {};
        d.rows = 576;
        d.nonparallel = true;
        d.script = {'idcol', 'id', 'meascol', 'meas', 'weightcol', 'weight', 'splits', 3};
        d.expected = {'splits', 3, 'diffest', 1};
    case 'subject_difference'
        d.preferences = struct('diffest', 2, 'sserrvar', 2);
        d.script = [roles, {'whichevents', both, 'diffest', 2, 'ssubjrel', 2}];
        d.expected = {'diffest', 2, 'sserrvar', 2};
    case 'typed_settings'
        d.events = {'inc_err'};
        d.rows = 1887;
        d.preferences = struct('nchains', '3', 'nwarmup', '1100', 'nsampling', '900', ...
            'seed', '777', 'adapt_delta', '0.95', 'max_treedepth', '12');
        d.expected = {'chains', 3, 'warmup', 1100, 'sampling', 900, 'seed', 777, ...
            'adapt_delta', 0.95, 'max_treedepth', 12};
        d.script = [roles, {'whichevents', {'inc_err'}}, d.expected];
end
d.file = fullfile(testCase.projectRoot(), 'test_data', single);
d.script = [{'file', d.file}, d.script];
end

% ---- the two routes -----------------------------------------------------

function call = localGuiCall(testCase, d, savename)
%Enter D through the GUI's own controls and return the call Analyze makes.
global PSYRAT_ONP_UIGETFILE PSYRAT_ONP_UIPUTFILE %#ok<GVMIS>
PSYRAT_ONP_UIGETFILE = d.file;
PSYRAT_ONP_UIPUTFILE = fullfile(testCase.Ctx.save, savename);
localResetCalls();
console = evalc('localEnterAndAnalyze(testCase, d);');
call = localOnlyCall(testCase, console);
end

function localEnterAndAnalyze(testCase, d)
close all force;
figure('Tag', 'psyrat_gui', 'Visible', 'off');   %the stand-in home screen
prefs = psyrat_defaults;                         %as psyrat_start builds them
prefs.ver = psyrat_defineversion;
prefs.guis.fsize = psyrat_guifsize;
psyrat_startproc('psyrat_prefs', prefs);

%columns: every popup is set, so nothing rests on the GUI's guesses
fig = localFigure(testCase, 'Specify Inputs');
popups = localCallbackValue(testCase, fig, 'Analyze', 'inplists');
order = {'id', 'meas', 'group', 'event', 'time', 'dim1', 'dim2', '', 'weight'};
for k = 1:numel(order)
    if isempty(order{k}); continue; end
    column = '(none)';
    if isfield(d.columns, order{k}); column = d.columns.(order{k}); end
    localChoose(testCase, popups(k), column);
end
if d.nonparallel
    localChoose(testCase, popups(10), 'Nonparallel (unequal n_i)');
end

%preferences: type or pick the chapter's settings and press Save
if ~isempty(fieldnames(d.preferences))
    localPress(testCase, fig, 'Preferences');
    fig = localFigure(testCase, 'Specify Processing Preferences');
    controls = localCallbackValue(testCase, fig, 'Save', 'newprefs');
    for name = fieldnames(d.preferences)'
        value = d.preferences.(name{1});
        testCase.assertEqual(controls.(name{1}).Enable, 'on', name{1});
        if ischar(value)
            controls.(name{1}).String = value;
        else
            controls.(name{1}).Value = value;
        end
    end
    localPress(testCase, fig, 'Save');
    fig = localFigure(testCase, 'Specify Inputs');
end

%events: pick them in the dialog and press Save
if ~isempty(d.events)
    localPress(testCase, fig, 'Select Events');
    fig = localFigure(testCase, 'Specify Which Events to Process');
    list = findall(fig, 'Style', 'listbox');
    testCase.assertNumElements(list, 1, 'expected one event list');
    list.Value = find(ismember(cellstr(list.String), d.events));
    testCase.assertNumElements(list.Value, numel(d.events), 'an event is not in the list');
    localPress(testCase, fig, 'Save');
    fig = localFigure(testCase, 'Specify Inputs');
end
localPress(testCase, fig, 'Analyze');
end

function call = localScriptCall(testCase, args, savename)
%Run psyrat_run with ARGS and return the call it makes.
args = [args, {'savepath', testCase.Ctx.save, 'savename', savename}]; %#ok<NASGU>
localResetCalls();
console = evalc('psyrat_run(args{:});');
call = localOnlyCall(testCase, console);
end

function fig = localFigure(testCase, name)
fig = findall(groot, 'Type', 'figure', 'Name', name);
testCase.assertNumElements(fig, 1, ['expected exactly one window named ' name]);
end

function btn = localButton(testCase, fig, label)
btn = findall(fig, 'Style', 'pushbutton', 'String', label);
testCase.assertNumElements(btn, 1, ['expected exactly one button named ' label]);
end

function localPress(testCase, fig, label)
btn = localButton(testCase, fig, label);
testCase.assertEqual(btn.Enable, 'on', label);
fcn = btn.Callback{1};
fcn(btn, [], btn.Callback{2:end});
end

function value = localCallbackValue(testCase, fig, label, name)
%A button's callback carries the handles of the controls it reads.
btn = localButton(testCase, fig, label);
k = find(cellfun(@(a) ischar(a) && strcmp(a, name), btn.Callback), 1);
testCase.assertNotEmpty(k, [label ' does not carry ' name]);
value = btn.Callback{k + 1};
end

function localChoose(testCase, popup, entry)
k = find(strcmp(cellstr(popup.String), entry));
testCase.assertNumElements(k, 1, [entry ' is not one entry of the popup']);
testCase.assertEqual(popup.Enable, 'on', entry);
popup.Value = k;
end

% ---- the recorder -------------------------------------------------------

function localWriteRecorder(folder)
%Replace the fixture's estimation stub by one that also records the call and
%the Stan input the real function builds from it.
OutputNameFixture.writeLines(fullfile(folder, 'psyrat_computevarcomp.m'), {
    'function REL = psyrat_computevarcomp(varargin)'
    '% TEST SHADOW (TestRouteParity): records the call. Nothing is fitted.'
    'global PSYRAT_PARITY_CALLS'
    'PSYRAT_PARITY_CALLS{end + 1} = struct(''args'', {varargin}, ...'
    '    ''stan'', psyrat_parity_stan_input(varargin));'
    '% A real run also stamps these three, and the run-config file records them.'
    'REL = struct(''analysis'', ''stub'', ''out'', struct(''conv'', struct(''converged'', 1)), ...'
    '    ''dispersion'', 1, ''gammascale'', 1, ''priors'', psyrat_default_priors);'
    'end'});
OutputNameFixture.writeLines(fullfile(folder, 'psyrat_parity_stan_input.m'), {
    'function stan = psyrat_parity_stan_input(args)'
    '% TEST HELPER (TestRouteParity): the first Stan program the REAL psyrat_computevarcomp'
    '% builds from ARGS. This folder leaves the path meanwhile, so the real function answers.'
    '% The PSYRAT_EMIT_* hooks write the input and stop the call before CmdStan.'
    'here = fileparts(mfilename(''fullpath''));'
    'out = tempname(fileparts(here));'
    'mkdir(out);'
    'own = strcmp(args(1:2:end), ''cmdstanoutdir'');   % replaced by a folder of this test below'
    'args([own; own]) = [];'
    'names = {''PSYRAT_EMIT_MODEL_FILE'', ''PSYRAT_EMIT_DATA_FILE'', ''PSYRAT_EMIT_ARGS_FILE''};'
    'files = fullfile(out, {''model.stan'', ''data.mat'', ''args.mat''});'
    'restore = onCleanup(@() cellfun(@(n) setenv(n, ''''), names));'
    'cellfun(@setenv, names, files);'
    'rmpath(here);'
    'readd = onCleanup(@() addpath(here, ''-begin''));'
    'real = which(''psyrat_computevarcomp'');'
    'assert(~startsWith(real, here), ''TestRouteParity:shadow'', ''the shadow is still first on the path'');'
    'id = '''';'
    'try'
    '    psyrat_computevarcomp(args{:}, ''cmdstanoutdir'', fullfile(out, ''cmdstan''));'
    'catch stopME'
    '    id = stopME.identifier;'
    '    if ~strcmp(id, ''PsyRAT:emitModelOnly''); rethrow(stopME); end'
    'end'
    'assert(strcmp(id, ''PsyRAT:emitModelOnly''), ''TestRouteParity:hook'', ''the no-fit hook did not stop the call'');'
    'd = load(files{2});'
    's = load(files{3});'
    'stan = struct(''program'', fileread(files{1}), ''data'', d.stan_data, ''sampler'', {s.sampler_args});'
    'end'});
clear psyrat_computevarcomp psyrat_parity_stan_input;
rehash;
end

function localResetCalls()
global PSYRAT_PARITY_CALLS %#ok<GVMIS>
PSYRAT_PARITY_CALLS = {};
end

function call = localOnlyCall(testCase, console)
global PSYRAT_PARITY_CALLS %#ok<GVMIS>
testCase.assertNumElements(PSYRAT_PARITY_CALLS, 1, ...
    sprintf('expected exactly one estimation call. Console output:\n%s', console));
call = PSYRAT_PARITY_CALLS{1};
%The run's own CmdStan folder has a new name each time, and there is none when the home folder has
%no Desktop. TestRunCmdstanFolder tests it.
call.args = localWithout(call.args, {'cmdstanoutdir'});
end

% ---- the comparison -----------------------------------------------------

function value = localArgument(args, name)
value = args{find(strcmp(args(1:2:end), name), 1) * 2};
end

function args = localWithout(args, names)
%ARGS without the name-value pairs in NAMES.
drop = ismember(args(1:2:end), names);
args([drop; drop]) = [];
end

function diffs = localDifferences(a, b)
%Name everything that differs between two recorded calls ({} when nothing
%does). isequaln ignores class, so classes are compared as well.
diffs = {};
if ~isequal(a.args(1:2:end), b.args(1:2:end))
    diffs{end + 1} = 'argument names or their order';
    return;
end
for k = 1:2:numel(a.args)
    if ~localSame(a.args{k + 1}, b.args{k + 1})
        diffs{end + 1} = ['argument ' a.args{k}]; %#ok<AGROW>
    end
end
if ~strcmp(a.stan.program, b.stan.program); diffs{end + 1} = 'Stan program'; end
if ~localSame(a.stan.data, b.stan.data); diffs{end + 1} = 'Stan data'; end
if ~localSame(a.stan.sampler, b.stan.sampler); diffs{end + 1} = 'Stan sampler settings'; end
end

function tf = localSame(x, y)
tf = strcmp(class(x), class(y)) && isequaln(x, y);
if ~tf; return; end
if istable(x)
    names = x.Properties.VariableNames;
    tf = isequal(names, y.Properties.VariableNames) && ...
        all(cellfun(@(n) localSame(x.(n), y.(n)), names));
elseif isstruct(x)
    %field order is the order in which the Stan data file is written
    names = fieldnames(x);
    tf = isequal(names, fieldnames(y)) && numel(x) == numel(y);
    for k = 1:numel(x)
        tf = tf && all(cellfun(@(n) localSame(x(k).(n), y(k).(n)), names));
    end
elseif iscell(x)
    tf = all(cellfun(@localSame, x(:), y(:)));
end
end
