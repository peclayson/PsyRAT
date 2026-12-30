classdef TestGammaSsrhoViewer < PsyRATTestBase
    % The dynamic-reliability viewer (psyrat_startview_dynrel) on a Gamma
    % design 21 result: its two table windows and their exports. No CmdStan
    % and no click: the buttons' callbacks are called directly, and a
    % shadow uiputfile answers the save dialog.
    %
    % WHAT IS PINNED
    %   - The component window says on screen what its two rows are, in the
    %     words of psyrat_gamma_ssrho_lines.
    %   - The component column is wide enough for the full label, and the
    %     figure's save button is below the axis decorations.
    %   - The participant window shows every participant's own row and says
    %     on screen what the table estimates and at which score length.
    %   - Each export carries the lines of the table it writes, the
    %     provenance lines of the fit, and no sentence about a reliability
    %     surface, which this design does not report.
    %   - The "Trials n'" field rescores the participant table.
    %   - A run whose stages failed opens, shows no number, and says why.
    %
    % WHAT IS NOT CLAIMED
    % These are structural checks of what the callbacks build. Whether a
    % note is fully visible on a display, and the look of the windows, need
    % a click-through on that display. The results come from the real
    % orchestrator on the stand-in chain files of
    % tests/helpers/PsyRATGammaSsrhoFakeFit.m, which do not hold a posterior
    % sample, so no number here says anything about the method.
    %
    % SPDX-License-Identifier: GPL-3.0-or-later

    properties
        ShadowDir
    end

    properties (TestParameter)
        noticeSource = {'diagnostics', 'nativeEngine'};
        legacyNotice = {'blank', 'scopeOnly'};
    end

    methods (TestMethodSetup)
        function setupSaveShadow(testCase)
            % A uiputfile on the path that answers the save dialog from a
            % global, so the save callbacks do not block on a file picker
            % (the pattern of TestExportCallbacks).
            testCase.ShadowDir = tempname;
            mkdir(testCase.ShadowDir);
            fid = fopen(fullfile(testCase.ShadowDir, 'uiputfile.m'), 'w');
            fprintf(fid, '%s\n', ...
                'function [filename,pathname,filterindex] = uiputfile(varargin)', ...
                '% TEST SHADOW: answers the save dialog from a global.', ...
                'global PSYRAT_FAKE_SAVE', ...
                '[p,n,e] = fileparts(PSYRAT_FAKE_SAVE);', ...
                'filename = [n e]; pathname = [p filesep]; filterindex = 1;', ...
                'end');
            fclose(fid);
            addpath(testCase.ShadowDir, '-begin');
            rehash;
            testCase.addTeardown(@() localTeardownShadow(testCase));
        end
    end

    methods (Test)

        function testDeletingARequiredNoticeCancelsViewing(testCase, noticeSource)
            [pd, titleText] = localNoticeData(testCase, noticeSource);
            state = localOpenWithNoticeAction(pd, titleText, 'delete');

            testCase.verifyFalse(state.watchdogFired);
            testCase.verifyTrue(state.acted, ['expected notice: ' titleText]);
            testCase.verifyFalse(state.viewerBeforeAction);
            testCase.verifyEqual(state.nViewers, 0, 'deleting the notice must cancel viewing');
            testCase.verifyEqual(state.nNotices, 0);
        end

        function testOKOnARequiredNoticeOpensTheViewer(testCase, noticeSource)
            [pd, titleText] = localNoticeData(testCase, noticeSource);
            state = localOpenWithNoticeAction(pd, titleText, 'ok');

            testCase.verifyFalse(state.watchdogFired);
            testCase.verifyTrue(state.acted, ['expected an OK button in ' titleText]);
            testCase.verifyFalse(state.viewerBeforeAction);
            testCase.verifyEqual(state.nViewers, 1, 'OK must allow the results viewer to open');
            testCase.verifyEqual(state.nNotices, double(strcmp(noticeSource, 'nativeEngine')), ...
                'only the scope-only diagnostics may remain after acknowledgment');
        end

        function testLegacyResultsOpenWithoutAcknowledgment(testCase, legacyNotice)
            pd = localData(testCase, 'complete');
            pd.rel = rmfield(pd.rel, 'engine');
            if strcmp(legacyNotice, 'blank')
                pd.rel.out = rmfield(pd.rel.out, 'conv');
            end
            state = localOpenWithNoticeAction(pd, '', '');

            testCase.verifyFalse(state.watchdogFired, 'viewing must return without interaction');
            testCase.verifyEqual(state.nViewers, 1);
            testCase.verifyEqual(state.nNotices, double(strcmp(legacyNotice, 'scopeOnly')));
            testCase.verifyEqual(state.nBlockingNotices, 0);
        end

        function testComponentWindowSaysWhatItsRowsAre(testCase)
            [pd, S] = localData(testCase, 'complete');
            viewer = localViewer(testCase, pd);
            localFire(testCase, viewer, 'Show variance components');
            win = findall(groot, 'Type', 'figure', 'Name', 'Dynamic reliability: variance components');
            testCase.assertNumElements(win, 1);
            tbl = findall(win, 'Type', 'uitable');
            testCase.assertNumElements(tbl, 1);
            data = tbl.Data;
            testCase.verifyEqual(size(data, 1), 2);
            testCase.verifyEqual(data(:, 3), {'mu_h(copula)'; 'tau_h(copula)'});
            V = S.strata.varcomp;
            testCase.verifyEqual(data(:, 2), V.component);
            testCase.verifyGreaterThanOrEqual(tbl.ColumnWidth{2}, 500, ...
                'the 440 px column clipped the Fisher-z location label');
            testCase.verifyEqual(cell2mat(data(:, 4)), round(V.estimate, 4));
            note = findall(win, 'Tag', 'psyrat_dynrel_varcomp_note');
            testCase.assertNumElements(note, 1, 'the component window carries a note');
            % The lines carry no closing period (the report joins them with
            % ' | '); the window shows each line as a sentence. After the
            % component lines comes this fit's spread sentence: the decision,
            % or why none is made (here the stand-in is not in the evaluated
            % configuration).
            shown = localJoin(note.String);
            testCase.verifyEqual(shown, localSentences([psyrat_gamma_ssrho_lines(S, 'components'); ...
                psyrat_gamma_ssrho_lines(S, 'spread')]));
            testCase.verifySubstring(shown, ['intervals of both rows are descriptive. Both rows were ' ...
                'estimated from 10 complete trial pairs per participant']);
            testCase.verifySubstring(shown, 'participants differ). Not tabulated');
            testCase.verifySubstring(shown, ['only). Population spread (SD, Fisher z) of the participant ' ...
                'residual correlations, posterior median: ']);
            testCase.verifyTrue(endsWith(shown, ['No calibrated cutoff applies to this configuration, so ' ...
                'no decision about variation between participants is made.']), shown);
        end

        function testPlotSaveButtonClearsAxisLabels(testCase)
            pd = localData(testCase, 'complete');
            viewer = localViewer(testCase, pd);
            localFire(testCase, viewer, 'Plot reliability surface');
            cap = findall(groot, 'Tag', 'psyrat_gamma_ssrho_caption');
            testCase.assertNumElements(cap, 1);
            win = ancestor(cap, 'figure');
            ax = findobj(win, 'Type', 'axes');
            testCase.assertNumElements(ax, 1);
            saveButton = findobj(win, 'Style', 'pushbutton', 'String', 'Save figure (PNG/PDF)');
            testCase.assertNumElements(saveButton, 1);

            drawnow('nocallbacks');
            units = ax.Units;
            ax.Units = 'pixels';
            axisBottom = ax.Position(2) - ax.TightInset(2);
            ax.Units = units;
            buttonTop = saveButton.Position(2) + saveButton.Position(4);
            testCase.verifyGreaterThanOrEqual(axisBottom, buttonTop + 4);
        end

        function testComponentWindowNamesTheBuildThatWithholdsTheDecision(testCase)
            % A fit in the evaluated configuration whose draws come from
            % CmdStan 2.39.0 gets no decision, because the cutoffs apply
            % only to draws from 2.36.0, the calibration build, and 2.38.0,
            % which reproduced the calibration. The window says so on
            % screen, not only in the export header.
            [pd, ~] = localData(testCase, 'complete');
            R = pd.rel.out.ssrho{1};
            R.evaluated.matched = true;
            R.evaluated.pairs = 24;
            R.evaluated.cmdstan_version = '2.39.0';
            pd.rel.out.ssrho = {R};
            viewer = localViewer(testCase, pd);
            localFire(testCase, viewer, 'Show variance components');
            win = findall(groot, 'Type', 'figure', 'Name', 'Dynamic reliability: variance components');
            testCase.assertNumElements(win, 1);
            note = findall(win, 'Tag', 'psyrat_dynrel_varcomp_note');
            testCase.assertNumElements(note, 1);
            shown = localJoin(note.String);
            testCase.verifySubstring(shown, ['No decision about variation between participants is made: ' ...
                'the cutoffs were calibrated with draws from CmdStan 2.36.0 and apply also to CmdStan ' ...
                '2.38.0, which reproduced all 998 calibration fits draw for draw on the cluster the ' ...
                'calibration ran on; this fit''s draws come ' ...
                'from CmdStan 2.39.0, which has not been shown to reproduce the calibration.']);
            testCase.verifyFalse(contains(shown, 'is detected'));
            testCase.verifyFalse(contains(shown, 'is not detected'));
        end

        function testParticipantWindowCarriesTheEstimandNote(testCase)
            [pd, S] = localData(testCase, 'complete');
            viewer = localViewer(testCase, pd);
            localFire(testCase, viewer, 'Show per-participant table');
            win = findall(groot, 'Type', 'figure', 'Name', 'Dynamic reliability: per-participant');
            testCase.assertNumElements(win, 1);
            tbl = findall(win, 'Type', 'uitable');
            data = tbl.Data;
            T = S.strata.ssrel_table;
            testCase.verifyEqual(size(data, 1), 12);
            % Every row is that participant's own: find the label column and
            % one coefficient column by value.
            labelcol = find(cellfun(@(c) ischar(c) || isstring(c), data(1, :)) & ...
                arrayfun(@(k) isequal(cellstr(string(data(:, k))), T.id), 1:size(data, 2)), 1);
            testCase.assertNotEmpty(labelcol, 'the participant labels are shown in the fit''s order');
            num = cellfun(@(c) isnumeric(c) && isscalar(c), data(1, :));
            shown = cell2mat(data(:, num));
            want = round(T.gen_pt, 3);     % the window shows three decimals
            testCase.assertTrue(all(isfinite(want)) && numel(unique(want)) > 6, ...
                'the stand-in medians are distinct enough to identify a column');
            hit = any(all(abs(shown - want) < 1e-9, 1));
            testCase.verifyTrue(hit, 'a column holds each participant''s own G median');
            note = findall(win, 'Tag', 'psyrat_dynrel_subject_target_note');
            testCase.assertNumElements(note, 1, 'the participant window carries a note');
            % Each line is a sentence of its own: the score-evidence line used
            % to run into the next one ("(24 trial pairs) Point estimates").
            shown = localJoin(note.String);
            testCase.verifyEqual(shown, localSentences(psyrat_gamma_ssrho_lines(S, 'participants')));
            testCase.verifySubstring(shown, '(24 trial pairs). Point estimates are posterior medians');
            testCase.verifyFalse(contains(shown, '..'), 'no doubled period');
            testCase.verifyTrue(endsWith(shown, 'only).'), 'the note ends with a period');
        end

        function testExportsCarryTheLinesOfTheirOwnTable(testCase)
            [pd, S] = localData(testCase, 'complete');
            viewer = localViewer(testCase, pd);
            fx = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            result = psyrat_gamma_ssrho_lines(pd.rel);

            % Participant table.
            file = fullfile(fx.Folder, 'participants.csv');
            localFireSave(testCase, viewer, 'Save per-participant table (CSV)', file);
            testCase.assertTrue(isfile(file), 'the participant export was not written');
            text = fileread(file);
            part = psyrat_gamma_ssrho_lines(S, 'participants');
            for k = 1:numel(part)
                testCase.verifyTrue(localHasLine(text, part{k}), sprintf('participant line %d', k));
            end
            for k = 1:numel(result)
                testCase.verifyTrue(localHasLine(text, result{k}), sprintf('result line %d', k));
            end
            testCase.verifyFalse(contains(text, 'Components (Gamma analysis 21)'), ...
                'the component lines belong to the other export');
            localVerifyNoSurfaceWording(testCase, text);
            testCase.verifySubstring(text, 'P-117');
            testCase.verifySubstring(text, 'gen_pt');

            % Component table.
            file = fullfile(fx.Folder, 'components.csv');
            localFireSave(testCase, viewer, 'Save variance table (CSV)', file);
            testCase.assertTrue(isfile(file), 'the component export was not written');
            text = fileread(file);
            comp = psyrat_gamma_ssrho_lines(S, 'components');
            for k = 1:numel(comp)
                testCase.verifyTrue(localHasLine(text, comp{k}), sprintf('component line %d', k));
            end
            for k = 1:numel(result)
                testCase.verifyTrue(localHasLine(text, result{k}), sprintf('result line %d', k));
            end
            testCase.verifyFalse(contains(text, 'Estimand: per-participant table'), ...
                'the participant lines belong to the other export');
            localVerifyNoSurfaceWording(testCase, text);
            testCase.verifySubstring(text, 'tau_h(copula)');
        end

        function testTrialsFieldRescoresTheParticipantTable(testCase)
            % A blank field is the default, 24 trial pairs (the score length
            % the feasibility study evaluated); the word observed gives each
            % participant's own number of observed pairs (10 here); a number
            % gives that length for everyone.
            pd = localData(testCase, 'complete');
            viewer = localViewer(testCase, pd);
            % The label and its tooltip say so.
            lbl = localLabel(testCase, viewer, 'Trials n');
            testCase.verifyEqual(localJoin(lbl.String), 'Trials n'' (blank = 24, or observed):');
            testCase.verifySubstring(lbl.Tooltip, 'Blank: 24 trial pairs');
            testCase.verifySubstring(lbl.Tooltip, 'observed');
            % A positive number below one half rounds to 0 but is scored at
            % one pair (the summary applies max(1, round(obs))), so the
            % tooltip gives the floor.
            testCase.verifySubstring(lbl.Tooltip, 'rounded to a whole number of pairs (at least 1)');
            % Zero or a negative number is no length: it is cleared and
            % scored as blank, so the tooltip asks for a positive number.
            testCase.verifySubstring(lbl.Tooltip, 'or a positive number for that length');
            testCase.verifySubstring(lbl.Tooltip, 'Any other entry is cleared and scored as blank.');
            dflt = psyrat_gamma_ssrho_summary(pd.rel);
            own = psyrat_gamma_ssrho_summary(pd.rel, 'obs', 'observed');
            twelve = psyrat_gamma_ssrho_summary(pd.rel, 'obs', 12);
            testCase.assertGreaterThan(abs(dflt.strata.ssrel_table.gen_pt(1) - own.strata.ssrel_table.gen_pt(1)), 1e-3);
            testCase.assertGreaterThan(abs(twelve.strata.ssrel_table.gen_pt(1) - own.strata.ssrel_table.gen_pt(1)), 1e-3);
            % Each request in turn, and the blank field again at the end, so a
            % cached table of another request would be caught.
            cases = {'', dflt; 'observed', own; ' Observed ', own; '12', twelve; '', dflt};
            fx = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            for k = 1:size(cases, 1)
                localSetEditByLabel(testCase, viewer, 'Trials n', cases{k, 1});
                file = fullfile(fx.Folder, sprintf('participants%d.csv', k));
                localFireSave(testCase, viewer, 'Save per-participant table (CSV)', file);
                text = fileread(file);
                S = cases{k, 2};
                part = psyrat_gamma_ssrho_lines(S, 'participants');
                testCase.verifyTrue(localHasLine(text, part{2}), ...
                    sprintf('case %d: the header names the fitted and scored lengths', k));
                written = readtable(file, 'NumHeaderLines', localHeaderCount(text), 'Delimiter', ',', 'TextType', 'string');
                testCase.verifyEqual(written.gen_pt, S.strata.ssrel_table.gen_pt, 'AbsTol', 1e-10, ...
                    sprintf('case %d', k));
            end
            part = psyrat_gamma_ssrho_lines(dflt, 'participants');
            testCase.verifySubstring(part{2}, ...
                'n = 24 trial pairs for every participant (the default). Fitted length: 10 complete');
        end

        function testAnEntryTheFieldCannotUseIsClearedAndScoredAtTheDefault(testCase)
            % Text that is neither observed nor a positive number (a
            % misspelled observed, zero, a negative number) cannot be used.
            % It is scored at the default, 24 trial pairs, and the field is
            % cleared, so the field shows the length that was used. A usable
            % entry stays as typed.
            pd = localData(testCase, 'complete');
            viewer = localViewer(testCase, pd);
            dflt = psyrat_gamma_ssrho_summary(pd.rel);
            fx = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            typed = {'observd', '0', '-10', 'Inf', 'obs'};
            for k = 1:numel(typed)
                localSetEditByLabel(testCase, viewer, 'Trials n', typed{k});
                file = fullfile(fx.Folder, sprintf('unusable%d.csv', k));
                localFireSave(testCase, viewer, 'Save per-participant table (CSV)', file);
                text = fileread(file);
                part = psyrat_gamma_ssrho_lines(dflt, 'participants');
                testCase.verifyTrue(localHasLine(text, part{2}), sprintf('"%s" is scored at the default', typed{k}));
                written = readtable(file, 'NumHeaderLines', localHeaderCount(text), 'Delimiter', ',', 'TextType', 'string');
                testCase.verifyEqual(written.gen_pt, dflt.strata.ssrel_table.gen_pt, 'AbsTol', 1e-10, typed{k});
                testCase.verifyEqual(char(localEditByLabel(testCase, viewer, 'Trials n').String), '', ...
                    sprintf('"%s" is cleared from the field', typed{k}));
            end
            for usable = {'observed', '12'}
                localSetEditByLabel(testCase, viewer, 'Trials n', usable{1});
                file = fullfile(fx.Folder, sprintf('usable-%s.csv', usable{1}));
                localFireSave(testCase, viewer, 'Save per-participant table (CSV)', file);
                testCase.verifyEqual(char(localEditByLabel(testCase, viewer, 'Trials n').String), usable{1});
            end
        end

        function testAFailedStageIsShownAsSuch(testCase)
            [pd, S] = localData(testCase, 'margins_failed');
            viewer = localViewer(testCase, pd);
            one = psyrat_gamma_ssrho_lines(S);
            testCase.assertEqual(numel(one), 1);
            testCase.assertSubstring(one{1}, 'Estimand: none reported (Gamma analysis 21).');

            localFire(testCase, viewer, 'Show per-participant table');
            win = findall(groot, 'Type', 'figure', 'Name', 'Dynamic reliability: per-participant');
            testCase.assertNumElements(win, 1);
            note = findall(win, 'Tag', 'psyrat_dynrel_subject_target_note');
            testCase.assertNumElements(note, 1);
            testCase.verifyEqual(localJoin(note.String), localSentences(one));
            data = findall(win, 'Type', 'uitable').Data;
            num = cellfun(@(c) isnumeric(c) && isscalar(c), data(1, :));
            shown = cell2mat(data(:, num));
            % Only the moderator and the pair counts are finite; no coefficient is.
            T = S.strata.ssrel_table;
            testCase.verifyTrue(all(isnan(T.gen_pt)) && all(isnan(T.dep_pt)));
            testCase.verifyLessThanOrEqual(nnz(all(isfinite(shown), 1)), 4, ...
                'no coefficient column of a failed run holds a number');

            localFire(testCase, viewer, 'Show variance components');
            win = findall(groot, 'Type', 'figure', 'Name', 'Dynamic reliability: variance components');
            testCase.assertNumElements(win, 1);
            testCase.verifyEqual(size(findall(win, 'Type', 'uitable').Data, 1), 0);
            note = findall(win, 'Tag', 'psyrat_dynrel_varcomp_note');
            testCase.assertNumElements(note, 1);
            testCase.verifyEqual(localJoin(note.String), localSentences(one));

            fx = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            file = fullfile(fx.Folder, 'failed.csv');
            localFireSave(testCase, viewer, 'Save per-participant table (CSV)', file);
            text = fileread(file);
            testCase.verifyTrue(localHasLine(text, one{1}));
            testCase.verifyTrue(localHasLine(text, ...
                ['No participant correlation, G or D is stored. ' pd.rel.out.ssrho{1}.message]));
            localVerifyNoSurfaceWording(testCase, text);
        end

    end
end

%==========================================================================
function [pd, S] = localData(testCase, kind)
% psyrat_data around a stand-in Gamma 21 result, and its default summary.
fx = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
REL = PsyRATGammaSsrhoFakeFit.result(fx.Folder, kind);
pd = struct('rel', REL, 'ver', 'test');
S = psyrat_gamma_ssrho_summary(REL);
end

function [pd, titleText] = localNoticeData(testCase, source)
pd = localData(testCase, 'complete');
if strcmp(source, 'diagnostics')
    pd.rel.out.conv.ndivergent = 1;
    titleText = 'Estimation diagnostics';
else
    pd.rel.engine = 'hmc';
    titleText = 'Native estimation engine';
end
end

function state = localOpenWithNoticeAction(pd, titleText, action)
% Run the real loader. Only interact with figures created by this call.
before = findall(groot, 'Type', 'figure');
state = struct('acted', false, 'viewerBeforeAction', false, 'watchdogFired', false);
cleanupFigures = onCleanup(@() localDeleteViewerFigures(before)); %#ok<NASGU>
guard = timer('StartDelay', 10, 'TimerFcn', @releaseUnexpectedWait);
cleanupGuard = onCleanup(@() localDeleteNoticeTimer(guard));
start(guard);
if ~isempty(action)
    actor = timer('StartDelay', 0.25, 'ExecutionMode', 'fixedSpacing', ...
        'Period', 0.25, 'TimerFcn', @actOnNotice);
    cleanupActor = onCleanup(@() localDeleteNoticeTimer(actor));
    start(actor);
end

psyrat_startview('psyrat_prefs', psyrat_defaults(), 'psyrat_data', pd);
clear cleanupActor cleanupGuard

state.nViewers = numel(localNewDynamicViewers(before));
notices = localNewNoticeFigures(before);
state.nNotices = numel(notices);
state.nBlockingNotices = nnz(arrayfun(@(h) strcmp(h.WindowStyle, 'modal'), notices));

    function actOnNotice(t, ~)
        notice = setdiff(findall(groot, 'Type', 'figure', 'Name', titleText), before);
        if ~isscalar(notice) || ~strcmp(notice.Visible, 'on')
            return;
        end
        state.viewerBeforeAction = ~isempty(localNewDynamicViewers(before));
        if strcmp(action, 'delete')
            delete(notice);
        else
            btn = findall(notice, 'Style', 'pushbutton', 'Tag', 'psyrat_diagnostic_ok', 'String', 'OK');
            if ~isscalar(btn)
                return;
            end
            feval(btn.Callback, btn, []);
        end
        state.acted = true;
        stop(t);
    end

    function releaseUnexpectedWait(~, ~)
        % Also handles an unintended wait on a stock warning dialog.
        state.watchdogFired = true;
        delete(localNewNoticeFigures(before));
    end
end

function figures = localNewNoticeFigures(before)
figures = findall(groot, 'Type', 'figure', '-regexp', 'Name', ...
    '^(Estimation diagnostics|Native estimation engine)$');
figures = setdiff(figures, before);
end

function figures = localNewDynamicViewers(before)
figures = setdiff(findall(groot, 'Type', 'figure', 'Tag', 'psyrat_gui_dynrelview'), before);
end

function localDeleteViewerFigures(before)
delete(localNewNoticeFigures(before));
delete(localNewDynamicViewers(before));
end

function localDeleteNoticeTimer(t)
stop(t);
delete(t);
end

function viewer = localViewer(testCase, pd)
name = 'Dynamic Reliability: View Results';
delete(findall(groot, 'Type', 'figure', 'Name', name));
psyrat_startview_dynrel('psyrat_prefs', psyrat_defaults(), 'psyrat_data', pd);
viewer = findall(groot, 'Type', 'figure', 'Name', name);
testCase.assertNumElements(viewer, 1, 'expected one dynamic-reliability viewer');
end

function localFire(testCase, fig, label)
% Calls the callback of the push button with this exact label.
btns = findall(fig, 'Style', 'pushbutton');
hit = btns(arrayfun(@(h) strcmp(localJoin(h.String), label), btns));
testCase.assertNumElements(hit, 1, sprintf('button "%s" not found', label));
cb = hit.Callback;
if iscell(cb)
    fcn = cb{1};
    fcn(hit, [], cb{2:end});
else
    cb(hit, []);
end
end

function localFireSave(testCase, fig, label, file)
global PSYRAT_FAKE_SAVE %#ok<GVMIS>
PSYRAT_FAKE_SAVE = file;
localFire(testCase, fig, label);
end

function lbl = localLabel(testCase, fig, labelprefix)
% The text control whose string starts with labelprefix.
lbl = [];
for h = findall(fig, 'Style', 'text')'
    if startsWith(localJoin(h.String), labelprefix)
        lbl = h;
        break
    end
end
testCase.assertNotEmpty(lbl, sprintf('"%s" label not found on the viewer', labelprefix));
end

function localSetEditByLabel(testCase, fig, labelprefix, str)
% Types into the edit box that shares its layout row with the label that
% starts with labelprefix (the viewer's controls carry no tags; the same
% approach as TestExportCallbacks).
set(localEditByLabel(testCase, fig, labelprefix), 'String', str);
end

function ed = localEditByLabel(testCase, fig, labelprefix)
% The edit box that shares its layout row with the label that starts with
% labelprefix.
lbl = localLabel(testCase, fig, labelprefix);
p = get(lbl, 'Position');
eds = findall(fig, 'Style', 'edit');
match = arrayfun(@(h) abs(h.Position(2) - p(2)) < 5, eds);
testCase.assertEqual(nnz(match), 1, 'expected one edit box on the label''s row');
ed = eds(match);
end

function s = localSentences(lines)
% The window form of disclosure lines: a closing period added to each line
% that has none, the lines joined by a space.
for k = 1:numel(lines)
    if isempty(regexp(lines{k}, '[.?!]\s*$', 'once'))
        lines{k} = [lines{k} '.'];
    end
end
s = strjoin(reshape(lines, 1, []), ' ');
end

function s = localJoin(s)
% A uicontrol String as one char row.
if iscell(s)
    s = strjoin(s(:)', ' ');
elseif size(s, 1) > 1
    s = strjoin(cellstr(s)', ' ');
end
s = char(s);
end

function tf = localHasLine(text, line)
% True when the CSV holds the header line, as written (a line with a comma
% or a quote is one quoted spreadsheet field).
if contains(line, ',') || contains(line, '"')
    line = ['"' strrep(line, '"', '""') '"'];
end
tf = contains(text, [line newline]);
end

function n = localHeaderCount(text)
% Number of lines before the table's own column-name row.
lines = splitlines(text);
n = find(startsWith(lines, 'stratum,') | startsWith(lines, 'id,') | contains(lines, ',gen_pt,'), 1) - 1;
end

function localVerifyNoSurfaceWording(testCase, text)
% Sentences of other designs' exports that would misdescribe this one.
foreign = {'Reliability surface n''', 'surface = population average', ...
    'typical person (delta_p = 0)', 'rho_e,12(copula)', 'gamma estimand #2'};
for k = 1:numel(foreign)
    testCase.verifyFalse(contains(text, foreign{k}), ...
        sprintf('another design''s sentence appears: %s', foreign{k}));
end
end

function localTeardownShadow(testCase)
clear global PSYRAT_FAKE_SAVE
if ~isempty(testCase.ShadowDir) && isfolder(testCase.ShadowDir)
    % The base-class teardown may already have restored the path.
    if any(strcmp(strsplit(path, pathsep), testCase.ShadowDir))
        rmpath(testCase.ShadowDir);
    end
    rmdir(testCase.ShadowDir, 's');
end
close(findall(0, 'Type', 'figure', 'Tag', 'psyrat_output'));
end
