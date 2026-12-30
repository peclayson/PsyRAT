classdef TestG125VarcompDisplay < PsyRATTestBase
    %TESTG125VARCOMPDISPLAY The dynamic-reliability variance-components window
    %(psyrat_startview_dynrel, "Show variance components") and its CSV export.
    %
    %The window shows six data columns plus one empty, display-only column after "CI upper",
    %to keep a vertical overlay scrollbar off the CI digits (native verification required). These
    %tests check what must stay true on any platform: the six data columns equal the export
    %builder's rows, the extra column is empty and never exported, the columns fit the table
    %without a horizontal scrollbar, the cut-posterior and nonconcurrent-DoD notes keep their
    %exact wording (and the right family noun) without overlapping the table, and windows
    %without a note keep their height. Whether a note's full text is visible on a given
    %display is checked on that display; it is not asserted here.
    %
    %Fixtures: G125VarcompFixture (constants and the frozen nonconcurrent-DoD reference lane).
    %No model is fitted: a shadow psyrat_computevarcomp fails any test that reaches estimation.

    properties (Constant)
        DataColumns = {'Stratum', 'Component', 'Symbol', 'Estimate', 'CI lower', 'CI upper'};
        DataWidths = {120 440 130 80 80 80};
        RowHeaderPx = 40;          % numbered row header of the table
        Slack = 20;                % grid slack a rendered uitable needs
        ScrollbarAllowance = 18;   % a vertical scrollbar's width
        CutNote = ['Modular CUT posterior: rho_e,12(copula) is estimated conditionally on ' ...
            'the retained margin draws with no copula feedback; intervals are not full ' ...
            'joint-posterior credible intervals. See the exported header for the full provenance.'];
    end

    methods (TestMethodSetup)
        function installEngineTripwire(testCase)
            d = tempname;
            mkdir(d);
            fid = fopen(fullfile(d, 'psyrat_computevarcomp.m'), 'w');
            fprintf(fid, '%s\n', ...
                'function varargout = psyrat_computevarcomp(varargin) %#ok<STOUT>', ...
                'assignin(''base'', ''PSYRAT_VARCOMP_DISPLAY_ENGINE_REACHED'', true);', ...
                'error(''TestG125VarcompDisplay:engineReached'', ''A display test reached estimation.'');', ...
                'end');
            fclose(fid);
            evalin('base', 'clear PSYRAT_VARCOMP_DISPLAY_ENGINE_REACHED');
            addpath(d, '-begin');
            rehash;
            clear psyrat_computevarcomp
            testCase.assertTrue(startsWith(which('psyrat_computevarcomp'), d), ...
                'the estimation tripwire must be the resolved psyrat_computevarcomp');
            w = warning('off', 'dynrel:dodinvalidity');
            before = findall(groot, 'Type', 'figure');
            testCase.addTeardown(@() warning(w));
            testCase.addTeardown(@() delete(setdiff(findall(groot, 'Type', 'figure'), before)));
            testCase.addTeardown(@() localRemoveDir(d));
            testCase.addTeardown(@() testCase.verifyFalse( ...
                evalin('base', 'exist(''PSYRAT_VARCOMP_DISPLAY_ENGINE_REACHED'', ''var'') == 1'), ...
                'a display test reached estimation'));
        end
    end

    methods (Test)

        function testDataColumnsMatchBuilderAcrossDesigns(testCase)
            %Columns 1-6: names, widths, values rounded to 4 decimals as numbers, signs and
            %row order equal the export builder's rows.
            for kind = {'plain', 'cut', 'dod_gaussian', 'dod_gamma'}
                pd = localFixture(testCase, kind{1});
                [~, t] = localVarcompWindow(testCase, pd);
                names = reshape(cellstr(t.ColumnName), 1, []);
                testCase.assertGreaterThanOrEqual(numel(names), 6, kind{1});
                testCase.verifyEqual(names(1:6), TestG125VarcompDisplay.DataColumns, kind{1});
                cw = t.ColumnWidth;
                testCase.verifyEqual(cw(1:6), TestG125VarcompDisplay.DataWidths, kind{1});
                T = localBuilderTable(pd);
                expected = [cellstr(string(T.stratum)) cellstr(string(T.component)) ...
                    cellstr(string(T.symbol)) num2cell(round(T.estimate, 4)) ...
                    num2cell(round(T.ci_lower, 4)) num2cell(round(T.ci_upper, 4))];
                testCase.assertGreaterThan(size(expected, 1), 0, [kind{1} ': the fixture must yield rows']);
                testCase.verifyEqual(t.Data(:, 1:6), expected, ...
                    [kind{1} ': the displayed data columns must equal the builder rows']);
            end
        end

        function testSpacerColumnIsEmptyAndDisplayOnly(testCase)
            %A seventh column follows "CI upper": empty header, every cell empty, not editable.
            for kind = {'plain', 'dod_gaussian', 'dod_gamma'}
                [~, t] = localVarcompWindow(testCase, localFixture(testCase, kind{1}));
                names = reshape(cellstr(t.ColumnName), 1, []);
                testCase.verifyNumElements(names, 7, [kind{1} ': the table needs its empty seventh column']);
                if numel(names) ~= 7; continue; end
                testCase.verifyEqual(names{7}, '', kind{1});
                testCase.verifyEqual(size(t.Data, 2), 7, kind{1});
                testCase.verifyTrue(all(cellfun(@(x) ischar(x) && isempty(x), t.Data(:, 7))), ...
                    [kind{1} ': every cell of the seventh column must be empty']);
                cw = t.ColumnWidth;
                testCase.verifyTrue(isnumeric(cw{7}) && cw{7} > 0, kind{1});
                ed = t.ColumnEditable;
                testCase.verifyTrue(isempty(ed) || ~any(ed), [kind{1} ': no column may be editable']);
            end
        end

        function testColumnsFitTableWithScrollbarRoom(testCase)
            %Row header + every column + slack + a vertical scrollbar fit the table, so no
            %horizontal scrollbar appears.
            [~, t] = localVarcompWindow(testCase, localFixture(testCase, 'plain'));
            cw = t.ColumnWidth;
            testCase.assertTrue(all(cellfun(@isnumeric, cw)), 'every column needs a numeric width');
            tp = getpixelposition(t);
            need = TestG125VarcompDisplay.RowHeaderPx + sum(cellfun(@(x) x, cw)) + ...
                TestG125VarcompDisplay.Slack + TestG125VarcompDisplay.ScrollbarAllowance;
            testCase.verifyLessThanOrEqual(need, tp(3), sprintf( ...
                '%d px of header, columns, slack and scrollbar must fit the %.1f px table', need, tp(3)));
        end

        function testCutNoteIsVerbatimAndClearOfTable(testCase)
            [vf, t] = localVarcompWindow(testCase, localFixture(testCase, 'cut'));
            localVerifyNote(testCase, vf, t, 'Modular CUT posterior', TestG125VarcompDisplay.CutNote, 'cut');
            testCase.verifyEmpty(localTextByPrefix(vf, 'Nonconcurrent counterfactual estimand'), ...
                'a cut-copula result must not show the DoD note');
        end

        function testDodNoteIsVerbatimWithFamilyAndClearOfTable(testCase)
            fams = {'dod_gaussian', 'Gaussian', 'Gamma'; 'dod_gamma', 'Gamma', 'Gaussian'};
            for r = 1:size(fams, 1)
                [vf, t] = localVarcompWindow(testCase, localFixture(testCase, fams{r, 1}));
                note = localVerifyNote(testCase, vf, t, 'Nonconcurrent counterfactual estimand', ...
                    localDodNote(fams{r, 2}), fams{r, 1});
                testCase.verifyFalse(contains(localJoin(note.String), [fams{r, 3} ' margins']), ...
                    sprintf('%s: the note must not name %s margins', fams{r, 1}, fams{r, 3}));
                testCase.verifyEmpty(localTextByPrefix(vf, 'Modular CUT posterior'), ...
                    [fams{r, 1} ': a DoD result must not show the cut note']);
            end
        end

        function testCsvExportIsBuilderTable(testCase)
            %"Save variance table" writes exactly the builder table: its CSV ends with the bytes
            %writetable produces for that table, so no display column reaches the export.
            cleaner = localInstallSaveShadow(); %#ok<NASGU>
            for kind = {'plain', 'dod_gaussian', 'dod_gamma'}
                pd = localFixture(testCase, kind{1});
                viewer = localViewer(testCase, pd);
                out = [tempname '.csv'];
                localFireSave(testCase, viewer, out);
                testCase.assertTrue(isfile(out), [kind{1} ': the variance CSV was not written']);
                T = localBuilderTable(pd);
                ref = [tempname '.csv'];
                writetable(T, ref, 'WriteVariableNames', true);
                got = localFileLines(out);
                want = localFileLines(ref);
                delete(out); delete(ref);
                testCase.assertGreaterThan(numel(want), 1, kind{1});
                testCase.verifyEqual(want{1}, strjoin(T.Properties.VariableNames, ','), kind{1});
                testCase.assertGreaterThanOrEqual(numel(got), numel(want), kind{1});
                testCase.verifyEqual(got(end - numel(want) + 1:end), want, ...
                    [kind{1} ': the exported table must be exactly the builder table']);
            end
        end

        function testNoNoteWindowKeepsHeight(testCase)
            [vf, t] = localVarcompWindow(testCase, localFixture(testCase, 'plain'));
            fp = getpixelposition(vf);
            testCase.verifyEqual(fp(4), 360, 'AbsTol', 0.5);
            testCase.verifyEqual(t.Units, 'normalized');
            testCase.verifyEqual(t.Position, [0.02 0.02 0.96 0.96], 'AbsTol', 1e-12);
            testCase.verifyEmpty(localTextByPrefix(vf, 'Modular CUT posterior'));
            testCase.verifyEmpty(localTextByPrefix(vf, 'Nonconcurrent counterfactual estimand'));
        end

    end
end


function note = localVerifyNote(testCase, vf, t, prefix, want, what)
%exact words; the note lies inside the window and wholly below the table
note = localTextByPrefix(vf, prefix);
testCase.assertNotEmpty(note, sprintf('%s: the "%s..." note must be on the window', what, prefix));
testCase.verifyEqual(localJoin(note.String), want, [what ': the note must keep its exact wording']);
np = getpixelposition(note);
tp = getpixelposition(t);
fp = getpixelposition(vf);
testCase.verifyGreaterThanOrEqual(np(2), 0, [what ': note bottom inside the window']);
testCase.verifyGreaterThan(np(4), 0, [what ': note has height']);
testCase.verifyLessThanOrEqual(np(2) + np(4), tp(2) + 0.5, [what ': the note must not overlap the table']);
testCase.verifyLessThanOrEqual(tp(2) + tp(4), fp(4) + 0.5, [what ': table inside the window']);
end

function s = localDodNote(fam)
s = ['Nonconcurrent counterfactual estimand: the four constituents are treated as not ' ...
    'measured together, so all six error covariances between them are zero. This is the ' ...
    'full Bayesian posterior of four conditionally ' ...
    'independent ' fam ' margins (no dependence module exists) - not a concurrent ' ...
    'reliability, and not a cut posterior. See the exported header for the full provenance.'];
end

function pd = localFixture(testCase, kind)
%fixture plus the precondition that it reaches the intended note branch
pd = G125VarcompFixture(kind, testCase.projectRoot());
s = localSummary(pd);
hasCut = ~isempty(s.copula_labels);
hasDod = isfield(s, 'dod_labels') && ~isempty(s.dod_labels);
isGamma = isfield(s, 'isgamma') && s.isgamma;
switch kind
    case 'plain'
        testCase.assertFalse(hasCut || hasDod, 'plain: no note carrier expected');
    case 'cut'
        testCase.assertTrue(hasCut && ~hasDod, 'cut: the cut-copula labels must reach the summary');
    case 'dod_gaussian'
        testCase.assertTrue(hasDod && ~hasCut && ~isGamma, 'dod_gaussian: Gaussian DoD labels expected');
    case 'dod_gamma'
        testCase.assertTrue(hasDod && ~hasCut && isGamma, 'dod_gamma: gamma DoD labels expected');
end
end

function s = localSummary(pd)
%the viewer's default request for these difference designs (estimand control disabled at
%its first entry, one facet, no surface target)
s = psyrat_dynrel_summary(pd.rel, 'CI', 0.95, 'obs', [], 'marginal', 0);
end

function T = localBuilderTable(pd)
T = psyrat_dynrel_varcomp_concat(localSummary(pd));
end

function viewer = localViewer(testCase, pd)
name = 'Dynamic Reliability: View Results';
delete(findall(groot, 'Type', 'figure', 'Name', name));
psyrat_startview_dynrel('psyrat_prefs', psyrat_defaults(), 'psyrat_data', pd);
viewer = findall(groot, 'Type', 'figure', 'Name', name);
testCase.assertNumElements(viewer, 1, 'expected one dynamic-reliability viewer');
end

function [vf, t] = localVarcompWindow(testCase, pd)
viewer = localViewer(testCase, pd);
name = 'Dynamic reliability: variance components';
delete(findall(groot, 'Type', 'figure', 'Name', name));
localFire(testCase, viewer, 'Show variance components');
vf = findall(groot, 'Type', 'figure', 'Name', name);
testCase.assertNumElements(vf, 1, 'expected one variance-components window');
t = findall(vf, 'Type', 'uitable');
testCase.assertNumElements(t, 1, 'expected one variance-components table');
end

function localFire(testCase, fig, label)
btns = findall(fig, 'Style', 'pushbutton');
hit = btns(arrayfun(@(h) contains(localJoin(h.String), label), btns));
testCase.assertNumElements(hit, 1, sprintf('button "%s" not found', label));
cb = hit.Callback;
if iscell(cb); fcn = cb{1}; fcn(hit, [], cb{2:end}); else; cb(hit, []); end
end

function localFireSave(testCase, fig, outfile)
global PSYRAT_FAKE_SAVE %#ok<GVMIS> -- read by the uiputfile shadow
PSYRAT_FAKE_SAVE = outfile;
c = onCleanup(@() localClearFakeSave()); %#ok<NASGU>
localFire(testCase, fig, 'Save variance table');
end

function localClearFakeSave()
global PSYRAT_FAKE_SAVE %#ok<GVMIS>
PSYRAT_FAKE_SAVE = [];
end

function cleaner = localInstallSaveShadow()
%a uiputfile that answers from PSYRAT_FAKE_SAVE instead of opening a dialog
shadowdir = tempname;
mkdir(shadowdir);
fid = fopen(fullfile(shadowdir, 'uiputfile.m'), 'w');
fprintf(fid, '%s\n', ...
    'function [filename,pathname,filterindex] = uiputfile(varargin)', ...
    'global PSYRAT_FAKE_SAVE', ...
    '[p,n,e] = fileparts(PSYRAT_FAKE_SAVE);', ...
    'filename = [n e]; pathname = [p filesep]; filterindex = 1;', ...
    'end');
fclose(fid);
addpath(shadowdir, '-begin');
rehash;
cleaner = onCleanup(@() localRemoveDir(shadowdir));
end

function h = localTextByPrefix(fig, prefix)
h = [];
txts = findall(fig, 'Style', 'text');
for j = 1:numel(txts)
    if strncmp(localJoin(txts(j).String), prefix, numel(prefix))
        h = txts(j);
        return;
    end
end
end

function s = localJoin(s)
if iscell(s); s = strjoin(cellfun(@char, s(:)', 'UniformOutput', false), ' ');
elseif size(s, 1) > 1; s = strjoin(cellstr(s)', ' '); end
s = char(string(s));
end

function c = localFileLines(f)
c = splitlines(string(fileread(f)));
if ~isempty(c) && c(end) == ""; c(end) = []; end
c = cellstr(c);
end

function localRemoveDir(d)
if any(strcmp(strsplit(path, pathsep), d)); rmpath(d); end
rehash;
if isfolder(d); rmdir(d, 's'); end
end
