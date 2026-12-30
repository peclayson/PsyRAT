classdef TestG125GuiLayout < PsyRATTestBase
    %G125 (queue row 45; ledger G125): GUI layout defects that the manual's
    %screenshots capture. Each test builds the REAL window or figure from an
    %existing synthetic fixture (no fit, no saved result, no data file outside
    %the repository) and reads its built geometry.
    %
    %EVIDENCE BOUNDARY. This class asserts direct geometry and preservation
    %only: control rectangles, axes-label boxes, window edges, reading order,
    %and necessary-condition widths anchored to the width at which a capture
    %showed the defect. It does NOT decide whether a label fits its control.
    %
    %Why there is no label-fit assertion here. The first RED
    %(audit/implementation-20261011-queue/g125/red-launch.log; the test bytes
    %are kept as TestG125GuiLayout-red1.m) tried a label proxy: a hidden text
    %control's Extent plus a pad measured from the captures. Its calibration
    %failed. At fsize 13 it called whole only 3 of 9 captured-whole DoD labels,
    %2 of 4 popups and 2 of 4 symbols. Each pad interval consistent with the
    %captures excluded the chosen pad: buttons [-29, -23) against 12, popups
    %[-35, 15) against 42, symbols [-4, 1) against 8. Under -batch, Extent
    %measured "Back to Home" at 114.7 px, against 80.5 px rendered in the
    %native look F capture (a ratio of about 1.42; why, whether pixel density,
    %font substitution or both, is not established). A headless Extent is
    %therefore not an oracle for native label fit, and no pad is re-tuned here.
    %Label extents are logged as DIAGNOSTIC lines only. Whether a label is
    %whole is settled by the native look, not by this class.
    %
    %Text-dependent geometry (axes label boxes) is measured with the same
    %headless text metrics. Those metrics run larger than the native ones
    %above, so a headless pass on "label clears X" is conservative but still
    %not native acceptance.
    %
    %ENGINE TRIPWIRE. No route here should reach estimation. A shadow
    %psyrat_computevarcomp is first on the path in every test; reaching it
    %errors and is reported in teardown.

    properties (Constant)
        %Widths at which a capture showed the defect. A repaired control
        %must be wider: a necessary condition, not proof of fit.
        DodClipWidth = 94;          % look F native capture: two labels clipped at 94 px
        EngineClipWidth = 170;      % input_main.png (native): "Automatic (recom..." at 170 px
        OccasionClipWidth = 170;    % viewer_trt.png (exportapp, not native): "Single-occasion (n..." at 170 px
        %G125 phase 21: native session C (2026-10-11) captures, named below.
        EquistabClipWidth = 170;    % N4-equistab-clipped-C.png: "Equivalence + ..." at 170 px
        CriterionClipWidth = 155;   % N9-criterion-equistab-C.png: "Equivalence ..." at 155 px
        InputsSplitClipWidth = 170; % input_main-C-engine-pass.png: "Parallel (equal ..." and "Population (sha..." at 170 px
        GenerateClipWidth = 102;    % viewer_trt-C-before-equistab-fix.png: "Figures/Table" at 102 px (six-button row)
        GenerateWholeWidth = 124;   % N6-generate-settings-C.png: "Figures/Tables" whole at 124 px, same font (five-button row)
        %Estimated native need of a closed popup: PopupInsetPx + text +
        %PopupReservePx, with text = Helvetica advance units x PopupPxPerUnit x
        %fsize/11. Measured on the 2x captures and halved: left inset 5.5 px; the
        %largest reserve after a truncation ellipsis, 34.5 px (N4; the true reserve
        %is at most that, so the need is conservative). 0.01725 px/unit reproduces
        %the rendered "Automatic (recommended)" (203 px), "Parallel (equal"
        %(110 px), "Equivalence" (94 px) and "Dependability" (104.5 px). The
        %fsize 13 scaling is an assumption. An estimate from native pixels, never a
        %headless Extent; the native look decides.
        PopupInsetPx = 5.5;
        PopupReservePx = 34.5;
        PopupPxPerUnit = 0.01725;
        PopupUnits = {'Population (shared)', 8726; 'Per-subject', 5057; ...
            'Parallel (equal n_i)', 8336; 'Nonparallel (unequal n_i)', 11171; ...
            'Equivalence', 5447; 'Stability', 3501; 'Equivalence + Stability', 10088};
        %The same model for the View Preferences label font: N5-trt-overlap-C.png
        %shows "Measure ... calculat" over 422.5 px for 25120 units. The autofit
        %(psyrat_autofitbuttontext) shrinks a text font while its Extent exceeds
        %width - 8 or height - 4. The line pitch (1.2 em, em = fsize x 96/72 px at
        %the session's 96 ppi) is an assumption.
        LabelPxPerUnit = 0.01682;
        AutofitPadPx = 8;
        AutofitPadHeightPx = 4;
        LinePitchEm = 1.2;
        LabelUnits = {'Measure of central tendency for overall reliability calculations', 26954; ...
            'Measure of central tendency for overall', 17285; 'reliability calculations', 9391};
        SymbolClipWidth = 90;       % viewer_dynrel_varcomp_note.png (exportapp): sigma^2_p_delta(0 cut at 90 px
        RowHeaderPx = 40;           % same capture: the numbered row header is 39 px wide
        Slack = 20;                 % TestUitableWidthSlack rule
        ScrollbarAllowance = 18;    % TestUitableWidthSlack rule
        ClearPx = 4;                % LS27FigureFixture.CLEAR_PX
        FontSizes = [11 13];        % psyrat_guifsize's range
        DisplayTop = 1117;          % the 1728 x 1117 display invariant used elsewhere
        DodLabels = {'Back to Home', 'Open Another .psyrat File', ...
            'Generate DoD Outputs', 'Other Single- Session Metrics...', ...
            'Observed DoD Table', 'Export DoD Var Components', 'Refresh', ...
            'Close PsyRAT Outputs'};
        VarcompColumns = {'Stratum', 'Component', 'Symbol', 'Estimate', 'CI lower', 'CI upper'};
        %G125 native D (2026-10-13, fsize 11, 1728 x 1117 display): captures of
        %psyrat_startview_dynrel that showed a qualifier cut.
        ComponentClipWidth = 320;   % N7-middle-scroll.png (real c_cut): rows 21/22 cut after "(reported; does not"
        DynrelCoeffClipWidth = 300; % native F gamma27 f13: default cut at "both ran..."
        EstimandClipWidth = 230;    % SYNTH-E2-closed-ellipsis.png (analysis 26): "Population-marginal surface..."
        %Heuristic estimated need (localScaledNeedPx): a capture showed the text
        %SHOWN in the clip width, so a label is estimated to need
        %clip width x units(label) / units(SHOWN). Units are Helvetica advance
        %widths, as in PopupUnits. The estimate assumes the rendered font has
        %Helvetica's proportions; it is not a bound. No absolute px-per-unit
        %scale and no headless Extent is used. The native look decides.
        ScaledUnits = { ...
            'Person mean<->log-sigma correlation, event 1 (reported; does not enter the conversion)', 38962; ...
            'Person mean<->log-sigma correlation, event 2 (reported; does not enter the conversion)', 38962; ...
            'Person mean<->log-sigma correlation, event 1 (reported; does not ', 29569; ...
            'Population-marginal surface (primary)', 16726; ...
            'Typical-person surface (zero person effects)', 19562; ...
            'Typical person (delta_p = 0)', 12422; ...
            'One residual SD per event, all participants', 18730; ...
            'Population average (lognormal)', 13950; ...
            ['Population-marginal surface' char(8230)], 13449};
        ComponentShown = 'Person mean<->log-sigma correlation, event 1 (reported; does not ';
        EstimandShown = ['Population-marginal surface' char(8230)];
        %The table clipped at the column border with no right cell padding in
        %view, so the Component estimate adds this allowance (not a measurement).
        ComponentRightPadPx = 6;
        %The production text the Component estimate is about
        %(psyrat_dynrel_summary, local_gamma_diff_varcomp_table_ls), as source
        %literals; a wording change there must stop the test, not age it.
        ComponentSourceFragments = {'''Person mean<->log-sigma correlation, event 1 ''', ...
            '''Person mean<->log-sigma correlation, event 2 ''', ...
            '''(reported; does not enter the conversion)'''};
    end

    methods (TestMethodSetup)
        function installEngineTripwire(testCase)
            d = tempname;
            mkdir(d);
            fid = fopen(fullfile(d, 'psyrat_computevarcomp.m'), 'w');
            fprintf(fid, '%s\n', ...
                'function varargout = psyrat_computevarcomp(varargin) %#ok<STOUT>', ...
                '% TEST TRIPWIRE (TestG125GuiLayout): a layout test must never reach estimation.', ...
                'assignin(''base'', ''PSYRAT_G125_ENGINE_REACHED'', true);', ...
                'error(''TestG125GuiLayout:engineReached'', ''A G125 layout test reached psyrat_computevarcomp.'');', ...
                'end');
            fclose(fid);
            evalin('base', 'clear PSYRAT_G125_ENGINE_REACHED');
            addpath(d, '-begin');
            rehash;
            clear psyrat_computevarcomp
            testCase.assertTrue(startsWith(which('psyrat_computevarcomp'), d), ...
                'harness: the engine tripwire must be the resolved psyrat_computevarcomp');
            testCase.addTeardown(@() localRemoveDir(d));
            testCase.addTeardown(@() testCase.verifyFalse( ...
                evalin('base', 'exist(''PSYRAT_G125_ENGINE_REACHED'', ''var'') == 1'), ...
                'a G125 layout route reached the estimation engine'));
        end
    end

    methods (Test)

        % ------------------------------------------------ Trial Browser (Fig. 26)

        function testTrialBrowserTimeAxisClearsInformationLines(testCase)
            %The three information lines (trial, metadata, score) are opaque
            %text controls under the axes. The lowest axis text (the x-label,
            %which sits below the tick labels) must end above the highest of
            %them, and so must the axes' tight inset.
            psyrat_import_trialbrowser('project', localBrowserProject());
            fig = findall(groot, 'Type', 'figure', 'Tag', 'psyrat_gui_trialbrowser');
            testCase.assertNumElements(fig, 1, 'the trial browser should open one figure');
            drawnow;
            ax = findall(fig, 'Type', 'axes');
            testCase.assertNumElements(ax, 1, 'the trial browser draws one axes');
            info = findall(fig, 'Style', 'text');
            info = info(arrayfun(@(h) h.Position(3) == 900, info));
            testCase.assertNumElements(info, 3, 'expected the three 900 px information lines');
            infoTop = max(arrayfun(@(h) h.Position(2) + h.Position(4), info));

            xb = localTextBox(ax, ax.XLabel);
            testCase.verifyGreaterThanOrEqual(xb(2), infoTop + TestG125GuiLayout.ClearPx, sprintf( ...
                'the "Time (ms)" label bottom (%.1f px) must clear the information lines (top %.1f px)', ...
                xb(2), infoTop));
            au = ax.Units; ax.Units = 'pixels';
            p = ax.Position; ti = ax.TightInset;
            ax.Units = au;
            testCase.verifyGreaterThanOrEqual(p(2) - ti(2), infoTop + TestG125GuiLayout.ClearPx, sprintf( ...
                'the axes tick/label region bottom (%.1f px) must clear the information lines (top %.1f px)', ...
                p(2) - ti(2), infoTop));

            %controls: the window is unchanged, the title stays inside it, and
            %the information lines overlap neither each other nor the
            %navigation row
            testCase.verifyEqual(fig.Position(3:4), [980 620], 'the window size is unchanged');
            tb = localTextBox(ax, ax.Title);
            testCase.verifyLessThanOrEqual(tb(4), fig.Position(4), ...
                'the axes title must stay inside the window');
            localVerifyNoOverlapAmong(testCase, findall(fig, 'Type', 'uicontrol', 'Visible', 'on'), ...
                'trial browser controls');
        end

        % --------------------------------------------- DoD Reliability Setup (Fig. 34)

        function testDodSetupButtonGeometry(testCase)
            %Every button is wider than the 94 px at which look F clipped two
            %labels natively (necessary, not sufficient), inside the unchanged
            %window, below the posterior-draws note, overlapping nothing, and
            %in source order when read top to bottom, left to right.
            for fs = TestG125GuiLayout.FontSizes
                fig = localOpenDod(testCase, fs, 'gamma');
                [btns, P] = localDodButtons(testCase, fig);
                what = sprintf('fsize %d', fs);
                testCase.verifyEqual(fig.Position(3:4), [820 610], ...
                    sprintf('%s: the window size is unchanged', what));
                for k = 1:numel(btns)
                    testCase.verifyGreaterThan(P(k, 3), TestG125GuiLayout.DodClipWidth, sprintf( ...
                        '%s: "%s" is %g px wide; look F clipped labels natively at %d px', ...
                        what, TestG125GuiLayout.DodLabels{k}, P(k, 3), TestG125GuiLayout.DodClipWidth));
                end
                localVerifyInside(testCase, btns, fig, what);
                localVerifyNoOverlapAmong(testCase, findall(fig, 'Type', 'uicontrol', 'Visible', 'on'), what);
                note = localTextByPrefix(fig, 'Heatmaps use posterior mean');
                testCase.assertNotEmpty(note, 'the posterior-draws note is missing');
                testCase.verifyGreaterThanOrEqual(note.Position(2), max(P(:, 2) + P(:, 4)), ...
                    sprintf('%s: the buttons must sit below the posterior-draws note', what));
                %reading order: by row (top edge, descending), then by x
                [~, ord] = sortrows([-round(P(:, 2) + P(:, 4)), P(:, 1)]);
                testCase.verifyEqual(ord(:)', 1:numel(btns), ...
                    sprintf('%s: read top to bottom, left to right, the buttons keep the source order', what));
                for k = 1:numel(btns)
                    localLogExtent(testCase, fig, sprintf('%s DoD button', what), ...
                        localLines(btns(k).String), btns(k).FontName, btns(k).FontSize, P(k, 3));
                end
                close(fig);
            end
        end

        function testGaussianDodSetupDisclosureGeometry(testCase)
            %The Gaussian setup keeps its layout with the reporting notice
            %and neither heatmap control displayed.
            for fs = TestG125GuiLayout.FontSizes
                fig = localOpenDod(testCase, fs, 'gaussian');
                [btns, P] = localDodButtons(testCase, fig);
                what = sprintf('fsize %d', fs);
                testCase.verifyEqual(fig.Position(3:4), [820 610]);
                localVerifyInside(testCase, btns, fig, what);
                localVerifyNoOverlapAmong(testCase, findall(fig, 'Type', 'uicontrol', 'Visible', 'on'), what);
                note = localTextByPrefix(fig, 'Heatmaps are withheld');
                testCase.assertNotEmpty(note, 'the Gaussian DoD disclosure is missing');
                testCase.verifyEqual(char(note.Visible),'on');
                testCase.verifySubstring(strjoin(localLines(note.String)), 'residual variance mean');
                testCase.verifyGreaterThanOrEqual(note.Position(2), max(P(:, 2) + P(:, 4)));
                metric = localTextByPrefix(fig, 'Heatmap metric:');
                grid = localTextByPrefix(fig, 'Heatmap trial grid max:');
                testCase.assertNotEmpty(metric);
                testCase.assertNotEmpty(grid);
                testCase.verifyEqual(char(metric.Visible),'off');
                testCase.verifyEqual(char(grid.Visible),'off');
                close(fig);
            end
        end

        % ------------------------------------------------ Specify Inputs (Figs. 3/13/16/48)

        function testBareCallWithTheHomeWindowOpenUsesTheDefaults(testCase)
            %G232: psyrat_startproc without arguments closed the open home
            %window, read the file, and stopped on settings that were never made.
            localInstallUigetfileShadow(testCase, localInputsCsv(testCase));
            fig = localOpenInputsBare(testCase);
            testCase.verifyNotEmpty(findall(fig, 'Style', 'popupmenu'));
            close(fig);
        end

        function testEnginePopupGeometry(testCase)
            %Wider than the 170 px at which input_main.png showed the default
            %label truncated natively (necessary, not sufficient), inside the
            %window and overlapping no control.
            csv = localInputsCsv(testCase);
            localInstallUigetfileShadow(testCase, csv);
            for fs = TestG125GuiLayout.FontSizes
                fig = localOpenInputs(testCase, fs);
                pops = findall(fig, 'Style', 'popupmenu');
                pop = pops(arrayfun(@(h) any(strcmp(cellstr(h.String), 'CmdStan only')), pops));
                testCase.assertNumElements(pop, 1, 'expected one estimation-engine popup');
                what = sprintf('fsize %d engine popup', fs);
                testCase.verifyGreaterThan(pop.Position(3), TestG125GuiLayout.EngineClipWidth, sprintf( ...
                    '%s is %g px wide; input_main.png showed it truncated natively at %d px', ...
                    what, pop.Position(3), TestG125GuiLayout.EngineClipWidth));
                localVerifyInside(testCase, pop, fig, what);
                localVerifyNoOverlapWith(testCase, pop, findall(fig, 'Type', 'uicontrol', 'Visible', 'on'), what);
                localLogExtent(testCase, fig, what, cellstr(pop.String), pop.FontName, pop.FontSize, pop.Position(3));
                close(fig);
            end
        end

        % ------------------------------------------- Test-retest viewer (Fig. 33)

        function testTrtOccasionPopupGeometry(testCase)
            %The occasion-score popup is wider than the 170 px at which
            %viewer_trt.png showed it truncated (an exportapp capture, not a
            %native one), keeps the column's right edge (root's design), clears
            %its own label box, and overlaps nothing. The equistab popup in the
            %same column has its own test (testTrtReliabilityTypePopupGeometry);
            %its option extents are logged here as before.
            pd = localStamp(PsyRATTestDataFactory.makeTRTSummaryData());
            for fs = TestG125GuiLayout.FontSizes
                prefs = psyrat_defaults(); prefs.guis.fsize = fs;
                psyrat_startview_trt('psyrat_prefs', prefs, 'psyrat_data', pd);
                fig = localOneFigure(testCase, 'View Results Setup');
                depgen = localPopupWith(testCase, fig, 'Generalizability');
                equistab = localPopupWith(testCase, fig, 'Equivalence + Stability');
                noccmode = localPopupWith(testCase, fig, 'Single-occasion (n''_o = 1)');
                what = sprintf('fsize %d occasion-score popup', fs);
                testCase.verifyGreaterThan(noccmode.Position(3), TestG125GuiLayout.OccasionClipWidth, sprintf( ...
                    '%s is %g px wide; viewer_trt.png showed it truncated at %d px', ...
                    what, noccmode.Position(3), TestG125GuiLayout.OccasionClipWidth));
                rightEdge = @(h) h.Position(1) + h.Position(3);
                testCase.verifyEqual(rightEdge(noccmode), rightEdge(depgen), 'AbsTol', 0.5, ...
                    sprintf('%s keeps the column''s right edge', what));
                lbl = localTextByPrefix(fig, 'Test-Retest Occasion Score:');
                testCase.assertNotEmpty(lbl, 'the occasion-score label is missing');
                testCase.verifyGreaterThanOrEqual(noccmode.Position(1), ...
                    lbl.Position(1) + lbl.Position(3) + TestG125GuiLayout.ClearPx, ...
                    sprintf('%s must clear its label box', what));
                visible = findall(fig, 'Type', 'uicontrol', 'Visible', 'on');
                for h = [depgen, equistab, noccmode]
                    localVerifyInside(testCase, h, fig, sprintf('fsize %d', fs));
                    localVerifyNoOverlapWith(testCase, h, visible, sprintf('fsize %d popup', fs));
                end
                localLogExtent(testCase, fig, what, cellstr(noccmode.String), noccmode.FontName, ...
                    noccmode.FontSize, noccmode.Position(3));
                localLogExtent(testCase, fig, sprintf('fsize %d equistab popup', fs), ...
                    cellstr(equistab.String), equistab.FontName, equistab.FontSize, equistab.Position(3));
                close(fig);
            end
        end

        % ------------------------------------------- G125 phase 21 (native session C controls)

        function testTrtReliabilityTypePopupGeometry(testCase)
            %Test-retest View Results Setup, native session C
            %(N4-equistab-clipped-C.png): the closed Type of Reliability
            %Coefficient popup read "Equivalence + ..." at 170 px; its open menu
            %showed the whole text. Asserted: wider than 170 px and at least the
            %estimated native need of its longest option (PopupUnits model); the
            %column's right edge kept; its own label box cleared; inside;
            %overlapping nothing. Preserved: options, Value from
            %prefs.view.reltype for all three values, the source font size
            %(popups are never autofitted), and the very handle the Generate,
            %Output Prefs and Criterion callbacks read. Whether the closed text
            %reads whole is the native look's call.
            pd = localStamp(PsyRATTestDataFactory.makeTRTSummaryData());
            opts = {'Equivalence', 'Stability', 'Equivalence + Stability'};
            for fs = TestG125GuiLayout.FontSizes
                for rt = 1:3
                    close all force;
                    prefs = psyrat_defaults(); prefs.guis.fsize = fs; prefs.view.reltype = rt;
                    psyrat_startview_trt('psyrat_prefs', prefs, 'psyrat_data', pd);
                    fig = localOneFigure(testCase, 'View Results Setup');
                    depgen = localPopupWith(testCase, fig, 'Generalizability');
                    equistab = localPopupWith(testCase, fig, 'Equivalence + Stability');
                    what = sprintf('fsize %d reltype %d reliability-type popup', fs, rt);
                    testCase.verifyEqual(reshape(cellstr(equistab.String), 1, []), opts, ...
                        sprintf('%s: options unchanged', what));
                    testCase.verifyEqual(equistab.Value, rt, ...
                        sprintf('%s: Value from prefs.view.reltype unchanged', what));
                    testCase.verifyEqual(equistab.FontSize, fs, ...
                        sprintf('%s: the source font size is unchanged', what));
                    for b = {'Generate Figures/Tables', 'Output Prefs', 'Criterion Score Outputs'}
                        inp = localCallbackArg(testCase, localButtonByLabel(testCase, fig, b{1}), 'inputs');
                        testCase.verifyTrue(isequal(inp.equistab, equistab), ...
                            sprintf('%s: the "%s" callback still reads this popup', what, b{1}));
                    end
                    if rt == 1
                        localVerifyPopupWidth(testCase, equistab, opts, fs, ...
                            TestG125GuiLayout.EquistabClipWidth, what);
                        testCase.verifyEqual(equistab.Position(1) + equistab.Position(3), ...
                            depgen.Position(1) + depgen.Position(3), 'AbsTol', 0.5, ...
                            sprintf('%s keeps the column''s right edge', what));
                        localVerifyClearsLabel(testCase, fig, equistab, 'Type of Reliability Coefficient:', what);
                        localVerifyInside(testCase, equistab, fig, what);
                        localVerifyNoOverlapWith(testCase, equistab, ...
                            findall(fig, 'Type', 'uicontrol', 'Visible', 'on'), what);
                        localLogExtent(testCase, fig, what, opts, equistab.FontName, ...
                            equistab.FontSize, equistab.Position(3));
                    end
                    close(fig);
                end
            end
        end

        function testCriterionReliabilityTypePopupGeometry(testCase)
            %Criterion Score Outputs Setup on its real test-retest route, native
            %session C (N9-criterion-equistab-C.png): View Results Setup ->
            %Criterion Score Outputs; Equivalence + Stability chosen whole in the
            %open menu, after which the closed popup read "Equivalence ..." at
            %155 px. Asserted as for the viewer popup; the column's right edge is
            %the Criterion Cutoff box's, which stays where it was. The route is
            %the viewer's own callback, so the reltype the viewer hands over is
            %checked for all three values, as are the handle and analysis the
            %Generate Criterion Outputs callback reads.
            pd = localStamp(PsyRATTestDataFactory.makeTRTSummaryData());
            opts = {'Equivalence', 'Stability', 'Equivalence + Stability'};
            for fs = TestG125GuiLayout.FontSizes
                for rt = 1:3
                    close all force;
                    prefs = psyrat_defaults(); prefs.guis.fsize = fs;
                    psyrat_startview_trt('psyrat_prefs', prefs, 'psyrat_data', pd);
                    main = localOneFigure(testCase, 'View Results Setup');
                    src = localPopupWith(testCase, main, 'Equivalence + Stability');
                    src.Value = rt;
                    localFire(localButtonByLabel(testCase, main, 'Criterion Score Outputs'));
                    fig = localOneFigure(testCase, 'Criterion Score Outputs Setup');
                    pop = localPopupWith(testCase, fig, 'Equivalence + Stability');
                    what = sprintf('fsize %d reltype %d criterion reliability-type popup', fs, rt);
                    testCase.verifyEqual(reshape(cellstr(pop.String), 1, []), opts, ...
                        sprintf('%s: options unchanged', what));
                    testCase.verifyEqual(pop.Value, rt, ...
                        sprintf('%s: shows the reltype the viewer handed over', what));
                    testCase.verifyEqual(pop.FontSize, fs, ...
                        sprintf('%s: the source font size is unchanged', what));
                    gen = localButtonByLabel(testCase, fig, 'Generate Criterion Outputs');
                    inp = localCallbackArg(testCase, gen, 'inputs');
                    testCase.verifyTrue(isequal(inp.reltype, pop), ...
                        sprintf('%s: Generate Criterion Outputs still reads this popup', what));
                    testCase.verifyEqual(localCallbackArg(testCase, gen, 'analysis'), 'trt', ...
                        sprintf('%s: the route stays test-retest', what));
                    if rt == 1
                        cut = findall(fig, 'Style', 'edit');
                        testCase.assertNumElements(cut, 1, 'expected the one Criterion Cutoff box');
                        testCase.verifyEqual(cut.Position([1 3]), [350 155], 'AbsTol', 0.5, ...
                            sprintf('%s: the Criterion Cutoff box is unchanged', what));
                        localVerifyPopupWidth(testCase, pop, opts, fs, ...
                            TestG125GuiLayout.CriterionClipWidth, what);
                        testCase.verifyEqual(pop.Position(1) + pop.Position(3), ...
                            cut.Position(1) + cut.Position(3), 'AbsTol', 0.5, ...
                            sprintf('%s keeps the column''s right edge (the Criterion Cutoff box''s)', what));
                        localVerifyClearsLabel(testCase, fig, pop, 'Type of Reliability Coefficient:', what);
                        localVerifyInside(testCase, pop, fig, what);
                        localVerifyNoOverlapWith(testCase, pop, ...
                            findall(fig, 'Type', 'uicontrol', 'Visible', 'on'), what);
                        localLogExtent(testCase, fig, what, opts, pop.FontName, pop.FontSize, pop.Position(3));
                    end
                    close(fig);
                end
            end
        end

        function testInputsResidualAndSplitPopupGeometry(testCase)
            %Specify Inputs, native session C (input_main-C-engine-pass.png): the
            %closed Residual correlation popup (disabled, "Population (sha...")
            %and Split type popup ("Parallel (equal ...") were truncated at
            %170 px. Neither row has a subset button. Asserted: wider than 170 px
            %and at least the estimated native need of the longer option; the
            %column's left edge and the engine popup's right edge (that popup
            %read whole natively at this width); its label cleared; inside;
            %overlapping nothing. Preserved under default and non-default stored
            %choices: options, Value, Enable (the residual popup is enabled only
            %for the subject-level concurrent difference combination), tooltip,
            %source font size and the absence of a callback. Controls: the Items
            %per split popup and the five subset buttons do not move.
            csv = localInputsCsv(testCase);
            localInstallUigetfileShadow(testCase, csv);
            rows = {'Residual correlation:', {'Population (shared)', 'Per-subject'}, ...
                    'Residual-correlation parameterization'; ...
                'Split type:', {'Parallel (equal n_i)', 'Nonparallel (unequal n_i)'}, ...
                    'Declares whether the data splits'};
            subsets = {'Select Measurements', 'Select Groups', 'Select Events', ...
                'DoD Contrast...', 'Select Occasions'};
            for fs = TestG125GuiLayout.FontSizes
                for variant = 1:2
                    prefs = psyrat_defaults();
                    prefs.ver = psyrat_defineversion;
                    prefs.guis.fsize = fs;
                    if variant == 1
                        %psyrat_defaults has neither proc.ssrescor nor
                        %proc.splitsmode; psyrat_startproc backfills both to 1
                        wantValue = 1; wantEnable = 'off';
                    else
                        %the one stored combination that enables the residual
                        %popup (psyrat_startproc.m:587-591), with both choices at 2
                        prefs.proc.diffest = 2; prefs.proc.ssubjrel = 2; prefs.proc.diffwpcov = 2;
                        prefs.proc.ssrescor = 2; prefs.proc.splitsmode = 2;
                        wantValue = 2; wantEnable = 'on';
                    end
                    fig = localOpenInputsWith(testCase, prefs);
                    engine = localPopupWith(testCase, fig, 'CmdStan only');
                    visible = findall(fig, 'Type', 'uicontrol', 'Visible', 'on');
                    for r = 1:size(rows, 1)
                        h = localPopupWith(testCase, fig, rows{r, 2}{1});
                        what = sprintf('fsize %d variant %d %s popup', fs, variant, rows{r, 1});
                        testCase.verifyEqual(reshape(cellstr(h.String), 1, []), rows{r, 2}, ...
                            sprintf('%s: options unchanged', what));
                        testCase.verifyEqual(h.Value, wantValue, sprintf('%s: shows the stored choice', what));
                        testCase.verifyEqual(h.FontSize, fs, sprintf('%s: the source font size is unchanged', what));
                        testCase.verifyEmpty(h.Callback, sprintf('%s: no callback, as before', what));
                        testCase.verifyTrue(startsWith(char(h.Tooltip), rows{r, 3}), ...
                            sprintf('%s: tooltip unchanged', what));
                        if r == 1
                            testCase.verifyEqual(char(h.Enable), wantEnable, ...
                                sprintf('%s: Enable follows the stored preferences, as before', what));
                        else
                            testCase.verifyEqual(char(h.Enable), 'on', sprintf('%s: enabled, as before', what));
                        end
                        localVerifyPopupWidth(testCase, h, rows{r, 2}, fs, ...
                            TestG125GuiLayout.InputsSplitClipWidth, what);
                        testCase.verifyEqual(h.Position(1), engine.Position(1), 'AbsTol', 0.5, ...
                            sprintf('%s keeps the column''s left edge', what));
                        testCase.verifyEqual(h.Position(1) + h.Position(3), ...
                            engine.Position(1) + engine.Position(3), 'AbsTol', 0.5, ...
                            sprintf('%s ends where the engine popup ends', what));
                        localVerifyClearsLabel(testCase, fig, h, rows{r, 1}, what);
                        localVerifyInside(testCase, h, fig, what);
                        localVerifyNoOverlapWith(testCase, h, visible, what);
                        localLogExtent(testCase, fig, what, rows{r, 2}, h.FontName, h.FontSize, h.Position(3));
                    end
                    ctl = sprintf('fsize %d variant %d', fs, variant);
                    weight = localControlRightOf(testCase, fig, 'Items per split (n_i):', 'popupmenu');
                    testCase.verifyEqual(weight.Position([1 3]), [engine.Position(1) 170], 'AbsTol', 0.5, ...
                        sprintf('%s: the Items per split popup is unchanged', ctl));
                    for k = 1:numel(subsets)
                        b = localButtonByLabel(testCase, fig, subsets{k});
                        testCase.verifyEqual(b.Position([1 3]), [engine.Position(1) + 175, 120], 'AbsTol', 0.5, ...
                            sprintf('%s: "%s" is unchanged', ctl, subsets{k}));
                    end
                    close(fig);
                end
            end
        end

        function testViewerGenerateButtonWithinRow(testCase)
            %Single-session and test-retest View Results Setup, six-button rows.
            %Native session C: viewer_trt-C-before-equistab-fix.png (and root's
            %single-viewer look) read "Figures/Table" in the 102 px Generate
            %button; N6-generate-settings-C.png showed "Figures/Tables" whole at
            %124 px, same font, in a five-button row. Asserted: Generate at least
            %the natively whole 124 px; every other button keeps the base 102 px
            %(a narrower button would get a smaller autofitted font); the row's
            %outer edges (14 .. 666), one bottom, height 50; positive, uniform
            %gaps; source order; no overlap; inside. Preserved: labels, each
            %button's callback function, Generate's tooltip and its callback's
            %named arguments. The width a fsize 13 label needs is not established
            %natively (the five-button rows share that limit); it is logged only.
            labels = {'Back to Home', 'Open Another .psyrat File', 'Generate Figures/Tables', ...
                'Output Prefs', 'Criterion Score Outputs', 'Close PsyRAT Outputs'};
            fcns = {'psyrat_svb', 'psyrat_view_loadnewfile', 'psyrat_svh', 'psyrat_viewprefs', ...
                'psyrat_viewcriterion', 'psyrat_closefigs'};
            V = {@psyrat_startview_sing, PsyRATTestDataFactory.makeICSummaryData(), 'single-session'; ...
                 @psyrat_startview_trt, PsyRATTestDataFactory.makeTRTSummaryData(), 'test-retest'};
            for v = 1:size(V, 1)
                pd = localStamp(V{v, 2});
                for fs = TestG125GuiLayout.FontSizes
                    close all force;
                    prefs = psyrat_defaults(); prefs.guis.fsize = fs;
                    V{v, 1}('psyrat_prefs', prefs, 'psyrat_data', pd);
                    fig = localOneFigure(testCase, 'View Results Setup');
                    what = sprintf('%s fsize %d button row', V{v, 3}, fs);
                    btns = localButtonRow(testCase, fig, labels, fcns, what);
                    P = cell2mat(arrayfun(@(h) h.Position, btns, 'UniformOutput', false));
                    testCase.verifyGreaterThanOrEqual(P(3, 3), TestG125GuiLayout.GenerateWholeWidth, sprintf( ...
                        '%s: Generate is %g px; natively it clipped at %d px and read whole at %d px', ...
                        what, P(3, 3), TestG125GuiLayout.GenerateClipWidth, TestG125GuiLayout.GenerateWholeWidth));
                    testCase.verifyEqual(P([1 2 4 5 6], 3)', repmat(TestG125GuiLayout.GenerateClipWidth, 1, 5), ...
                        'AbsTol', 0.5, sprintf('%s: every other button keeps its base width', what));
                    localVerifyRowFrame(testCase, P, 14, 666, what);
                    testCase.verifyEqual(char(btns(3).Tooltip), 'Generate the selected plots and tables', ...
                        sprintf('%s: Generate tooltip unchanged', what));
                    cb = btns(3).Callback;
                    testCase.verifyEqual(reshape(cb(2:2:end), 1, []), {'psyrat_prefs', 'psyrat_data', 'inputs'}, ...
                        sprintf('%s: the Generate callback''s arguments are unchanged', what));
                    localVerifyInside(testCase, btns, fig, what);
                    localVerifyNoOverlapAmong(testCase, btns, what);
                    localLogExtent(testCase, fig, [what ' Generate'], localLines(btns(3).String), ...
                        btns(3).FontName, btns(3).FontSize, P(3, 3));
                    close(fig);
                end
            end
        end

        function testViewerFiveButtonRowUnchanged(testCase)
            %Control. Rows without the Criterion button were natively whole
            %(N6-generate-settings-C.png: Generate at 124 px) and must not move:
            %the base arithmetic gives five 124 px buttons at x = 14 + (k-1)*132.
            %Fixtures: a single-session difference run (ic_diff) and a
            %test-retest difference run (trt_diff), both of which hide the
            %Criterion button.
            labels = {'Back to Home', 'Open Another .psyrat File', 'Generate Figures/Tables', ...
                'Output Prefs', 'Close PsyRAT Outputs'};
            fcns = {'psyrat_svb', 'psyrat_view_loadnewfile', 'psyrat_svh', 'psyrat_viewprefs', ...
                'psyrat_closefigs'};
            trtdiff = PsyRATTestDataFactory.makeTRTSummaryData();
            trtdiff.rel.analysis = 'trt_diff';
            V = {@psyrat_startview_sing, PsyRATTestDataFactory.makeICDiffSummaryData(), 'single-session ic_diff'; ...
                 @psyrat_startview_trt, trtdiff, 'test-retest trt_diff'};
            for v = 1:size(V, 1)
                pd = localStamp(V{v, 2});
                for fs = TestG125GuiLayout.FontSizes
                    close all force;
                    prefs = psyrat_defaults(); prefs.guis.fsize = fs;
                    V{v, 1}('psyrat_prefs', prefs, 'psyrat_data', pd);
                    fig = localOneFigure(testCase, 'View Results Setup');
                    what = sprintf('%s fsize %d five-button row', V{v, 3}, fs);
                    btns = localButtonRow(testCase, fig, labels, fcns, what);
                    P = cell2mat(arrayfun(@(h) h.Position, btns, 'UniformOutput', false));
                    testCase.verifyEqual(P(:, 1)', 14 + (0:4) * 132, 'AbsTol', 0.5, ...
                        sprintf('%s: every left edge is unchanged', what));
                    testCase.verifyEqual(P(:, 3)', repmat(124, 1, 5), 'AbsTol', 0.5, ...
                        sprintf('%s: every width is unchanged', what));
                    localVerifyRowFrame(testCase, P, 14, 666, what);
                    close(fig);
                end
            end
        end

        % ------------------------------------------- View Preferences (Fig. 28 + twin)

        function testSingCentralTendencyListHeight(testCase)
            localVerifyCentralTendencyList(testCase, @psyrat_startview_sing, ...
                PsyRATTestDataFactory.makeICSummaryData(), 'single-session');
        end

        function testTrtCentralTendencyListHeight(testCase)
            localVerifyCentralTendencyList(testCase, @psyrat_startview_trt, ...
                PsyRATTestDataFactory.makeTRTSummaryData(), 'test-retest');
        end

        function testTrtCentralTendencyLabelClearsList(testCase)
            %Test-retest View Preferences, native session C
            %(N5-trt-overlap-C.png): the Mean/Median list covered the end of its
            %label ("...calculat"); the label box (pos(4)/2 = 467.5 px) ran under
            %the list at 453.3 px. On one line the words need about 453 px
            %natively (LabelPxPerUnit), more than fits before the list, so two
            %lines are allowed: the same words in the same order. Asserted: the
            %wording; the box ends at least ClearPx before the list; inside; no
            %overlap with any control; each line fits the box with the autofit
            %pad, and the box holds the lines at the assumed pitch (estimates
            %from native pixels, so that natively the autofit has no reason to
            %shrink the font). Preserved: the list's options, its Value from
            %preferences, the handle the Save callback reads, and the input
            %column.
            %Control: the single-session window, whose label box already ends
            %before its list (prefs_view-C-single-pass.png). It passes before and
            %after. There the words are whole only because the autofit shrank
            %them onto one line (recorded in phase 21's findings, not changed), so
            %the fit checks are not applied to it.
            want = 'Measure of central tendency for overall reliability calculations';
            V = {@psyrat_startview_trt, PsyRATTestDataFactory.makeTRTSummaryData(), 'test-retest', 'relcentmeas', true; ...
                 @psyrat_startview_sing, PsyRATTestDataFactory.makeICSummaryData(), 'single-session', 'depcentmeas', false};
            for v = 1:size(V, 1)
                pd = localStamp(V{v, 2});
                for fs = TestG125GuiLayout.FontSizes
                    close all force;
                    prefs = psyrat_defaults(); prefs.guis.fsize = fs; prefs.view.(V{v, 4}) = 2;
                    V{v, 1}('psyrat_prefs', prefs, 'psyrat_data', pd);
                    main = localOneFigure(testCase, 'View Results Setup');
                    localFire(localButtonByLabel(testCase, main, 'Output Prefs'));
                    fig = localOneFigure(testCase, 'View Preferences');
                    what = sprintf('%s fsize %d central-tendency label', V{v, 3}, fs);
                    lbl = localTextByPrefix(fig, 'Measure of central tendency');
                    testCase.assertNotEmpty(lbl, sprintf('%s is missing', what));
                    lns = localLines(lbl.String);
                    testCase.verifyEqual(strjoin(lns, ' '), want, sprintf('%s: wording unchanged', what));
                    lbs = findall(fig, 'Style', 'listbox');
                    cent = lbs(arrayfun(@(h) numel(cellstr(h.String)) == 2, lbs));
                    testCase.assertNumElements(cent, 1, sprintf('%s: expected one Mean/Median list', what));
                    testCase.verifyEqual(reshape(cellstr(cent.String), 1, []), {'Mean', 'Median'}, ...
                        sprintf('%s: list options unchanged', what));
                    testCase.verifyEqual(cent.Value, 2, sprintf('%s: the list shows prefs.view.%s', what, V{v, 4}));
                    np = localCallbackArg(testCase, localButtonByLabel(testCase, fig, 'Save'), 'newprefs');
                    testCase.verifyTrue(isequal(np.(V{v, 4}), cent), sprintf('%s: Save still reads this list', what));
                    testCase.verifyEqual(arrayfun(@(h) h.Position(1), lbs)', ...
                        repmat(cent.Position(1), 1, numel(lbs)), 'AbsTol', 0.5, ...
                        sprintf('%s: the input column is unchanged', what));
                    right = lbl.Position(1) + lbl.Position(3);
                    testCase.verifyLessThanOrEqual(right + TestG125GuiLayout.ClearPx, cent.Position(1), sprintf( ...
                        '%s: box right edge %.1f must end %d px before the list at %.1f', ...
                        what, right, TestG125GuiLayout.ClearPx, cent.Position(1)));
                    localVerifyInside(testCase, lbl, fig, what);
                    if V{v, 5}
                        localVerifyNoOverlapWith(testCase, lbl, findall(fig, 'Type', 'uicontrol', 'Visible', 'on'), what);
                        for k = 1:numel(lns)
                            need = localUnits(testCase, TestG125GuiLayout.LabelUnits, lns{k}) * ...
                                TestG125GuiLayout.LabelPxPerUnit * fs / 11 + TestG125GuiLayout.AutofitPadPx;
                            testCase.verifyGreaterThanOrEqual(lbl.Position(3), need, sprintf( ...
                                '%s: line "%s" needs about %.1f px natively (autofit pad included); the box is %.1f px', ...
                                what, lns{k}, need, lbl.Position(3)));
                        end
                        hneed = numel(lns) * TestG125GuiLayout.LinePitchEm * fs * 96 / 72 + ...
                            TestG125GuiLayout.AutofitPadHeightPx;
                        testCase.verifyGreaterThanOrEqual(lbl.Position(4), hneed, sprintf( ...
                            '%s: %d line(s) need about %.1f px of height; the box is %.1f px', ...
                            what, numel(lns), hneed, lbl.Position(4)));
                    end
                    localLogExtent(testCase, fig, what, lns, lbl.FontName, lbl.FontSize, lbl.Position(3));
                    close(fig);
                end
            end
        end

        % ------------------------------------------- Caterpillar (Figs. 42/63)

        function testCaterpillarOnePanelGeometryUnchanged(testCase)
            %Preservation: a one-panel figure keeps its exact window.
            pd = localExpandFacets(PsyRATTestDataFactory.makeICSummaryData(), {'GroupA'}, {'inc_err'});
            for s = {'dep', 'icc'}
                fig = localCaterpillar(testCase, pd, s{1});
                testCase.verifyEqual(fig.Position, [125 630 900 450], 'AbsTol', 0.5, sprintf( ...
                    '1x1 %s: the window geometry must be unchanged', s{1}));
                testCase.verifyNumElements(findobj(fig, 'Type', 'axes'), 1);
                close(fig);
            end
        end

        function testCaterpillarOrdinaryStackedPanelsClearLabels(testCase)
            %Preservation. 2x1 (two groups) and 2x2 (two groups x two events)
            %without a difference caption passed on the original code (RED1):
            %each upper x-label ends at least ClearPx above the next title.
            %Any change made for the G108 route must keep this.
            base = PsyRATTestDataFactory.makeICSummaryData();
            cases = {'2x1', localExpandFacets(base, {'GroupA'; 'GroupB'}, 'none'), {'dep', 'icc'}; ...
                '2x2', localExpandFacets(base, {'GroupA'; 'GroupB'}, {'inc_cor'; 'inc_err'}), {'dep'}};
            for c = 1:size(cases, 1)
                for s = cases{c, 3}
                    fig = localCaterpillar(testCase, cases{c, 2}, s{1});
                    what = sprintf('%s %s', cases{c, 1}, s{1});
                    npairs = localStackClears(testCase, fig, what, true);
                    testCase.verifyGreaterThan(npairs, 0, sprintf('%s: expected stacked panels', what));
                    localVerifyFigureOnDisplay(testCase, fig, what);
                    close(fig);
                end
            end
        end

        function testCaterpillarDifferenceCaptionPreserved(testCase)
            %The Figure 42 route: two-group difference scores with the G108
            %caption. Asserted: the caption is drawn once and overlaps no axes
            %title or x-label box, and the figure stays on the display.
            %RED1 also found, on this route only, the upper x-label 6.4 px into
            %the lower title and the top title box 2.1 px above the window. They
            %stay LOGGED here; the corrected geometry is asserted against an
            %ordinary twin in testCaterpillarDifferenceRouteKeepsAsDrawnPanels
            %(cause: local_diff_caption read subplot's default boxes before the
            %first draw; probes 1-2).
            [pd, ~] = G108DiffFixture.build({G108DiffFixture.groupA('GA'), G108DiffFixture.groupB('GB')});
            out = psyrat_relsummary('psyrat_data', pd, 'analysis', 'sing_diff_sserr', ...
                'depcutoff', 0.50, 'meascutoff', 2, 'depcentmeas', 1, 'diffgcoeff', 1, ...
                'CI', 0.95, 'interactive', false);
            for s = {'dep', 'icc'}
                fig = localCaterpillar(testCase, out, s{1});
                what = sprintf('G108 two-group %s', s{1});
                cap = findall(fig, 'Tag', G108DiffFixture.CAPTION_TAG);
                testCase.assertNumElements(cap, 1, sprintf('%s: the G108 caption is missing', what));
                %G108's own contract is box geometry (TestDifferencePresentationContracts
                %pins panels 20 px above the caption); here: no overlap, no extra pad
                localVerifyAnnotationClearsAxesText(testCase, cap, fig, what, 0);
                localVerifyFigureOnDisplay(testCase, fig, what);
                localStackClears(testCase, fig, what, false);
                close(fig);
            end
        end

        function testCaterpillarRestrictedNotePreserved(testCase)
            %Analysis 25 under gamma: the Restricted disclosure is still drawn
            %and still keeps LS27FigureFixture.CLEAR_PX from every axis label
            %and title (that disclosure's own clearance contract).
            summ = LS27FigureFixture.trt25Summary('ls');
            for s = {'dep', 'icc'}
                fig = LS27FigureFixture.subjectPlot(summ, s{1});
                testCase.assertNumElements(fig, 1, 'expected one analysis-25 subject plot');
                drawnow;
                what = sprintf('Restricted 25 %s', s{1});
                note = LS27FigureFixture.disclosure(fig);
                testCase.assertNumElements(note, 1, sprintf('%s: the disclosure is missing', what));
                localVerifyAnnotationClearsAxesText(testCase, note, fig, what, LS27FigureFixture.CLEAR_PX);
                localStackClears(testCase, fig, what, true);
                close(fig);
            end
        end

        function testCaterpillarDifferenceRouteKeepsAsDrawnPanels(testCase)
            %The Figure 42 route (two-group derived difference score, G108
            %caption), paired with an ordinary twin: the same 2x1 subplot
            %layout, 900 x 450, 20-pt titles and 16-pt x-labels, drawn without
            %a caption. Display geometry only; no value, line or caption text is
            %compared.
            %EXPECTED (independent of production): the window grows by exactly
            %the caption band, numel(caption lines) x 18 + 14 px
            %(psyrat_ssrelplot local_diff_caption's documented rule); every
            %panel keeps the twin's height; every bottom and title box moves
            %up by the band; the x-label-to-next-title gap equals the twin's
            %and, as originally preregistered for this route (test 10), is at
            %least ClearPx. Tolerance 0.5 px: probe 2 found the as-drawn
            %twin geometry reproduced to about 1e-13 px, while the defect
            %(probe 1 / RED1) is 16.01 px of height and -6.37 px of gap.
            [pd, ~] = G108DiffFixture.build({G108DiffFixture.groupA('GA'), G108DiffFixture.groupB('GB')});
            out = localG108Summary(pd);
            twin = localExpandFacets(PsyRATTestDataFactory.makeICSummaryData(), {'GA'; 'GB'}, 'none');
            for s = {'dep', 'icc'}
                localVerifyCaptionTwin(testCase, localCaterpillar(testCase, out, s{1}), ...
                    localCaterpillar(testCase, twin, s{1}), sprintf('G108 two-group %s', s{1}), true);
            end
        end

        function testCaterpillarOneGroupDifferenceRouteKeepsAsDrawnPanel(testCase)
            %Neighbor: the one-group difference route (one panel plus caption)
            %against a one-panel ordinary twin given the same title. This was
            %first written as a preservation check on the premise (probe 2,
            %Q5/Q7) that a 1x1 panel is unaffected by the read order. That
            %premise was FALSIFIED: Q5/Q7 drew an ordinary panel with an EMPTY
            %title, which needs no room. With the title-matched twin, RED4 on
            %the original psyrat_ssrelplot.m failed here too: panel height
            %366.75 px against the twin's as-drawn 363.17 px, and the title box
            %3.33 px higher (audit/.../g125/ROOT_RED4_ADJUDICATION.md). So the
            %original code has TWO real failures, two-group and one-group, and
            %the same one-line drawnow corrects both (GREEN4 14/0/0).
            %TWIN TITLE (RED3 correction). The ordinary one-group, one-event
            %branch draws title('') (psyrat_ssrelplot.m:315-316), while the
            %difference route draws title('diff score','FontSize',20) with the
            %default interpreter (:294-295). In RED3 the empty twin title made
            %the title-box comparison fail by 400.66 px, a reference-fixture
            %error, not a geometry finding. The expected title contract is read
            %from the drawn difference figure and asserted against :294-295;
            %the twin is then given that same title and redrawn before anything
            %is measured. No tolerance or production code changed.
            [pd, ~] = G108DiffFixture.build(G108DiffFixture.groupA());
            out = localG108Summary(pd);
            twin = localExpandFacets(PsyRATTestDataFactory.makeICSummaryData(), {'GroupA'}, {'inc_err'});
            for s = {'dep', 'icc'}
                what = sprintf('G108 one-group %s', s{1});
                figG = localCaterpillar(testCase, out, s{1});
                figT = localCaterpillar(testCase, twin, s{1});
                axG = findobj(figG, 'Type', 'axes');
                axT = findobj(figT, 'Type', 'axes');
                testCase.assertNumElements(axG, 1, sprintf('%s: expected one panel', what));
                testCase.assertNumElements(axT, 1, sprintf('%s: expected one twin panel', what));
                %provenance: the difference route's one-group title contract
                testCase.assertEqual(localStr(axG.Title.String), 'diff score', ...
                    sprintf('%s: title contract changed (psyrat_ssrelplot.m:294-295)', what));
                testCase.assertEqual(axG.Title.FontSize, 20, ...
                    sprintf('%s: title font size contract changed', what));
                testCase.assertEqual(char(axG.Title.Interpreter), 'tex', ...
                    sprintf('%s: title interpreter contract changed', what));
                %the twin's own title is the empty one this correction replaces
                testCase.assertEmpty(strtrim(localStr(axT.Title.String)), ...
                    sprintf('%s: the ordinary one-group twin was expected to draw title('''')', what));
                title(axT, 'diff score', 'FontSize', 20, 'Interpreter', axG.Title.Interpreter);
                drawnow;
                localVerifyCaptionTwin(testCase, figG, figT, what, false);
            end
        end

        function testRestrictedTwoGroupNoteKeepsIndependentReferenceLayout(testCase)
            %Sibling path (independent review): psyrat_restricted_figure_note
            %on the real gamma analysis-25 subject plot, two groups (2x1), dep
            %and ICC. REFERENCE, independent of the helper's code: the same
            %summary relabelled 'gaussian' (no note; plotted values identical,
            %a label swap only), drawn, each axes frozen at its as-drawn pixel
            %box (an explicit pixel Position write), the window grown at the top
            %by the band, drawn and measured. Its units are restored to
            %normalized afterwards. Asserted, 0.5 px: same window; every panel
            %height, bottom and title box; the same x-label-to-next-title gap,
            %at least ClearPx; the note at least LS27FigureFixture.CLEAR_PX
            %above every title and x-label (the existing contract); note text and
            %UserData exact; plotted values unchanged; final axes units
            %normalized and titles still auto-placed.
            %EVIDENCE: on the original helper this route drew 153.52 px panels
            %(subplot's default box), a -6.23 px gap and a 2.10 px note
            %clearance (g125-restricted-probe.csv, R0). The independent pixel
            %reference reproduced the as-drawn layout exactly (probe R2); the
            %pixel-unit resize matched it within 0.18 px (probe 3, variant B).
            localVerifyRestrictedAgainstReference(testCase, ...
                PsyRATTestDataFactory.makeTRTSSErrRelDataMultiGroup(), 'two-group', true);
        end

        function testRestrictedOneGroupNoteKeepsIndependentReferenceLayout(testCase)
            %Neighbor: the one-group analysis-25 plot (1x1). Its real title is
            %'' on this route (psyrat_ssrelplot.m:315-316), so this panel needs no
            %title room. The original helper already matched the as-drawn layout
            %here (restricted probe, one-group R0 = N0), so this is a control
            %that must pass before and after.
            localVerifyRestrictedAgainstReference(testCase, LS27FigureFixture.trt25('ls'), ...
                'one-group', false);
        end

        function testRestrictedDynamicSurfacesKeepIndependentReferenceLayout(testCase)
            %The helper's other caller: psyrat_dynrelplot for analyses 14 and 27
            %(independent review T2/T3). Fixtures as the review lists them:
            %1-D g27ls and g14lognu; 2-D two-stratum (1x2 grid, one colorbar per
            %panel) g14ls and g27lognu; gcoeff 2. TWIN: the same summary
            %relabelled ic_dynrel_sserrvar (LS27FigureFixture.relabel; no note).
            %REFERENCE, independent of the helper's code: the twin drawn, each
            %axes and the target-caption TextBox frozen at its as-drawn pixel box
            %(explicit pixel Position writes), the window grown at the top by the
            %band, drawn and measured. Colorbars and the Save button are left to
            %MATLAB, as the helper leaves them.
            %Asserted: window, every axes box and every title box top within
            %0.5 px; the target-caption box (a TextBox that already exists when
            %the helper runs) within 0.5 px; colorbar readable boxes within
            %LS27FigureFixture.GEOM_TOL_PX (the existing colorbar allowance); the
            %Save button box within 0.5 px; the note at least CLEAR_PX above every
            %axes' readable box and colorbar. Final state: axes and caption in
            %normalized units (the helper's contract; the caption was created
            %normalized, psyrat_dynrelplot.m:212), titles auto-placed, figure
            %units as the twin's, note text and UserData record exact.
            %EVIDENCE: none yet for this route under either helper. This test is
            %the first measurement (see the class's RED/GREEN record).
            cases = {'g27ls', '1-D'; 'g14lognu', '1-D'; 'g14ls', '2-D'; 'g27lognu', '2-D'};
            for c = 1:size(cases, 1)
                arm = cases{c, 1};
                if strcmp(cases{c, 2}, '1-D')
                    s = LS27FigureFixture.dynrelSummary(arm);
                else
                    s = LS27FigureFixture.twoDimSummary(arm);
                end
                figR = psyrat_dynrelplot(s, 'gcoeff', 2);
                drawnow;
                figT = psyrat_dynrelplot(LS27FigureFixture.relabel(s, 'ic_dynrel_sserrvar'), 'gcoeff', 2);
                drawnow;
                localVerifyDynamicAgainstReference(testCase, figR, figT, ...
                    sprintf('%s %s surface', arm, cases{c, 2}), LS27FigureFixture.label(arm));
            end
        end

        function testDynrelSaveButtonClearsTheAxis(testCase)
            %A figure without a caption at the bottom had no room for the Save
            %button, which then covered the first number under the axis (seen on
            %the screen for analyses 12, 13 and 15 on 2026-12-26).
            s = LS27FigureFixture.relabel(LS27FigureFixture.dynrelSummary('g27ls'), 'ic_dynrel_sserrvar');
            s2 = LS27FigureFixture.relabel(LS27FigureFixture.twoDimSummary('g27ls'), 'ic_dynrel_sserrvar');
            %The plain Gaussian designs carry no caption about the target.
            s = rmfield(s, intersect(fieldnames(s), {'gamma_target'}));
            s2 = rmfield(s2, intersect(fieldnames(s2), {'gamma_target'}));
            figs = {s, s2};
            for c = 1:2
                fig = psyrat_dynrelplot(figs{c}, 'gcoeff', 2);
                testCase.addTeardown(@() close(fig(ishghandle(fig)), 'force'));
                drawnow;
                b = findall(fig, 'Style', 'pushbutton', 'String', 'Save figure (PNG/PDF)');
                testCase.assertNumElements(b, 1);
                bp = getpixelposition(b);
                axs = findobj(fig, 'Type', 'axes');
                testCase.assertNotEmpty(axs);
                for k = 1:numel(axs)
                    axs(k).Units = 'pixels';
                    testCase.verifyGreaterThan(axs(k).Position(2) - axs(k).TightInset(2), ...
                        bp(2) + bp(4), sprintf('Figure %d, panel %d: the button covers the axis text.', c, k));
                end
            end
        end

        function testImportScreenButtonsDoNotOverlap(testCase)
            %Back to Home covered 5 pixels of Cells / Events Help.
            before = findall(groot, 'Type', 'figure');
            psyrat_startimportscore();
            fig = setdiff(findall(groot, 'Type', 'figure'), before);
            testCase.addTeardown(@() delete(fig(ishghandle(fig))));
            testCase.assertNumElements(fig, 1);
            hs = findall(fig, 'Style', 'pushbutton');
            testCase.assertGreaterThan(numel(hs), 5);
            localVerifyNoOverlapAmong(testCase, hs, 'Import screen');
            localVerifyInside(testCase, hs, fig, 'Import screen');
        end

        % ------------------------------------------- Dynamic variance components (Fig. 66)

        function testDynrelVarcompTableLeavesScrollbarRoom(testCase)
            %Row header + columns + 20 px slack + 18 px scrollbar inside the
            %table (the TestUitableWidthSlack rule; rows are data-driven).
            [~, t] = localVarcompWindow(testCase);
            cw = t.ColumnWidth;
            testCase.assertTrue(all(cellfun(@isnumeric, cw)), 'every column needs a numeric width');
            testCase.verifyNumElements(cw, numel(t.ColumnName));
            tp = getpixelposition(t);
            need = TestG125GuiLayout.RowHeaderPx + sum(cellfun(@(x) x, cw)) + ...
                TestG125GuiLayout.Slack + TestG125GuiLayout.ScrollbarAllowance;
            testCase.verifyLessThanOrEqual(need, tp(3), sprintf( ...
                '%d px row header + %d px columns + %d slack + %d scrollbar must fit the %.1f px table', ...
                TestG125GuiLayout.RowHeaderPx, sum(cellfun(@(x) x, cw)), TestG125GuiLayout.Slack, ...
                TestG125GuiLayout.ScrollbarAllowance, tp(3)));
        end

        function testDynrelVarcompSymbolColumnGeometry(testCase)
            %The six data columns keep their names and order; a seventh, empty
            %display-only column follows them (G125 N7: the native overlay scrollbar
            %sits over the last column). The Symbol column is wider than the 90 px
            %at which the capture cut sigma^2_p_delta(0) (necessary, not
            %sufficient). Symbol extents are logged only.
            [vf, t] = localVarcompWindow(testCase);
            names = reshape(cellstr(t.ColumnName), 1, []);
            testCase.assertEqual(names, [TestG125GuiLayout.VarcompColumns {''}]);
            testCase.verifyEqual(size(t.Data, 2), 7, 'every row keeps six data cells plus the empty seventh');
            testCase.verifyTrue(all(cellfun(@isempty, t.Data(:, 7))), 'the seventh column holds no data');
            cw = t.ColumnWidth;
            testCase.verifyGreaterThan(cw{3}, TestG125GuiLayout.SymbolClipWidth, sprintf( ...
                'the Symbol column is %g px; the capture cut a symbol at %d px', ...
                cw{3}, TestG125GuiLayout.SymbolClipWidth));
            syms = unique([cellfun(@(x) char(string(x)), t.Data(:, 3), 'UniformOutput', false); ...
                {'sigma^2_p_delta(0)'; 'sigma^2_i_delta(0)'; 'rho_e,12(copula)'; 'SD(rho_e,s)'}]);
            localLogExtent(testCase, vf, 'Symbol column', syms, t.FontName, t.FontSize, cw{3});
        end

        % ------------------------------------------- G125 native D (dynamic viewer)

        function testDynrelVarcompComponentColumnCoversEstimatedNeed(testCase)
            %Native D (N7-middle-scroll.png, the real c_cut result, analysis 19
            %under gamma): rows 21/22, "Person mean<->log-sigma correlation, event
            %1/2 (reported; does not enter the conversion)", stopped after "does
            %not" at the 320 px Component border. Premise: those words are still
            %the production labels (ComponentSourceFragments). Asserted: wider
            %than 320 px (the observed failure) and at least the heuristic
            %estimated need of both labels plus ComponentRightPadPx; names, order,
            %the other five widths and the empty seventh column unchanged.
            %showVarcomp sets no table font size, so the table font does not
            %follow the GUI font size and no font-size scaling applies here. The
            %widths do not depend on the rows, so the plain window is read; no
            %synthetic fixture here builds rows 21/22, and whether they read
            %whole is the native look's call. Room for the row header, slack and
            %scrollbar is testDynrelVarcompTableLeavesScrollbarRoom.
            src = fileread(which('psyrat_dynrel_summary'));
            for k = 1:numel(TestG125GuiLayout.ComponentSourceFragments)
                frag = TestG125GuiLayout.ComponentSourceFragments{k};
                testCase.assertTrue(contains(src, frag), sprintf( ...
                    'premise: psyrat_dynrel_summary no longer carries %s; re-derive ScaledUnits', frag));
            end
            [vf, t] = localVarcompWindow(testCase);
            names = reshape(cellstr(t.ColumnName), 1, []);
            testCase.assertEqual(names, [TestG125GuiLayout.VarcompColumns {''}]);
            cw = t.ColumnWidth;
            testCase.assertTrue(all(cellfun(@isnumeric, cw)), 'every column needs a numeric width');
            testCase.verifyEqual(cw([1 3:7]), {120 130 80 80 80 24}, ...
                'the Stratum, Symbol, Estimate, CI and spacer widths are unchanged');
            labels = TestG125GuiLayout.ScaledUnits(1:2, 1)';
            testCase.verifyGreaterThan(cw{2}, TestG125GuiLayout.ComponentClipWidth, sprintf( ...
                'the Component column is %g px; native D cut rows 21/22 at %d px (observed)', ...
                cw{2}, TestG125GuiLayout.ComponentClipWidth));
            need = localScaledNeedPx(testCase, TestG125GuiLayout.ComponentClipWidth, ...
                TestG125GuiLayout.ComponentShown, labels) + TestG125GuiLayout.ComponentRightPadPx;
            testCase.verifyGreaterThanOrEqual(cw{2}, need, sprintf( ...
                ['the Component column is %g px; the full labels need an estimated %.1f px ' ...
                '(heuristic, right padding included)'], cw{2}, need));
            localLogExtent(testCase, vf, 'Component column', labels, t.FontName, t.FontSize, cw{2});
        end

        function testDynrelTwoFacetCoefficientClearsNativeClipWidth(testCase)
            %Native F gamma27: fsize 13 clips the default longest choice at
            %300 px; fsize 11 reads it whole. A width above 300 is a necessary
            %regression condition at 13, not a native label-fit oracle. Extent
            %is diagnostic only. These are construction-only fixtures: the
            %shared two-facet branch reads analysis/labels, never fits a model.
            analyses = {'ic_dynrel_trt', 'ic_diff_dynrel_trt', ...
                'ic_diff_dynrel_sserrvar_trt', 'ic_diff_dynrel_trt_rescor', ...
                'ic_diff_dynrel_sserrvar_trt_rescor', 'ic_diff_dynrel_sserrvar_trt_rho', ...
                'ic_dynrel_sserrvar_trt', 'ic_dodiff_dynrel_sserrvar_trt'};
            options = {'Equivalence (occasion fixed)', 'Stability (trial fixed)', ...
                'Equivalence + stability (both random)'};
            for a = 1:numel(analyses)+1
                for fs = TestG125GuiLayout.FontSizes
                    close all force;
                    prefs = psyrat_defaults(); prefs.guis.fsize = fs;
                    if a <= numel(analyses)
                        pd = PsyRATTestDataFactory.makeDynrelTrtSummaryData();
                        pd.rel.analysis = analyses{a}; %only construct the shared selector row
                    else
                        pd = PsyRATTestDataFactory.makeGammaDynrelSubjNondiffTrtSummaryData();
                    end
                    psyrat_startview_dynrel('psyrat_prefs', prefs, 'psyrat_data', pd);
                    fig = localOneFigure(testCase, 'Dynamic Reliability: View Results');
                    what = sprintf('%s fsize %d coefficient selector', pd.rel.analysis, fs);
                    pop = localPopupWith(testCase, fig, options{3});
                    testCase.verifyEqual(reshape(cellstr(pop.String), 1, []), options, ...
                        [what ': exact options/order unchanged']);
                    testCase.verifyEqual(pop.Value, 3, [what ': both-random default unchanged']);
                    testCase.verifyEqual(pop.Enable, 'on', [what ': selector remains enabled']);
                    testCase.verifyEqual(pop.FontSize, fs, [what ': font unchanged']);
                    testCase.assertClass(pop.Callback, 'function_handle', ...
                        [what ': selection has a bound evidence refresh']);
                    testCase.verifyEqual(fig.Position(3), 660, [what ': window width unchanged']);
                    occasions = localPopupWith(testCase, fig, 'Observed occasions');
                    testCase.verifyEqual(pop.Position(1)+pop.Position(3), ...
                        occasions.Position(1)+TestG125GuiLayout.DynrelCoeffClipWidth, 'AbsTol', 0.5, ...
                        [what ': preserve the original right edge']);
                    label = localTextByPrefix(fig, 'Reliability coefficient:');
                    testCase.assertNotEmpty(label, [what ': label remains present']);
                    testCase.verifyEqual(label.String, 'Reliability coefficient:', [what ': label unchanged']);
                    %The unchanged text CreateFcn may legitimately shrink this label.
                    %Its requested font/source and box are preserved; no rendered-size oracle.
                    testCase.verifyEqual(label.Position(2), pop.Position(2), 'AbsTol', 0.5, ...
                        [what ': preserve label row']);
                    for v = 1:numel(options)
                        pop.Value = v;
                        localFire(pop);
                        testCase.verifyEqual(pop.Value, v, [what ': callback preserves the selection']);
                        localVerifyClearsLabel(testCase, fig, pop, 'Reliability coefficient:', what);
                        localVerifyInside(testCase, pop, fig, what);
                        localVerifyNoOverlapWith(testCase, pop, findall(fig, 'Type', 'uicontrol', 'Visible', 'on'), what);
                        if fs == 13
                            testCase.verifyGreaterThan(pop.Position(3), TestG125GuiLayout.DynrelCoeffClipWidth, ...
                                [what ': must exceed the observed 300-px clipping width']);
                        else
                            testCase.verifyGreaterThanOrEqual(pop.Position(3), TestG125GuiLayout.DynrelCoeffClipWidth, ...
                                [what ': retain the observed whole fsize-11 width']);
                        end
                    end
                    pop.Value = 3;
                    if a == 1 || a > numel(analyses)
                        localVerifyTwoOccasionEvidence(testCase, fig, pop, what);
                    end
                    localLogExtent(testCase, fig, what, options, pop.FontName, fs, pop.Position(3));
                    close(fig);
                end
            end
        end

        function testDynrelEstimandPopupWidthCoversEstimatedNeed(testCase)
            %Native D (SYNTH-E2-closed-ellipsis.png, analysis 26 under gamma,
            %fsize 11): the enabled closed Estimand popup read "Population-marginal
            %surface..." at 230 px; its open list showed both options whole. That
            %is the only observed failure. Each arm states its basis:
            %  gamma 26     observed;
            %  gamma 27     inferred from gamma 26 (same strings, width and font);
            %  Gaussian 26  predicted by the estimate, not observed;
            %  difference   control: the disabled popup read "Typical person
            %               (delta_p = 0)" whole at 230 px (E1-CUT-viewer-before.png,
            %               fsize 11); at fsize 13 the estimate predicts a cut there,
            %               which is not observed.
            %Each arm at fsize 11 and 13. Preserved: options and order, default
            %Value, Enable, Tag, font size; the label's row and Enable; the right
            %edge the 230 px popup had. Asserted: the popup clears its label box,
            %stays inside the window, overlaps no control, and when enabled is
            %wider than 230 px. Its width covers the heuristic estimated need
            %(ScaledUnits) of every option it can show closed (a disabled popup
            %shows only its Value), scaled by fsize/11 (an assumption: the scale
            %also applies to the inset and reserve). Native ND3/ND5 at fsize 11
            %and 13 decide. On the gamma 26 arm the plot still follows the popup.
            arms = { ...
                'makeGammaDynrelSubjNondiffSummaryData', {'Population-marginal surface (primary)', ...
                'Typical-person surface (zero person effects)'}, 'on', 'observed natively at fsize 11'; ...
                'makeDynrelSubjNondiffSummaryData', {'Typical person (delta_p = 0)', ...
                'Population average (lognormal)'}, 'on', 'predicted by the estimate; not observed natively'; ...
                'makeDynrelDiffSummaryData', {'One residual SD per event, all participants'}, ...
                'off', 'NUM-209: no person-specific residual SD'; ...
                'makeGammaDynrelSubjNondiffTrtSummaryData', {'Population-marginal surface (primary)', ...
                'Typical-person surface (zero person effects)'}, 'on', ...
                'inferred from gamma 26 (same strings, width and font); not observed natively'};
            for a = 1:size(arms, 1)
                for fs = TestG125GuiLayout.FontSizes
                    close all force;
                    prefs = psyrat_defaults(); prefs.guis.fsize = fs;
                    make = str2func(['PsyRATTestDataFactory.' arms{a, 1}]);
                    psyrat_startview_dynrel('psyrat_prefs', prefs, 'psyrat_data', make());
                    fig = localOneFigure(testCase, 'Dynamic Reliability: View Results');
                    what = sprintf('fsize %d %s estimand popup', fs, arms{a, 1});
                    pop = findall(fig, 'Tag', 'psyrat_dynrel_estimand');
                    testCase.assertNumElements(pop, 1, sprintf('%s: expected one', what));
                    testCase.verifyEqual(reshape(cellstr(pop.String), 1, []), arms{a, 2}, ...
                        sprintf('%s: options and order unchanged', what));
                    testCase.verifyEqual(pop.Value, 1, sprintf('%s: default choice unchanged', what));
                    testCase.verifyEqual(pop.Enable, arms{a, 3}, sprintf('%s: Enable rule unchanged', what));
                    testCase.verifyEqual(pop.FontSize, fs, sprintf('%s: source font size unchanged', what));
                    lbl = localTextByPrefix(fig, 'Estimand:');
                    testCase.assertNotEmpty(lbl, sprintf('%s: the Estimand label is missing', what));
                    testCase.verifyEqual(lbl.Enable, arms{a, 3}, sprintf('%s: label Enable unchanged', what));
                    testCase.verifyEqual(lbl.Position(2), pop.Position(2), 'AbsTol', 0.5, ...
                        sprintf('%s stays on its label''s row', what));
                    coeff = localPopupWith(testCase, fig, 'Generalizability G(z)');
                    testCase.verifyEqual(pop.Position(1) + pop.Position(3), ...
                        coeff.Position(1) + TestG125GuiLayout.EstimandClipWidth, 'AbsTol', 0.5, ...
                        sprintf('%s keeps the right edge the 230 px popup had', what));
                    localVerifyClearsLabel(testCase, fig, pop, 'Estimand:', what);
                    localVerifyInside(testCase, pop, fig, what);
                    localVerifyNoOverlapWith(testCase, pop, findall(fig, 'Type', 'uicontrol', 'Visible', 'on'), what);
                    if strcmp(arms{a, 3}, 'on')
                        shown = arms{a, 2};
                        testCase.verifyGreaterThan(pop.Position(3), TestG125GuiLayout.EstimandClipWidth, sprintf( ...
                            '%s is %g px wide; the gamma 26 popup was cut at %d px (this arm: %s)', ...
                            what, pop.Position(3), TestG125GuiLayout.EstimandClipWidth, arms{a, 4}));
                    else
                        shown = arms{a, 2}(pop.Value);
                    end
                    need = localScaledNeedPx(testCase, TestG125GuiLayout.EstimandClipWidth, ...
                        TestG125GuiLayout.EstimandShown, shown) * fs / 11;
                    testCase.verifyGreaterThanOrEqual(pop.Position(3), need, sprintf( ...
                        ['%s is %g px wide; its options need an estimated %.1f px (heuristic, scaled ' ...
                        'by fsize/11; this arm: %s)'], what, pop.Position(3), need, arms{a, 4}));
                    localLogExtent(testCase, fig, what, arms{a, 2}, pop.FontName, pop.FontSize, pop.Position(3));
                    if a == 1 && fs == 11
                        targets = {'population_marginal', 'typical_person'};
                        for v = 1:2
                            pop.Value = v;
                            before = findall(groot, 'Type', 'figure', 'Tag', 'psyrat_output');
                            localFire(localButtonByLabel(testCase, fig, 'Plot reliability surface'));
                            out = setdiff(findall(groot, 'Type', 'figure', 'Tag', 'psyrat_output'), before);
                            testCase.assertNumElements(out, 1, sprintf('%s: one surface figure', what));
                            testCase.assertTrue(isstruct(out.UserData) && isfield(out.UserData, 'dynrel'), ...
                                sprintf('%s: the surface figure carries its target record', what));
                            testCase.verifyEqual(out.UserData.dynrel.surface_target, targets{v}, ...
                                sprintf('%s: choice %d still sets the surface target', what, v));
                            close(out);
                        end
                    end
                    close(fig);
                end
            end
        end

    end
end


% ===========================================================================
% Fixtures and builders
% ===========================================================================

function project = localBrowserProject()
%A canonical single-trial project the browser accepts, on the captured
%figure's time range (-400 to 800 ms) so the tick vocabulary matches.
nTrials = 5; nSamp = 301;
time = linspace(-400, 800, nSamp)';
signals = zeros(nTrials, 1, nSamp);
for t = 1:nTrials
    signals(t, 1, :) = 10 * sin(linspace(0, 4*pi, nSamp)) * (1 + 0.1*t);
end
project = struct();
project.canonical = struct();
project.canonical.has_single_trial = true;
project.canonical.single_trial = struct('signals', signals, 'time_ms', time, ...
    'channel_labels', {{'E6'}});
project.canonical.trial_table = table( ...
    repmat({'1001'}, nTrials, 1), repmat({'B2(112)'}, nTrials, 1), ...
    repmat({''}, nTrials, 1), repmat({''}, nTrials, 1), ...
    arrayfun(@(k) sprintf('trial_%02d', k), (1:nTrials)', 'UniformOutput', false), ...
    'VariableNames', {'subject_id', 'event_id', 'occasion_id', 'group_id', 'trial_uid'});
project.scoring_specs = [];
end

function fig = localOpenDod(testCase, fs, family)
pd = PsyRATTestDataFactory.makeDoDRelData();
pd.rel.family = family;
if ~isfield(pd, 'ver'); pd.ver = '0-test'; end
if ~isfield(pd, 'proc') || ~isfield(pd.proc, 'measheader'); pd.proc.measheader = 'meas'; end
prefs = psyrat_defaults(); prefs.guis.fsize = fs;
psyrat_startview_dodiff('psyrat_prefs', prefs, 'psyrat_data', pd);
fig = localOneFigure(testCase, 'DoD Reliability Setup');
end

function [btns, P] = localDodButtons(testCase, fig)
%The eight buttons in source order, matched by label, and their positions.
all_ = findall(fig, 'Style', 'pushbutton');
testCase.assertNumElements(all_, 8, 'DoD Reliability Setup carries eight buttons');
labels = arrayfun(@(h) strjoin(localLines(h.String), ' '), all_, 'UniformOutput', false);
btns = gobjects(8, 1);
for k = 1:8
    hit = find(strcmp(labels, TestG125GuiLayout.DodLabels{k}));
    testCase.assertNumElements(hit, 1, sprintf('button "%s" not found', TestG125GuiLayout.DodLabels{k}));
    btns(k) = all_(hit);
end
P = cell2mat(arrayfun(@(h) h.Position, btns, 'UniformOutput', false));
end

function csv = localInputsCsv(testCase)
d = tempname; mkdir(d);
testCase.addTeardown(@() localRemoveDir(d));
csv = fullfile(d, 'g125_inputs.csv');
fid = fopen(csv, 'w');
fprintf(fid, 'id,meas,group,event\n');
row = 0;
for g = 1:2
    for s = 1:4
        for e = 1:2
            for r = 1:3
                row = row + 1;
                fprintf(fid, 'g%ds%d,%0.3f,%s,e%d\n', g, s, mod(0.37*row, 5) - 2.5, char('A' + g - 1), e);
            end
        end
    end
end
fclose(fid);
end

function localInstallUigetfileShadow(testCase, csv)
%The TestSelectDialogEmptySave shadow: answers the open dialog from a global.
d = tempname; mkdir(d);
fid = fopen(fullfile(d, 'uigetfile.m'), 'w');
fprintf(fid, '%s\n', ...
    'function [filename,pathname,filterindex] = uigetfile(varargin)', ...
    '% TEST SHADOW (TestG125GuiLayout): answers the open dialog from a global.', ...
    'global PSYRAT_TEST_UIGETFILE', ...
    '[p,n,e] = fileparts(PSYRAT_TEST_UIGETFILE);', ...
    'filename = [n e]; pathname = [p filesep]; filterindex = 1;', ...
    'end');
fclose(fid);
addpath(d, '-begin');
rehash;
testCase.assertTrue(startsWith(which('uigetfile'), d), 'the uigetfile shadow must resolve first');
global PSYRAT_TEST_UIGETFILE %#ok<GVMIS>
PSYRAT_TEST_UIGETFILE = csv;
testCase.addTeardown(@() localDropShadow(d));
end

function localDropShadow(d)
clear global PSYRAT_TEST_UIGETFILE
if any(strcmp(strsplit(path, pathsep), d)); rmpath(d); end
rehash;
localRemoveDir(d);
end

function fig = localOpenInputs(testCase, fs)
%A stand-in home figure makes psyrat_startproc honor the passed prefs (the
%TestStartprocAnalyzeDrive route); nothing here presses Analyze.
close all force;
figure('Tag', 'psyrat_gui', 'Visible', 'off');
prefs = psyrat_defaults();
prefs.ver = psyrat_defineversion;
prefs.guis.fsize = fs;
psyrat_startproc('psyrat_prefs', prefs);
fig = localOneFigure(testCase, 'Specify Inputs');
end

function fig = localOpenInputsBare(testCase)
%The call without arguments while the home window is open (G232).
close all force;
figure('Tag', 'psyrat_gui', 'Visible', 'off');
psyrat_startproc;
fig = localOneFigure(testCase, 'Specify Inputs');
end

function fig = localOpenInputsWith(testCase, prefs)
%localOpenInputs with caller-built preferences (the same stand-in home figure;
%nothing here presses Analyze).
close all force;
figure('Tag', 'psyrat_gui', 'Visible', 'off');
psyrat_startproc('psyrat_prefs', prefs);
fig = localOneFigure(testCase, 'Specify Inputs');
end

function need = localPopupNeedPx(testCase, options, fs)
%Estimated native width a closed popup needs to show its longest option whole
%(the PopupUnits model in the class constants). An estimate from native pixels,
%not a headless Extent and not a fit oracle.
need = 0;
for k = 1:numel(options)
    u = localUnits(testCase, TestG125GuiLayout.PopupUnits, options{k});
    need = max(need, TestG125GuiLayout.PopupInsetPx + ...
        u * TestG125GuiLayout.PopupPxPerUnit * fs / 11 + TestG125GuiLayout.PopupReservePx);
end
end

function u = localUnits(testCase, unitTable, str)
%Helvetica advance units recorded for STR; a missing entry means the wording or
%the line break changed, which these tests must not absorb silently.
hit = find(strcmp(unitTable(:, 1), str), 1);
testCase.assertNotEmpty(hit, sprintf('no native width estimate for "%s" (wording or line break changed?)', str));
u = unitTable{hit, 2};
end

function need = localScaledNeedPx(testCase, clipwidth, shown, labels)
%Heuristic estimated need (ScaledUnits): a native capture at fsize 11 showed
%SHOWN in CLIPWIDTH px, so a label is estimated to need
%CLIPWIDTH x units(label)/units(SHOWN). An estimate, not a bound and not a
%headless Extent.
u0 = localUnits(testCase, TestG125GuiLayout.ScaledUnits, shown);
need = 0;
for k = 1:numel(labels)
    need = max(need, clipwidth * localUnits(testCase, TestG125GuiLayout.ScaledUnits, labels{k}) / u0);
end
end

function localVerifyPopupWidth(testCase, h, options, fs, clipwidth, what)
%Wider than the width at which the native capture truncated it, and at least
%the estimated native need of its longest option at this font size.
w = h.Position(3);
testCase.verifyGreaterThan(w, clipwidth, sprintf( ...
    '%s is %g px wide; the native capture showed it truncated at %d px', what, w, clipwidth));
need = localPopupNeedPx(testCase, options, fs);
testCase.verifyGreaterThanOrEqual(w, need, sprintf( ...
    '%s is %g px wide; its longest option needs about %.1f px natively at fsize %d', what, w, need, fs));
end

function localVerifyClearsLabel(testCase, fig, h, prefix, what)
%The control starts at least ClearPx after the box of its own row label.
lbl = localTextByPrefix(fig, prefix);
testCase.assertNotEmpty(lbl, sprintf('%s: the label "%s" is missing', what, prefix));
testCase.verifyGreaterThanOrEqual(h.Position(1), lbl.Position(1) + lbl.Position(3) + TestG125GuiLayout.ClearPx, ...
    sprintf('%s must start at least %d px after its label box', what, TestG125GuiLayout.ClearPx));
end

function h = localControlRightOf(testCase, fig, prefix, style)
%The control of STYLE on the row of the text label starting with PREFIX: to its
%right and sharing the most vertical extent (the row-pairing rule of
%TestViewerComplexLiteralValidation).
lbl = localTextByPrefix(fig, prefix);
testCase.assertNotEmpty(lbl, sprintf('the label "%s" is missing', prefix));
tp = lbl.Position;
cands = findall(fig, 'Style', style);
h = [];
best = 0;
for k = 1:numel(cands)
    cp = cands(k).Position;
    ov = min(tp(2) + tp(4), cp(2) + cp(4)) - max(tp(2), cp(2));
    if cp(1) > tp(1) && ov > best
        best = ov;
        h = cands(k);
    end
end
testCase.assertNotEmpty(h, sprintf('no %s on the "%s" row', style, prefix));
end

function v = localCallbackArg(testCase, h, name)
%The value that follows NAME in a {@fcn, name, value, ...} callback.
cb = h.Callback;
testCase.assertTrue(iscell(cb), sprintf('"%s" has no cell callback', localStr(h.String)));
k = find(cellfun(@(x) ischar(x) && strcmp(x, name), cb), 1);
testCase.assertNotEmpty(k, sprintf('the callback of "%s" carries no %s', localStr(h.String), name));
v = cb{k + 1};
end

function btns = localButtonRow(testCase, fig, labels, fcns, what)
%The window's push buttons in source order, matched by label, each with its
%unchanged callback function.
testCase.assertNumElements(findall(fig, 'Style', 'pushbutton'), numel(labels), ...
    sprintf('%s: the fixture must show the captured %d-button row', what, numel(labels)));
btns = gobjects(numel(labels), 1);
for k = 1:numel(labels)
    btns(k) = localButtonByLabel(testCase, fig, labels{k});
    cb = btns(k).Callback;
    if iscell(cb); cb = cb{1}; end
    testCase.verifyEqual(func2str(cb), fcns{k}, sprintf('%s: "%s" callback unchanged', what, labels{k}));
end
end

function localVerifyRowFrame(testCase, P, left, right, what)
%A bottom button row: the base outer edges, one bottom, height 50, positive and
%uniform gaps, source order.
testCase.verifyEqual(P(1, 1), left, 'AbsTol', 0.5, sprintf('%s: left edge unchanged', what));
testCase.verifyEqual(P(end, 1) + P(end, 3), right, 'AbsTol', 0.5, sprintf('%s: right edge unchanged', what));
testCase.verifyLessThan(max(P(:, 2)) - min(P(:, 2)), 0.5, sprintf('%s: one row', what));
testCase.verifyEqual(P(:, 4)', repmat(50, 1, size(P, 1)), sprintf('%s: heights unchanged', what));
gaps = P(2:end, 1) - (P(1:end - 1, 1) + P(1:end - 1, 3));
testCase.verifyGreaterThan(min(gaps), 0, sprintf('%s: buttons must not touch (gaps %s)', what, mat2str(gaps', 4)));
testCase.verifyLessThan(max(gaps) - min(gaps), 0.5, sprintf('%s: uniform gaps (%s)', what, mat2str(gaps', 4)));
testCase.verifyTrue(all(diff(P(:, 1)) > 0), sprintf('%s: source order kept', what));
end

function localVerifyCentralTendencyList(testCase, viewerfcn, pd, what)
%The two-item Mean/Median list must be at least as tall as the three-item
%siblings in the same window, which show two whole rows in prefs_view.png
%(an exportapp capture; the native look decides).
pd = localStamp(pd);
for fs = TestG125GuiLayout.FontSizes
    close all force;
    prefs = psyrat_defaults(); prefs.guis.fsize = fs;
    viewerfcn('psyrat_prefs', prefs, 'psyrat_data', pd);
    main = localOneFigure(testCase, 'View Results Setup');
    localFire(localButtonByLabel(testCase, main, 'Output Prefs'));
    fig = localOneFigure(testCase, 'View Preferences');
    lbs = findall(fig, 'Style', 'listbox');
    n = arrayfun(@(h) numel(cellstr(h.String)), lbs);
    cent = lbs(n == 2);
    sib = lbs(n == 3);
    testCase.assertNumElements(cent, 1, sprintf('%s: expected one Mean/Median list', what));
    testCase.assertEqual(cellstr(cent.String)', {'Mean', 'Median'});
    testCase.assertNotEmpty(sib, sprintf('%s: expected the three-item sibling lists', what));
    lbl = sprintf('%s fsize %d', what, fs);
    testCase.verifyGreaterThanOrEqual(cent.Position(4), max(arrayfun(@(h) h.Position(4), sib)), sprintf( ...
        '%s: the Mean/Median list (%g px) must be as tall as its siblings (%g px)', ...
        lbl, cent.Position(4), max(arrayfun(@(h) h.Position(4), sib))));
    localVerifyInside(testCase, cent, fig, lbl);
    %text labels excluded: the test-retest window's label boxes already span
    %into the input column on the original code (pre-existing, out of scope)
    others = findall(fig, 'Type', 'uicontrol', 'Visible', 'on');
    others = others(~strcmp(get(others, 'Style'), 'text'));
    localVerifyNoOverlapWith(testCase, cent, others, [lbl ' Mean/Median list']);
end
end

function fig = localCaterpillar(testCase, pd, stat)
before = findall(groot, 'Type', 'figure');
psyrat_ssrelplot('psyrat_data', pd, 'stat', stat);
fig = setdiff(findall(groot, 'Type', 'figure'), before);
testCase.assertNumElements(fig, 1, 'psyrat_ssrelplot should draw one figure');
drawnow;
end

function out = localG108Summary(pd)
%The real analysis-8 summary route, headless (TestDifferencePresentationContracts
%scenario "D partial mean"); its values are not inspected here.
out = psyrat_relsummary('psyrat_data', pd, 'analysis', 'sing_diff_sserr', ...
    'depcutoff', 0.50, 'meascutoff', 2, 'depcentmeas', 1, 'diffgcoeff', 1, ...
    'CI', 0.95, 'interactive', false);
end

function localVerifyCaptionTwin(testCase, figG, figT, what, stacked)
%Compare a captioned difference-route figure with its ordinary twin (see
%testCaterpillarDifferenceRouteKeepsAsDrawnPanels). Both figures are closed.
tol = 0.5;
cap = findall(figG, 'Tag', G108DiffFixture.CAPTION_TAG);
testCase.assertNumElements(cap, 1, sprintf('%s: the G108 caption is missing', what));
testCase.assertEmpty(findall(figT, 'Tag', G108DiffFixture.CAPTION_TAG), ...
    sprintf('%s: the ordinary twin must carry no caption', what));
nlines = numel(cellstr(cap.String));
LS27FigureFixture.settle();   % both windows, before they are measured (G155)
G = localPanelGeometry(figG);
T = localPanelGeometry(figT);
close(figG); close(figT);
band = nlines*18 + 14;
testCase.verifyEqual(G.fig_h - T.fig_h, band, 'AbsTol', tol, sprintf( ...
    '%s: the window must grow by the caption band (%d lines x 18 + 14 = %d px)', what, nlines, band));
testCase.assertEqual(numel(G.h), numel(T.h), sprintf('%s: panel count differs from the twin', what));
testCase.verifyLessThanOrEqual(max(abs(G.h - T.h)), tol, sprintf( ...
    '%s: panel heights [%s] must equal the as-drawn twin''s [%s]', what, ...
    num2str(G.h', '%.2f '), num2str(T.h', '%.2f ')));
testCase.verifyLessThanOrEqual(max(abs(G.bottom - (T.bottom + band))), tol, sprintf( ...
    '%s: panel bottoms must be the twin''s moved up by the %d px band', what, band));
testCase.verifyLessThanOrEqual(max(abs(G.title_top - (T.title_top + band))), tol, sprintf( ...
    '%s: title boxes must be the twin''s moved up by the %d px band', what, band));
if stacked
    testCase.verifyEqual(G.gap, T.gap, 'AbsTol', tol, sprintf( ...
        '%s: the x-label-to-next-title gap (%.2f px) must equal the twin''s (%.2f px)', what, G.gap, T.gap));
    testCase.verifyGreaterThanOrEqual(G.gap, TestG125GuiLayout.ClearPx, sprintf( ...
        '%s: the x-label-to-next-title gap (%.2f px) must be at least %d px', what, G.gap, TestG125GuiLayout.ClearPx));
end
end

function M = localPanelGeometry(fig)
%Panels top to bottom, then left to right: pixel heights, bottoms and title
%box tops; the smallest x-label-to-next-title gap in any column (NaN for a
%single row); the window height.
axs = findobj(fig, 'Type', 'axes');
P = cell2mat(arrayfun(@(a) getpixelposition(a), axs, 'UniformOutput', false));
[~, o] = sortrows([-round(P(:, 2)), round(P(:, 1))]);
axs = axs(o); P = P(o, :);
M.h = P(:, 4);
M.bottom = P(:, 2);
M.title_top = arrayfun(@(a) localTextTop(a), axs);
fp = getpixelposition(fig);
M.fig_h = fp(4);
M.gap = NaN;
for c = unique(round(P(:, 1)))'
    in = find(round(P(:, 1)) == c);
    for k = 1:numel(in) - 1
        xb = localTextBox(axs(in(k)), axs(in(k)).XLabel);
        tb = localTextBox(axs(in(k + 1)), axs(in(k + 1)).Title);
        M.gap = min([M.gap, xb(2) - tb(4)], [], 'omitnan');
    end
end
end

function y = localTextTop(ax)
b = localTextBox(ax, ax.Title);
y = b(4);
end

function localVerifyRestrictedAgainstReference(testCase, pd, what, stacked)
%See testRestrictedTwoGroupNoteKeepsIndependentReferenceLayout.
tol = 0.5;
pd.rel.family = 'gamma';
pd.rel.gammascale = 2;
pd.proc = struct('interactive', false);
[summG, ~] = psyrat_relsummary('psyrat_data', pd, 'analysis', 'trt_sserr', ...
    'gcoeff', 1, 'reltype', 3, 'depcutoff', 0.7, 'meascutoff', 2, ...
    'depcentmeas', 1, 'noccmode', 1);
summN = summG;
summN.rel.family = 'gaussian';   % reference label only: the gate adds no note
Rt = psyrat_gamma_twofacet_restriction();
for s = {'dep', 'icc'}
    lbl = sprintf('Restricted 25 %s %s', what, s{1});
    figR = LS27FigureFixture.subjectPlot(summG, s{1});
    testCase.assertNumElements(figR, 1, sprintf('%s: expected one subject plot', lbl));
    drawnow;
    note = LS27FigureFixture.disclosure(figR);
    testCase.assertNumElements(note, 1, sprintf('%s: the disclosure is missing', lbl));
    band = numel(cellstr(get(note, 'String'))) * 17 + 12;   % helper's documented band rule
    figT = LS27FigureFixture.subjectPlot(summN, s{1});
    testCase.assertNumElements(figT, 1, sprintf('%s: expected one reference plot', lbl));
    drawnow;
    testCase.assertEmpty(LS27FigureFixture.disclosure(figT), sprintf('%s: the reference must carry no note', lbl));
    sigT = LS27FigureFixture.signature(figT);
    figUnitsT = char(figT.Units);   % the twin's figure units, before the reference touches them
    LS27FigureFixture.settle();     % both windows, before they are measured (G155)
    T = localPixelFreezeGrowReference(figT, band);
    G = localPanelGeometry(figR);
    G.fig = getpixelposition(figR);
    testCase.verifyEqual(G.fig(3:4), T.fig(3:4), 'AbsTol', tol, sprintf( ...
        '%s: window [%g %g] must equal the reference''s [%g %g] (grown by the %d px band). %s; production window [%s]', ...
        lbl, G.fig(3:4), T.fig(3:4), band, T.diag, num2str(G.fig)));
    testCase.assertEqual(numel(G.h), numel(T.h), sprintf('%s: panel count differs from the reference', lbl));
    testCase.verifyLessThanOrEqual(max(abs(G.h - T.h)), tol, sprintf( ...
        '%s: panel heights [%s] must equal the reference''s [%s]', lbl, ...
        num2str(G.h', '%.3f '), num2str(T.h', '%.3f ')));
    testCase.verifyLessThanOrEqual(max(abs(G.bottom - T.bottom)), tol, sprintf( ...
        '%s: panel bottoms [%s] must equal the reference''s [%s]', lbl, ...
        num2str(G.bottom', '%.3f '), num2str(T.bottom', '%.3f ')));
    testCase.verifyLessThanOrEqual(max(abs(G.title_top - T.title_top)), tol, sprintf( ...
        '%s: title box tops [%s] must equal the reference''s [%s]', lbl, ...
        num2str(G.title_top', '%.3f '), num2str(T.title_top', '%.3f ')));
    if stacked
        testCase.verifyEqual(G.gap, T.gap, 'AbsTol', tol, sprintf( ...
            '%s: gap %.3f px must equal the reference''s %.3f px', lbl, G.gap, T.gap));
        testCase.verifyGreaterThanOrEqual(G.gap, TestG125GuiLayout.ClearPx, sprintf( ...
            '%s: gap %.3f px must be at least %d px', lbl, G.gap, TestG125GuiLayout.ClearPx));
    end
    %note clearance above every title and x-label (existing LS27 contract)
    axs = findobj(figR, 'Type', 'axes');
    tops = arrayfun(@(a) localTextTop(a), axs);
    xtops = arrayfun(@(a) localXLabelTop(a), axs);
    u = get(note, 'Units'); set(note, 'Units', 'pixels');
    np = get(note, 'Position'); set(note, 'Units', u);
    testCase.verifyGreaterThanOrEqual(np(2) - max([tops; xtops]), LS27FigureFixture.CLEAR_PX, sprintf( ...
        '%s: the note must sit at least %d px above every title and x-label (clearance %.3f px)', ...
        lbl, LS27FigureFixture.CLEAR_PX, np(2) - max([tops; xtops])));
    %disclosure text, record and plotted values unchanged
    testCase.verifyEqual(LS27FigureFixture.textOf(note), LS27FigureFixture.expectedText(), ...
        sprintf('%s: the disclosure must be the shared text', lbl));
    testCase.verifyEqual(figR.UserData.design_maturity, struct('label', Rt.label, ...
        'analysis', summG.rel.analysis, 'family', 'gamma', 'text', Rt.figure, ...
        'source', 'psyrat_gamma_twofacet_restriction'), sprintf('%s: UserData record changed', lbl));
    testCase.verifyTrue(isequaln(LS27FigureFixture.signature(figR), sigT), ...
        sprintf('%s: plotted content must equal the reference''s', lbl));
    %final state: normalized axes, auto-placed titles
    testCase.verifyTrue(all(strcmp(arrayfun(@(a) char(a.Units), axs, 'UniformOutput', false), 'normalized')), ...
        sprintf('%s: axes must end in normalized units', lbl));
    testCase.verifyTrue(all(strcmp(arrayfun(@(a) char(a.Title.PositionMode), axs, 'UniformOutput', false), 'auto')), ...
        sprintf('%s: titles must stay auto-placed', lbl));
    testCase.verifyEqual(char(figR.Units), figUnitsT, sprintf('%s: figure units must be as the twin''s', lbl));
    close(figR); close(figT);
end
end

function localVerifyDynamicAgainstReference(testCase, figR, figT, lbl, analysis)
%See testRestrictedDynamicSurfacesKeepIndependentReferenceLayout.
tol = 0.5;
note = LS27FigureFixture.disclosure(figR);
testCase.assertNumElements(note, 1, sprintf('%s: the disclosure is missing', lbl));
testCase.assertEmpty(LS27FigureFixture.disclosure(figT), sprintf('%s: the twin must carry no note', lbl));
band = numel(cellstr(get(note, 'String'))) * 17 + 12;   % helper's documented band rule
axR = findobj(figR, 'Type', 'axes');
axT = findobj(figT, 'Type', 'axes');
testCase.assertEqual(numel(axR), numel(axT), sprintf('%s: axes count differs from the twin', lbl));
testCase.assertEqual(arrayfun(@(a) localStr(a.Title.String), axR, 'UniformOutput', false), ...
    arrayfun(@(a) localStr(a.Title.String), axT, 'UniformOutput', false), ...
    sprintf('%s: the twin must draw the same titles (precondition for the title comparison)', lbl));
capR = findall(figR, 'Tag', LS27FigureFixture.TARGET_TAG);
capT = findall(figT, 'Tag', LS27FigureFixture.TARGET_TAG);
testCase.assertNumElements(capR, 1, sprintf('%s: expected one target caption', lbl));
testCase.assertNumElements(capT, 1, sprintf('%s: expected one twin target caption', lbl));
cbR = findall(figR, 'Type', 'colorbar');
cbT = findall(figT, 'Type', 'colorbar');
testCase.assertEqual(numel(cbR), numel(cbT), sprintf('%s: colorbar count differs from the twin', lbl));
uiR = findall(figR, 'Type', 'uicontrol');
uiT = findall(figT, 'Type', 'uicontrol');
testCase.assertEqual(numel(uiR), numel(uiT), sprintf('%s: control count differs from the twin', lbl));
figUnitsT = char(figT.Units);
LS27FigureFixture.settle();   % both windows, before they are measured (G155)
%the twin's window as found, before the reference touches it (diagnostic)
fEntryT = getpixelposition(figT);
%---- independent reference: freeze axes and caption in pixels, grow, draw
for k = 1:numel(axT)
    p = getpixelposition(axT(k));
    set(axT(k), 'Units', 'pixels');
    set(axT(k), 'Position', p);
    assert(max(abs(getpixelposition(axT(k)) - p)) < 1e-9, 'reference pixel freeze did not round-trip');
end
set(capT, 'Units', 'pixels');
set(capT, 'Position', get(capT, 'Position'));
set(figT, 'Units', 'pixels');
%G155. This test failed now and then with the twin, not the production figure,
%ending short (534 or 520 px against the designed 583 = 520 + 63). MATLAB can
%report such a height for a moment and then the right one, so settle is called
%before each measurement (see LS27FigureFixture.settle). The values recorded
%here (the twin as found, before the grow, as requested, as read back, and
%after the draw) go into the failure message. Do NOT add a drawnow between the
%pixel freeze above and this read: tried on 2026-11-11, it made both 2-D
%sub-cases fail in both runs of this class alone (the grow was accepted, read
%back as 583, and came back as 534 after the next draw), and removing it gave 26
%of 26 in two runs.
fp = get(figT, 'Position');
want = [fp(1) fp(2)-band fp(3) fp(4)+band];
set(figT, 'Position', want);
fSetT = get(figT, 'Position');   % read back before any draw (diagnostic)
drawnow;
LS27FigureFixture.settle();
%---- comparisons
fR = getpixelposition(figR); fT = getpixelposition(figT);
testCase.verifyEqual(fR(3:4), fT(3:4), 'AbsTol', tol, sprintf( ...
    ['%s: window [%g %g] must equal the reference''s [%g %g]. G155 diagnostic: ' ...
    'twin at entry [%s], before grow [%s], band %d, requested [%s], read back ' ...
    'before draw [%s], after draw [%s]; production window [%s]; ScreenSize [%s]'], ...
    lbl, fR(3:4), fT(3:4), num2str(fEntryT), num2str(fp), band, num2str(want), ...
    num2str(fSetT), num2str(fT), num2str(fR), num2str(get(groot, 'ScreenSize'))));
for k = 1:numel(axR)
    testCase.verifyEqual(getpixelposition(axR(k)), getpixelposition(axT(k)), 'AbsTol', tol, ...
        sprintf('%s: axes %d box must equal the reference''s', lbl, k));
    testCase.verifyEqual(localTextTop(axR(k)), localTextTop(axT(k)), 'AbsTol', tol, ...
        sprintf('%s: axes %d title box top must equal the reference''s', lbl, k));
end
testCase.verifyEqual(LS27FigureFixture.box(capR, figR), LS27FigureFixture.box(capT, figT), 'AbsTol', tol, ...
    sprintf('%s: the target caption (existing TextBox) must keep the reference''s box', lbl));
for k = 1:numel(cbR)
    testCase.verifyEqual(LS27FigureFixture.colorbarReadableBox(cbR(k), figR), ...
        LS27FigureFixture.colorbarReadableBox(cbT(k), figT), 'AbsTol', LS27FigureFixture.GEOM_TOL_PX, ...
        sprintf('%s: colorbar %d readable box must equal the reference''s', lbl, k));
end
for k = 1:numel(uiR)
    testCase.verifyEqual(getpixelposition(uiR(k)), getpixelposition(uiT(k)), 'AbsTol', tol, ...
        sprintf('%s: control %d (Save button) must keep the reference''s box', lbl, k));
end
%note clearance above every readable axes box and colorbar (existing contract)
nb = LS27FigureFixture.box(note, figR);
tops = arrayfun(@(a) sum(LS27FigureFixture.readableBox(a) .* [0 1 0 1]), axR);
for k = 1:numel(cbR)
    cb = LS27FigureFixture.colorbarReadableBox(cbR(k), figR);
    tops(end + 1) = cb(2) + cb(4); %#ok<AGROW>
end
testCase.verifyGreaterThanOrEqual(nb(2) - max(tops), LS27FigureFixture.CLEAR_PX, sprintf( ...
    '%s: the note must sit at least %d px above every panel and colorbar (clearance %.3f px)', ...
    lbl, LS27FigureFixture.CLEAR_PX, nb(2) - max(tops)));
%---- final state and record
testCase.verifyTrue(all(strcmp(arrayfun(@(a) char(a.Units), axR, 'UniformOutput', false), 'normalized')), ...
    sprintf('%s: axes must end in normalized units', lbl));
testCase.verifyTrue(all(strcmp(arrayfun(@(a) char(a.Title.PositionMode), axR, 'UniformOutput', false), 'auto')), ...
    sprintf('%s: titles must stay auto-placed', lbl));
testCase.verifyEqual(char(capR.Units), 'normalized', sprintf('%s: the caption must end in normalized units', lbl));
testCase.verifyEqual(char(figR.Units), figUnitsT, sprintf('%s: figure units must be as the twin''s', lbl));
testCase.verifyEqual(LS27FigureFixture.textOf(note), LS27FigureFixture.expectedText(), ...
    sprintf('%s: the disclosure must be the shared text', lbl));
Rt = psyrat_gamma_twofacet_restriction();
testCase.verifyEqual(figR.UserData.design_maturity, struct('label', Rt.label, 'analysis', analysis, ...
    'family', 'gamma', 'text', Rt.figure, 'source', 'psyrat_gamma_twofacet_restriction'), ...
    sprintf('%s: UserData record changed', lbl));
close(figR); close(figT);
end

function T = localPixelFreezeGrowReference(fig, band)
%Independent reference: each axes frozen at its as-drawn pixel box (explicit
%Position write in pixels, round trip checked), the window grown by BAND px with
%its top edge fixed, drawn, measured; units restored to normalized afterwards.
%T.diag records each stage of the grow for the caller's failure message (G155).
fEntry = getpixelposition(fig);   % the window as found (diagnostic)
axs = findobj(fig, 'Type', 'axes');
for k = 1:numel(axs)
    p = getpixelposition(axs(k));
    set(axs(k), 'Units', 'pixels');
    set(axs(k), 'Position', p);
    assert(max(abs(getpixelposition(axs(k)) - p)) < 1e-9, 'reference pixel freeze did not round-trip');
end
set(fig, 'Units', 'pixels');
%G155 diagnostic, as in localVerifyDynamicAgainstReference: the stages of the
%grow are recorded for the caller's failure message. No drawnow is called between
%the pixel freeze and this read (see the note in that function).
fp = get(fig, 'Position');
want = [fp(1) fp(2)-band fp(3) fp(4)+band];
set(fig, 'Position', want);
fSet = get(fig, 'Position');   % read back before any draw (diagnostic)
drawnow;
LS27FigureFixture.settle();
T = localPanelGeometry(fig);
T.fig = getpixelposition(fig);
T.diag = sprintf(['G155 diagnostic: reference at entry [%s], before grow [%s], ' ...
    'band %d, requested [%s], read back before draw [%s], after draw [%s]; ' ...
    'ScreenSize [%s]'], num2str(fEntry), num2str(fp), band, num2str(want), ...
    num2str(fSet), num2str(T.fig), num2str(get(groot, 'ScreenSize')));
set(axs, 'Units', 'normalized');
end

function y = localXLabelTop(ax)
b = localTextBox(ax, ax.XLabel);
y = b(4);
end

function [vf, t] = localVarcompWindow(testCase)
pd = G110WorkbookHarness.withHeader(PsyRATTestDataFactory.makeDynrelDiffSummaryData());
psyrat_startview_dynrel('psyrat_prefs', psyrat_defaults(), 'psyrat_data', pd);
viewer = localOneFigure(testCase, 'Dynamic Reliability: View Results');
btns = findall(viewer, 'Style', 'pushbutton');
hit = btns(arrayfun(@(h) contains(strjoin(localLines(h.String), ' '), 'Show variance components'), btns));
testCase.assertNumElements(hit, 1, 'Show variance components button not found');
localFire(hit);
vf = localOneFigure(testCase, 'Dynamic reliability: variance components');
t = findall(vf, 'Type', 'uitable');
testCase.assertNumElements(t, 1, 'expected one variance-components table');
end

function pd = localExpandFacets(pd, groups, events)
%TestSsrelplotPanelTitles' replication of the factory's single cell across
%the requested strata ('none' = an absent facet, the loader's spelling).
if ischar(groups); gnames = {''}; pd.rel.groups = groups;
else; gnames = groups(:); pd.rel.groups = groups(:); end
if ischar(events); enames = {''}; pd.rel.events = events;
else; enames = events(:); pd.rel.events = events(:); end
g1 = pd.relsummary.group(1);
e1 = g1.event(1);
d1 = pd.relsummary.data.g(1).e(1);
for g = 1:numel(gnames)
    pd.relsummary.group(g) = g1;
    pd.relsummary.group(g).name = gnames{g};
    for e = 1:numel(enames)
        pd.relsummary.group(g).event(e) = e1;
        pd.relsummary.group(g).event(e).name = enames{e};
        pd.relsummary.data.g(g).e(e) = d1;
    end
end
end

function pd = localStamp(pd)
if ~isfield(pd, 'ver'); pd.ver = '0-test'; end
if ~isfield(pd.rel, 'filename'); pd.rel.filename = 'test'; end
if ~isfield(pd, 'proc') || ~isfield(pd.proc, 'measheader'); pd.proc.measheader = 'meas'; end
end


% ===========================================================================
% Geometry
% ===========================================================================

function npairs = localStackClears(testCase, fig, what, asserted)
%Within each panel column, the upper panel's x-label box should end at least
%ClearPx above the lower panel's title box. ASSERTED false: measured and
%logged only. The title-inside-window measurement is always logged only: a
%title's Extent box includes leading above the glyphs and uses headless
%text metrics (class comment), so a box top a few pixels past the window
%edge does not show a clipped title. Returns the number of stacked pairs.
axs = findobj(fig, 'Type', 'axes');
P = cell2mat(arrayfun(@(a) getpixelposition(a), axs, 'UniformOutput', false));
fh = getpixelposition(fig); fh = fh(4);
for k = 1:numel(axs)
    tb = localTextBox(axs(k), axs(k).Title);
    testCase.log(matlab.unittest.Verbosity.Terse, sprintf( ...
        'DIAGNOSTIC %s: title "%s" box top %.2f px, window height %.2f px', ...
        what, localStr(axs(k).Title.String), tb(4), fh));
end
cols = unique(round(P(:, 1)));
npairs = 0;
for c = cols(:)'
    in = find(round(P(:, 1)) == c);
    [~, ord] = sort(P(in, 2), 'descend');
    in = in(ord);
    for k = 1:numel(in) - 1
        up = axs(in(k)); lo = axs(in(k + 1));
        xb = localTextBox(up, up.XLabel);
        tb = localTextBox(lo, lo.Title);
        npairs = npairs + 1;
        msg = sprintf('%s: x-label "%s" (bottom %.1f px) vs next title "%s" (top %.1f px): gap %.1f px, required %d', ...
            what, localStr(up.XLabel.String), xb(2), localStr(lo.Title.String), tb(4), ...
            xb(2) - tb(4), TestG125GuiLayout.ClearPx);
        if asserted
            testCase.verifyGreaterThanOrEqual(xb(2) - tb(4), TestG125GuiLayout.ClearPx, msg);
        else
            testCase.log(matlab.unittest.Verbosity.Terse, ['DIAGNOSTIC (not asserted) ' msg]);
        end
    end
end
end

function localVerifyAnnotationClearsAxesText(testCase, h, fig, what, pad)
%An annotation's box (read in pixels, units restored) must not come within
%PAD px of any axes title or x-label box.
u = get(h, 'Units');
set(h, 'Units', 'pixels');
p = get(h, 'Position');
set(h, 'Units', u);
bp = localBox(p) + [-pad -pad pad pad];
axs = findobj(fig, 'Type', 'axes');
for k = 1:numel(axs)
    for part = {'Title', 'XLabel'}
        tb = localTextBox(axs(k), axs(k).(part{1}));
        testCase.verifyFalse(localOverlaps(bp, tb), sprintf( ...
            '%s: the annotation comes within %d px of the %s "%s"', what, pad, part{1}, ...
            localStr(axs(k).(part{1}).String)));
    end
end
end

function localVerifyFigureOnDisplay(testCase, fig, what)
p = fig.Position;
testCase.verifyEqual(p(3), 900, sprintf('%s: the figure width is unchanged', what));
testCase.verifyGreaterThanOrEqual(p(2), 0, sprintf('%s: the figure bottom must stay on the display', what));
testCase.verifyLessThanOrEqual(p(2) + p(4), TestG125GuiLayout.DisplayTop, ...
    sprintf('%s: the figure top must stay on a 1117 px display', what));
end

function localVerifyInside(testCase, hs, fig, what)
fp = getpixelposition(fig);
for k = 1:numel(hs)
    p = getpixelposition(hs(k));
    testCase.verifyTrue(p(1) >= 0 && p(2) >= 0 && p(1) + p(3) <= fp(3) && p(2) + p(4) <= fp(4), ...
        sprintf('%s: control "%s" at [%g %g %g %g] leaves the %gx%g window', what, ...
        localStr(hs(k).String), p, fp(3), fp(4)));
end
end

function localVerifyNoOverlapWith(testCase, h, others, what)
bh = localBox(getpixelposition(h));
for k = 1:numel(others)
    if others(k) == h; continue; end
    testCase.verifyFalse(localOverlaps(bh, localBox(getpixelposition(others(k)))), sprintf( ...
        '%s overlaps "%s"', what, localStr(others(k).String)));
end
end

function localVerifyNoOverlapAmong(testCase, hs, what)
for i = 1:numel(hs)
    for j = i + 1:numel(hs)
        testCase.verifyFalse(localOverlaps(localBox(getpixelposition(hs(i))), ...
            localBox(getpixelposition(hs(j)))), sprintf('%s: "%s" overlaps "%s"', what, ...
            localStr(hs(i).String), localStr(hs(j).String)));
    end
end
end

function b = localTextBox(ax, h)
%An axes text object's box in figure pixels: its pixel Extent is measured
%from the axes' lower-left corner (the TestDodHeatmapMask.localXLabelBox rule).
au = ax.Units; ax.Units = 'pixels';
hu = h.Units; h.Units = 'pixels';
e = h.Extent; p = ax.Position;
h.Units = hu; ax.Units = au;
b = [p(1) + e(1), p(2) + e(2), p(1) + e(1) + e(3), p(2) + e(2) + e(4)];
end

function b = localBox(pos)
b = [pos(1), pos(2), pos(1) + pos(3), pos(2) + pos(4)];
end

function tf = localOverlaps(a, b)
tf = a(1) < b(3) && b(1) < a(3) && a(2) < b(4) && b(2) < a(4);
end


% ===========================================================================
% Diagnostic label extents (logged, never asserted; see the class comment)
% ===========================================================================

function localLogExtent(testCase, fig, what, lines, fontname, fontsize, width)
w = zeros(1, numel(lines));
for k = 1:numel(lines)
    c = uicontrol(fig, 'Style', 'text', 'String', lines{k}, 'FontName', fontname, ...
        'FontUnits', 'points', 'FontSize', fontsize, 'Units', 'pixels', ...
        'Position', [1 1 4000 40], 'Visible', 'off', 'CreateFcn', '');
    e = get(c, 'Extent');
    delete(c);
    w(k) = e(3);
end
testCase.log(matlab.unittest.Verbosity.Terse, sprintf( ...
    ['DIAGNOSTIC (headless Extent, not a native-fit oracle) %s: control %g px at %g pt; ' ...
    'widest line %.1f px ("%s")'], what, width, fontsize, max(w), lines{find(w == max(w), 1)}));
end


% ===========================================================================
% Small utilities
% ===========================================================================

function fig = localOneFigure(testCase, name)
fig = findall(groot, 'Type', 'figure', 'Name', name);
testCase.assertNumElements(fig, 1, sprintf('expected exactly one "%s" figure', name));
end

function pop = localPopupWith(testCase, fig, option)
pops = findall(fig, 'Style', 'popupmenu');
pop = pops(arrayfun(@(h) any(strcmp(cellstr(h.String), option)), pops));
testCase.assertNumElements(pop, 1, sprintf('expected one popup offering "%s"', option));
end

function localVerifyTwoOccasionEvidence(testCase, fig, pop, what)
%Both source fixtures have two fitted occasions. Drive the actual G/D and
%facet selectors and check both the displayed text and the tooltip.
coeff = localPopupWith(testCase, fig, 'Dependability D(z)');
evidence = findall(fig, 'Tag', 'psyrat_gamma_difftrt_output_evidence');
testCase.assertNumElements(evidence, 1, [what ': evidence text control']);
notice = ['Only two occasions were fitted. D can be sensitive to the prior for ' ...
    'between-occasion variance. Report the interval and check plausible priors where possible.'];
coeff.Value = 2;
localFire(coeff);
verifyEvidence(notice, 'on');
pop.Value = 1;
localFire(pop);
verifyEvidence('', 'off');
pop.Value = 2;
localFire(pop);
verifyEvidence(notice, 'on');
pop.Value = 3;
localFire(pop);
verifyEvidence(notice, 'on');
coeff.Value = 1;
localFire(coeff);
verifyEvidence('', 'off');

    function verifyEvidence(expected, visible)
        testCase.verifyEqual(evidence.String, expected, what);
        testCase.verifyEqual(evidence.Tooltip, expected, what);
        testCase.verifyEqual(char(get(evidence, 'Visible')), visible, what);
    end
end

function lbl = localTextByPrefix(fig, prefix)
lbl = [];
txts = findall(fig, 'Style', 'text');
for j = 1:numel(txts)
    if strncmp(strjoin(localLines(txts(j).String), ' '), prefix, numel(prefix))
        lbl = txts(j);
        return;
    end
end
end

function btn = localButtonByLabel(testCase, fig, label)
btns = findall(fig, 'Style', 'pushbutton');
hit = btns(arrayfun(@(h) strcmp(strjoin(localLines(h.String), ' '), label), btns));
testCase.assertNumElements(hit, 1, sprintf('button "%s" not found', label));
btn = hit(1);
end

function localFire(h)
%Viewer buttons carry {@fcn, args...}; others a bare handle.
cb = h.Callback;
if iscell(cb)
    fcn = cb{1};
    fcn(h, [], cb{2:end});
else
    cb(h, []);
end
end

function lines = localLines(s)
%A control String as trimmed, non-empty lines (cellstr, char matrix, or
%char with newlines), whitespace runs collapsed.
if iscell(s)
    lines = s(:)';
elseif isstring(s)
    lines = cellstr(s(:))';
elseif size(s, 1) > 1
    lines = cellstr(s)';
else
    lines = strsplit(char(s), newline);
end
lines = cellfun(@(x) strtrim(regexprep(char(x), '\s+', ' ')), lines, 'UniformOutput', false);
lines = lines(~cellfun(@isempty, lines));
end

function s = localStr(s)
if iscell(s); s = strjoin(cellfun(@char, s(:)', 'UniformOutput', false), ' '); end
s = char(string(s));
if size(s, 1) > 1; s = strjoin(cellstr(s)', ' '); end
end

function localRemoveDir(d)
if any(strcmp(strsplit(path, pathsep), d)); rmpath(d); end
if isfolder(d); rmdir(d, 's'); end
end
