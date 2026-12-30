classdef TestTableAndFigureDetails < PsyRATTestBase
    %One check for each small fault of G229 in tables, figures and saved files.
    %Row 1 is in TestTrtDiffCurveWiring, rows 2, 9 and 12 in
    %TestExportCallbacks, row 3 in TestGroupRowPopulation and row 4 in
    %TestDifferencePresentationContracts. Row 8 cannot occur in practice.

    methods (TestMethodTeardown)
        function closeWindows(~)
            close all force
        end
    end

    methods (Test)

        function testCriterionFileSaysHowParticipantsWereSelected(testCase)
            % Row 5, in the window.
            pd = PsyRATTestDataFactory.makeRawSingRelData();
            txt = localCriterionText(pd);     % the screen selects them itself
            testCase.verifySubstring(txt, 'selected for dependability at one occasion');
            % a summary carried in keeps its participants, whatever its selection
            for gcoeff = 1:2
                carried = psyrat_relsummary('psyrat_data', pd, 'analysis', 'sing', 'depcutoff', .1, ...
                    'meascutoff', 2, 'depcentmeas', 1, 'gcoeff', gcoeff, 'CI', .95);
                testCase.verifyFalse(contains(localCriterionText(carried), 'selected for dependability'));
            end
        end

        function testCutoffTextKeepsAllDecimals(testCase)
            % Row 6
            testCase.verifyEqual(psyrat_cutoff_text(.7), '0.70');
            testCase.verifyEqual(psyrat_cutoff_text(.85), '0.85');
            testCase.verifyEqual(psyrat_cutoff_text(.705), '0.705');
            testCase.verifyEqual(psyrat_cutoff_text(1), '1.00');
        end

        function testWidthOfTheIntervalIsNotRounded(testCase)
            % Row 7: 99.5% was printed as 100% (and .985 as 98%).
            pd = G108DiffFixture.build(G108DiffFixture.groupA());
            for c = {.95, '95%'; .985, '98.5%'}'
                out = psyrat_relsummary('psyrat_data', pd, 'analysis', 'sing_diff_sserr', ...
                    'depcutoff', .1, 'meascutoff', 1, 'depcentmeas', 1, 'diffgcoeff', 1, ...
                    'CI', c{1}, 'interactive', false);
                testCase.verifySubstring(out.relsummary.meascutoff, [' ' c{2} ' Credible']);
            end
            fig = localNew(@() psyrat_variancet('psyrat_data', out, 'gui', 1));
            testCase.verifySubstring(fig(1).Name, '98.5% Interval');
        end

        function testFourGroupsStandSideBySide(testCase)
            % Rows 10 and 11: groups 1 and 2 (and 3 and 4) lay on each other.
            pd = PsyRATTestDataFactory.makeICSummaryData();
            pd.relsummary.ciperc = .9;
            pd.rel.events = 'none';
            ev = pd.relsummary.group(1).event(1);
            for n = [2 3 4 5]
                pd.rel.groups = arrayfun(@(k) sprintf('g%d', k), (1:n)', 'UniformOutput', false);
                pd.relsummary.group = struct('event', repmat({ev}, 1, n));
                fig = localNew(@() psyrat_ptintervalplot('psyrat_data', pd, 'stat', 'icc'));
                bars = findall(fig, 'Type', 'errorbar');
                x = sort(arrayfun(@(b) b.XData(1), bars))';
                testCase.assertNumElements(x, n);
                testCase.verifyGreaterThan(min(diff(x)), .1);
                testCase.verifyEqual(mean(x), 1, 'AbsTol', 1e-12);
                if n < 4     % the present places stay
                    testCase.verifyEqual([x(1) x(end)], 1 + [-.4 .4]/n, 'AbsTol', 1e-12);
                end
                testCase.verifySubstring(localTexts(fig), 'Bars: 90% credible intervals.');
                close(fig);
            end
        end

        function testAnalysis6BarsUseTheWidthOfTheSummary(testCase)
            % Row 11: these bars had the width of the call, 95% by default.
            pd = PsyRATTestDataFactory.makeICSSErrRelDataMultiGroup();
            up = zeros(1, 2); widths = [.95 .60];
            for k = 1:2
                out = psyrat_relsummary('psyrat_data', pd, 'analysis', 'sing_sserr', ...
                    'depcutoff', .5, 'meascutoff', 2, 'depcentmeas', 1, 'gcoeff', 1, 'CI', widths(k));
                fig = localNew(@() psyrat_ptintervalplot('psyrat_data', out, 'stat', 'bet'));
                testCase.verifySubstring(localTexts(fig), sprintf('Bars: %g%% credible', 100*widths(k)));
                bars = findall(fig, 'Type', 'errorbar');
                up(k) = sum(arrayfun(@(b) sum(b.UData), bars));
                close(fig);
            end
            testCase.verifyLessThan(up(2), up(1));
        end

        function testNegativeDrawsAreCountedAgainstAllDraws(testCase)
            % Row 13: a cell without a negative draw was left out of the total.
            a = psyrat_admissibility([], 'universe-score variance', [-1; 1; 1; 1], 'f');
            b = psyrat_admissibility([], 'universe-score variance', [1; 1; 1; 1], 'f');
            testCase.verifySubstring(psyrat_admissibility_note([a b]), 'negative in 1 of 8 draws');
            a = psyrat_admissibility([], 'universe-score variance', [0; 1; 1; 1], 'f');
            testCase.verifySubstring(psyrat_admissibility_note([a b]), 'exactly zero in 1 of 8 draws');
        end
    end
end

function fig = localNew(fn)
before = findall(groot, 'Type', 'figure');
fn();
fig = setdiff(findall(groot, 'Type', 'figure'), before);
end

function txt = localTexts(fig)
%Every text and title of the windows, plus their names.
t = findall(fig, 'Type', 'text');
txt = strjoin([arrayfun(@(k) strjoin(cellstr(k.String)', ' '), t(:)', 'UniformOutput', false), {fig.Name}], ' | ');
end

function txt = localCriterionText(pd)
prefs = psyrat_defaults();
prefs.view.criterioncutoff = 0; prefs.view.plotcriterion = 0; prefs.view.tablecriterion = 1;
fig = localNew(@() psyrat_criterionfigures('psyrat_data', pd, 'psyrat_prefs', prefs, 'analysis', 'sing'));
u = findall(fig, 'Style', 'text');
txt = strjoin(arrayfun(@(k) strjoin(cellstr(k.String)', ' '), u(:)', 'UniformOutput', false), ' ');
close(fig);
end
