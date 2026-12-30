classdef TestGammaSsrhoOutputs < PsyRATTestBase
    % Where a Gamma design 21 result is shown outside its own summary: the
    % headless report and the files it writes, the provenance lines that
    % every export header carries, and the figure. No CmdStan.
    %
    % WHY THESE TESTS EXIST
    % Gamma analysis 21 shares its analysis name with the Gaussian
    % analysis 21 and its family with the other Gamma designs. Every output
    % routine chooses its wording from those two facts, so without a branch
    % of its own a Gamma 21 result would be described in the words of
    % another design: a population-average surface it does not report, a
    % cut-copula sentence about a common correlation, or the Gaussian
    % typical-person label. Wrong prose passes every numeric gate. These
    % tests pin that each output
    %   - carries the Gamma 21 lines of psyrat_gamma_ssrho_lines,
    %   - carries none of the other designs' estimand sentences, and
    %   - says that nothing is reported when a stage of the fit failed.
    %
    % The results come from the real orchestrator on the stand-in chain
    % files of tests/helpers/PsyRATGammaSsrhoFakeFit.m. Those files do not
    % hold a posterior sample: no number in these tests says anything about
    % the method.
    %
    % SPDX-License-Identifier: GPL-3.0-or-later

    methods (Test)

        function testProvenanceLinesCarryTheFitRecord(testCase)
            REL = localRel(testCase, 'complete');
            own = psyrat_gamma_ssrho_lines(REL);
            testCase.assertEqual(numel(own), 7);
            lines = psyrat_provenance_lines(struct('rel', REL));
            testCase.verifyEqual(size(lines, 2), 1);
            for k = 1:numel(own)
                testCase.verifyTrue(any(strcmp(lines, own{k})), sprintf('result line %d is missing', k));
            end
            % The early-workflow verdict stays the generic one.
            testCase.verifyTrue(any(strcmp(lines, 'Early-workflow Rhat/ESS check: passed')));
            localVerifyNoForeignEstimand(testCase, lines);

            % A run whose stages failed still carries its record.
            REL = localRel(testCase, 'margins_failed');
            lines = psyrat_provenance_lines(struct('rel', REL));
            testCase.verifyTrue(any(contains(lines, 'No participant correlation, G or D is stored.')));
            testCase.verifyTrue(any(contains(lines, 'margins attempt 2 failed')));

            % Without the record nothing of Gamma 21 is added, also for the
            % Gaussian design of the same analysis name.
            other = rmfield(REL.out, 'ssrho');
            REL.out = other;
            REL.family = 'gaussian';
            lines = psyrat_provenance_lines(struct('rel', REL));
            testCase.verifyFalse(any(contains(lines, 'Gamma analysis 21')));

            % A record that cannot be read is named as such. It is not
            % described in the words of another design and does not raise.
            REL = localRel(testCase, 'complete');
            REL.out.ssrho = {5};
            lines = psyrat_provenance_lines(struct('rel', REL));
            testCase.verifyTrue(any(contains(lines, ...
                'Gamma analysis 21: the stored stage record could not be read')));
            localVerifyNoForeignEstimand(testCase, lines);
        end

        function testReportDescribesAGamma21ResultInItsOwnWords(testCase)
            REL = localRel(testCase, 'complete');
            report = psyrat_report(struct('rel', REL));
            S = psyrat_gamma_ssrho_summary(REL);
            testCase.verifyEqual(report.analysis, 'dynrel');
            testCase.verifyEqual(report.estimand_note, ...
                strjoin(psyrat_gamma_ssrho_lines(S, 'all')', ' | '));
            localVerifyNoForeignEstimand(testCase, {report.estimand_note});
            % The report scores at the default length, 24 trial pairs, and
            % states the fitted length beside it. It takes no 'obs' for a
            % dynamic design (owner ruling G142); the summary function and
            % the viewer take it.
            testCase.verifySubstring(report.estimand_note, ['Score length: n = 24 trial pairs for every ' ...
                'participant (the default). Fitted length: 10 complete trial pairs per participant.']);
            testCase.verifyEqual(report.tables.ssrel.gen_pt, ...
                psyrat_gamma_ssrho_summary(REL, 'obs', 24).strata.ssrel_table.gen_pt);
            testCase.verifyError(@() psyrat_report(struct('rel', REL), 'obs', 'observed'), ...
                'psyrat_report:obsNotUsed');

            % The participant table is the summary's, row for row.
            T = report.tables.ssrel;
            testCase.verifyEqual(height(T), 12);
            testCase.verifyEqual(cellstr(string(T.id)), S.strata.ssrel_table.id);
            testCase.verifyEqual(T.gen_pt, S.strata.ssrel_table.gen_pt);
            testCase.verifyEqual(T.dep_ul, S.strata.ssrel_table.dep_ul);

            % The component table holds the two population rows.
            V = report.tables.varcomp;
            testCase.verifyEqual(height(V), 2);
            testCase.verifyEqual(cellstr(string(V.symbol)), {'mu_h(copula)'; 'tau_h(copula)'});
            testCase.verifyEqual(V.estimate(2), REL.out.ssrho{1}.conditional.statistic);

            % No curve: every coefficient of the surface table is NaN.
            F = report.tables.surface;
            testCase.verifyEqual(height(F), 25);
            testCase.verifyTrue(all(isnan(F.Generalizability)) && all(isnan(F.Dependability)));
            testCase.verifyTrue(all(isnan(F.GLow)) && all(isnan(F.DHigh)));

            % The interval width follows the report's option.
            narrow = psyrat_report(struct('rel', REL), 'CI', .8);
            testCase.verifySubstring(narrow.estimand_note, 'central 80% intervals');
            testCase.verifyTrue(all(narrow.tables.ssrel.gen_ll >= T.gen_ll));
        end

        function testReportOfAFailedStageShowsNoNumber(testCase)
            for kind = {'margins_failed', 'conditional_failed'}
                REL = localRel(testCase, kind{1});
                report = psyrat_report(struct('rel', REL));
                testCase.verifySubstring(report.estimand_note, ...
                    'Estimand: none reported (Gamma analysis 21).', kind{1});
                testCase.verifySubstring(report.estimand_note, REL.out.ssrho{1}.message);
                localVerifyNoForeignEstimand(testCase, {report.estimand_note});
                T = report.tables.ssrel;
                testCase.verifyEqual(height(T), 12, kind{1});
                testCase.verifyTrue(all(isnan(T.gen_pt)) && all(isnan(T.dep_pt)), kind{1});
                testCase.verifyEqual(height(report.tables.varcomp), 0, kind{1});
                % A failed chain's message holds its console lines, one per
                % line; the note puts them on one line.
                REL2 = REL;
                REL2.out.ssrho{1}.message = sprintf('first console line\n  second line\r\nthird');
                report2 = psyrat_report(struct('rel', REL2));
                testCase.verifyFalse(contains(report2.estimand_note, {newline, char(13)}), kind{1});
                testCase.verifySubstring(report2.estimand_note, ...
                    'first console line second line third', kind{1});
            end
        end

        function testWrittenFilesCarryTheLinesInTheirHeaders(testCase)
            REL = localRel(testCase, 'complete');
            fx = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            data = struct('rel', REL);
            data.proc = struct('savename', 'gamma21_standin.psyrat');
            psyrat_report(data, 'outdir', fx.Folder, 'format', 'csv');
            listing = dir(fullfile(fx.Folder, '*.csv'));
            testCase.assertNotEmpty(listing, 'the report wrote its tables');
            names = {listing.name};
            testCase.verifyTrue(any(contains(names, 'ssrel')), strjoin(names, ', '));
            own = psyrat_gamma_ssrho_lines(REL);
            for k = 1:numel(names)
                text = fileread(fullfile(fx.Folder, names{k}));
                testCase.verifySubstring(text, 'Estimand: per-participant table', names{k});
                testCase.verifySubstring(text, 'Not reported for this design', names{k});
                % The frozen specification and the input fingerprint of the fit.
                testCase.verifySubstring(text, REL.out.ssrho{1}.freeze_sha256, names{k});
                testCase.verifySubstring(text, REL.out.ssrho{1}.input_sha256, names{k});
                testCase.verifySubstring(text, 'Evaluated configuration: not matched', names{k});
                testCase.verifyFalse(contains(text, 'typical person (delta_p = 0)'), names{k});
                testCase.verifyFalse(contains(text, 'population average'), names{k});
            end
            testCase.assertEqual(numel(own), 7);
        end

        function testFigureSaysWhyItHasNoCurve(testCase)
            REL = localRel(testCase, 'complete');
            S = psyrat_gamma_ssrho_summary(REL, 'obs', 24);
            fh = psyrat_dynrelplot(S, 'gcoeff', 2);
            note = findall(fh, 'Tag', 'psyrat_gamma_ssrho_caption');
            testCase.assertNumElements(note, 1, 'the figure carries one Gamma 21 caption');
            text = strjoin(cellstr(get(note, 'String'))', ' ');
            want = strjoin(psyrat_gamma_ssrho_lines(S, 'figure')', ' ');
            testCase.verifyEqual(regexprep(text, '\s+', ' '), regexprep(want, '\s+', ' '));
            % The participants' medians are drawn at their own moderator values.
            pts = findall(fh, 'Type', 'scatter');
            testCase.assertNumElements(pts, 1);
            testCase.verifyEqual(pts.XData(:), S.strata.ssrel_table.z1);
            testCase.verifyEqual(pts.YData(:), S.strata.ssrel_table.gen_pt);
            % No curve is drawn: the line holds no finite value.
            ln = findall(fh, 'Type', 'line');
            finite = arrayfun(@(h) any(isfinite(h.YData)), ln);
            testCase.verifyFalse(any(finite), 'no reliability curve is drawn for this design');
            close(fh);

            % Dependability takes the D column.
            fh = psyrat_dynrelplot(S, 'gcoeff', 1);
            pts = findall(fh, 'Type', 'scatter');
            testCase.verifyEqual(pts.YData(:), S.strata.ssrel_table.dep_pt);
            close(fh);

            % A run whose stages failed gives an empty panel that says so.
            F = psyrat_gamma_ssrho_summary(localRel(testCase, 'conditional_failed'));
            fh = psyrat_dynrelplot(F, 'gcoeff', 2);
            note = findall(fh, 'Tag', 'psyrat_gamma_ssrho_caption');
            testCase.assertNumElements(note, 1);
            text = regexprep(strjoin(cellstr(get(note, 'String'))', ' '), '\s+', ' ');
            testCase.verifySubstring(text, 'Estimand: none reported (Gamma analysis 21).');
            close(fh);

            % Another design's figure has no such caption.
            G = S;
            G = rmfield(G, 'ssrho');
            fh = psyrat_dynrelplot(G, 'gcoeff', 2);
            testCase.verifyEmpty(findall(fh, 'Tag', 'psyrat_gamma_ssrho_caption'));
            close(fh);
        end

    end
end

%==========================================================================
function REL = localRel(testCase, kind)
fx = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
REL = PsyRATGammaSsrhoFakeFit.result(fx.Folder, kind);
end

function localVerifyNoForeignEstimand(testCase, lines)
% Sentences that describe other designs and must never label a Gamma 21
% result: the Gaussian typical-person label, the population-average
% surface of the other Gamma difference designs, their conditioning
% statements, and the common-correlation cut-copula wording.
foreign = {'typical person (delta_p = 0)', 'surface = population average', ...
    'gamma estimand #2', 'conditional on each person''s own log residual SD', ...
    'conditional on each person''s own log-mean and log-nu', 'rho_e,12(copula)'};
text = strjoin(lines(:)', ' || ');
for k = 1:numel(foreign)
    testCase.verifyFalse(contains(text, foreign{k}), ...
        sprintf('another design''s sentence appears: %s', foreign{k}));
end
end
