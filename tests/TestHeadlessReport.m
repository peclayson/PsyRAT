classdef TestHeadlessReport < PsyRATTestBase
    %Tests for psyrat_report (headless, render-free reporting) and its helpers
    %psyrat_write_table and psyrat_provenance_lines. These run in the standard
    %unit suite: no CmdStan, no figures, no save dialogs.

    methods (Test)

        function testNativeCutoffAndOverallFilesNameThresholdAndBasis(testCase)
            pd = PsyRATTestDataFactory.makeICSummaryData();
            pd.rel.engine = 'fitlme';
            pd.relsummary.depcutoff = .8;
            pd.relsummary.meascutoff = 'Upper Limit of 95% Credible Interval';
            dest = tempname; mkdir(dest);
            testCase.addTeardown(@()rmdir(dest,'s'));
            report = psyrat_report(pd,'outdir',dest,'format','.csv');
            for path = report.files(:)'
                text = fileread(path{1});
                expected = endsWith(path{1},{'_cutoff.csv','_overall.csv'});
                testCase.verifyEqual(contains(text,'Coefficient cutoff: 0.8'),expected);
                testCase.verifyEqual(contains(text,'Cutoff measure: Upper Limit of 95% Bootstrap Interval'),expected);
            end
        end

        function testReportReturnsSingTables(testCase)
            psyrat_data = PsyRATTestDataFactory.makeICSummaryData();

            report = psyrat_report(psyrat_data);

            testCase.verifyEqual(report.analysis, 'sing');
            testCase.verifyTrue(isfield(report.tables, 'cutoff'));
            testCase.verifyTrue(isfield(report.tables, 'overall'));
            testCase.verifyTrue(istable(report.tables.cutoff));
            testCase.verifyTrue(istable(report.tables.overall));
            % The returned tables match what the GUI builders produce headlessly.
            expectedCutoff = psyrat_depcutofft('psyrat_data', psyrat_data, 'gui', 0);
            testCase.verifyEqual(report.tables.cutoff, expectedCutoff);
            % Provenance lines are present and include the seed and convergence.
            testCase.verifyFalse(isempty(report.provenance));
            joined = strjoin(report.provenance, '|');
            testCase.verifySubstring(joined, 'Seed:');
            testCase.verifySubstring(joined, 'Analysis:');
            testCase.verifySubstring(joined, 'Early-workflow Rhat/ESS check:');
        end

        function testReportOpensNoFigures(testCase)
            psyrat_data = PsyRATTestDataFactory.makeICSummaryData();
            nBefore = numel(findall(0, 'Type', 'figure'));
            psyrat_report(psyrat_data);
            nAfter = numel(findall(0, 'Type', 'figure'));
            testCase.verifyEqual(nAfter, nBefore, ...
                'psyrat_report must not open any figures.');
        end

        function testReportWritesFilesWithProvenance(testCase)
            psyrat_data = PsyRATTestDataFactory.makeICSummaryData();
            tdir = localTempDir(testCase);

            report = psyrat_report(psyrat_data, 'outdir', tdir, 'format', '.csv');

            % One file per table, all present on disk.
            testCase.verifyEqual(numel(report.files), numel(fieldnames(report.tables)));
            for k = 1:numel(report.files)
                testCase.verifyEqual(exist(report.files{k}, 'file'), 2);
            end

            % The written file carries the provenance header above the table.
            txt = fileread(report.files{1});
            testCase.verifySubstring(txt, 'Seed:');
            testCase.verifySubstring(txt, 'Analysis:');
            testCase.verifySubstring(txt, 'Early-workflow Rhat/ESS check:');
            testCase.verifySubstring(txt, 'PsyRAT v');
        end

        function testReportWritesXlsx(testCase)
            psyrat_data = PsyRATTestDataFactory.makeICSummaryData();
            tdir = localTempDir(testCase);
            report = psyrat_report(psyrat_data, 'outdir', tdir, 'format', '.xlsx');
            testCase.verifyFalse(isempty(report.files));
            for k = 1:numel(report.files)
                testCase.verifyEqual(exist(report.files{k}, 'file'), 2);
                [~, ~, ext] = fileparts(report.files{k});
                testCase.verifyEqual(ext, '.xlsx');
            end
        end

        function testReportDoDTables(testCase)
            % DoD reads rel directly (no relsummary) and is render-free.
            psyrat_data = PsyRATTestDataFactory.makeDoDRelData();
            nBefore = numel(findall(0, 'Type', 'figure'));
            report = psyrat_report(psyrat_data);
            nAfter = numel(findall(0, 'Type', 'figure'));

            testCase.verifyEqual(nAfter, nBefore, 'DoD report must not open figures.');
            testCase.verifyEqual(report.analysis, 'dod');
            testCase.verifyTrue(isfield(report.tables, 'dod_observed'));
            testCase.verifyTrue(isfield(report.tables, 'dod_varcomp'));
            testCase.verifyTrue(istable(report.tables.dod_observed));
            % The fixture has two groups -> one contrast row per group, with a
            % prepended Group column identifying each.
            testCase.verifyEqual(height(report.tables.dod_observed), 2);
            testCase.verifyTrue(ismember('Group', ...
                report.tables.dod_observed.Properties.VariableNames));
            testCase.verifyEqual(report.tables.dod_observed.Group, ...
                {'Control'; 'Clinical'});
        end

        function testReportDoDWithoutGroupingColumn(testCase)
            pd = PsyRATTestDataFactory.makeDoDRelData();
            pd.rel.groups = 'none';      % scalar character sentinel from estimation
            report = psyrat_report(pd);
            testCase.verifyEqual(report.tables.dod_observed.Group, {'none'});
            testCase.verifyEqual(unique(report.tables.dod_varcomp.Group), {'none'});
        end

        function testReportGammaDoDWithoutGroupingColumn(testCase)
            % The same for a Gamma result, which reads the group names in its own branch. Taking
            % the 'none' sentinel for a list there stopped the whole report with an error.
            pd = PsyRATTestDataFactory.makeDoDRelData();
            pd.rel.groups = 'none';
            pd.rel.family = 'gamma';
            report = psyrat_report(pd);
            testCase.verifyEqual(report.tables.dod_observed.Group, {'none'});
            testCase.verifyEqual(unique(report.tables.dod_varcomp.Group), {'none'});
        end

        function testReportDoDHonorsExplicitCi(testCase)
            % G52: the DoD route dropped an explicit 'CI' on the floor -- the
            % two DoD builders carry their own .95 defaults and psyrat_report
            % never threaded ciperc into local_dod_tables, and with no
            % relsummary there is no stored width, so neither the provenance
            % line nor the mismatch note could disclose the drop. The widths
            % compared here are far apart (.50 vs the .95 default) on
            % purpose: at small draw counts MATLAB's quantile clamps extreme
            % quantiles to min/max, so ADJACENT widths can render identically
            % and the differential below could not fail.
            psyrat_data = PsyRATTestDataFactory.makeDoDRelData();

            wide = psyrat_report(psyrat_data);
            explicit95 = psyrat_report(psyrat_data, 'CI', .95);
            narrow = psyrat_report(psyrat_data, 'CI', .50);

            % default and explicit .95 must agree exactly, pinning that the
            % default path did not move
            testCase.verifyEqual(explicit95.tables.dod_varcomp, ...
                wide.tables.dod_varcomp, ...
                'explicit CI .95 must reproduce the default tables');

            wWide = wide.tables.dod_varcomp.High_CrI - ...
                wide.tables.dod_varcomp.Low_CrI;
            wNarrow = narrow.tables.dod_varcomp.High_CrI - ...
                narrow.tables.dod_varcomp.Low_CrI;
            % precondition: the fixture's draws vary, so the .95 intervals
            % have real width for the differential below to bite on
            testCase.assertGreaterThan(max(wWide,[],'omitnan'), 0, ...
                'fixture precondition broken: all DoD varcomp draws identical');
            supported = isfinite(wWide);
            testCase.verifyEqual(isfinite(wNarrow),supported);
            testCase.verifyTrue(all(wNarrow(supported) <= wWide(supported) + 1e-12), ...
                'a .50 interval must never be wider than its .95 interval');
            testCase.verifyLessThan(sum(wNarrow(supported)), sum(wWide(supported)), ...
                ['an explicit CI .50 must narrow the DoD varcomp intervals; ', ...
                'equality means the option is still being dropped']);

            % the OBSERVED table is equally CI-governed (adversarial wave:
            % a regression threading ciperc into only one builder must not
            % pass) -- its intervals are string-formatted, so pin by
            % equality/difference of the rendered tables
            testCase.verifyEqual(explicit95.tables.dod_observed, ...
                wide.tables.dod_observed, ...
                'explicit CI .95 must reproduce the default observed table');
            testCase.verifyNotEqual(narrow.tables.dod_observed, ...
                wide.tables.dod_observed, ...
                ['an explicit CI .50 must change the DoD observed table''s ', ...
                'rendered intervals; equality means only one builder got ciperc']);
        end

        function testReportDoDExportHeaderRecordsTheWidth(testCase)
            % G52 disclosure (adversarial wave): DoD has no relsummary, so
            % the provenance block cannot record an interval width -- yet
            % the width is now user-settable, and two exports at different
            % widths must not be byte-indistinguishable in their headers.
            % The report writes a 'Credible interval' header line with the
            % width it actually applied.
            psyrat_data = PsyRATTestDataFactory.makeDoDRelData();
            tdir = localTempDir(testCase);
            report = psyrat_report(psyrat_data, 'CI', .50, ...
                'outdir', tdir, 'format', '.csv');
            testCase.assertFalse(isempty(report.files));
            txt = fileread(report.files{1});
            testCase.verifySubstring(txt, 'Credible interval: 50%', ...
                'the DoD export header must record the honored width');
        end

        function testReportDoDWritesFiles(testCase)
            psyrat_data = PsyRATTestDataFactory.makeDoDRelData();
            tdir = localTempDir(testCase);
            report = psyrat_report(psyrat_data, 'outdir', tdir, 'format', '.csv');
            testCase.verifyEqual(numel(report.files), 2);
            for k = 1:numel(report.files)
                testCase.verifyEqual(exist(report.files{k}, 'file'), 2);
            end
            txt = fileread(report.files{1});
            testCase.verifySubstring(txt, 'Seed:');
            testCase.verifySubstring(txt, 'Analysis:');
        end

        function testReportRequiresRelsummary(testCase)
            psyrat_data = struct();
            psyrat_data.rel.analysis = 'ic';
            testCase.verifyError(@() psyrat_report(psyrat_data), ...
                'psyrat_report:norelsummary');
        end

        function testReportUnsupportedAnalysisErrors(testCase)
            psyrat_data = PsyRATTestDataFactory.makeICSummaryData();
            % An unrecognized analysis string (family '', no dynrel/splits/dodiff
            % substring): passes the relsummary guard then hits the inner switch's
            % otherwise. sserr is now supported (see the sserr tests below), so this
            % uses a synthetic unknown label to keep exercising the guard.
            psyrat_data.rel.analysis = 'ic_notarealvariant';
            testCase.verifyError(@() psyrat_report(psyrat_data), ...
                'psyrat_report:unsupported');
        end

        function testVariancetGuiZeroOpensNoFigure(testCase)
            % C3 step 1: psyrat_variancet('gui',0) must return the table without
            % opening a figure (so psyrat_report can build the sserr group-level
            % table headlessly).
            psyrat_data = PsyRATTestDataFactory.makeICSummaryData();
            nBefore = numel(findall(0, 'Type', 'figure'));
            tbl = psyrat_variancet('psyrat_data', psyrat_data, 'gui', 0);
            nAfter = numel(findall(0, 'Type', 'figure'));
            testCase.verifyEqual(nAfter, nBefore, ...
                'psyrat_variancet(''gui'',0) must not open a figure.');
            testCase.verifyTrue(istable(tbl));
        end

        function testReportSserrTables(testCase)
            % Subject-level error-variance family. Build a real sserr relsummary
            % through the pipeline (makeICDiffSSErrRelData + psyrat_relsummary), so
            % the per-event ssrel_table and the location-scale data are genuine,
            % then report headlessly.
            psyrat_data = localMakeSserrData();
            nBefore = numel(findall(0, 'Type', 'figure'));
            report = psyrat_report(psyrat_data);
            nAfter = numel(findall(0, 'Type', 'figure'));

            testCase.verifyEqual(nAfter, nBefore, ...
                'sserr report must not open figures.');
            testCase.verifyEqual(report.analysis, 'sserr');
            % Group-level SD/SEM/ICC table (render-free psyrat_variancet).
            testCase.verifyTrue(isfield(report.tables, 'variance'));
            testCase.verifyTrue(istable(report.tables.variance));
            % Per-subject coefficients flattened into one long table.
            testCase.verifyTrue(isfield(report.tables, 'sscoeffs'));
            sc = report.tables.sscoeffs;
            testCase.verifyTrue(istable(sc));
            testCase.verifyGreaterThan(height(sc), 0);
            expectedCols = {'Group','Event','id','ind2include','trls', ...
                'dep_pt','dep_ll','dep_ul','icc_pt','icc_ll','icc_ul', ...
                'sem_pt','sem_ll','sem_ul','ss_errvar'};
            testCase.verifyEqual(sc.Properties.VariableNames, expectedCols);
            % Two events in the fixture -> both strata stacked.
            testCase.verifyEqual(numel(unique(sc.Event)), 2);
            % Coefficient label note is surfaced for the export header.
            testCase.verifyTrue(isfield(report, 'sscoeff_note'));
            testCase.verifySubstring(report.sscoeff_note, 'coefficient');
            % No reliability-vs-n curve for sserr.
            testCase.verifyFalse(isfield(report.tables, 'curve'));
        end

        function testReportTrtSserrTables(testCase)
            % Subject-level CROSSED TEST-RETEST error-variance family
            % (trt_sserrvar, analysis 25). Build a real relsummary through the
            % pipeline (makeTRTSSErrRelData + psyrat_relsummary 'trt_sserr') then
            % report headlessly. It routes to the same 'sserr' report family as
            % the single-occasion ic_sserrvar, with the crossed facet SDs.
            psyrat_data = localMakeTrtSserrData();
            nBefore = numel(findall(0, 'Type', 'figure'));
            report = psyrat_report(psyrat_data, 'reltype', 3);
            nAfter = numel(findall(0, 'Type', 'figure'));

            testCase.verifyEqual(nAfter, nBefore, ...
                'trt_sserr report must not open figures.');
            testCase.verifyEqual(report.analysis, 'sserr');
            testCase.verifyEqual(report.rel_analysis, 'trt_sserrvar');
            % Group-level SD/SEM/ICC table (render-free psyrat_variancet).
            testCase.verifyTrue(isfield(report.tables, 'variance'));
            testCase.verifyTrue(istable(report.tables.variance));
            % Per-subject coefficients flattened into one long table.
            testCase.verifyTrue(isfield(report.tables, 'sscoeffs'));
            sc = report.tables.sscoeffs;
            testCase.verifyTrue(istable(sc));
            expectedCols = {'Group','Event','id','ind2include','trls', ...
                'dep_pt','dep_ll','dep_ul','icc_pt','icc_ll','icc_ul', ...
                'sem_pt','sem_ll','sem_ul','ss_errvar'};
            testCase.verifyEqual(sc.Properties.VariableNames, expectedCols);
            % Three participants, single measure (no events) in the fixture.
            testCase.verifyEqual(height(sc), 3);
            % Coefficient label note is surfaced for the export header.
            testCase.verifyTrue(isfield(report, 'sscoeff_note'));
            testCase.verifySubstring(report.sscoeff_note, 'coefficient');
            % No reliability-vs-n curve for sserr.
            testCase.verifyFalse(isfield(report.tables, 'curve'));
        end

        function testReportSserrWritesFilesWithProvenance(testCase)
            psyrat_data = localMakeSserrData();
            tdir = localTempDir(testCase);
            report = psyrat_report(psyrat_data, 'outdir', tdir, 'format', '.csv');
            testCase.verifyEqual(numel(report.files), numel(fieldnames(report.tables)));
            for k = 1:numel(report.files)
                testCase.verifyEqual(exist(report.files{k}, 'file'), 2);
            end
            % The sscoeffs file records the coefficient-label note + provenance.
            idx = find(contains(report.files, 'sscoeffs'), 1);
            testCase.verifyNotEmpty(idx);
            txt = fileread(report.files{idx});
            testCase.verifySubstring(txt, 'Seed:');
            testCase.verifySubstring(txt, 'Analysis:');
            testCase.verifySubstring(txt, 'coefficient');
        end

        function testReportCurveTableSing(testCase)
            % One-facet reliability-vs-n curve, tabulated from the calc layer.
            psyrat_data = PsyRATTestDataFactory.makeICSummaryData();
            report = psyrat_report(psyrat_data);
            testCase.verifyTrue(isfield(report.tables, 'curve'));
            crv = report.tables.curve;
            testCase.verifyTrue(istable(crv));
            % 1 group x 1 event x 50 trials (default ntrials).
            testCase.verifyEqual(height(crv), 50);
            testCase.verifyEqual(crv.n_trials, (1:50)');
            testCase.verifyEqual(crv.Properties.VariableNames, ...
                {'Group','Event','n_trials', ...
                'Dependability_LowerLimit','Dependability_PointEstimate', ...
                'Dependability_UpperLimit'});
            % Reliability is a proper coefficient in [0,1] and non-decreasing in n.
            testCase.verifyGreaterThanOrEqual(min(crv.Dependability_PointEstimate), 0);
            testCase.verifyLessThanOrEqual(max(crv.Dependability_PointEstimate), 1);
            testCase.verifyGreaterThanOrEqual( ...
                crv.Dependability_PointEstimate(end), crv.Dependability_PointEstimate(1));
            testCase.verifyTrue(isfield(report, 'curve_note'));
        end

        function testReportCurveTableTrt(testCase)
            % Test-retest reliability-vs-n curve (psyrat_rel_trt path).
            psyrat_data = PsyRATTestDataFactory.makeTRTSummaryData();
            report = psyrat_report(psyrat_data, 'ntrials', 20);
            testCase.verifyTrue(isfield(report.tables, 'curve'));
            crv = report.tables.curve;
            testCase.verifyEqual(height(crv), 20);
            testCase.verifyEqual(crv.n_trials, (1:20)');
        end

        function testReportCurveTableTrtHonorsOccasionEstimand(testCase)
            % RC-10. The headless reliability-vs-n curve passed no nocc, so it
            % silently used n'_o = 1 while the summary tables in the same export
            % used the k the user selected. Both artifacts answer "how many
            % trials do I need?" under an identical "Dependability" header, so a
            % reader had no way to see they disagreed.
            psyrat_data = PsyRATTestDataFactory.makeTRTSummaryData();
            rs = psyrat_data.relsummary;
            % The point-estimate column is named for the selected coefficient.
            if rs.gcoeff == 2
                ptcol = 'Generalizability_PointEstimate';
            else
                ptcol = 'Dependability_PointEstimate';
            end

            % The fixture carries no nocc field at all, so this baseline is the
            % legacy fallback path (a file saved before the option existed).
            testCase.assertFalse(isfield(rs, 'nocc'));
            single = psyrat_report(psyrat_data, 'ntrials', 10);

            multi_data = psyrat_data;
            multi_data.relsummary.noccmode = 2;
            multi_data.relsummary.nocc = 4;
            multi = psyrat_report(multi_data, 'ntrials', 10);

            % Non-vacuity: the multi-occasion curve must actually MOVE. Without
            % this the test would pass on the broken code, because under the
            % shipped default (noccmode = 1) the fix is a strict no-op.
            testCase.verifyGreaterThan( ...
                max(abs(multi.tables.curve.(ptcol) - ...
                    single.tables.curve.(ptcol))), 1e-3, ...
                'n''_o = 4 must give a different curve than n''_o = 1.');

            % And it must equal the coefficient computed at n'_o = 4 directly --
            % the same call psyrat_relsummary makes for the summary tables. The
            % table stores values rounded to 4 dp, so compare like with like.
            d = rs.data.g(1).e(1);
            [~, pt4, ~] = psyrat_rel_trt('gcoeff', rs.gcoeff, ...
                'reltype', rs.reltype, ...
                'bp', d.sig_id.raw, 'bo', d.sig_occ.raw, 'bt', d.sig_trl.raw, ...
                'txp', d.sig_trlxid.raw, 'oxp', d.sig_occxid.raw, ...
                'txo', d.sig_trlxocc.raw, 'err', d.sig_err.raw, ...
                'obs', [1 10], 'nocc', 4, 'CI', 0.95);
            testCase.verifyEqual(multi.tables.curve.(ptcol), ...
                round(pt4(:), 4), 'AbsTol', 1e-12);

            % The other direction of the guard: an explicit n'_o = 1 must give
            % exactly the legacy fallback curve, so honoring the field cannot
            % change a single-occasion result.
            explicit_data = psyrat_data;
            explicit_data.relsummary.noccmode = 1;
            explicit_data.relsummary.nocc = 1;
            explicit = psyrat_report(explicit_data, 'ntrials', 10);
            testCase.verifyEqual(explicit.tables.curve.(ptcol), ...
                single.tables.curve.(ptcol), 'AbsTol', 1e-12);
        end

        function testWriteTableRejectsBadExtension(testCase)
            tbl = table([1;2], {'a';'b'}, 'VariableNames', {'x', 'y'});
            testCase.verifyError( ...
                @() psyrat_write_table(fullfile(tempdir, 'x.txt'), {}, tbl), ...
                'psyrat_write_table:ext');
        end

        function testProvenanceLinesDegradeGracefully(testCase)
            % An empty struct (no rel) still yields the standard lines as
            % "not recorded"/"not assessed" rather than erroring.
            lines = psyrat_provenance_lines(struct());
            testCase.verifyFalse(isempty(lines));
            joined = strjoin(lines, '|');
            testCase.verifySubstring(joined, 'Seed: not recorded');
            testCase.verifySubstring(joined, 'Early-workflow Rhat/ESS check: unassessed');
        end

        function testProvenancePrintsTheSeedInFull(testCase)
            % Users archive the seed from the header of an exported table (manual, Chapter 17).
            % With '%g' only six digits were left: 20261222 and 20261215 both read 2.02612e+07.
            for seed = [12345 20261215 20261222 4294967295]
                lines = psyrat_provenance_lines(struct('rel', struct('seed', seed)));
                testCase.verifyTrue(any(strcmp(lines, sprintf('Seed: %.0f', seed))), ...
                    sprintf('The header does not show the seed %.0f in full.', seed));
            end
        end

        function testProvenanceFamilyLineGammaOnly(testCase)
            % The gamma family adds a "Likelihood family" provenance line; the
            % Gaussian default and a legacy file (no family field) add nothing,
            % so their headers stay byte-identical.
            gammaLines = psyrat_provenance_lines( ...
                struct('rel', struct('family', 'gamma')));
            gammaJoined = strjoin(gammaLines, '|');
            testCase.verifySubstring(gammaJoined, ...
                'Likelihood family: Gamma / scaled chi-square');

            gaussLines = psyrat_provenance_lines( ...
                struct('rel', struct('family', 'gaussian')));
            testCase.verifyFalse( ...
                any(contains(gaussLines, 'Likelihood family')), ...
                'Gaussian runs must not emit a family line.');

            legacyLines = psyrat_provenance_lines(struct());
            testCase.verifyFalse( ...
                any(contains(legacyLines, 'Likelihood family')), ...
                'Legacy runs (no family field) must not emit a family line.');

            % A string-typed empty family (e.g. a hand-built/legacy rel) must be
            % treated as absent, not emit a blank "Likelihood family:" line.
            emptyStrLines = psyrat_provenance_lines( ...
                struct('rel', struct('family', "")));
            testCase.verifyFalse( ...
                any(contains(emptyStrLines, 'Likelihood family')), ...
                'A string-typed empty family must not emit a family line.');
        end

        function testProvenanceDisclosesModularCutPosterior(testCase)
            % Pre-merge review, Increment A. Analyses 19/20 under gamma are a
            % modular CUT posterior (no copula feedback into the margins;
            % intervals are not full joint-posterior credible intervals). The
            % provenance must say so, quoting the stage's archived framework
            % token, and must aggregate the stage-2 diagnostic flag counts so
            % absence of trouble is affirmative rather than silence.
            cop = struct('sel', (1:4)', 'rho_e', 0.3*ones(4,1), ...
                'invalidity_flag', logical([1;0;0;0]), ...
                'calibration_flag', logical([0;1;1;0]), ...
                'labels', struct( ...
                'inference_framework', ...
                'modular_cut_two_stage_gamma_margins_gaussian_copula_v1', ...
                'copula_feedback_to_margins', false, ...
                'joint_posterior_status', ...
                'not_a_full_joint_bayesian_posterior'));
            rel = struct('analysis', 'ic_diff_dynrel_sserrvar_rescor', ...
                'family', 'gamma', 'out', struct('copula', {{cop}}));
            txt = strjoin(psyrat_provenance_lines(struct('rel', rel)), '|');
            testCase.verifySubstring(txt, 'modular CUT posterior');
            testCase.verifySubstring(txt, ...
                'modular_cut_two_stage_gamma_margins_gaussian_copula_v1');
            testCase.verifySubstring(txt, ...
                'Not a full joint Bayesian posterior');
            % The location-scale estimand statement every other gamma LS
            % design (12/13) emits must appear here too (2026-08-11 review).
            testCase.verifySubstring(txt, 'DIFFERENT ESTIMAND');
            testCase.verifySubstring(txt, ...
                '1 of 4 retained draws flagged numerically invalid');
            testCase.verifySubstring(txt, '2 flagged for PIT calibration');

            % The two-facet analysis string discloses identically.
            rel20 = rel;
            rel20.analysis = 'ic_diff_dynrel_sserrvar_trt_rescor';
            txt20 = strjoin(psyrat_provenance_lines(struct('rel', rel20)), '|');
            testCase.verifySubstring(txt20, 'modular CUT posterior');

            % A clean stage-2 reports "none flagged" affirmatively.
            cop2 = cop;
            cop2.invalidity_flag(:) = false;
            cop2.calibration_flag(:) = false;
            rel2 = rel;
            rel2.out.copula = {cop2};
            txt2 = strjoin(psyrat_provenance_lines(struct('rel', rel2)), '|');
            testCase.verifySubstring(txt2, ...
                'none of 4 retained draws flagged');

            % The affirmative all-clear must be EARNED: a stratum the counter
            % could not summarize (no sel, flags present but uncountable) must
            % downgrade the line, not vanish into "none flagged" (2026-08-11
            % review: absence of evidence was printed as evidence of absence).
            badcop = struct('rho_e', 0.3*ones(500,1), ...
                'invalidity_flag', true(500,1));
            relmix = rel2;
            relmix.out.copula = {cop2, badcop};
            txtmix = strjoin(psyrat_provenance_lines(struct('rel', relmix)), '|');
            testCase.verifyFalse(contains(txtmix, 'none of'), ...
                'A skipped stratum must forfeit the affirmative all-clear.');
            testCase.verifySubstring(txtmix, 'not fully recorded');

            % Same downgrade when a recorded stratum merely lacks a flag field.
            nofl = struct('sel', (1:4)', 'rho_e', 0.3*ones(4,1));
            relnf = rel2;
            relnf.out.copula = {nofl};
            txtnf = strjoin(psyrat_provenance_lines(struct('rel', relnf)), '|');
            testCase.verifyFalse(contains(txtnf, 'none of'), ...
                'Missing flag fields must not read as an affirmative zero.');
            testCase.verifySubstring(txtnf, 'not fully recorded');

            % Negative controls: a GAUSSIAN analysis-19 run and a gamma
            % non-copula run must not emit the disclosure - existing output
            % stays byte-identical outside the modular cut designs.
            gauss = psyrat_provenance_lines(struct('rel', struct( ...
                'analysis', 'ic_diff_dynrel_sserrvar_rescor', ...
                'family', 'gaussian')));
            testCase.verifyFalse( ...
                any(contains(gauss, 'CUT posterior')), ...
                'Gaussian analysis 19 must not emit the cut disclosure.');
            g12 = psyrat_provenance_lines(struct('rel', struct( ...
                'analysis', 'ic_diff_dynrel', 'family', 'gamma')));
            testCase.verifyFalse( ...
                any(contains(g12, 'CUT posterior')), ...
                'Gamma analysis 12 must not emit the cut disclosure.');

            % A gamma 19 result WITHOUT a stored copula stage (older file)
            % emits nothing rather than erroring.
            nostage = psyrat_provenance_lines(struct('rel', struct( ...
                'analysis', 'ic_diff_dynrel_sserrvar_rescor', ...
                'family', 'gamma')));
            testCase.verifyFalse(any(contains(nostage, 'CUT posterior')));

            % Labels absent from the stored stage (pre-release result): the
            % estimator class is still disclosed, from the analysis string.
            cop3 = rmfield(cop, 'labels');
            rel3 = rel;
            rel3.out.copula = {cop3};
            txt3 = strjoin(psyrat_provenance_lines(struct('rel', rel3)), '|');
            testCase.verifySubstring(txt3, 'modular CUT posterior');
        end

        function testProvenanceFlagsUnestimatedTrialMainEffect(testCase)
            % RC-15. When the one-facet trial main effect is absent or zero, the
            % absolute-error term contains no trial component, so dependability
            % and generalizability are numerically identical and a "Dependability"
            % heading is unearned. The number cannot show this, so the header must.
            % Emitted only in that case, so ordinary output stays byte-identical.
            estimated = psyrat_provenance_lines(struct('rel', struct( ...
                'analysis', 'ic', ...
                'out', struct('sig_trl', [0.4; 0.5; 0.6]))));
            testCase.verifyFalse( ...
                any(contains(estimated, 'Trial main effect')), ...
                'An estimated sigma_i must not add a caveat line.');

            % Explicit producer flag wins over inference.
            flagged = psyrat_provenance_lines(struct('rel', struct( ...
                'analysis', 'ic', ...
                'out', struct('sig_trl', [0.4; 0.5], ...
                'sig_trl_source', 'legacy_default'))));
            testCase.verifySubstring(strjoin(flagged, '|'), ...
                'Trial main effect (sigma_i): NOT estimated');

            % Backfilled zeros: the case the flag exists to make visible.
            zeroed = psyrat_provenance_lines(struct('rel', struct( ...
                'analysis', 'ic', 'out', struct('sig_trl', [0; 0; 0]))));
            testCase.verifySubstring(strjoin(zeroed, '|'), ...
                'Trial main effect (sigma_i): NOT estimated');

            % Absent entirely (pre-sigma_i saved file).
            missing = psyrat_provenance_lines(struct('rel', struct( ...
                'analysis', 'ic', 'out', struct('sig_u', [1; 2]))));
            testCase.verifySubstring(strjoin(missing, '|'), ...
                'Trial main effect (sigma_i): NOT estimated');

            % Scoped: designs that partition error differently would be
            % misdescribed by this line, so they must never emit it.
            trt = psyrat_provenance_lines(struct('rel', struct( ...
                'analysis', 'trt', 'out', struct('sig_u', [1; 2]))));
            testCase.verifyFalse(any(contains(trt, 'Trial main effect')), ...
                'Test-retest designs must not emit the one-facet sigma_i caveat.');

            % And a struct with no analysis at all must not error or emit.
            testCase.verifyFalse( ...
                any(contains(psyrat_provenance_lines(struct()), 'Trial main effect')));
        end

        function testProvenanceLabelsCopulaDispersionParameterization(testCase)
            % S11 (scope NARROWED 2026-07-31). The Gaussian-copula concurrent
            % gamma difference designs run one of two structurally different
            % models, selected by 'dispersion': per-person log-nu (1) has a
            % person-level funnel whose convergence is not established in this
            % repo, while global fixed nu (2) is the group-level default and was
            % checked live. Nothing user-facing said which one produced a table.
            % The label must name the PARAMETERIZATION, not the family, and must
            % not fire where 'dispersion' is meaningless -- rel.dispersion is
            % stamped on EVERY run (defaulting to 1), including Gaussian ones.
            key = 'Gamma copula dispersion parameterization';

            % (1) Global fixed nu: reported as checked, but explicitly NOT a
            % convergence guarantee (S11: "establishes tractability, not
            % robustness" -- one simulated dataset, one settings choice, and the
            % two-facet run still produced divergent transitions).
            globalLines = psyrat_provenance_lines(localCopulaData(2, ...
                {'is_global_nu', true}));
            globalJoined = strjoin(globalLines, '|');
            testCase.verifySubstring(globalJoined, ...
                [key ': GLOBAL fixed nu per event (dispersion = 2)']);
            testCase.verifySubstring(globalJoined, ...
                'not a convergence guarantee for this dataset');
            testCase.verifyFalse(contains(globalJoined, 'EXPERIMENTAL'), ...
                'The global-nu parameterization must not be labeled experimental.');

            % (2) Per-person log-nu: experimental, convergence not established
            % here, with the single-fit evidence reported as a single fit.
            perPerson = psyrat_provenance_lines(localCopulaData(1, {}));
            ppJoined = strjoin(perPerson, '|');
            testCase.verifySubstring(ppJoined, ...
                [key ': PER-PERSON log-nu (dispersion = 1) - EXPERIMENTAL']);
            testCase.verifySubstring(ppJoined, ...
                'has NOT been established in this repository');
            testCase.verifySubstring(ppJoined, ...
                'one in-repo subject-level fit reached R-hat of about 2.5');
            testCase.verifyFalse(contains(ppJoined, 'invalid'), ...
                'The label must not claim the estimates are invalid.');

            % (3) Analysis 8 (subject-level concurrent gamma difference) always
            % runs per-person nu, because global dispersion is a group-level
            % estimand. Say so, so the user knows there is no other option.
            case8 = strjoin(psyrat_provenance_lines(localCopulaData(1, ...
                {'is_diff_sserr', true})), '|');
            testCase.verifySubstring(case8, ...
                [key ': PER-PERSON log-nu (dispersion = 1) - EXPERIMENTAL']);
            testCase.verifySubstring(case8, ...
                'Subject-level reliability requires per-person nu');
            % ...and the group-level run must NOT carry that clause.
            testCase.verifyFalse( ...
                contains(ppJoined, 'Subject-level reliability requires'), ...
                'The group-level copula run must not claim it is subject-level.');

            % (4) Legacy saved file: no dispersion field at all. Best-effort
            % contract -- a "not recorded" line, never an error.
            legacyData = localCopulaData(1, {});
            legacyData.rel = rmfield(legacyData.rel, 'dispersion');
            legacyLines = psyrat_provenance_lines(legacyData);
            testCase.verifySubstring(strjoin(legacyLines, '|'), ...
                [key ': not recorded']);

            % (5) Scoping. A gamma design that is NOT the copula concurrent
            % difference family records a dispersion (the default 1) but must
            % emit no label: the option selects nothing there.
            plainSserr = localCopulaData(1, {'is_diff_sserr', true});
            plainSserr.rel.out.gamma_disp = rmfield( ...
                plainSserr.rel.out.gamma_disp, 'is_diff_copula');
            testCase.verifyFalse( ...
                any(contains(psyrat_provenance_lines(plainSserr), key)), ...
                'A non-copula gamma design must not gain a dispersion label.');

            % (6) ...and neither must a plain Gaussian run, even though the
            % estimator stamps dispersion = 1 on it.
            gauss = psyrat_provenance_lines(struct('rel', struct( ...
                'family', 'gaussian', 'analysis', 'ic', 'dispersion', 1)));
            testCase.verifyFalse(any(contains(gauss, key)), ...
                'Gaussian runs must not gain a dispersion label.');

            % (7) The degenerate struct must neither error nor emit.
            testCase.verifyFalse( ...
                any(contains(psyrat_provenance_lines(struct()), key)));
        end

        function testCopulaDispersionLineFollowsTheStoredAnalysis10Program(testCase)
            % Analysis 10 is sampled in cell coordinates since version 0.1.2-beta.
            % The statements about the funnel and about divergent transitions belong
            % to the earlier program, so the program stored with the result decides.
            key = 'Gamma copula dispersion parameterization';
            newProgram = {'parameters {'; '}'; 'real coordinate_log_density;'};
            oldProgram = {'parameters {'; 'matrix[2,NSUB] z_p;'; '}'};
            for d = [1 2]
                flags = {};
                if d == 2; flags = {'is_global_nu', true}; end
                data = localCopulaData(d, flags);
                data.rel.analysis = 'trt_diff';

                % (1) New program, one group and two groups.
                for programs = {{newProgram}, {newProgram, newProgram}}
                    data.rel.stan_in = programs{1};
                    text = strjoin(psyrat_provenance_lines(data), '|');
                    testCase.verifySubstring(text, [key ': ']);
                    testCase.verifySubstring(text, ...
                        'samples cell totals instead of standardized effects');
                    testCase.verifySubstring(text, ...
                        'not a convergence guarantee for this dataset');
                    testCase.verifyFalse(contains(text, 'funnel'));
                    testCase.verifyFalse(contains(text, 'still produced divergent'));
                    testCase.verifyFalse(contains(text, 'R-hat of about 2.5'));
                    testCase.verifyEqual(contains(text, 'EXPERIMENTAL'), d == 1);
                    testCase.verifyEqual(contains(text, ...
                        'tractability, not robustness'), d == 2);
                    testCase.verifyEqual(contains(text, 'nearly identical'), d == 1);
                    testCase.verifySubstring(text, 'G and D across occasions were too low');
                end

                % (2) A result saved with the earlier program keeps the earlier text,
                % also when the program was not stored or only one group has the new one.
                for programs = {{oldProgram}, {}, {newProgram, oldProgram}}
                    data.rel.stan_in = programs{1};
                    text = strjoin(psyrat_provenance_lines(data), '|');
                    testCase.verifySubstring(text, [key ': ']);
                    testCase.verifyFalse(contains(text, 'samples cell totals'));
                    testCase.verifyTrue(contains(text, 'funnel'));
                end
                data.rel = rmfield(data.rel, 'stan_in');
                testCase.verifyFalse(contains(strjoin( ...
                    psyrat_provenance_lines(data), '|'), 'samples cell totals'));

                % (3) Analyses 7 and 8 have no such program.
                data.rel.analysis = 'ic_diff';
                data.rel.stan_in = {newProgram};
                testCase.verifyFalse(contains(strjoin( ...
                    psyrat_provenance_lines(data), '|'), 'samples cell totals'));
            end
        end

        function testCopulaDispersionLineOfAnalyses7And8FollowsTheStoredProgram(testCase)
            % The fit with R-hat of about 2.5 used Stan's gamma_cdf, whose slope is
            % wrong. A result of the corrected program gets the evidence for that
            % program. The EXPERIMENTAL label stays on both.
            corrected = {'functions {'; '  real gamma18_normal_score(real a, real x) {'; '}'};
            earlier = {'functions {'; '  real u1 = gamma_cdf(y1 | shape1, rate1);'; '}'};
            for design = {'ic_diff', 'ic_diff_sserrvar'}
                isSubjectLevel = strcmp(design{1}, 'ic_diff_sserrvar');
                flags = {};
                if isSubjectLevel; flags = {'is_diff_sserr', true}; end
                data = localCopulaData(1, flags);
                data.rel.analysis = design{1};
                for programs = {{corrected}, {corrected, corrected}, {earlier}, {corrected, earlier}, {}}
                    data.rel.stan_in = programs{1};
                    isCorrected = ~isempty(programs{1}) && ...
                        all(cellfun(@(p) isequal(p, corrected), programs{1}));
                    text = strjoin(psyrat_provenance_lines(data), '|');
                    testCase.verifySubstring(text, '(dispersion = 1) - EXPERIMENTAL');
                    testCase.verifyFalse(contains(text, 'invalid', 'IgnoreCase', true));
                    testCase.verifyEqual(contains(text, 'all 240 of its fits passed'), isCorrected);
                    testCase.verifyEqual(contains(text, 'R-hat of about 2.5'), ~isCorrected);
                    testCase.verifyEqual(contains(text, ...
                        'Subject-level reliability requires per-person nu'), isSubjectLevel);
                end
            end
        end

        function testProvenanceLabelsRestrictedGammaTwoFacetDesigns(testCase)
            % Queue row 3a (owner rulings 2-4, 2026-09-21). The six gamma
            % two-facet arms (analyses 14, 25, 27; location-scale and log-nu
            % alike) carry the RESTRICTED maturity label: with three or four
            % occasion levels their variance components and pooled residual
            % were not recovered at level in any reviewed capture. The export header is the one surface every
            % table shares, so the line is pinned here; the words come from
            % psyrat_gamma_twofacet_restriction so the viewer and the Analyze
            % notice cannot drift from it. The gate is family = gamma AND an
            % EXACT analysis label: gammascale is stamped on every run
            % (including Gaussian) and both arms are in scope, so nothing
            % reads it; the labels nest as prefixes, so a prefix test would
            % put the caveat on a design it does not describe.
            key = 'Design maturity: RESTRICTED';
            R = psyrat_gamma_twofacet_restriction();

            % (1) Each covered label emits exactly one line, the shared one,
            % and it is not conflated with the copula EXPERIMENTAL label
            % (which means non-convergence; these fits converged).
            for k = 1:numel(R.designs)
                L = psyrat_provenance_lines(struct('rel', struct( ...
                    'family', 'gamma', 'analysis', R.designs{k})));
                hits = L(contains(L, key));
                testCase.verifyNumElements(hits, 1, sprintf( ...
                    '%s: expected exactly one RESTRICTED line', R.designs{k}));
                if ~isempty(hits)
                    testCase.verifyEqual(hits{1}, R.header, sprintf( ...
                        '%s: the header line must be the shared text', R.designs{k}));
                    testCase.verifySubstring(hits{1}, 'analyses 14, 25 and 27');
                    testCase.verifyFalse(contains(hits{1}, 'EXPERIMENTAL'), ...
                        'RESTRICTED must not be worded as the copula EXPERIMENTAL label.');
                end
            end

            % (2) The Gaussian arm of the same design is Supported: no line.
            gauss = psyrat_provenance_lines(struct('rel', struct( ...
                'family', 'gaussian', 'analysis', 'ic_dynrel_trt', 'gammascale', 2)));
            testCase.verifyFalse(any(contains(gauss, key)), ...
                'A Gaussian two-facet run must not carry the gamma RESTRICTED label.');

            % (3) Gamma designs outside the label: the one-facet dynamic
            % designs 11 and 26 (ruling 4), the population test-retest 5, and
            % the two-facet DIFFERENCE cousin 15 whose label contains
            % 'dynrel_trt' (the prefix/contains trap).
            outside = {'ic_dynrel', 'ic_dynrel_sserrvar', 'trt', 'ic_diff_dynrel_trt'};
            for k = 1:numel(outside)
                L = psyrat_provenance_lines(struct('rel', struct( ...
                    'family', 'gamma', 'analysis', outside{k})));
                testCase.verifyFalse(any(contains(L, key)), sprintf( ...
                    '%s is outside the RESTRICTED label and must not emit it', outside{k}));
            end

            % (4) The degenerate struct must neither error nor emit.
            testCase.verifyFalse( ...
                any(contains(psyrat_provenance_lines(struct()), key)));
        end

        function testGamma20HeaderSaysNotToReportTheResults(testCase)
            % G181. Gamma analysis 20 is not to be reported; every export says so
            % once. Case matters: the headers of gamma 15 and 16 can hold the word
            % "Development-only".
            key = 'DEVELOPMENT-ONLY';
            header = @(family,analysis) psyrat_provenance_lines(struct('rel', ...
                struct('family',family,'analysis',analysis)));
            lines = header('gamma','ic_diff_dynrel_sserrvar_trt_rescor');
            hits = lines(contains(lines,key));
            testCase.assertNumElements(hits,1);
            testCase.verifySubstring(hits{1},'Design maturity: DEVELOPMENT-ONLY (gamma analysis 20)');
            testCase.verifySubstring(hits{1},'Do not report these results');
            others = {'gamma','ic_diff_dynrel_trt'; 'gamma','ic_diff_dynrel_sserrvar_trt'; ...
                'gamma','ic_diff_dynrel_sserrvar_rescor'; 'gamma','ic_diff_dynrel_trt_rescor'; ...
                'gaussian','ic_diff_dynrel_sserrvar_trt_rescor'};
            for k = 1:size(others,1)
                testCase.verifyFalse(any(contains(header(others{k,:}),key)),strjoin(others(k,:)));
            end
        end

        function testPairedGammaHeaderNamesTheSimulationBehindEachDraw(testCase)
            % G188. The sizes are read from the code that simulates, so that the
            % text and the code stay equal.
            sizes = @(name) localSimulationSizes(testCase,name);
            one = sizes('psyrat_gamma_extract_diff_copula');
            two = sizes('psyrat_gamma_extract_diff_trt_copula');
            testCase.verifyEqual(sizes('psyrat_gamma_extract_diff_copula_fixnu'),one);
            testCase.verifyEqual(sizes('psyrat_gamma_extract_diff_trt_copula_fixnu'),two);
            pairs = sizes('psyrat_gamma_extract_diff_copula_sserr').M_mc;
            cases = {'ic_diff',one,''; 'ic_diff_sserrvar',one,'pairs'; 'trt_diff',two,'occasions'};
            for k = 1:size(cases,1)
                data = localCopulaData(1,{});
                data.rel.analysis = cases{k,1};
                lines = psyrat_provenance_lines(data);
                hit = lines(startsWith(lines,'Simulation behind the intervals:'));
                testCase.assertNumElements(hit,1,cases{k,1});
                n = cases{k,2};
                testCase.verifySubstring(hit{1},sprintf('%d simulated participants by %d trials',n.nsim_p,n.nsim_i));
                testCase.verifySubstring(hit{1},sprintf('at most %d posterior draws',n.n_use));
                testCase.verifyEqual(contains(hit{1},'occasions'),strcmp(cases{k,3},'occasions'));
                testCase.verifyEqual(contains(hit{1},'pairs of scores'),strcmp(cases{k,3},'pairs'));
                if strcmp(cases{k,3},'occasions')
                    testCase.verifySubstring(hit{1},sprintf('by %d occasions',n.nsim_o));
                elseif strcmp(cases{k,3},'pairs')
                    testCase.verifySubstring(hit{1},sprintf('%d simulated pairs of scores',pairs));
                end
            end
            plain = localCopulaData(1,{});
            plain.rel.analysis = 'ic_diff';
            plain.rel.out.gamma_disp = rmfield(plain.rel.out.gamma_disp,'is_diff_copula');
            testCase.verifyFalse(any(startsWith(psyrat_provenance_lines(plain),'Simulation behind')), ...
                'events that are not paired need no simulation');
        end

        function testCutCopulaHeaderNamesTheNumberOfDraws(testCase)
            % G188. Analyses 19 and 20 carry at most 500 draws of a fit into the
            % results. The header says how many, whatever the number saved.
            cop = struct('sel',(1:4)','settings',struct('max_draws',500));
            rel = struct('analysis','ic_diff_dynrel_sserrvar_rescor','family','gamma', ...
                'out',struct('copula',{{cop,cop}}));
            lines = psyrat_provenance_lines(struct('rel',rel));
            hit = lines(startsWith(lines,'Posterior draws used:'));
            testCase.assertNumElements(hit,1);
            testCase.verifySubstring(hit{1},'8 in 2 fits');
            testCase.verifySubstring(hit{1},'at most 500 of each fit');
        end

        function testHeaderPrintsTheConvergenceExtremes(testCase)
            % G194. A methods section reports the largest R-hat and the smallest
            % effective sample size. Constants (NaN) are left out, and a fitlme
            % result has no such values: its table is a placeholder.
            pd = PsyRATTestDataFactory.makeICSummaryData();
            head = {'name','n_eff','r_hat'};
            pd.rel.out.conv.data = {[head; {'mu',900.7,1.0012; 'fixed',NaN,NaN}], ...
                [head; {'mu',412.9,1.0034; 'sig_u',800,1.0001}]};
            lines = psyrat_provenance_lines(pd);
            testCase.verifyEqual(sum(strcmp(lines, ...
                'Largest R-hat: 1.0034; smallest effective sample size: 412')),1);
            pd.rel.engine = 'fitlme';
            testCase.verifyFalse(any(startsWith(psyrat_provenance_lines(pd),'Largest R-hat')));
            pd.rel.engine = 'cmdstan';
            %a parameter that could not be assessed: no numbers for the rest
            pd.rel.out.conv.data = {[head; {'mu',900.7,1.0012; 'diagnostic_parse_failure',0,Inf}]};
            testCase.verifyFalse(any(startsWith(psyrat_provenance_lines(pd),'Largest R-hat')));
            pd.rel.out.conv.data = {[head; {'fixed',NaN,NaN}]};
            testCase.verifyFalse(any(startsWith(psyrat_provenance_lines(pd),'Largest R-hat')));
        end

        function testHeaderNamesMeanOrMedianBehindTheOverallCoefficient(testCase)
            % G237. The coefficient holds at the mean or the median number of
            % trials. The summary stores the count, not the choice.
            key = 'Trial count behind the overall coefficient: ';
            pd = PsyRATTestDataFactory.makeICSummaryData();
            event = pd.relsummary.group(1).event(1);
            event.trlinfo.mean = 40; event.trlinfo.med = 35; event.dep.meas = 40;
            pd.relsummary.group = struct('event',event);
            line = @(d) localLineAfter(psyrat_provenance_lines(d),key);
            testCase.verifyEqual(line(pd),'mean across participants');
            pd.relsummary.group.event.dep.meas = 35;
            testCase.verifyEqual(line(pd),'median across participants');
            pd.relsummary.group.event.trlinfo.mean = 35;
            testCase.verifyEqual(line(pd),'mean and median across participants are the same');
            %Analysis 8: events at the mean, the difference at the chosen measure.
            pd.relsummary.group.event.trlinfo.mean = 40;
            pd.relsummary.group.event.dep.meas = 40;
            pd.rel.analysis = 'ic_diff_sserrvar';
            pd.relsummary.group.diffscore.obsbasis.centmeas = 'median';
            testCase.verifyEqual(line(pd), ...
                'mean across participants for single events, median for the difference score');
            pd.relsummary.group.diffscore.obsbasis.centmeas = 'mean';
            testCase.verifyEqual(line(pd),'mean across participants');
            pd.relsummary.group.event.trlinfo.med = 40;
            pd.relsummary.group.diffscore.obsbasis.centmeas = 'median';
            testCase.verifyEqual(line(pd),['mean and median across participants are the same ' ...
                'for single events, median for the difference score']);
            %Two occasions: the counts are per participant and occasion, and in the
            %difference design per participant.
            pd.relsummary.group = struct('event',event);
            pd.rel.analysis = 'trt';
            testCase.verifyEqual(line(pd),'mean across participants and occasions');
            pd.rel.analysis = 'trt_diff';
            testCase.verifyEqual(line(pd), ...
                'mean across participants (each participant''s mean count per occasion)');
            %Parallel splits run as analysis 1 with a mark.
            pd.rel.analysis = 'ic'; pd.rel.splits = 2;
            lines = psyrat_provenance_lines(pd);
            testCase.verifyTrue(any(startsWith(lines,'Split count behind')));
            pd.rel.splits = 1;
            %Analysis 6 averages the participants' own coefficients.
            pd.rel.analysis = 'ic_sserrvar';
            testCase.verifyEmpty(line(pd));
            testCase.verifyEmpty(line(struct()));
        end

        function testStaticGammaHeaderNamesTheFitBehindTheDispersion(testCase)
            % G218 (1). The stored dispersion is that of the last fit. With more
            % than one fit the header names it, in all four texts.
            key = 'The dispersion values above come from the last of ';
            for k = 1:4
                data = localStaticGammaData(k);
                testCase.verifyFalse(any(startsWith(psyrat_provenance_lines(data),key)),sprintf('%d',k));
                if isfield(data.rel.out,'glabels')
                    data.rel.out.glabels = {'groupA','groupB'};
                else
                    data.rel.out.labels = {'err_;_groupA','err_;_groupB'};
                end
                lines = psyrat_provenance_lines(data);
                hit = lines(startsWith(lines,key));
                testCase.assertNumElements(hit,1,sprintf('%d',k));
                testCase.verifySubstring(hit{1},'2 separate fits');
                testCase.verifySubstring(hit{1},'groupB');
                testCase.verifyFalse(contains(hit{1},'_;_') || contains(hit{1},'groupA'));
            end
        end

        function testUnpairedGammaNotesDoNotClaimHowEventsWereMeasured(testCase)
            % G218 (2) and (5). PsyRAT does not know how the events were measured,
            % and log-nu is no longer the default.
            twelve = localConcurrentGammaData('ic_diff_dynrel',false);
            thirteen = localConcurrentGammaData('ic_diff_dynrel_sserrvar',false);
            for data = {localStaticGammaData(2),localStaticGammaData(3),twelve,thirteen}
                text = strjoin(psyrat_provenance_lines(data{1}),'|');
                name = data{1}.rel.analysis;
                testCase.verifySubstring(text, ...
                    'set to zero because the events are treated as not measured together',name);
                for bad = {'were not measured together','structurally zero','different physical trials','default log-nu'}
                    testCase.verifyFalse(contains(text,bad{1}),[name ': ' bad{1}]);
                end
            end
            testCase.verifySubstring(strjoin(psyrat_provenance_lines(localStaticGammaData(4)),'|'), ...
                'older log-nu parameterization');
        end

        function testTrtCoefLabelNamesTheEstimand(testCase)
            % RC-12. A test-retest run reports ONE of three coefficients and the
            % selection is recorded nowhere else in an exported table, so the
            % label must name all three parts of the estimand: which facets are
            % generalized over (CE/CS/CES), the error type, and n'_o.
            mk = @(rt, gc) struct('relsummary', ...
                struct('reltype', rt, 'gcoeff', gc));

            testCase.verifyEqual(psyrat_trt_coeflabel(mk(1, 1)), ...
                ['Coefficient of Equivalence (CE), Dependability ' ...
                '(absolute error); Single-occasion TRT reliability, n''_o = 1']);
            testCase.verifyEqual(psyrat_trt_coeflabel(mk(2, 1)), ...
                ['Coefficient of Stability (CS), Dependability ' ...
                '(absolute error); Single-occasion TRT reliability, n''_o = 1']);
            testCase.verifyEqual(psyrat_trt_coeflabel(mk(3, 1)), ...
                ['Coefficient of Equivalence and Stability (CES), Dependability ' ...
                '(absolute error); Single-occasion TRT reliability, n''_o = 1']);

            % The error type is part of the estimand, not decoration: the same
            % components give different numbers under gcoeff 1 vs 2.
            testCase.verifySubstring(psyrat_trt_coeflabel(mk(2, 2)), ...
                'Generalizability (relative error)');

            % The occasion clause is delegated to psyrat_trt_occlabel, so it
            % tracks the multi-occasion selection rather than restating n'_o = 1.
            multi = mk(3, 1);
            multi.relsummary.noccmode = 2;
            multi.relsummary.nocc = 4;
            testCase.verifySubstring(psyrat_trt_coeflabel(multi), ...
                'Multi-occasion composite TRT reliability, n''_o = 4');

            % No reltype -> empty, NOT a guessed default. CE/CS/CES are three
            % different estimands and none is what a struct without the field
            % "must have been", so silence beats a mislabel. Unlike
            % psyrat_trt_occlabel, which can honestly default to n'_o = 1.
            testCase.verifyEmpty(psyrat_trt_coeflabel(struct()));
            testCase.verifyEmpty(psyrat_trt_coeflabel( ...
                struct('relsummary', struct('gcoeff', 1))));
            testCase.verifyEmpty(psyrat_trt_coeflabel( ...
                struct('relsummary', struct('reltype', 7, 'gcoeff', 1))));

            % A legacy struct with no gcoeff omits that clause rather than
            % guessing which error term produced the archived number.
            partial = psyrat_trt_coeflabel(struct('relsummary', ...
                struct('reltype', 2)));
            testCase.verifySubstring(partial, 'Coefficient of Stability (CS)');
            testCase.verifyFalse(contains(partial, 'error)'), ...
                'A struct with no gcoeff must not assert an error type.');
        end

        function testTrtCoefLabelReportsBothErrorTypesOnDifferenceScores(testCase)
            % A trt_diff export holds TWO coefficients under two independently
            % selected error types: psyrat_depoverallt prints the per-condition
            % rows at gcoeff and a "diff score" row at diffgcoeff in the same
            % table, and psyrat_relfigures reads the two from separate prefs.
            % Naming only gcoeff put the wrong error type beside half the table.
            split = struct('relsummary', struct( ...
                'reltype', 2, 'gcoeff', 1, 'diffgcoeff', 2));
            lbl = psyrat_trt_coeflabel(split);
            testCase.verifySubstring(lbl, 'Dependability (absolute error)');
            testCase.verifySubstring(lbl, ...
                'difference score: Generalizability (relative error)');

            % ...and the other way round, so the clause tracks the field rather
            % than always appending "Generalizability".
            flipped = struct('relsummary', struct( ...
                'reltype', 2, 'gcoeff', 2, 'diffgcoeff', 1));
            testCase.verifySubstring(psyrat_trt_coeflabel(flipped), ...
                'difference score: Dependability (absolute error)');

            % When the two agree - the shared default, and the common case -
            % the second clause is suppressed so output stays unchanged.
            agree = struct('relsummary', struct( ...
                'reltype', 2, 'gcoeff', 1, 'diffgcoeff', 1));
            testCase.verifyFalse( ...
                contains(psyrat_trt_coeflabel(agree), 'difference score'), ...
                'Matching selectors must not add a redundant clause.');

            % A non-difference design records no diffgcoeff at all.
            plain = struct('relsummary', struct('reltype', 2, 'gcoeff', 1));
            testCase.verifyFalse( ...
                contains(psyrat_trt_coeflabel(plain), 'difference score'));
        end

        function testProvenanceRecordsTrtCoefficientOnly(testCase)
            % RC-12. The coefficient line reaches every export through
            % psyrat_provenance_lines, and is gated so that designs recording no
            % reltype (one-facet, splits, dynamic) stay byte-identical.
            trt = psyrat_provenance_lines(struct( ...
                'rel', struct('analysis', 'trt'), ...
                'relsummary', struct('reltype', 2, 'gcoeff', 1)));
            testCase.verifySubstring(strjoin(trt, '|'), ...
                ['Coefficient: Coefficient of Stability (CS), Dependability ' ...
                '(absolute error); Single-occasion TRT reliability, n''_o = 1']);

            % One-facet summary fixture: no reltype, so no line at all.
            ic = psyrat_provenance_lines( ...
                PsyRATTestDataFactory.makeICSummaryData());
            testCase.verifyFalse(any(contains(ic, 'Coefficient:')), ...
                'One-facet output must not gain a coefficient line.');

            % And the degenerate structs must neither error nor emit.
            testCase.verifyFalse( ...
                any(contains(psyrat_provenance_lines(struct()), 'Coefficient:')));
        end

        function testReportSurfacesGammaFamilyEndToEnd(testCase)
            % End-to-end: a gamma REL propagates the family label through
            % psyrat_report into report.provenance and into the written file
            % header (no live fit; reuses the one-facet summary fixture).
            psyrat_data = PsyRATTestDataFactory.makeICSummaryData();
            psyrat_data.rel.family = 'gamma';
            tdir = localTempDir(testCase);

            report = psyrat_report(psyrat_data, 'outdir', tdir, 'format', '.csv');

            joined = strjoin(report.provenance, '|');
            testCase.verifySubstring(joined, ...
                'Likelihood family: Gamma / scaled chi-square');

            % The label rides the provenance header of the exported table.
            txt = fileread(report.files{1});
            testCase.verifySubstring(txt, ...
                'Likelihood family: Gamma / scaled chi-square');
        end

        function testReportReturnsSplitsTables(testCase)
            % Nonparallel data-splits (ic_splits): reads rel directly (no
            % relsummary) and is render-free, like DoD.
            psyrat_data = PsyRATTestDataFactory.makeSplitsSummaryData();

            report = psyrat_report(psyrat_data);

            testCase.verifyEqual(report.analysis, 'splits');
            testCase.verifyTrue(isfield(report.tables, 'coefficients'));
            testCase.verifyTrue(isfield(report.tables, 'varcomp'));
            testCase.verifyTrue(istable(report.tables.coefficients));
            testCase.verifyTrue(istable(report.tables.varcomp));
            % One stratum, one coefficient for the single-occasion design.
            testCase.verifyEqual(height(report.tables.coefficients), 1);
            % The flattened coefficient row reflects psyrat_splits_summary
            % (the compute layer) -- the Dependability point estimate matches.
            summ = psyrat_splits_summary(psyrat_data.rel, 'CI', .95, 'obs', [], 'nocc', []);
            testCase.verifyEqual(report.tables.coefficients.Dependability(1), ...
                round(summ.strata(1).coef(1).D(2), 3));
            % The generalizability lower-bound caveat is surfaced.
            testCase.verifyFalse(isempty(report.gbias_note));
            testCase.verifySubstring(report.gbias_note, 'common ordinal split weights');
            % Provenance lines are present.
            testCase.verifyFalse(isempty(report.provenance));
        end

        function testReportSplitsOpensNoFigures(testCase)
            psyrat_data = PsyRATTestDataFactory.makeSplitsSummaryData();
            nBefore = numel(findall(0, 'Type', 'figure'));
            psyrat_report(psyrat_data);
            nAfter = numel(findall(0, 'Type', 'figure'));
            testCase.verifyEqual(nAfter, nBefore, ...
                'Data-splits report must not open any figures.');
        end

        function testReportSplitsWritesFilesWithProvenance(testCase)
            psyrat_data = PsyRATTestDataFactory.makeSplitsSummaryData();
            tdir = localTempDir(testCase);

            report = psyrat_report(psyrat_data, 'outdir', tdir, 'format', '.csv');

            % One file per table (coefficients + varcomp).
            testCase.verifyEqual(numel(report.files), 2);
            for k = 1:numel(report.files)
                testCase.verifyEqual(exist(report.files{k}, 'file'), 2);
            end
            % The header carries provenance, the toolbox identity, and the
            % generalizability lower-bound caveat above the table.
            txt = fileread(report.files{1});
            testCase.verifySubstring(txt, 'Seed:');
            testCase.verifySubstring(txt, 'PsyRAT v');
            testCase.verifySubstring(txt, 'common ordinal split weights');
        end

        function testReportSplitsTRT(testCase)
            % Multi-occasion data-splits (trt_splits): three test-retest
            % reltypes (CE/CS/CES) per stratum.
            psyrat_data = PsyRATTestDataFactory.makeSplitsTRTSummaryData();

            report = psyrat_report(psyrat_data);

            testCase.verifyEqual(report.analysis, 'splits');
            testCase.verifyEqual(height(report.tables.coefficients), 3);
            testCase.verifyFalse(isempty(report.tables.varcomp));
        end

        function testReportReturnsDynrelTables(testCase)
            % Dynamic reliability (ic_diff_dynrel): reads rel directly (no
            % relsummary) and is render-free. Surface + variance components; no
            % per-participant table for this group-level variant.
            psyrat_data = PsyRATTestDataFactory.makeDynrelDiffSummaryData();

            report = psyrat_report(psyrat_data);

            testCase.verifyEqual(report.analysis, 'dynrel');
            testCase.verifyTrue(isfield(report.tables, 'surface'));
            testCase.verifyTrue(isfield(report.tables, 'varcomp'));
            testCase.verifyTrue(istable(report.tables.surface));
            testCase.verifyTrue(istable(report.tables.varcomp));
            % One stratum, default ngrid = 25 -> 25 surface rows.
            testCase.verifyEqual(height(report.tables.surface), 25);
            % The flattened surface reflects psyrat_dynrel_summary (compute layer).
            summ = psyrat_dynrel_summary(psyrat_data.rel, 'CI', .95, ...
                'marginal', 0, 'reltype', 3, 'nocc', [], 'ngrid', 25);
            testCase.verifyEqual(report.tables.surface.Generalizability(1), ...
                round(summ.strata(1).G.pt(1), 4));
            testCase.verifyEqual(report.tables.surface.Dependability(end), ...
                round(summ.strata(1).D.pt(end), 4));
            % The raw surface struct is returned for programmatic use.
            testCase.verifyTrue(isfield(report, 'strata'));
            % The estimand note is surfaced.
            testCase.verifySubstring(report.estimand_note, 'one residual SD per event');
            testCase.verifyFalse(isempty(report.provenance));
        end

        function testReportDynrelOpensNoFigures(testCase)
            psyrat_data = PsyRATTestDataFactory.makeDynrelDiffSummaryData();
            nBefore = numel(findall(0, 'Type', 'figure'));
            psyrat_report(psyrat_data);
            nAfter = numel(findall(0, 'Type', 'figure'));
            testCase.verifyEqual(nAfter, nBefore, ...
                'Dynamic-reliability report must not open any figures.');
        end

        function testReportDynrelSubjectLevelHasSsrel(testCase)
            % Subject-level variant (ic_diff_dynrel_sserrvar) produces a
            % per-participant table in addition to surface + variance components.
            psyrat_data = PsyRATTestDataFactory.makeDynrelSubjSummaryData();

            report = psyrat_report(psyrat_data);

            testCase.verifyEqual(report.analysis, 'dynrel');
            testCase.verifyTrue(isfield(report.tables, 'ssrel'));
            testCase.verifyTrue(istable(report.tables.ssrel));
            % 3 subjects in the fixture -> 3 per-participant rows.
            testCase.verifyEqual(height(report.tables.ssrel), 3);
            % Parity with the compute layer's per-participant table.
            summ = psyrat_dynrel_summary(psyrat_data.rel, 'CI', .95, 'ngrid', 25);
            testCase.verifyEqual(height(report.tables.ssrel), ...
                height(summ.strata(1).ssrel_table));
        end

        function testReportDynrelNondiffSubjectLevelHasSsrel(testCase)
            % NON-difference subject-level variants (ic_dynrel_sserrvar, analysis
            % 26; ic_dynrel_sserrvar_trt, analysis 27) also produce a
            % per-participant table alongside the surface + variance components.
            factories = {@() PsyRATTestDataFactory.makeDynrelSubjNondiffSummaryData(), ...
                @() PsyRATTestDataFactory.makeDynrelSubjNondiffTrtSummaryData()};
            for k = 1:numel(factories)
                psyrat_data = factories{k}();
                report = psyrat_report(psyrat_data);
                testCase.verifyEqual(report.analysis, 'dynrel');
                testCase.verifyTrue(isfield(report.tables, 'ssrel'));
                testCase.verifyTrue(istable(report.tables.ssrel));
                testCase.verifyEqual(height(report.tables.ssrel), 3);
                summ = psyrat_dynrel_summary(psyrat_data.rel, 'CI', .95, 'ngrid', 25);
                testCase.verifyEqual(height(report.tables.ssrel), ...
                    height(summ.strata(1).ssrel_table));
            end
        end

        function testReportDynrelNonSubjectOmitsSsrel(testCase)
            % Group-level variants have no per-participant table; the field is
            % omitted rather than written as an empty table.
            psyrat_data = PsyRATTestDataFactory.makeDynrelDiffSummaryData();
            report = psyrat_report(psyrat_data);
            testCase.verifyFalse(isfield(report.tables, 'ssrel'));
        end

        function testUnknownOptionNameIsRefused(testCase)
            % G227: a misspelled name left the default in force, silently.
            pd = PsyRATTestDataFactory.makeDynrelTrtSummaryData();
            testCase.verifyError(@() psyrat_report(pd, 'noc', 2), 'psyrat_report:unknownOption');
            testCase.verifyError(@() psyrat_report(pd, 'nocc'), 'psyrat_report:unknownOption');
            testCase.verifyError(@() psyrat_report(pd, 5, 2), 'psyrat_report:unknownOption');
            testCase.verifyWarningFree(@() psyrat_report(pd, 'NOCC', 2, "ngrid", 3));
        end

        function testOptionsWithoutEffectAreNamed(testCase)
            % G157: the option is right but the design does not use it.
            cases = { ...
                PsyRATTestDataFactory.makeDoDRelData(), {'nocc','reltype','marginal','ngrid','ntrials'}, {}; ...
                PsyRATTestDataFactory.makeSplitsSummaryData(), {'nocc','reltype','ngrid','ntrials'}, {}; ...
                PsyRATTestDataFactory.makeDynrelDiffSummaryData(), {'nocc','reltype','ntrials'}, {'ngrid'}; ...
                PsyRATTestDataFactory.makeDynrelTrtSummaryData(), {'ntrials'}, {'nocc','reltype','ngrid'}};
            for c = 1:size(cases, 1)
                for name = [cases{c,2} cases{c,3}]
                    %as an error, because a later warning of the summary would hide it
                    w = warning('error', 'psyrat_report:optionNotUsed');
                    restore = onCleanup(@() warning(w));
                    named = false;
                    try
                        psyrat_report(cases{c,1}, name{1}, 3 - 2*strcmp(name{1},'marginal'));
                    catch err
                        testCase.verifyEqual(err.identifier,'psyrat_report:optionNotUsed');
                        named = contains(err.message, ['''' name{1} '''']);
                    end
                    clear restore
                    testCase.verifyEqual(named, any(strcmp(name{1}, cases{c,2})), ...
                        [cases{c,1}.rel.analysis ' ' name{1}]);
                end
            end
        end

        function testDOccasionWarningFollowsTheExportedCoefficient(t)
            pd = PsyRATTestDataFactory.makeDynrelTrtSummaryData();
            pd.rel.engine = 'hmc';
            pd.rel.out.nocc = 2;
            folder = localTempDir(t);
            report = psyrat_report(pd,'reltype',3,'nocc',5,'ngrid',3, ...
                'outdir',folder,'format','.csv');
            t.verifyEqual(fieldnames(report.d_occasion_notes),{'surface'});
            note = report.d_occasion_notes.surface;
            t.verifySubstring(note,'two occasions');
            for k=1:numel(report.files)
                text = fileread(report.files{k});
                t.verifyEqual(count(text,note),double(endsWith(report.files{k},'_surface.csv')));
            end
            fixed = psyrat_report(pd,'reltype',1,'ngrid',3);
            t.verifyEmpty(fieldnames(fixed.d_occasion_notes));
            pd.rel.engine = 'fitlme';
            reml = psyrat_report(pd,'reltype',3,'ngrid',3);
            t.verifyEmpty(fieldnames(reml.d_occasion_notes));
        end

        function testReportDynrelTrtReltypePassthrough(testCase)
            % Two-facet variant (ic_dynrel_trt) consumes reltype/nocc: a
            % different coefficient yields a different surface, and the estimand
            % note records the coefficient + occasion n'.
            psyrat_data = PsyRATTestDataFactory.makeDynrelTrtSummaryData();

            r1 = psyrat_report(psyrat_data, 'reltype', 1);
            r3 = psyrat_report(psyrat_data, 'reltype', 3);

            testCase.verifyFalse(isequal(r1.tables.surface.Generalizability, ...
                r3.tables.surface.Generalizability), ...
                'reltype must change the two-facet surface.');
            testCase.verifySubstring(r3.estimand_note, 'coefficient:');
            testCase.verifySubstring(r3.estimand_note, 'occasion');
        end

        function testReportDynrel2DSurface(testCase)
            % Two-dimension surface flattens to ngrid^2 rows with a z2 column.
            psyrat_data = PsyRATTestDataFactory.makeDynrelTrt2DSummaryData();
            report = psyrat_report(psyrat_data, 'ngrid', 10);
            testCase.verifyEqual(height(report.tables.surface), 100);
            testCase.verifyTrue(ismember('z2', ...
                report.tables.surface.Properties.VariableNames));
        end

        function testReportDynrelWritesFilesWithProvenance(testCase)
            psyrat_data = PsyRATTestDataFactory.makeDynrelDiffSummaryData();
            tdir = localTempDir(testCase);

            report = psyrat_report(psyrat_data, 'outdir', tdir, 'format', '.csv');

            % One file per table (surface + varcomp), all present on disk.
            testCase.verifyEqual(numel(report.files), numel(fieldnames(report.tables)));
            for k = 1:numel(report.files)
                testCase.verifyEqual(exist(report.files{k}, 'file'), 2);
            end
            % The header carries provenance and the estimand note above the table.
            txt = fileread(report.files{1});
            testCase.verifySubstring(txt, 'Seed:');
            testCase.verifySubstring(txt, 'PsyRAT v');
            testCase.verifySubstring(txt, 'Estimand');
        end

        function testReportRefusesOverwriteWhenGeneric(testCase)
            % With no proc.savename the tables are named generically
            % ('psyrat_report_*'); a second run into the same outdir must refuse
            % to silently clobber the first.
            psyrat_data = PsyRATTestDataFactory.makeICSummaryData(); % no savename
            tdir = localTempDir(testCase);
            psyrat_report(psyrat_data, 'outdir', tdir, 'format', '.csv'); % first OK
            testCase.verifyError( ...
                @() psyrat_report(psyrat_data, 'outdir', tdir, 'format', '.csv'), ...
                'psyrat_report:overwrite');
        end

        function testReportOverwritesWhenNamed(testCase)
            % With proc.savename set, re-running into the same outdir overwrites
            % on purpose (deliberate re-runs) rather than erroring.
            psyrat_data = PsyRATTestDataFactory.makeSplitsSummaryData(); % has savename
            tdir = localTempDir(testCase);
            psyrat_report(psyrat_data, 'outdir', tdir, 'format', '.csv');
            report = psyrat_report(psyrat_data, 'outdir', tdir, 'format', '.csv');
            testCase.verifyEqual(numel(report.files), 2);
        end

        function testReportDatasetHeaderFallsBackToRaw(testCase)
            % Scripted/in-memory runs that never set rel.filename still record a
            % dataset in the export header via the raw.filename fallback.
            psyrat_data = PsyRATTestDataFactory.makeICSummaryData();
            psyrat_data.raw = struct('filename', 'inmemory_source.csv');
            tdir = localTempDir(testCase);
            report = psyrat_report(psyrat_data, 'outdir', tdir, 'format', '.csv');
            txt = fileread(report.files{1});
            testCase.verifySubstring(txt, 'Dataset: inmemory_source.csv');
        end

        function testReportSurfaceRecordsOccasionForTwoFacet(testCase)
            % Two-facet dynrel surfaces carry the occasion n' as a column (the
            % G(z)/D(z) values depend on it); one-facet variants omit it.
            r2 = psyrat_report(PsyRATTestDataFactory.makeDynrelTrtSummaryData());
            testCase.verifyTrue(ismember('nOccasions', ...
                r2.tables.surface.Properties.VariableNames));
            r1 = psyrat_report(PsyRATTestDataFactory.makeDynrelDiffSummaryData());
            testCase.verifyFalse(ismember('nOccasions', ...
                r1.tables.surface.Properties.VariableNames));
        end

        function testReportUnsupportedDynrelVariantErrorsClearly(testCase)
            % A dynrel-family analysis string not in the dispatch list errors
            % with the clear 'unsupported' id rather than the misleading
            % 'norelsummary' one (dynrel never populates relsummary).
            psyrat_data = PsyRATTestDataFactory.makeDynrelDiffSummaryData();
            psyrat_data.rel.analysis = 'ic_dynrel_unknownvariant';
            testCase.verifyError(@() psyrat_report(psyrat_data), ...
                'psyrat_report:unsupported');
        end

        function testReportDefaultsCiToTheStoredWidth(testCase)
            % G41(i): a plain psyrat_report call must compute its intervals
            % at the width the summary was built at, so one export carries
            % ONE width (the TestCiCoverageConsistency one-width rule). The
            % stored width is doctored to .50 so "default follows stored" is
            % distinguishable from the old hardcoded .95 -- and far enough
            % from it that the fixture's FOUR drifting draws move the
            % quantiles (at n = 4 the extreme quantiles clamp to min/max, so
            % adjacent widths render identically; the anti-vacuity assert
            % below caught exactly that on a first draft, and .50
            % interpolates interior positions instead).
            pd = PsyRATTestDataFactory.makeICSummaryData();
            pd.relsummary.ciperc = 0.50;

            repDefault = psyrat_report(pd);
            repStored  = psyrat_report(pd, 'CI', 0.50);
            repWide    = psyrat_report(pd, 'CI', 0.95);

            % anti-vacuity: the width genuinely moves the curve intervals on
            % this fixture, so the equality below cannot hold trivially
            testCase.assertFalse( ...
                isequal(repStored.tables.curve, repWide.tables.curve), ...
                'fixture draws must make the interval width observable');
            testCase.verifyEqual(repDefault.tables.curve, ...
                repStored.tables.curve, ...
                'the default CI must be the stored relsummary.ciperc');
            testCase.verifyEmpty(repDefault.ci_note, ...
                'one width in the export: no disclosure note');
            testCase.verifyEmpty(repStored.ci_note, ...
                'an explicit CI equal to the stored width needs no note');
        end

        function testReportDisclosesAnExplicitMismatchedCi(testCase)
            % G41 disclosure: an explicit 'CI' differing from the stored
            % width still puts two widths in one export (the stored-width
            % tables cannot be recomputed), so the header must say which
            % intervals carry which width -- and the note must reach the
            % written file, not just the return struct.
            pd = PsyRATTestDataFactory.makeICSummaryData();   % stored .95
            rep = psyrat_report(pd, 'CI', 0.99);
            testCase.verifyTrue(contains(rep.ci_note, '99%'), ...
                'the note must name the report''s computed width');
            testCase.verifyTrue(contains(rep.ci_note, '95%'), ...
                'the note must name the stored width');

            tdir = localTempDir(testCase);
            rep = psyrat_report(pd, 'CI', 0.99, 'outdir', tdir, ...
                'format', '.csv');
            txt = fileread(rep.files{1});
            %pin the note's substance in the written file, not just a
            %comma-free prefix: both widths must survive the CSV write
            testCase.verifySubstring(txt, ...
                'reliability-vs-n curve intervals in this report use 99%');
            testCase.verifySubstring(txt, ...
                '95% width recorded above');
        end

        function testMismatchNoteIsHonestWhenCiGovernsNothing(testCase)
            %G41 disclosure honesty (adversarial wave, 2026-08-29): on the
            %sserr route the report's 'CI' option reaches no table at all
            %(.variance and .sscoeffs are built from summary-time and
            %precomputed values), so a mismatched explicit 'CI' must NOT
            %claim curve intervals exist -- it must say the option did not
            %apply. The .curve-family sibling above pins the other wording.
            pd = PsyRATTestDataFactory.makeICSSErrRelDataMultiGroup();
            [pd, ~] = psyrat_relsummary( ...
                'psyrat_data', pd, ...
                'analysis', 'sing_sserr', ...
                'depcutoff', 0.1, ...
                'meascutoff', 2, ...
                'depcentmeas', 1, ...
                'CI', 0.95);
            testCase.assertFalse(isfield(psyrat_report(pd).tables, 'curve'), ...
                'weld: the sserr report must carry no curve table');

            rep = psyrat_report(pd, 'CI', 0.50);
            testCase.verifyTrue(contains(rep.ci_note, 'does not affect'), ...
                'a CI that governs nothing must be disclosed as inert');
            testCase.verifyFalse(contains(rep.ci_note, 'curve'), ...
                'the inert-CI note must not assert curve intervals exist');
        end

        function testMismatchGateIsNanSafe(testCase)
            %G41 (adversarial wave): an explicit 'CI',NaN used to defeat the
            %disclosure gate (abs(NaN - stored) > tol is false), so the
            %header asserted the stored width with no note. The gate is now
            %spelled ~(<= tol), so NaN counts as a mismatch. Driven through
            %the sserr family, where the option governs no computation, so
            %the NaN cannot hard-error in a quantile call before the note is
            %reached -- on the curve families a NaN width fails loudly
            %downstream, which is also acceptable (the silent-lie state is
            %what the gate fix removes).
            pd = PsyRATTestDataFactory.makeICSSErrRelDataMultiGroup();
            [pd, ~] = psyrat_relsummary( ...
                'psyrat_data', pd, ...
                'analysis', 'sing_sserr', ...
                'depcutoff', 0.1, ...
                'meascutoff', 2, ...
                'depcentmeas', 1, ...
                'CI', 0.95);
            rep = psyrat_report(pd, 'CI', NaN);
            testCase.verifyNotEmpty(rep.ci_note, ...
                'an explicit NaN width must be disclosed, not swallowed');
        end

        function testProvenanceRecordsTheStoredCiWidth(testCase)
            % G41(ii): the shared provenance header records the width the
            % summary was built at, so a saved table's intervals can be
            % interpreted on their own. Emit-only-when-applicable: a struct
            % with no built summary contributes no line, so those exports
            % stay byte-identical.
            pd = PsyRATTestDataFactory.makeICSummaryData();
            joined = strjoin(psyrat_provenance_lines(pd), '|');
            testCase.verifySubstring(joined, 'Credible interval: 95%');

            joinedNone = strjoin(psyrat_provenance_lines(struct()), '|');
            testCase.verifyFalse(contains(joinedNone, 'Credible interval'), ...
                'no summary, no width line (emit-only-when-applicable)');

            %the interesting negative branches (adversarial wave): a summary
            %that RECORDS a degenerate width -- NaN, empty, non-scalar --
            %must contribute no line either; relsummary's own validator
            %accepts these, so the gate is the only guard.
            for bad = {NaN, [], [0.9 0.95]}
                pdBad = pd;
                pdBad.relsummary.ciperc = bad{1};
                testCase.verifyFalse(contains( ...
                    strjoin(psyrat_provenance_lines(pdBad), '|'), ...
                    'Credible interval'), ...
                    'a degenerate recorded width must emit no line');
            end
        end

        % ---------- G141: the export header names both versions ----------

        function testReportVersionLineNamesFitAndRunningVersions(testCase)
            % A stored result is often viewed or re-summarized under a later
            % toolbox version. The exported header must then say which version
            % fit the model AND which version computed the summary in the file.
            % The fit stamp below is deliberately different from the running
            % version, so a header that prints only one of them fails.
            psyrat_data = PsyRATTestDataFactory.makeICSummaryData();
            psyrat_data.ver = '0.0.1-fitstamp';
            runver = psyrat_defineversion();
            testCase.assertNotEqual(runver, psyrat_data.ver, ...
                'the fixture fit stamp must differ from the running version');
            tdir = localTempDir(testCase);

            report = psyrat_report(psyrat_data, 'outdir', tdir, 'format', '.csv');

            % The expected line is spelled out here rather than built by the
            % production helper, so this test pins the wording independently.
            expected = sprintf(['PsyRAT v%s (fit version) / PsyRAT v%s ' ...
                '(version that computed this summary)'], psyrat_data.ver, runver);
            testCase.assertNotEmpty(report.files, 'the report wrote no file');
            for k = 1:numel(report.files)
                txt = fileread(report.files{k});
                testCase.verifySubstring(txt, expected);
            end
        end

        function testReportVersionLineLabelsAnAbsentFitStamp(testCase)
            % Before G141 the report printed the RUNNING version, unlabeled, when
            % the result carried no fit stamp, so a reader could take it for
            % the fit version. The fallback must now say the fit version was
            % not recorded and label the running version as such.
            psyrat_data = PsyRATTestDataFactory.makeICSummaryData();
            if isfield(psyrat_data, 'ver')
                psyrat_data = rmfield(psyrat_data, 'ver');
            end
            tdir = localTempDir(testCase);

            report = psyrat_report(psyrat_data, 'outdir', tdir, 'format', '.csv');

            expected = sprintf(['PsyRAT fit version not recorded / PsyRAT v%s ' ...
                '(version that computed this summary)'], psyrat_defineversion());
            txt = fileread(report.files{1});
            testCase.verifySubstring(txt, expected);
        end

        % ---------- G142: 'obs' is refused where the report does not use it ---

        function testReportRefusesObsOnDoDResult(testCase)
            % The difference-of-differences route builds its tables at the
            % default trial counts and never read 'obs', so a scripted call
            % that passed counts got default-count tables with no message.
            % The report must refuse instead, and name the public call that
            % does take counts.
            psyrat_data = PsyRATTestDataFactory.makeDoDRelData();
            testCase.verifyError(@() psyrat_report(psyrat_data, ...
                'obs', [10 10 10 10]), 'psyrat_report:obsNotUsed');
            msg = localErrorMessage(@() psyrat_report(psyrat_data, ...
                'obs', [10 10 10 10]));
            testCase.verifySubstring(msg, 'psyrat_dod_varcompt');
            testCase.verifySubstring(msg, 'psyrat_dynrel_summary');
            % control: an explicit EMPTY 'obs' is "unset" and still reports
            report = psyrat_report(psyrat_data, 'obs', []);
            testCase.verifyEqual(report.analysis, 'dod');
        end

        function testReportRefusesObsOnDynrelResult(testCase)
            % Same silent no-op on the dynamic-reliability route.
            psyrat_data = PsyRATTestDataFactory.makeDynrelDiffSummaryData();
            testCase.verifyError(@() psyrat_report(psyrat_data, 'obs', 10), ...
                'psyrat_report:obsNotUsed');
            msg = localErrorMessage(@() psyrat_report(psyrat_data, 'obs', 10));
            testCase.verifySubstring(msg, 'psyrat_dod_varcompt');
            testCase.verifySubstring(msg, 'psyrat_dynrel_summary');
            % control: an explicit EMPTY 'obs' still reports
            report = psyrat_report(psyrat_data, 'obs', []);
            testCase.verifyEqual(report.analysis, 'dynrel');
        end

        % ---------- G152: the refusal also covers the summary-based families ---

        function testReportRefusesObsOnOneFacetResult(testCase)
            % The one-facet route reads its tables from the stored summary and
            % takes the curve length from 'ntrials', so before G152 a non-empty
            % 'obs' was dropped with no message. It must now be refused, and the
            % message must point to the report's own curve table.
            psyrat_data = PsyRATTestDataFactory.makeICSummaryData();
            testCase.verifyError(@() psyrat_report(psyrat_data, 'obs', 20), ...
                'psyrat_report:obsNotUsed');
            msg = localErrorMessage(@() psyrat_report(psyrat_data, 'obs', 20));
            testCase.verifySubstring(msg, 'stored summary');
            testCase.verifySubstring(msg, '''ntrials''');
            testCase.verifySubstring(msg, 'report.tables.curve');
            % the instructions for the other two families do not belong in
            % the message for a one-facet result
            testCase.verifyFalse(contains(msg, 'psyrat_dod_varcompt'));
            % control: an explicit EMPTY 'obs' is "unset" and still reports
            report = psyrat_report(psyrat_data, 'obs', []);
            testCase.verifyEqual(report.analysis, 'sing');
        end

        function testReportRefusesObsOnTestRetestResult(testCase)
            % Same silent no-op on the test-retest route.
            psyrat_data = PsyRATTestDataFactory.makeTRTSummaryData();
            testCase.verifyError(@() psyrat_report(psyrat_data, 'obs', 20), ...
                'psyrat_report:obsNotUsed');
            msg = localErrorMessage(@() psyrat_report(psyrat_data, 'obs', 20));
            testCase.verifySubstring(msg, 'report.tables.curve');
            % control: an explicit EMPTY 'obs' still reports
            report = psyrat_report(psyrat_data, 'obs', []);
            testCase.verifyEqual(report.analysis, 'trt');
        end

        function testReportRefusesObsOnParallelSplitsResult(testCase)
            % PARALLEL data splits are stored under the plain label 'ic' with
            % rel.splits = 2 (the engine sets 'ic_splits' only for nonparallel
            % splits), so they take the one-facet route and never read 'obs'.
            % They must be refused like any one-facet result; only the
            % nonparallel route (testReportSplitsStillUsesObs) accepts it.
            % LIMIT: this fixture is the one-facet fixture relabeled with
            % rel.splits = 2, a field psyrat_report does not read, so this
            % test passes or fails together with the one-facet test. It
            % records the expectation; it is not a real parallel-splits fit.
            psyrat_data = PsyRATTestDataFactory.makeICSummaryData();
            psyrat_data.rel.splits = 2;
            testCase.verifyError(@() psyrat_report(psyrat_data, 'obs', 6), ...
                'psyrat_report:obsNotUsed');
            % control: an explicit EMPTY 'obs' still reports
            report = psyrat_report(psyrat_data, 'obs', []);
            testCase.verifyEqual(report.analysis, 'sing');
        end

        function testReportRefusesObsOnSubjectLevelResult(testCase)
            % The subject-level route (classified with the one-facet family)
            % builds per-participant tables from the stored summary and has no
            % trial-count projection at all.
            psyrat_data = localMakeSserrData();
            testCase.verifyError(@() psyrat_report(psyrat_data, 'obs', 20), ...
                'psyrat_report:obsNotUsed');
            % control: an explicit EMPTY 'obs' still reports
            report = psyrat_report(psyrat_data, 'obs', []);
            testCase.verifyEqual(report.analysis, 'sserr');
        end

        function testReportSplitsStillUsesObs(testCase)
            % Control for the refusal: besides gamma analyses 17 and 18, only the
            % nonparallel splits route uses 'obs' (a balanced projection to that
            % many splits). It must still accept it, and the projection must move
            % the coefficient, which shows the option reached the summary.
            psyrat_data = PsyRATTestDataFactory.makeSplitsSummaryData();
            observed  = psyrat_report(psyrat_data);
            projected = psyrat_report(psyrat_data, 'obs', 40);
            summ = psyrat_splits_summary(psyrat_data.rel, 'CI', .95, ...
                'obs', 40, 'nocc', []);
            testCase.verifyEqual(projected.tables.coefficients.Dependability(1), ...
                round(summ.strata(1).coef(1).D(2), 3));
            testCase.verifyNotEqual(projected.tables.coefficients.Dependability(1), ...
                observed.tables.coefficients.Dependability(1), ...
                'a projection to 40 splits must change the dependability');
        end

        % ---------- G139: concurrent gamma estimand note ----------

        function testConcurrentGammaNoteNamesCovarianceEvaluationPoint(testCase)
            % Gamma analysis 19 (concurrent, cut-copula location-scale
            % difference). The kernel marginalizes the variance terms over the
            % person residual-SD heterogeneity and, since G150, averages the
            % copula part of the cross-event residual covariance over the
            % person location, person scale and other location effects
            % (psyrat_rel_diffdynrel_gamma_ls calling
            % psyrat_gamma_copula_rescov_popavg). The note must say what each
            % term averages over, must call the surface a population average,
            % and must no longer name the typical person for the surface.
            psyrat_data = localConcurrentGammaData('ic_diff_dynrel_sserrvar_rescor', true);
            report = psyrat_report(psyrat_data, 'ngrid', 3);
            note = report.estimand_note;
            testCase.verifySubstring(note, ...
                'observation part averaged over person residual-SD heterogeneity');
            testCase.verifySubstring(note, 'surface = population average (gamma');
            testCase.verifySubstring(note, ['copula part averaged over the person ' ...
                'location effects, the person scale effects and the other location effects']);
            testCase.verifySubstring(note, ...
                'plus the mean-surface interaction cross term (a population quantity)');
            testCase.verifyFalse(contains(note, 'typical person'), ...
                'the group surface no longer evaluates any term at the typical person');
            testCase.verifyFalse(contains(note, 'mixed evaluation point'));
            testCase.verifyFalse(contains(note, ...
                'surface = population average over person residual-SD heterogeneity'), ...
                'the nonconcurrent wording must not be reused for this design');
            % per-participant clause: analysis 19 evaluates the covariance at
            % each participant's own expected means and own residual SD
            % (psyrat_ssrel_diffdynrel_rescor_gamma_ls: mu_ss and er_ss)
            testCase.verifySubstring(note, ...
                'per-participant table = conditional on each person''s own log residual SD');
            testCase.verifySubstring(note, ...
                'copula part at each person''s own expected means and own residual SD');

            % The dynamic viewer writes the same note from its own copy of
            % the text. Tie the two copies: the report's note must appear,
            % character for character once line continuations are joined,
            % in the viewer source. LIMITS: the check runs one way (viewer
            % text that continued past the report's would still pass), and it
            % runs on this one-facet fixture (analysis 19) only.
            vsrc = fileread(fullfile(testCase.projectRoot(), 'subroutines', ...
                'guis', 'psyrat_startview_dynrel.m'));
            vflat = regexprep(vsrc, '''\.\.\.\s*''', '');
            vflat = strrep(vflat, '''''', '''');
            parts = strsplit(note, '; per-participant table = ');
            testCase.assertNumElements(parts, 2);
            testCase.verifySubstring(vflat, parts{1}, ...
                'the viewer''s surface note differs from the report''s');
            testCase.verifySubstring(vflat, ['per-participant table = ' parts{2}], ...
                'the viewer''s per-participant note differs from the report''s');
        end

        function testNonconcurrentGammaNoteIsUnchanged(testCase)
            % Control: the nonconcurrent gamma location-scale difference design
            % (analysis 13) shares the label branch but carries no copula and no
            % residual covariance, so its existing wording is correct and must
            % stay byte-identical.
            psyrat_data = localConcurrentGammaData('ic_diff_dynrel_sserrvar', false);
            report = psyrat_report(psyrat_data, 'ngrid', 3);
            testCase.verifyEqual(report.estimand_note, ...
                ['Estimand: surface = population average over person ' ...
                'residual-SD heterogeneity (gamma location-scale); ' ...
                'per-participant table = conditional on each person''s own ' ...
                'log residual SD']);
        end

    end

    methods (Access = private)
        function tdir = localTempDir(testCase)
            tdir = tempname;
            mkdir(tdir);
            testCase.addTeardown(@() rmdir(tdir, 's'));
        end
    end

end

function msg = localErrorMessage(fn)
%Run fn and return the message of the error it raises ('' if none).
msg = '';
try
    fn();
catch ME
    msg = ME.message;
end
end

function psyrat_data = localConcurrentGammaData(analysis, withCopula)
%A minimal gamma location-scale two-event dynamic difference result, built here
%(not in the shared data factory) for the G139 estimand-note tests. The layout
%follows the analysis-19 REL.out the case-19 gamma arm writes, and the draw
%values follow the synthetic fixture in TestModularCutCopulaReliability, so the
%quadrature stays well conditioned. withCopula = true adds the per-participant
%expected means and the cut-copula stage record (analysis 19); false leaves
%them out (analysis 13, nonconcurrent). Only the routing and the note text are
%under test here, not the numbers.
rng(2718, 'twister');
nd = 12; nsub = 4;
b = [log(6.1) + 0.02*randn(nd,1), log(5.6) + 0.02*randn(nd,1)];
b_sigma = [log(1.8) + 0.02*randn(nd,1), log(1.6) + 0.02*randn(nd,1)];
b_dim = [0.10 + 0.01*randn(nd,1), -0.06 + 0.01*randn(nd,1)];
b_sigma_dim = [0.05 + 0.01*randn(nd,1), -0.03 + 0.01*randn(nd,1)];
sd_id = [0.30*ones(nd,1), 0.34*ones(nd,1), 0.20*ones(nd,1), 0.22*ones(nd,1)];
sd_trl = [0.12*ones(nd,1), 0.14*ones(nd,1)];
cor_id = repmat(reshape(eye(4),1,4,4), nd, 1, 1);
cor_id(:,1,2) = 0.45; cor_id(:,2,1) = 0.45;
cor_i = 0.25*ones(nd,1);
er_ss1 = log(1.8) + 0.15*repmat(1:nsub, nd, 1)/nsub;
er_ss2 = log(1.6) + 0.12*repmat(1:nsub, nd, 1)/nsub;
idtable = table((1:nsub)', (1:nsub)', linspace(-1.2, 1.2, nsub)', ...
    repmat(9, nsub, 1), repmat(9, nsub, 1), repmat(9, nsub, 1), ...
    'VariableNames', {'id','id2','z1','trls1','trls2','trls'});

REL = struct();
REL.analysis = analysis;
REL.family = 'gamma';
REL.gammascale = 2;
REL.ndim = 1;
REL.dim_names = {'dim1'};
REL.filename = 'gamma_ls_difference_fixture.psyrat';
REL.out = struct();
REL.out.labels = {'none'};
REL.out.b           = {num2cell(b)};
REL.out.b_sigma     = {num2cell(b_sigma)};
REL.out.b_dim       = {num2cell(b_dim)};
REL.out.b_sigma_dim = {num2cell(b_sigma_dim)};
REL.out.sd_id       = {num2cell(sd_id)};
REL.out.sd_trl      = {num2cell(sd_trl)};
REL.out.cor_id      = {num2cell(cor_id)};
REL.out.cor_i       = {num2cell(cor_i)};
REL.out.er_var_ss1  = {num2cell(er_ss1)};
REL.out.er_var_ss2  = {num2cell(er_ss2)};
if withCopula
    REL.out.mu_ss1 = {num2cell(log(6.1) + 0.20*repmat(1:nsub, nd, 1)/nsub)};
    REL.out.mu_ss2 = {num2cell(log(5.6) + 0.18*repmat(1:nsub, nd, 1)/nsub)};
    sel = (1:2:nd)';
    REL.out.copula = {struct( ...
        'sel', sel, ...
        'rho_e', 0.30 + (0:numel(sel)-1)' * 0.01, ...
        'labels', struct( ...
            'inference_framework', 'modular_cut_two_stage_gamma_margins_gaussian_copula_v1', ...
            'copula_feedback_to_margins', false, ...
            'joint_posterior_status', 'not_a_full_joint_bayesian_posterior'))};
end
REL.out.ssinfo  = {idtable};
REL.out.dimz    = {idtable.z1};
REL.out.ntrials = 9;
REL.out.elabels = {'e1';'e2'};
REL.out.glabels = {'none'};

psyrat_data = struct();
psyrat_data.rel = REL;
psyrat_data.proc = struct('savename', 'gamma_ls_difference_fixture.psyrat');
psyrat_data.ver = 'test';
end

function psyrat_data = localCopulaData(dispersion, extraFlags)
%Minimal Gaussian-copula concurrent gamma difference result: the dispersion
%provenance struct psyrat_gamma_extract_diff_copula* writes into
%rel.out.gamma_disp (s_v / disp_factor draws plus the is_diff_copula flag),
%carried on a gamma rel with the RESOLVED dispersion the estimator stamps as
%REL.dispersion. extraFlags is a name/value cell appended to gamma_disp, e.g.
%{'is_global_nu', true} for the dispersion=2 extractor's structural zeros or
%{'is_diff_sserr', true} for the subject-level (analysis 8) inheritor.
gd = struct('s_v', [0.30; 0.35], 'rho_pv', [-0.10; -0.12], ...
    'disp_factor', [1.05; 1.06], 'is_diff_copula', true);
for k = 1:2:numel(extraFlags)
    gd.(extraFlags{k}) = extraFlags{k+1};
end
if isfield(gd, 'is_global_nu') && gd.is_global_nu
    % The global-nu extractor supplies structural zeros, not estimates.
    gd.s_v = zeros(2,2);
    gd.disp_factor = ones(2,2);
    gd = rmfield(gd, 'rho_pv');
end
psyrat_data = struct('rel', struct( ...
    'family', 'gamma', 'analysis', 'ic_diff', 'dispersion', dispersion, ...
    'out', struct('gamma_disp', gd)));
end

function psyrat_data = localMakeSserrData()
%Build a genuine subject-level (sserr) result by running psyrat_relsummary on the
%difference sserr fixture, so the per-event ssrel_table and the location-scale
%data are real (matching the pipeline). analysis becomes 'ic_diff_sserrvar'. This
%mirrors TestSummaryAndPresentationFunctions' subject-level-diff setup.
psyrat_data = PsyRATTestDataFactory.makeICDiffSSErrRelData();
[psyrat_data, ~] = psyrat_relsummary( ...
    'psyrat_data', psyrat_data, ...
    'analysis', 'sing_diff_sserr', ...
    'depcutoff', 0.5, ...
    'meascutoff', 2, ...
    'depcentmeas', 1, ...
    'diffgcoeff', 1, ...
    'CI', 0.95);
end

function psyrat_data = localMakeTrtSserrData()
%Build a genuine subject-level crossed test-retest (trt_sserrvar) result by
%running psyrat_relsummary on the crossed test-retest sserr fixture, so the
%per-participant ssrel_table and the group-level variance data are real (matching
%the pipeline). analysis stays 'trt_sserrvar'.
psyrat_data = PsyRATTestDataFactory.makeTRTSSErrRelData();
[psyrat_data, ~] = psyrat_relsummary( ...
    'psyrat_data', psyrat_data, ...
    'analysis', 'trt_sserr', ...
    'gcoeff', 1, ...
    'reltype', 3, ...
    'depcutoff', 0.5, ...
    'meascutoff', 2, ...
    'CI', 0.95);
end

function sizes = localSimulationSizes(testCase,name)
%The simulation sizes assigned in the body of one local function of the engine.
text = fileread(which('psyrat_computevarcomp.m'));
body = regexp(text,['(?<=\nfunction out = ' name '\().*?(?=\nfunction )'],'match','once');
testCase.assertNotEmpty(body,name);
hits = regexp(body,'\n(nsim_p|nsim_i|nsim_o|n_use|M_mc)\s*=\s*(\d+);','tokens');
sizes = struct();
for k = 1:numel(hits), sizes.(hits{k}{1}) = str2double(hits{k}{2}); end
end

function text = localLineAfter(lines,key)
hit = lines(startsWith(lines,key));
text = '';
if ~isempty(hit), text = extractAfter(hit{1},key); end
end

function data = localStaticGammaData(k)
%One fit of a static gamma design for each of the four dispersion texts: log-nu
%(analysis 6), location-scale analyses 9, 7 and 6.
draws = @(c) repmat([.30;.35],1,c);
ls = @(c) struct('s_sd',draws(c),'rho_ps',draws(c),'disp_factor',1+draws(c),'is_ls',true);
switch k
    case 1
        disp = struct('s_v',draws(1),'rho_pv',draws(1),'disp_factor',1+draws(1));
        out = struct('gamma_disp',disp,'labels',{{'err_;_groupA'}});
        analysis = 'ic_sserrvar';
    case 2
        disp = ls(4); disp.is_dod = true;
        out = struct('gamma_disp',disp,'glabels',{{'groupA'}});
        analysis = 'ic_dodiff';
    case 3
        disp = ls(2); disp.is_diff = true;
        out = struct('gamma_disp',disp,'glabels',{{'groupA'}});
        analysis = 'ic_diff';
    case 4
        out = struct('gamma_disp',ls(1),'labels',{{'err_;_groupA'}});
        analysis = 'ic_sserrvar';
end
data = struct('rel',struct('family','gamma','analysis',analysis,'out',out));
end
