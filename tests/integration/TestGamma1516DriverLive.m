classdef TestGamma1516DriverLive < PsyRATTestBase
    %TESTGAMMA1516DRIVERLIVE The validation driver end to end through psyrat_run and CmdStan.
    %
    % LIVE: CmdStan fits at the shipped sampler setting (four chains, 1,000
    % warmup and 2,000 sampling iterations; specification section 3.3), each
    % with whatever refits the product makes. One dataset of the S1 design
    % (24 participants, two occasions, 50 and 50 trials: 4,800 scores) is
    % fitted under analysis 16 ONCE PER REMAINDER READING NAMED (below) and
    % once under analysis 15, all with the same sampler seed. The
    % specification's measured sampler time for a design of about this size
    % is 450 to 499 s per first fit (plain CmdStan); with compilation,
    % reading, the gate and a possible refit, expect 10 to 30 minutes per
    % run, so 20 to 60 minutes with one reading and 30 to 90 with two. NOT
    % MEASURED through the toolbox.
    %
    % HOW TO RUN. Under the protected execution machinery of the repository
    % (one CmdStan job at a time, a scratch HOME), with
    %   PSYRAT_G1516_DRIVER_LIVE_DIR   a durable folder; the test refuses to
    %                                  run without it (run folders are evidence
    %                                  and are never put in a temporary place)
    %   PSYRAT_G1516_DRIVER_LIVE_READINGS
    %                                  the remainder reading(s) to run under,
    %                                  separated by commas: omit, event_rows,
    %                                  difference_from_printed. REQUIRED: no
    %                                  reading is a default anywhere, and the
    %                                  test does not run without one. Each
    %                                  reading named costs one analysis-16
    %                                  run (the reading changes which columns
    %                                  are primary and whether the derived
    %                                  remainder is written, not the fit, but
    %                                  a run folder is used once). "omit,
    %                                  event_rows" gives validator-ready files
    %                                  for both, and shows that two runs of
    %                                  one specification store the same draws.
    %   (HOME)                         NOT the caller's. The chain files and
    %                                  the data file of a fit are written to
    %                                  HOME/Desktop/PsyRAT_CmdStan, where a
    %                                  real HOME can hold the chain files of
    %                                  earlier fits that CmdStan would
    %                                  overwrite (review
    %                                  20261126-144350-370318522, finding 7).
    %                                  The class therefore makes a FRESH,
    %                                  TASK-OWNED scratch HOME, with a
    %                                  Desktop, inside its own folder under
    %                                  PSYRAT_G1516_DRIVER_LIVE_DIR (an
    %                                  absolute path without white space,
    %                                  as runManualTutorialCheck requires),
    %                                  sets HOME (USERPROFILE on Windows) to
    %                                  it for the whole class, and puts the
    %                                  variable back in a teardown, which
    %                                  runs even when a test fails or errs.
    %                                  The class refuses to run when that
    %                                  folder would be the account home. The
    %                                  recording hook MOVES the chain files
    %                                  of every fit from there into the run
    %                                  folder (record/chains), by rename,
    %                                  which the scratch HOME's place inside
    %                                  the evidence folder keeps on one
    %                                  volume. Changing HOME does not change
    %                                  Java user.home, which CmdStan
    %                                  discovery consults after any explicit
    %                                  CmdStan environment override
    %                                  (PSYRAT_TEST_CMDSTAN_PATH, STAN_HOME,
    %                                  CMDSTAN_HOME, CMDSTAN); set one of
    %                                  those for a reproducible lane.
    %   PSYRAT_G1516_SCORING_DIR       the folder of the scoring tools, so that
    %                                  the printed shell lines are complete
    %   PSYRAT_G1516_DRIVER_LIVE_ALLOW_DIRTY
    %                                  set to 1 to run from a worktree with
    %                                  uncommitted changes. The "uncommitted"
    %                                  part of the driver's check is then set
    %                                  aside through its test seam; the fit
    %                                  files carry not_for_scoring for it and
    %                                  are rejected by the validator for that
    %                                  reason alone.
    %
    % WHAT IS ASSERTED HERE, in MATLAB: every run ends with a saved result;
    % every fit of each run has a fit file whose columns reproduce the gate's
    % record; check 3 passes and the data hash is bound to the data file
    % CmdStan read; for the analysis-16 runs the generating prior is the
    % fitted prior and the primary quantities, as many as the reading says,
    % carry generating values; the chain files of every fit were moved
    % beside its recording with the sizes the result records; for the first
    % fit of the first analysis-16 run, lp__ and every column that names a
    % column of the chain files (csv_column) equal that column of those
    % files, chain by chain and iteration by iteration, as the bundled
    % reader reads them (the comparison that closes the two limits of the
    % diagnostic guard, made here inside MATLAB; the orchestration makes it
    % independently); and the analysis-15 and analysis-16 runs give the same
    % Stan data, sampler arguments and first-fit stored draws (the part of
    % check 2 of section 3.7 that recordings allow).
    %
    % WHAT IS LEFT TO THE PRINTED SHELL LINES (this suite does not call
    % Python or R): the Python validator, the R cross-check of the gate, the
    % class list, and rank sealing, on the files of the analysis-16 run.
    % EXPECTED FOR THE ANALYSIS-15 RUN: its fit files are REJECTED by the
    % validator and the R cross-check reports one mismatch (the gate of
    % analysis 16, which does not apply to an analysis-15 result). The fit
    % file schema describes fits made under analysis 16, as every scored fit
    % is (specification section 10); the analysis-15 run exists for check 2.

    properties
        Root
    end

    methods (TestClassSetup)
        function requireFolder(t)
            base = strtrim(getenv('PSYRAT_G1516_DRIVER_LIVE_DIR'));
            t.assumeNotEmpty(base, 'Set PSYRAT_G1516_DRIVER_LIVE_DIR to a durable folder to run the live driver test.');
            t.assumeTrue(isfolder(base), 'PSYRAT_G1516_DRIVER_LIVE_DIR must be an existing folder.');
            t.Root = fullfile(base, ['live_' char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'))]);
            mkdir(t.Root);
            % In the same setup method, after the folder exists: the order of
            % several setup methods of one class is not something to rely on.
            t.useAScratchHome();
        end
    end

    methods
        function useAScratchHome(t)
            % A fresh, task-owned HOME for every fit of this class (class
            % header, HOME; review 20261126-144350-370318522, finding 7), as
            % runManualTutorialCheck requires for its refit: an absolute
            % path without white space, holding a Desktop, that is not the
            % account home. It lies inside this run's folder, so it is new
            % (nothing of an earlier fit is in its CmdStan folder) and on the
            % volume of the run folders. The variable is put back by a
            % teardown registered BEFORE it is changed, so it is restored
            % whatever happens afterward.
            homeVar = 'HOME';
            if ispc, homeVar = 'USERPROFILE'; end
            scratch = fullfile(t.Root, 'scratch_home');
            t.assertTrue(java.io.File(scratch).isAbsolute(), ...
                'PSYRAT_G1516_DRIVER_LIVE_DIR must be an absolute path: the scratch HOME is made inside it.');
            t.assertFalse(any(isspace(scratch)), ['The scratch HOME ' scratch ' would contain white space; ' ...
                'the toolbox would then write its CmdStan files to a temporary folder instead. Choose a ' ...
                'PSYRAT_G1516_DRIVER_LIVE_DIR without white space.']);
            t.assertFalse(isfolder(scratch), 'The scratch HOME exists already; it must be fresh.');
            mkdir(fullfile(scratch, 'Desktop'));
            javaHome = char(java.lang.System.getProperty('user.home'));
            t.assertFalse(~isempty(javaHome) && isfolder(javaHome) && ...
                java.nio.file.Files.isSameFile(java.io.File(scratch).toPath(), java.io.File(javaHome).toPath()), ...
                'The scratch HOME is the account home; the live test does not run under the account home.');
            old = getenv(homeVar);
            t.addTeardown(@() setenv(homeVar, old));
            setenv(homeVar, scratch);
            t.assertEqual(getenv(homeVar), scratch);
            cmdstanDir = fullfile(scratch, 'Desktop', 'PsyRAT_CmdStan');
            t.assertEmpty(dir(fullfile(cmdstanDir, 'output-*.csv')), 'The fresh CmdStan folder holds chain files.');
            fprintf('\n[TestGamma1516DriverLive] %s for this class: %s (CmdStan folder %s)\n', homeVar, scratch, cmdstanDir);
        end
    end

    methods (Test)
        function testOneDatasetUnderAnalysis16AndUnderAnalysis15(t)
            root = t.projectRoot();
            [st, out] = system(sprintf('git -C "%s" rev-parse HEAD', root));
            t.assertEqual(st, 0, out);
            head = strtrim(out);
            seams = struct();
            if strcmp(strtrim(getenv('PSYRAT_G1516_DRIVER_LIVE_ALLOW_DIRTY')), '1')
                % Only the "uncommitted changes" part is set aside: the commit
                % and the closure check (every file resolved under the
                % worktree) are the driver's own.
                state = PsyRATGamma1516Driver.repoState(root);
                state.dirty = false;
                state.detail = ['uncommitted changes allowed by the live test; ' state.detail];
                seams.repo_state_fcn = @(r) state;
            end
            scoring = strtrim(getenv('PSYRAT_G1516_SCORING_DIR'));
            if isempty(scoring), scoring = '<harness/scoring>'; end
            fx = fullfile(root, 'tests', 'fixtures', 'gamma1516_driver');

            % ---- the readings to run under: named by the caller, never assumed -
            readings = strtrim(strsplit(strtrim(getenv('PSYRAT_G1516_DRIVER_LIVE_READINGS')), ','));
            readings = readings(~cellfun(@isempty, readings));
            t.assumeNotEmpty(readings, ['Set PSYRAT_G1516_DRIVER_LIVE_READINGS to the remainder reading(s) to run under ' ...
                '(omit, event_rows, difference_from_printed; several separated by commas).']);
            t.assertTrue(all(ismember(readings, PsyRATGamma1516Driver.RemainderReadings)) && ...
                numel(unique(readings)) == numel(readings), 'PSYRAT_G1516_DRIVER_LIVE_READINGS names an unknown reading, or one twice.');
            % Primary quantities of analyses 15 and 16 under each reading, one
            % moderator (PsyRATGamma1516Driver, PRIMARY QUANTITIES).
            counts = struct('omit', [63 72], 'event_rows', [65 74], 'difference_from_printed', [64 73]);

            % ---- the dataset: generated once, hashed, and then named by its hash
            base = struct('schema', 'psyrat-g1516-run/1', 'run_id', '', 'dataset_id', 'live-S1-0001', ...
                'role', 'pilot', 'pilot_of', 'S1', 'design', 'one_moderator', 'cell', [], 'analysis', 16, ...
                'phase', 'development', 'position', 9001, 'seeds', struct('sampler', 20261121, 'generator', 20261120), ...
                'run_index', 1, 'data_sha256', [], 'source_dataset_id', [], 'source_run_folder', [], ...
                'variant', [], 'cap_minutes', 240, 'worktree_root', root, 'expected_head', head, ...
                'remainder_reading', [], 'out_dir', '');
            % What production builds for this specification, before any fit.
            b = t.folder('builder');
            bs = base; bs.run_id = 'live-builder'; bs.out_dir = b;
            B = PsyRATGamma1516Driver.builderCheck(t.writeSpec(bs));
            t.assertEqual(B.status, 'built', B.message);
            t.verifyTrue(B.check3.indices_identical && B.centers_as_the_role_requires);
            g = t.folder('generate');
            gs = base; gs.run_id = 'live-generate'; gs.out_dir = g;
            gr = PsyRATGamma1516Driver.generate(t.writeSpec(gs));
            t.assertEqual(gr.status, 'generated', gr.message);

            % ---- analysis 16: the path of every scored fit, once per reading ---
            d16 = '';                                   % the first analysis-16 run folder
            for r = 1:numel(readings)
                reading = readings{r};
                dr = t.folder(['analysis16_' reading]);
                s16 = base; s16.run_id = sprintf('live-S1-0001-a16-%s-r1', reading); s16.out_dir = dr;
                s16.data_sha256 = gr.data_sha256; s16.remainder_reading = reading;
                Rr = PsyRATGamma1516Driver.run(t.writeSpec(s16), seams);
                t.assertEqual(Rr.status, 'completed', Rr.message);
                t.assertGreaterThanOrEqual(Rr.n_fits, 1);
                t.verifyFalse(Rr.check3_failed);
                t.verifyTrue(Rr.prior_identity.before_fit);
                t.verifyEqual(Rr.prior_identity.after_fit, 'holds', 'the result does not record the prior that generated the dataset');
                C3 = jsondecode(fileread(fullfile(dr, 'check3.json')));
                t.verifyTrue(C3.passed, 'check 3 failed');
                t.verifyTrue(C3.hash_bound, 'the data hash is not bound to the data file CmdStan read');
                t.verifyEqual(C3.record_matching, 'by_name', 'a recording of Stan data was not attributed to its fit by name');
                t.verifyEqual(Rr.cmdstan_folder.same_volume, true);
                % The toolchain as the saved result of a real fit records it:
                % every key has a value (the capture's build record with the
                % make-settings hash, the header echo, the fit certificate),
                % and the model binary's hash is evidence, not a key.
                fprintf('\n[TestGamma1516DriverLive] toolchain (%s): %s\n  null keys: %s\n', Rr.toolchain_evidence.source, ...
                    PsyRATGamma1516Driver.toJson(Rr.toolchain), strjoin(Rr.toolchain_evidence.missing, ', '));
                t.verifyEqual(Rr.toolchain_evidence.source, 'saved_result');
                t.verifyEmpty(Rr.toolchain_evidence.missing, 'a toolchain key is null in a completed real run');
                t.verifyFalse(isfield(Rr.toolchain, 'model_binary_sha256'));
                t.verifyNotEmpty(Rr.toolchain_evidence.model_binary_sha256);
                % Compact copies: the saved result and every recording that is
                % still there have one, verified; no original was deleted.
                % (compact_result.json, written after run_result.json; the
                % entries are returned beside the result.)
                t.verifyTrue(Rr.compact_result.written, Rr.compact_result.error);
                t.verifyTrue(isfile(fullfile(dr, 'compact_result.json')));
                ce = Rr.compact_result.entries;
                nrec = 0;
                for k = 1:Rr.n_fits
                    nrec = nrec + (ischar(Rr.fits{k}.recording_file) && ~isempty(Rr.fits{k}.recording_file));
                end
                t.verifyEqual(numel(ce), 1 + nrec);
                for k = 1:numel(ce)
                    t.verifyTrue(ce(k).verified, sprintf('%s: %s %s', ce(k).original, ce(k).reason, ce(k).warning));
                    t.verifyTrue(isfile(fullfile(dr, ce(k).original)), 'the driver deleted an original');
                    fprintf('  %s: %.0f MB, compact copy %.1f MB, %.1f s\n', ce(k).original, ce(k).original_bytes / 1e6, ...
                        ce(k).bytes / 1e6, ce(k).seconds);
                end
                C3 = jsondecode(fileread(fullfile(dr, 'check3.json')));
                t.verifyTrue(C3.passed, 'check 3 failed');
                t.verifyTrue(C3.hash_bound, 'the data hash is not bound to the data file CmdStan read');
                t.verifyEqual(C3.record_matching, 'by_name', 'a recording of Stan data was not attributed to its fit by name');
                t.verifyEqual(Rr.cmdstan_folder.same_volume, true);
                % The toolchain as the saved result records it. Not asserted:
                % before the capture and certificate fields of unit 9 are in
                % this tree every key is null, which the orchestration treats
                % as toolchain_incomplete. Printed so that the log shows it.
                fprintf('\n[TestGamma1516DriverLive] toolchain (%s): %s\n  null keys: %s\n', Rr.toolchain_evidence.source, ...
                    PsyRATGamma1516Driver.toJson(Rr.toolchain), strjoin(Rr.toolchain_evidence.missing, ', '));
                for k = 1:Rr.n_fits
                    f = Rr.fits{k};
                    t.assertNotEmpty(f.fit_json, sprintf('fit %d: %s', k, PsyRATGamma1516DriverHarness.text(f.draws_unavailable_reason)));
                    t.verifyTrue(f.projection_agrees);
                    t.verifyTrue(f.generating_values_written, PsyRATGamma1516DriverHarness.text(f.generating_values_withheld_reason));
                    t.verifyLessThanOrEqual(f.max_rel_deviation_from_gate_record, PsyRATGamma1516Driver.RecordRelTol);
                    t.verifyEqual(f.n_columns_order_mismatch, 0, 'a column does not reproduce the gate''s record of it');
                    t.verifyTrue(f.on_ladder);
                    % Scoring eligibility of the fit (review
                    % 20261126-144350-370318522, findings 3 and 6): the sampler
                    % seed of the attempt, the capture, its recording and
                    % every chain header is the planned seed, and the fit is
                    % bound to the bytes of the data file its sampler read.
                    t.verifyTrue(f.seed_check.agrees, ['seed: ' PsyRATGamma1516DriverHarness.text(f.seed_check.reason)]);
                    t.verifyEqual(f.seed_check.capture_args, s16.seeds.sampler);
                    t.verifyTrue(f.data_binding.bound, ['data binding: ' PsyRATGamma1516DriverHarness.text(f.data_binding.reason)]);
                    meta = jsondecode(fileread(fullfile(dr, f.fit_json)));
                    q = meta.quantities;
                    t.verifyEqual([nnz([q.primary15]) nnz([q.primary16])], counts.(reading));
                    t.verifyEqual(numel(q), 106 + 3 + 24 * 6 * 3 + double(strcmp(reading, 'difference_from_printed')));
                    t.verifyEqual(meta.generating_values.remainder_reading, reading);
                    t.verifyEqual(f.prior_identity_after_fit.state, 'holds');
                    t.verifyTrue(f.residual_contrast_identity.holds, 'the variance row is not the squared residual SD, draw for draw');
                    t.verifyLessThanOrEqual(f.max_diagnostic_deviation_from_gate_record, PsyRATGamma1516Driver.DiagnosticRelTol);
                    t.verifyEqual(isfield(meta, 'not_for_scoring'), ~isempty(fieldnames(seams)) || f.n_columns_order_unverified > 0, ...
                        'not_for_scoring must be present exactly when a test seam was used or a column is not verified');
                    t.verifyEqual(meta.gate.x16.passed, strcmp(f.gate_category, 'passed'));
                    % Gate record schema 2 and the product's decision, in the
                    % fit file; the longest lp run has one source, the gate.
                    t.verifyEqual(numel(meta.gate.x16.sampler.lp_longest_repeat_run), 4);
                    t.verifyEqual(meta.gate.x16.sampler.lp_frozen_run_min, 10);
                    t.verifyTrue(f.lp_longest_run_equals_gate_record);
                    t.verifyTrue(isfield(meta.gate.x16, 'whatif_not_a_criterion') && isfield(meta.gate.x16, 'mean_not_certified'));
                    t.verifyEqual({meta.decision, meta.decision_reason}, {f.decision, f.decision_reason});
                    % The chain files of this fit, moved beside its recording.
                    t.assertNotEmpty(f.chain_files, sprintf(['fit %d: the chain files were not moved. They are written to the ' ...
                        'engine''s CmdStan folder (HOME/Desktop/PsyRAT_CmdStan of the HOME this MATLAB runs under) and are ' ...
                        'moved by rename, which needs that folder and the run folder on one volume.'], k));
                    cdir = fullfile(dr, 'record', 'chains', sprintf('attempt%02d', k));
                    CJ = jsondecode(fileread(fullfile(cdir, 'chains.json')));
                    t.verifyEqual(numel(CJ.files), 4);
                    for c = 1:numel(CJ.files)
                        info = dir(fullfile(cdir, CJ.files(c).name));
                        t.verifyNumElements(info, 1);
                        t.verifyEqual(info.bytes, CJ.files(c).bytes);
                    end
                    if r == 1 && k == 1
                        t.compareWithChainFiles(fullfile(dr, f.fit_json), cdir, CJ);
                    end
                    fj = fullfile(dr, f.fit_json);
                    fprintf('\n[TestGamma1516DriverLive] analysis 16, reading %s, fit %d (gate 15 %d, gate 16 %d, decision %s):\n', ...
                        reading, k, meta.gate.x15.passed, meta.gate.x16.passed, f.decision);
                    fprintf('  python3 "%s/score_campaign.py" validate-fit "%s"\n', scoring, fj);
                    fprintf('  Rscript "%s/gate_check.R" "%s" "%s/scoring_config.json" "%s"   # exit 0 AGREE, 4 near threshold, 5 tie-sensitive, 2 mismatch\n', ...
                        scoring, fj, scoring, strrep(fj, '.fit.json', '.gate_check.json'));
                    fprintf('  python3 "%s/check_fit_classes.py" "%s" "%s"\n', fx, scoring, fj);
                    fprintf('  python3 "%s/score_campaign.py" seal-ranks "%s" --ledger "%s" --rank-dir "%s"\n', ...
                        scoring, fj, fullfile(t.Root, ['live_ledger_' reading '.jsonl']), fullfile(t.Root, ['ranks_' reading]));
                    fprintf('  chain files: %s (%.0f MB)\n', cdir, sum([CJ.files.bytes]) / 1e6);
                end
                fprintf('  python3 "%s/check_dataset_hash.py" "%s" "%s"   # must print %s\n', fx, scoring, ...
                    fullfile(dr, 'dataset.csv'), Rr.data_sha256);
                if r == 1
                    d16 = dr; R16 = Rr;
                else
                    % Two runs of one specification: the first fits store the
                    % same draws in the same order (the reading changes no fit).
                    Cr = PsyRATGamma1516Driver.compareRuns(d16, dr);
                    t.verifyTrue(Cr.stan_data_equal && Cr.sampler_args_equal, 'two runs of one specification were given different inputs');
                    t.verifyTrue(Cr.stored_draws_equal_in_order, ...
                        ['two runs of one specification do not store the same draws: ' strjoin(Cr.differences, ', ')]);
                end
            end

            % ---- analysis 15, the same dataset and seed: check 2 material ------
            d15 = t.folder('analysis15');
            s15 = base; s15.run_id = 'live-S1-0001-a15-r1'; s15.out_dir = d15; s15.data_sha256 = gr.data_sha256;
            s15.analysis = 15; s15.role = 'check'; s15 = rmfield(s15, 'pilot_of');
            s15.variant = struct('check', struct('design_name', 'S1', 'generating_prior', 'shipped', ...
                'fit_prior', 'shipped', 'fixed_centers', true));
            R15 = PsyRATGamma1516Driver.run(t.writeSpec(s15), seams);
            t.assertEqual(R15.status, 'completed', R15.message);
            t.verifyEqual(R15.data_sha256, R16.data_sha256);
            f = R15.fits{1};
            t.assertNotEmpty(f.fit_json, PsyRATGamma1516DriverHarness.text(f.draws_unavailable_reason));
            meta15 = jsondecode(fileread(fullfile(d15, f.fit_json)));
            t.verifyEqual(numel(meta15.quantities), 106 + 3);
            t.verifyFalse(any([meta15.quantities.in16]));
            t.verifyEqual(meta15.gate.x16.codes, {'not_applicable'});
            % Every draw field of either result is compared; the two that only
            % an analysis-16 result stores by design (the participants' z = 0
            % log residual draws, formed in MATLAB) are named here and listed
            % in C.one_sided_fields, and any other one-sided field fails
            % (review 20261126-204417-8432331169, finding 6).
            C = PsyRATGamma1516Driver.compareRuns(d15, d16, {'er_var_ss1', 'er_var_ss2'});
            fprintf('  draw fields of one result only, by design: %s\n', strjoin(C.one_sided_fields, ', '));
            t.verifyTrue(C.stan_data_equal, 'analyses 15 and 16 were given different Stan data');
            t.verifyTrue(C.sampler_args_equal, 'analyses 15 and 16 were given different sampler arguments');
            t.verifyTrue(C.stored_draws_equal, ['stored draws differ between the first fits: ' strjoin(C.differences, ', ')]);
            fprintf('\n[TestGamma1516DriverLive] check 2 from the recordings: Stan data equal %d, sampler arguments equal %d, first-fit stored draws equal as sorted lists %d and in order %d, over %d fields.\n', ...
                C.stan_data_equal, C.sampler_args_equal, C.stored_draws_equal, C.stored_draws_equal_in_order, numel(C.fields));
            % The first fits of the two runs are one posterior: their gate of
            % analysis 15 must give the same verdict.
            m16 = jsondecode(fileread(fullfile(d16, R16.fits{1}.fit_json)));
            t.verifyEqual(meta15.gate.x15.passed, m16.gate.x15.passed);
            fprintf('  (the fit files of the analysis-15 run are expected to be REJECTED by validate-fit; see the class header)\n');
            fprintf('  run folders: %s\n', t.Root);
        end
    end

    methods
        function d = folder(t, name)
            d = fullfile(t.Root, name);
            mkdir(d);
        end

        function compareWithChainFiles(t, jsonFile, chainDir, CJ)
            % lp__ and every column of the fit file that names a column of the
            % chain files (csv_column), against that column of the files as
            % the bundled reader reads them (mstan.read_stan_csv, the reader
            % of every fit): chain c of the fit file is the c-th file of
            % chains.json, iteration by iteration, exactly. A name that the
            % files do not have, or a column that differs, is reported with
            % the quantity; nothing here stops the test.
            meta = jsondecode(fileread(jsonFile));
            [X, names, SX] = PsyRATGamma1516Driver.readFitFile(jsonFile);
            q = meta.quantities;
            want = cell(0, 2);                     % {fit-file name, column of the chain files}
            for j = 1:numel(q)
                if ~isempty(q(j).csv_column)
                    want(end+1, :) = {q(j).name, q(j).csv_column}; %#ok<AGROW>
                end
            end
            t.verifyEqual(size(want, 1), 36, 'one moderator: 33 sampled hyperparameters and 3 log-likelihood scalars name a column');
            problems = {};
            for c = 1:numel(CJ.files)
                try
                    [~, varNames, samples] = mstan.read_stan_csv(fullfile(chainDir, CJ.files(c).name));
                catch err
                    problems{end+1} = sprintf('chain file %d could not be read: %s', c, err.message); %#ok<AGROW>
                    continue
                end
                if size(samples, 1) ~= size(X, 1)
                    problems{end+1} = sprintf('chain file %d holds %d draws, the fit file %d', c, size(samples, 1), size(X, 1)); %#ok<AGROW>
                    continue
                end
                col = find(strcmp(varNames, 'lp__'), 1);
                if isempty(col) || ~isequal(samples(:, col), SX(:, c, 1))
                    problems{end+1} = sprintf('lp__ of chain %d is not the lp__ of chain file %d', c, c); %#ok<AGROW>
                end
                for j = 1:size(want, 1)
                    col = find(strcmp(varNames, want{j, 2}), 1);
                    if isempty(col)
                        problems{end+1} = sprintf('%s: the chain files have no column %s', want{j, 1}, want{j, 2}); %#ok<AGROW>
                    elseif ~isequal(samples(:, col), X(:, c, strcmp(names, want{j, 1})))
                        problems{end+1} = sprintf('%s: chain %d differs from column %s of chain file %d', ...
                            want{j, 1}, c, want{j, 2}, c); %#ok<AGROW>
                    end
                end
            end
            t.verifyEmpty(problems, strjoin(problems(1:min(10, numel(problems))), ' | '));
            fprintf('\n[TestGamma1516DriverLive] chain files against the fit file: lp__ and %d columns, %d chains, %d problem(s).\n', ...
                size(want, 1), numel(CJ.files), numel(problems));
        end

        function file = writeSpec(~, spec)
            file = fullfile(spec.out_dir, 'run_spec.json');
            fid = fopen(file, 'w');
            fwrite(fid, PsyRATGamma1516Driver.toJson(spec), 'char');
            fclose(fid);
        end
    end
end
