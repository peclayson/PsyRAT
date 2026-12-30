classdef TestGamma1516Driver < PsyRATTestBase
    %TESTGAMMA1516DRIVER The validation driver of Gamma analyses 15/16, without CmdStan.
    %
    % What is real and what is a stand-in. PsyRATGamma1516Driver.run is driven
    % through its documented test seams (fit_fcn in place of psyrat_run,
    % repo_state_fcn in place of the git queries). The stand-in for
    % psyrat_run runs the REAL estimation wrapper, prefit, postfit (with the
    % recording of every fit), finalize, per-draw seam and gate on synthetic
    % results in the production layout; only the engine is a stub, and the
    % gate's VERDICT is scripted where a test needs a run of a given length
    % (tests/helpers/PsyRATGamma1516DriverHarness.m). The generator, the
    % prior sampler and the oracle are the real test helpers.
    %
    % WHERE THE FILES GO. Set the environment variable
    % PSYRAT_G1516_DRIVER_TEST_DIR to a durable folder to keep every run
    % folder of this class (a dated subfolder is made). The tests then print
    % the shell lines that run the Python validator, the dataset-hash helper
    % and the ordered-identity comparison on the files they wrote; set
    % PSYRAT_G1516_SCORING_DIR to the folder of the scoring tools to have the
    % lines complete. Without the first variable a temporary folder is used
    % and removed, and no line is printed. To send evidence of a failure, run
    % the failing method with PSYRAT_G1516_DRIVER_TEST_DIR set and keep the
    % dated folder it names: each run folder holds run_spec.json,
    % run_result.json, check3.json, record/ and result/.
    %
    % HOW LONG IT TAKES, AND WHY. Measured once (2026-11-20, one run of the
    % 24-participant design with one fit of 8,000 draws): 169 s, of which
    % the real gate 51 s, the per-draw seam called again by the driver 42 s,
    % and most of the rest the saves and loads of a 573 MB result (the
    % wrapper's save, the recording, the driver's reading of the saved
    % result for the fit count and for the final fit's draws). All of it
    % grows with the number of draws, and the gate and the seam with the
    % number of participants too. So:
    %   - a test that asserts statuses, decisions and flags, not the files,
    %     uses synthetic results of SmallDraws iterations per chain
    %     (harness option 'DrawsPerChain'); its fit files are marked
    %     draw_count_differs_from_sampler_arguments by the driver;
    %   - a test of the files uses the shipped ladder: the completed run
    %     under each reading (2,000 iterations), the refitted run (2,000 and
    %     4,000), the run with three fits (up to 8,000 per chain: 32,000
    %     draws, the slowest method), the 151-participant role D1 (the only
    %     run in which the extraction works in more than one block), and
    %     the S4 and P5 runs.
    % PSYRAT_G1516_DRIVER_TEST_QUICK=1 makes the three-fit run and the role
    % runs small as well, for a quick pass while something is being changed.
    % It is not a substitute for the class as it stands: with it nothing
    % exercises 32,000 draws, the reference-size design or the block path.
    %
    % No test here calls Python or R: the tests assert in MATLAB what the
    % validator checks, and the printed lines let the same files be checked
    % by the validator itself. Every fit file of this suite is made through
    % test seams and carries not_for_scoring, which the validator rejects
    % before it reads anything else; tests/fixtures/gamma1516_driver/
    % validate_ignoring_test_seams.py runs the validator's remaining checks
    % on such a file (it refuses a file kept out for any other reason and
    % leaves no unmarked copy). The completed-run test is run once per
    % remainder reading, so those lines exist for each reading.

    properties
        Root
        Keep
        Quick       % PSYRAT_G1516_DRIVER_TEST_QUICK=1 (class header)
    end

    properties (Constant)
        % The remainder reading of the tests that are not about the reading.
        % It is named here and passed explicitly; nothing has a default
        % reading (the driver refuses a run without one).
        ReadingOfOtherTests = 'omit'
        % Iterations per chain of the first fit's synthetic result in the
        % tests that are not about the files (class header).
        SmallDraws = 250
    end

    properties (TestParameter)
        % The three readings of "the highest-order remainder" (Spec 5; driver
        % header). The completed-run test writes validator-ready files for
        % each of them.
        Reading = {'omit', 'event_rows', 'difference_from_printed'}
    end

    methods (TestClassSetup)
        function chooseRoot(t)
            base = strtrim(getenv('PSYRAT_G1516_DRIVER_TEST_DIR'));
            t.Keep = ~isempty(base);
            t.Quick = strcmp(strtrim(getenv('PSYRAT_G1516_DRIVER_TEST_QUICK')), '1');
            if t.Keep
                t.Root = fullfile(base, ['unit_' char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'))]);
            else
                t.Root = tempname;
            end
            mkdir(t.Root);
            if ~t.Keep
                root = t.Root;
                t.addTeardown(@() PsyRATGammaRefitHarness.removeDir(root));
            end
        end
    end

    methods (TestMethodSetup)
        function setUpEach(t)
            % The synthetic results need the bundled MatlabStan (mcmc, rdump).
            addpath(genpath(fullfile(t.projectRoot(), 'bundled_dependents', 'MatlabStan-2.15.1.0')));
            for name = {'PSYRAT_GAMMA_DIFFTRT_WALLCAP_SECONDS', 'PSYRAT_GAMMA_DIFFTRT_RECORD_DIR', ...
                    'PSYRAT_GAMMA_DIFFTRT_RECORD_FREE_BYTES', ...
                    'PSYRAT_EMIT_MODEL_FILE', 'PSYRAT_EMIT_DATA_FILE', 'PSYRAT_EMIT_NATIVE_FILE'}
                old = getenv(name{1});
                t.addTeardown(@() setenv(name{1}, old));
                setenv(name{1}, '');
            end
        end
    end

    methods (Test)

        % =================================================================
        % The data hash and the refusal record (datahash.py)
        % =================================================================
        function testDataHashEqualsThePinnedVectors(t)
            % Vector 1 is the test vector of the scoring report (R4, item 1).
            text = PsyRATGamma1516Driver.canonicalText([1 1 2], [1 1 1], [1 2 1], [1 1 1], [0.1234567891 250.0 3.5e-13]);
            t.verifyEqual(text, sprintf(['psyrat-g1516-data/1\n3\n1,1,1,1,1.234568e-01\n' ...
                '1,1,2,1,2.500000e+02\n2,1,1,1,3.500000e-13\n']));
            t.verifyEqual(PsyRATGamma1516Driver.dataHash([1 1 2], [1 1 1], [1 2 1], [1 1 1], [0.1234567891 250.0 3.5e-13]), ...
                '535474cc307e7ce6d7b59064f31358c020a35c0cf037ecc2aa4652f2f807170e');
            % Vector 2 is this unit's own: an integer-valued score, a trial
            % number of two digits, and exponents of three digits and of +20.
            % Python: datahash.data_sha256([1,1,1,2,2],[1,1,2,1,2],[1,2,1,2,2],
            %   [1,1,3,2,10],[5.0,0.000123456749,98765.4321,1.0e-300,7.7777775e+20])
            p = [1 1 1 2 2]; o = [1 1 2 1 2]; e = [1 2 1 2 2]; tr = [1 1 3 2 10];
            y = [5.0 0.000123456749 98765.4321 1.0e-300 7.7777775e+20];
            t.verifyEqual(PsyRATGamma1516Driver.canonicalText(p, o, e, tr, y), sprintf(['psyrat-g1516-data/1\n5\n' ...
                '1,1,1,1,5.000000e+00\n1,1,2,1,1.234567e-04\n1,2,1,3,9.876543e+04\n' ...
                '2,1,2,2,1.000000e-300\n2,2,2,10,7.777778e+20\n']));
            t.verifyEqual(PsyRATGamma1516Driver.dataHash(p, o, e, tr, y), ...
                '245209f58f6fe3457a53deb88d41673293cfd209b34ebbc59fe8ac471fa0fe42');
            % A changed score, a changed index and a changed row order each change the hash.
            h = PsyRATGamma1516Driver.dataHash(p, o, e, tr, y);
            y2 = y; y2(3) = 98765.44;
            t.verifyNotEqual(PsyRATGamma1516Driver.dataHash(p, o, e, tr, y2), h);
            tr2 = tr; tr2(5) = 11;
            t.verifyNotEqual(PsyRATGamma1516Driver.dataHash(p, o, e, tr2, y), h);
            k = [2 1 3 4 5];
            t.verifyNotEqual(PsyRATGamma1516Driver.dataHash(p(k), o(k), e(k), tr(k), y(k)), h);
        end

        function testRefusalRecordIsTheRecordOfTheManifestSchema(t)
            % Python: datahash.refusal_criterion([1.0, 0.0, nan, -2.0]) and
            % refusal_criterion([1.0, 0.0, 3.0, -2.0]).
            r = PsyRATGamma1516Driver.refusalRecord([1.0 0.0 NaN -2.0]);
            t.verifyEqual(r, struct('rule', 'non_finite_score', 'n_scores', 4, 'n_offending', 1, ...
                'first_offending_row', 3, 'first_offending_value', 'NaN'));
            r = PsyRATGamma1516Driver.refusalRecord([1.0 0.0 3.0 -2.0]);
            t.verifyEqual(r, struct('rule', 'non_positive_score', 'n_scores', 4, 'n_offending', 2, ...
                'first_offending_row', 2, 'first_offending_value', '0.000000e+00'));
            t.verifyEmpty(PsyRATGamma1516Driver.refusalRecord([1 2 3]));
            r = PsyRATGamma1516Driver.refusalRecord([1 -Inf]);
            t.verifyEqual(r.first_offending_value, '-Inf');
        end

        function testRefusalRecordRefusesAPositiveScoreBelowRealmin(t)
            % Owner's ruling of 2026-11-27, item 3: a positive score below
            % realmin (the smallest normal double) is refused under its own
            % rule, which comes after non_finite_score and non_positive_score.
            % 8.794368e-322 is the score CmdStan rejected in the failed run.
            % Without the change, the first vector gives no record at all.
            r = PsyRATGamma1516Driver.refusalRecord([1.0 8.794368e-322 3.0 8.794368e-322]);
            t.verifyEqual(r, struct('rule', 'score_below_smallest_normal_double', 'n_scores', 4, 'n_offending', 2, ...
                'first_offending_row', 2, 'first_offending_value', '8.794368e-322'));
            % realmin itself is accepted; half of it is not.
            t.verifyEmpty(PsyRATGamma1516Driver.refusalRecord([1 realmin 3]));
            r = PsyRATGamma1516Driver.refusalRecord([1 realmin / 2 3]);
            t.verifyEqual(r.rule, 'score_below_smallest_normal_double');
            t.verifyEqual(r.first_offending_row, 2);
            % Precedence: a zero beside a subnormal is non_positive_score, and
            % only the zero is counted and located.
            r = PsyRATGamma1516Driver.refusalRecord([1 8.794368e-322 0]);
            t.verifyEqual(r, struct('rule', 'non_positive_score', 'n_scores', 3, 'n_offending', 1, ...
                'first_offending_row', 3, 'first_offending_value', '0.000000e+00'));
            % Precedence: a NaN beside a zero and a subnormal is non_finite_score.
            r = PsyRATGamma1516Driver.refusalRecord([8.794368e-322 0 NaN]);
            t.verifyEqual(r, struct('rule', 'non_finite_score', 'n_scores', 3, 'n_offending', 1, ...
                'first_offending_row', 3, 'first_offending_value', 'NaN'));
        end

        % =================================================================
        % generate
        % =================================================================
        function testGenerateIsByteReproducibleAndItsHashIsThatOfItsRows(t)
            a = t.folder('generate_a');
            b = t.folder('generate_b');
            c = t.folder('generate_c');
            ra = PsyRATGamma1516Driver.generate(PsyRATGamma1516DriverHarness.writeSpec(PsyRATGamma1516DriverHarness.spec(a)));
            rb = PsyRATGamma1516Driver.generate(PsyRATGamma1516DriverHarness.writeSpec(PsyRATGamma1516DriverHarness.spec(b)));
            rc = PsyRATGamma1516Driver.generate(PsyRATGamma1516DriverHarness.writeSpec( ...
                PsyRATGamma1516DriverHarness.spec(c, 'position', 2, 'dataset_id', 'S1-0002')));
            t.assertEqual(ra.status, 'generated', ra.message);
            % The same specification in another folder: the same bytes.
            for name = {'dataset.csv', 'generating_values.json', 'generate_result.json'}
                t.verifyEqual(fileread(fullfile(a, name{1})), fileread(fullfile(b, name{1})), ...
                    [name{1} ' differs between two generations of one specification']);
            end
            % Another position of the phase is another dataset.
            t.verifyNotEqual(rc.data_sha256, ra.data_sha256);
            t.verifyEqual(ra.n_scores, 4800);        % 24 participants, 2 occasions, 50 + 50 trials (Spec 5, S1)
            t.verifyEmpty(ra.refusal);
            % The hash is the hash of the rows of dataset.csv, read back as text.
            C = readtable(fullfile(a, 'dataset.csv'), 'TextType', 'char');
            t.verifyEqual(PsyRATGamma1516Driver.dataHash(C.participant, C.occasion, C.event, C.trial, C.meas), ra.data_sha256);
            G = jsondecode(fileread(fullfile(a, 'generating_values.json')));
            t.verifyTrue(G.values_available, G.values_unavailable_reason);
            t.verifyEqual(G.data_sha256, ra.data_sha256);
            t.verifyEqual(numel(G.values_analysis16.names), numel(G.values_analysis16.values));
            t.printLine(['python3 "%s/check_dataset_hash.py" "%s" "%s"   # must print %s'], ...
                fullfile(t.projectRoot(), 'tests', 'fixtures', 'gamma1516_driver'), t.scoringDir(), ...
                fullfile(a, 'dataset.csv'), ra.data_sha256);
        end

        function testARefusedDatasetYieldsTheRefusalRecord(t)
            a = t.folder('generate_refused');
            seams = struct('alter_table_fcn', @(y) localPlantZero(y, 11));
            r = PsyRATGamma1516Driver.generate(PsyRATGamma1516DriverHarness.writeSpec(PsyRATGamma1516DriverHarness.spec(a)), seams);
            t.verifyEqual(r.status, 'dataset_refused');
            t.verifyEqual(r.refusal.rule, 'non_positive_score');
            t.verifyEqual(r.refusal.n_scores, 4800);
            t.verifyEqual(r.refusal.n_offending, 1);
            t.verifyEqual(r.refusal.first_offending_row, 11);
            t.verifyEqual(r.refusal.first_offending_value, '0.000000e+00');
            J = jsondecode(fileread(fullfile(a, 'generate_result.json')));
            t.verifyEqual(sort(fieldnames(J.refusal)), sort({'rule'; 'n_scores'; 'n_offending'; ...
                'first_offending_row'; 'first_offending_value'}));
            t.verifyEqual(J.test_seams, {'alter_table_fcn'});
            % The third rule (ruling of 2026-11-27, item 3) reaches the same
            % status: a positive score below realmin planted at row 11.
            a2 = t.folder('generate_refused_subnormal');
            r2 = PsyRATGamma1516Driver.generate(PsyRATGamma1516DriverHarness.writeSpec(PsyRATGamma1516DriverHarness.spec(a2)), ...
                struct('alter_table_fcn', @(y) localPlantValue(y, 11, 8.794368e-322)));
            t.verifyEqual(r2.status, 'dataset_refused');
            t.verifyEqual(r2.refusal.rule, 'score_below_smallest_normal_double');
            t.verifyEqual(r2.refusal.first_offending_row, 11);
            t.verifyEqual(r2.refusal.first_offending_value, '8.794368e-322');
            % A RESCALED DATASET (second reviewer, review of d2c3324). With
            % rescale_power10 = -310 at least one score of this fixture is
            % sent below the smallest normal double, or as zero. The
            % generator's flag, set before the rescaling, says accepted; the
            % driver's record, made from the scores that would be sent,
            % decides, and the generating record says in words which of its
            % fields describe the scores before and after the rescaling.
            a3 = t.folder('generate_refused_rescaled');
            r3 = PsyRATGamma1516Driver.generate(PsyRATGamma1516DriverHarness.writeSpec( ...
                PsyRATGamma1516DriverHarness.spec(a3, 'variant', struct('rescale_power10', -310))), struct());
            t.verifyEqual(r3.status, 'dataset_refused');
            t.verifyTrue(any(strcmp(r3.refusal.rule, {'score_below_smallest_normal_double', 'non_positive_score'})), ...
                'A dataset rescaled by 10^-310 is refused by the record of the rescaled scores.');
            G3 = jsondecode(fileread(fullfile(a3, 'generating_values.json')));
            t.verifyTrue(G3.refused, 'The generating record of a rescaled dataset states the refusal of the rescaled scores.');
            t.verifyEqual(G3.rescale_power10, -310);
            t.verifySubstring(G3.values_unavailable_reason, 'refused and data_sha256 are those of the scores after rescaling');
            t.verifySubstring(G3.values_unavailable_reason, 'log_likelihood and score_summary are those of the scores before rescaling');
            % The summary is the generator's, of the scores before rescaling:
            % its smallest score is one the generator accepted, so it is not
            % below the smallest normal double.
            t.verifyGreaterThanOrEqual(G3.score_summary.smallest, realmin);
            original = t.folder('generate_before_rescaling');
            base = PsyRATGamma1516Driver.generate(PsyRATGamma1516DriverHarness.writeSpec( ...
                PsyRATGamma1516DriverHarness.spec(original)));
            t.assertEqual(base.status,'generated',base.message);
            before = jsondecode(fileread(fullfile(original,'generating_values.json')));
            t.verifyEqual(G3.log_likelihood,before.log_likelihood);
            t.verifyEqual(G3.score_summary,before.score_summary);
            rows = readtable(fullfile(a3,'dataset.csv'));
            actual = PsyRATGamma1516Driver.dataHash(rows.participant,rows.occasion, ...
                rows.event,rows.trial,rows.meas);
            t.verifyEqual(G3.data_sha256,actual);
            t.verifyNotEqual(G3.data_sha256,base.data_sha256);
            t.verifySubstring(r3.message,'transmitted scores');
            % run refuses nothing here: it reports the refusal as its status.
            b = t.folder('run_refused');
            spec = PsyRATGamma1516DriverHarness.spec(b, 'data_sha256', r.data_sha256, 'remainder_reading', t.ReadingOfOtherTests);
            seams.repo_state_fcn = @PsyRATGamma1516DriverHarness.cleanRepo;
            seams.fit_fcn = @(varargin) error('test:mustNotFit', 'A refused dataset must not be fitted.');
            R = PsyRATGamma1516Driver.run(PsyRATGamma1516DriverHarness.writeSpec(spec), seams);
            t.verifyEqual(R.status, 'dataset_refused');
            t.verifyEqual(R.refusal.first_offending_row, 11);
            t.verifySubstring(R.message,'transmitted scores');
            % Whether the loader would read the table is recorded for a
            % refused dataset too.
            t.verifyTrue(isstruct(R.loadability) && R.loadability.loadable);
            t.verifyEqual(R.loadability.cell_counts, 4);
            t.verifyTrue(isfile(fullfile(b, 'run_result.json')));
        end

        % =================================================================
        % The fit file: golden example, and a completed run
        % =================================================================
        function testTheWriterReproducesTheGoldenFitFile(t)
            % tests/fixtures/gamma1516_driver/golden.* were written by the
            % REFERENCE writer of the scoring tools (fitfile.write, through
            % make_golden.py) and pass the Python validator and the R
            % cross-check. The MATLAB writer must give the same bytes for the
            % same arrays, and metadata with the same content.
            fx = fullfile(t.projectRoot(), 'tests', 'fixtures', 'gamma1516_driver');
            gold = jsondecode(fileread(fullfile(fx, 'golden.fit.json')));
            Z = PsyRATGammaGateFixture.baseNormal(20261120, 8000, 9);
            col = @(j) reshape(Z(:, j), 2000, 4);
            X = cat(3, 0.6 + 0.05 * col(1), 0.15 + 0.012 * col(2), 0.2 + 0.04 * col(3), -1000 + 5 * col(4), 0.9 + 0.05 * col(5));
            SX = cat(3, -5000 + 3 * col(6), 5000 + 3 * col(7), zeros(2000, 4), 5 * ones(2000, 4));
            names = {'surface.CES.reference.G', 'varcomp.s_o,1', 'varcomp.rho_o', 'loglik.joint', 'surface.reference.sige'};
            classes = {'bounded', 'positive', 'signed', 'signed', 'positive'};
            gated = [true true true true false];
            interval = [false true true false false];
            crit = {'c_rhat', 'c_ess_bulk', 'c_ess_tail', 'c_mcse_abs', 'c_mcse_rel_mean', 'c_mcse_rel_sd', ...
                'c_ess_lower', 'c_ess_upper', 'c_khat'};
            passed = {[1 2 3 4], [1 2 3 5 6 7 8 9], [1 2 3 6 7 8], [1 2 3 6], []};
            q = cell(1, 5);
            for j = 1:5
                x = X(:, :, j);
                c = struct();
                for m = 1:9
                    c.(crit{m}) = 'not_applicable';
                end
                for m = passed{j}
                    c.(crit{m}) = 'passed';
                end
                lo = []; hi = [];
                if interval(j)
                    lo = quantile(x(:), 0.025); hi = quantile(x(:), 0.975);
                end
                outcome = 'not_gated';
                if gated(j), outcome = 'passed'; end
                q{j} = struct('name', names{j}, 'class', classes{j}, 'in15', gated(j), 'in16', gated(j), ...
                    'primary15', false, 'primary16', false, 'generating_value', [], ...
                    'has_printed_interval', interval(j), 'printed_lower', lo, 'printed_upper', hi, ...
                    'structural_constant', [], 'matlab', struct('outcome', outcome, 'not_certified', '', 'criteria', c, ...
                    'values', struct('rhat', [], 'ess_bulk', [], 'ess_tail', [], 'ess_mean', [], 'mcse_mean', [], ...
                    'ess_lower', [], 'ess_upper', [], 'khat', [], 'mean', mean(x(:)), 'sd', std(x(:)))));
            end
            % Gate record schema 2: the frozen-stretch criterion with the
            % longest run per chain, the marks, and the descriptive what-if
            % record, as make_golden.py writes them.
            samp = struct('c_divergent', 'passed', 'c_treedepth', 'passed', 'c_ebfmi', 'passed', 'c_frozen', 'passed', ...
                'lp_longest_repeat_run', {{1, 1, 1, 1}}, 'lp_frozen_run_min', 10);
            marks = struct('count', 0, 'n_khat_high', 0, 'n_khat_unavailable', 0, 'quantities', {{}}, ...
                'count_at_kind', {{0, 0, 0}}, 'n_participant_rows', 0);
            whatif = struct('question', 'format example', 'count', 0, 'quantities', {{}}, 'khat', {{}}, 'reasons', {{}}, ...
                'would_pass', true, 'verdict_would_differ', false);
            g = struct('passed', true, 'codes', {{}}, 'refit_allowed', false, 'sampler', samp, ...
                'mean_not_certified', marks, 'whatif_not_a_criterion', whatif);
            meta = struct('schema', 'psyrat-g1516-fit/1', 'fit_id', 'golden', 'dataset_id', 'golden-dataset', ...
                'data_sha256', '245209f58f6fe3457a53deb88d41673293cfd209b34ebbc59fe8ac471fa0fe42', ...
                'data_sha256_generated', '245209f58f6fe3457a53deb88d41673293cfd209b34ebbc59fe8ac471fa0fe42', ...
                'generating_values', struct('written', false, 'withheld_reason', 'format_example_without_generating_values', ...
                'required_for_ranks', true, 'remainder_reading', []), ...
                'missing_occasions', gold.missing_occasions, 'missing_occasions_configured', gold.missing_occasions_configured, ...
                'decision', 'accept', 'decision_reason', 'gate_passed', 'early_check_passed', true, ...
                'early_check_unavailable', false, ...
                'role', 'S1', 'design', 'one_moderator', 'cell', [], 'stratum', 1, 'run_index', 1, ...
                'seed', 20261120, 'fit_index', 1, 'is_first_fit', true, 'is_refit', false, ...
                'sampler', struct('chains', 4, 'warmup', 1000, 'sampling', 2000, 'max_treedepth', 12));
            meta.quantities = q;
            meta.gate = PsyRATGamma1516Driver.jsonMap('15', g, '16', g);
            meta.elapsed_minutes = 1.5;
            meta.provenance = struct('commit', 'golden', 'matlab_version', 'none', 'cmdstan_version', 'none', 'policy_version', 4);
            t.verifyTrue(any(strcmp(gold.missing_occasions, PsyRATGamma1516Driver.MissingOccasions)));
            out = t.folder('golden_rewritten');
            [jsonFile, sha] = PsyRATGamma1516Driver.writeFitFile(out, meta, X, SX);
            % The binary: byte for byte.
            t.verifyEqual(sha, gold.draws.sha256, 'the draws written by MATLAB are not the bytes of the reference writer');
            t.verifyEqual(sha, PsyRATGamma1516Driver.sha256File(fullfile(fx, 'golden.draws.bin')));
            % The metadata: the same content. Text and flags exactly, numbers
            % to a relative 1e-12 (a quantile and an SD computed in two
            % languages may differ in the last bit).
            mine = jsondecode(fileread(jsonFile));
            problems = localCompareJson(gold, mine, 'meta', {});
            t.verifyEmpty(problems, strjoin(problems, newline));
            % And it reads back as it was written.
            [Xr, namesr, SXr] = PsyRATGamma1516Driver.readFitFile(jsonFile);
            t.verifyEqual(Xr, X);
            t.verifyEqual(SXr, SX);
            t.verifyEqual(namesr, names);
            t.printLine('python3 "%s/score_campaign.py" validate-fit "%s"   # must print: valid: golden', t.scoringDir(), jsonFile);
        end

        function testACompletedRunWritesFilesTheValidatorAccepts(t, Reading)
            [R, dir16, state, before] = t.runS1(['completed_' Reading], {'pass'}, 'Reading', Reading);
            isDiff = strcmp(Reading, 'difference_from_printed');
            counts = struct('omit', [63 72], 'event_rows', [65 74], 'difference_from_printed', [64 73]);
            t.assertEqual(R.status, 'completed', R.message);
            t.verifyFalse(R.check3_failed);
            t.verifyEqual(R.n_fits, 1);
            t.verifyEqual(R.test_seams, {'fit_fcn', 'repo_state_fcn', 'cmdstan_version'});
            J = jsondecode(fileread(fullfile(dir16, 'run_result.json')));
            t.verifyEqual(J.schema, 'psyrat-g1516-result/1');
            t.verifyEqual(J.status, 'completed');
            f = R.fits{1};
            t.assertNotEmpty(f.fit_json, PsyRATGamma1516DriverHarness.text(f.draws_unavailable_reason));
            jsonFile = fullfile(dir16, f.fit_json);
            meta = t.checkFitFile(jsonFile, 2000);
            t.verifyTrue(meta.is_first_fit);
            t.verifyEqual(meta.data_sha256, R.data_sha256);
            t.verifyEqual(meta.role, 'S1');
            t.verifyTrue(meta.gate.x15.passed && meta.gate.x16.passed);
            t.verifyEqual(meta.sampler.warmup, 1000);
            t.verifyEqual(meta.sampler.max_treedepth, 12);

            % GATE RECORD, SCHEMA 2 (policy version 4), as fitfile.py reads it.
            % Everything is the product's record, copied; what is verified
            % here is what the validator recomputes from the file itself.
            qa = meta.quantities;
            outcomes = arrayfun(@(x) x.matlab.outcome, qa, 'UniformOutput', false);
            t.verifyTrue(all(arrayfun(@(x) isfield(x.matlab, 'not_certified') && ischar(x.matlab.not_certified), qa)));
            t.verifyTrue(all(ismember(arrayfun(@(x) x.matlab.not_certified, qa, 'UniformOutput', false), ...
                {'', 'khat_high', 'khat_unavailable'})));
            [~, ~, SXg] = PsyRATGamma1516Driver.readFitFile(jsonFile);
            for a = {'15', '16'}
                ga = meta.gate.(['x' a{1}]);
                t.verifyTrue(all(isfield(ga.sampler, {'c_divergent', 'c_treedepth', 'c_ebfmi', 'c_frozen', ...
                    'lp_longest_repeat_run', 'lp_frozen_run_min'})), a{1});
                t.verifyFalse(any(ismember(PsyRATGamma1516DriverHarness.text(ga.codes), {'khat_high', 'khat_unavailable'})), a{1});
                % The longest run of identical lp__ values per chain: the
                % gate's number equals the count over the file's own lp__.
                runs = reshape(ga.sampler.lp_longest_repeat_run, 1, []);
                if isempty(runs)
                    t.verifyEqual(ga.sampler.c_frozen, 'unavailable', a{1});
                else
                    own = arrayfun(@(c) PsyRATGamma1516Driver.longestRun(SXg(:, c, 1)), 1:size(SXg, 2));
                    t.verifyEqual(runs, own, [a{1} ': the gate''s longest run is not that of the lp__ column of the file']);
                    t.verifyEqual(ga.sampler.lp_frozen_run_min, 10, a{1});
                    t.verifyEqual(strcmp(ga.sampler.c_frozen, 'passed'), all(runs < 10), a{1});
                end
                % The marks: count and names are those of the file's rows of
                % this analysis's gated set in the state mean_not_certified.
                M = ga.mean_not_certified;
                t.verifyTrue(all(isfield(M, {'count', 'n_khat_high', 'n_khat_unavailable', 'quantities', ...
                    'count_at_kind', 'n_participant_rows'})), a{1});
                marked = [qa.(['in' a{1}])]' & strcmp(outcomes, 'mean_not_certified');
                t.verifyEqual(M.count, nnz(marked), a{1});
                listed = M.quantities;
                if isempty(listed), listed = {}; elseif ischar(listed), listed = {listed}; end
                % Both sides as 1-by-n rows: with no marked quantity, {qa(marked).name}
                % is a 0-by-0 cell and the reshaped list a 1-by-0 cell, which
                % verifyEqual treats as different although both are empty.
                t.verifyEqual(sort(reshape(listed, 1, [])), ...
                    sort(reshape({qa(marked).name}, 1, [])), a{1});
                t.verifyEqual(M.n_khat_high + M.n_khat_unavailable, M.count, a{1});
                W = ga.whatif_not_a_criterion;
                t.verifyTrue(all(isfield(W, {'count', 'quantities', 'would_pass', 'verdict_would_differ'})), a{1});
                t.verifyTrue(islogical(W.would_pass) && islogical(W.verdict_would_differ), a{1});
            end
            t.verifyTrue(isequal(f.lp_longest_run_equals_gate_record, true) || isempty(f.lp_longest_run_equals_gate_record));
            % The product's decision after the fit, in the result and in the
            % fit file.
            t.verifyEqual({f.decision, f.decision_reason}, {'accept', 'gate_passed'});
            t.verifyEqual({meta.decision, meta.decision_reason}, {'accept', 'gate_passed'});
            t.verifyTrue(meta.early_check_passed && f.early_check_passed);
            % THE COMPACT COPY of the saved result: verified, on disk with the
            % size and hash the result states, and the original untouched.
            % run_result.json was written BEFORE the copy was made: there the
            % entry says pending. compact_result.json, written after it, is
            % the authority, and names the run_result.json it belongs to.
            t.verifyEqual(J.saved_result.compact.status, 'pending');
            t.verifyFalse(J.saved_result.compact.verified);
            CR = jsondecode(fileread(fullfile(dir16, 'compact_result.json')));
            t.verifyEqual(CR.schema, 'psyrat-g1516-compact/1');
            t.verifyEqual(CR.run_result_sha256, PsyRATGamma1516Driver.sha256File(fullfile(dir16, 'run_result.json')));
            t.verifyEqual([CR.n_originals CR.n_verified], [1 1]);
            t.verifyTrue(R.compact_result.written, R.compact_result.error);
            after = dir(fullfile(dir16, 'compact_result.json'));
            first = dir(fullfile(dir16, 'run_result.json'));
            t.verifyGreaterThanOrEqual(after.datenum, first.datenum, 'compact_result.json was written before run_result.json');
            cp = CR.entries;
            t.verifyEqual({cp.original, cp.kind}, {'result/g1516_result.psyrat', 'saved_result'});
            t.verifyEmpty(cp.fit_index);
            t.verifyTrue(cp.verified, PsyRATGamma1516DriverHarness.text(cp.reason));
            t.verifyEmpty(cp.warning);
            t.verifyEqual(cp.original_sha256, R.saved_result.sha256, 'the copy was not made from the saved result of this run');
            t.verifyEqual(cp.file, 'compact/g1516_result.compact.mat');
            cinfo = dir(fullfile(dir16, cp.file));
            t.assertNumElements(cinfo, 1);
            t.verifyEqual(cinfo.bytes, cp.bytes);
            t.verifyEqual(PsyRATGamma1516Driver.sha256File(fullfile(dir16, cp.file)), cp.sha256);
            t.verifyEqual(cp.original_bytes, R.saved_result.bytes);
            t.verifyLessThan(cp.bytes, cp.original_bytes);
            t.verifyGreaterThan(cp.n_converted, 0);
            t.verifyTrue(isfile(fullfile(dir16, 'result', 'g1516_result.psyrat')), 'the driver deleted the original');
            t.verifyEqual(R.compact_result.entries.sha256, cp.sha256);

            % Primary quantities under the reading of this run (63 and 72, 65
            % and 74, or 64 and 73 with one moderator). Each carries a
            % generating value; all but the remainder the driver forms under
            % 'difference_from_printed' belong to the gated set.
            q = meta.quantities;
            p15 = [q.primary15]; p16 = [q.primary16];
            t.verifyEqual([nnz(p15) nnz(p16)], counts.(Reading));
            derived = strcmp({q.name}, PsyRATGamma1516Driver.DerivedRemainderName);
            t.verifyEqual(nnz(derived), double(isDiff));
            t.verifyEqual(meta.generating_values.remainder_reading, Reading);
            t.verifyTrue(all([q(p16 & ~derived).in16]) && all([q(p15 & ~derived).in15]));
            t.verifyTrue(meta.generating_values.written);
            t.verifyEqual(meta.generating_values.prior_identity_after_fit, 'holds');
            t.verifyTrue(meta.generating_values.residual_contrast_identity.holds, ...
                'the variance row is not the squared residual SD of the seam, draw for draw');
            Xall = PsyRATGamma1516Driver.readFitFile(jsonFile);
            col = @(n) Xall(:, :, strcmp({q.name}, n));
            if isDiff
                % The remainder is the residual difference variance minus the
                % two observation variances, draw for draw; it is not gated.
                t.verifyTrue(q(derived).primary15 && ~q(derived).in15 && ~q(derived).in16);
                t.verifyEqual(q(derived).matlab.outcome, 'not_gated');
                % (a - Q_1) - Q_2 in that order, bit for bit, from the columns
                % as written: what the validator recomputes (fitfile.py).
                t.verifyTrue(isequal(col(PsyRATGamma1516Driver.DerivedRemainderName), ...
                    (col('varcomp.sigma^2_pto,e_delta(0)') - col('varcomp.Q_1(0)')) - col('varcomp.Q_2(0)')));
                % The driver's record of the column is in the fit file too.
                t.assertTrue(isfield(meta, 'derived_remainder'));
                t.verifyEqual(meta.derived_remainder.name, PsyRATGamma1516Driver.DerivedRemainderName);
                dcol = col(PsyRATGamma1516Driver.DerivedRemainderName); acol = col('varcomp.sigma^2_pto,e_delta(0)');
                t.verifyEqual(meta.derived_remainder.largest_cancellation, max(abs(acol(:)) ./ max(abs(dcol(:)), realmin)));
                t.verifyEqual(meta.derived_remainder.largest_cancellation, f.derived_remainder.largest_cancellation);
            else
                t.verifyFalse(isfield(meta, 'derived_remainder'));
                if strcmp(Reading, 'event_rows')
                    t.verifyTrue(all([q(ismember({q.name}, {'varcomp.R_1(0)', 'varcomp.R_2(0)'})).primary15]));
                end
            end
            % Every column says which column of the chain files it copies,
            % or that it copies none: the 33 sampled hyperparameters of a
            % one-moderator design and the three log-likelihood scalars.
            csv = containers.Map();
            for j = 1:numel(q)
                if ~isempty(q(j).csv_column), csv(q(j).name) = q(j).csv_column; end
            end
            t.verifyEqual(double(csv.Count), 36, ['columns that name a column of the chain files: ' strjoin(sort(values(csv)), ' ')]);
            t.verifyEqual({csv('varcomp.s_o,1'), csv('varcomp.s_sigma,2'), csv('varcomp.rho_o'), csv('varcomp.rho_p'), ...
                csv('hyper.cor_id[1,4]'), csv('varcomp.rho_sigma1,sigma2'), csv('varcomp.alpha_2(0)'), ...
                csv('varcomp.logsigma_1(0)'), csv('varcomp.b_dim,2_1'), csv('loglik.joint'), csv('loglik.event2')}, ...
                {'sd_occ.1', 'sd_id.4', 'cor_o', 'cor_id.1.2', 'cor_id.1.4', 'cor_id.3.4', 'b.2', 'b_sigma.1', ...
                'b_dim.2', 'joint_log_lik', 'joint_log_lik_event.2'});
            t.verifyFalse(isKey(csv, 'varcomp.sigma_1(0)') || isKey(csv, 'surface.CES.reference.G'));
            t.verifyTrue(all(arrayfun(@(x) strcmp(x.matlab.order_check, 'verified') || ...
                strncmp(x.matlab.order_check, 'not_reverified:formed', 21), q)));
            % The chain files of the fit were moved beside its recording, and
            % check 3 attributed the capture's recording by its creation time.
            t.verifyEqual(f.chain_files.folder, 'record/chains/attempt01');
            CJ = jsondecode(fileread(fullfile(dir16, 'record', 'chains', 'attempt01', 'chains.json')));
            t.verifyEqual({CJ.files.name}, {'output-1.csv', 'output-2.csv', 'output-3.csv', 'output-4.csv'});
            for c = 1:4
                info = dir(fullfile(dir16, 'record', 'chains', 'attempt01', CJ.files(c).name));
                t.verifyEqual(info.bytes, CJ.files(c).bytes);
            end
            t.verifyEmpty(dir(fullfile(dir16, 'result', 'PsyRAT_CmdStan', 'output-*.csv')));
            C3m = jsondecode(fileread(fullfile(dir16, 'check3.json')));
            % The recording of the Stan data was attributed to the fit by the
            % name its marker carries from the result itself.
            t.verifyEqual(C3m.record_matching, 'by_name');
            t.verifyEqual(C3m.fits.record_matched_by, 'name');
            mk = load(fullfile(dir16, 'record', 'gamma_difftrt_fit_attempt01_0001.done.mat'));
            t.verifyEqual(mk.capture_record_files, {'gamma_difftrt_record_stratum001_0001.mat'});
            t.verifyTrue(mk.result_recorded && mk.complete && mk.chain_files_moved);
            t.verifyEqual(mk.chain_files_folder, fullfile('chains', 'attempt01'));
            t.verifyEmpty(f.chain_files_reason);
            t.verifyEqual(R.cmdstan_folder.resolution, 'not_applicable:fit_fcn_seam');
            % THE TOOLCHAIN. What a synthetic result carries of the evidence is
            % the business of the fixture and of the product's finalize (which
            % writes the fit certificate into the saved result); it is not
            % assumed here. What must hold whatever it carries: the keys
            % exist; a key is null exactly when it is listed as missing and
            % has its warning; a key with a value has text; nothing else.
            keys6 = PsyRATGamma1516Driver.ToolchainKeys;
            t.verifyEqual(fieldnames(J.toolchain)', keys6);
            t.verifyEqual(J.toolchain_evidence.source, 'saved_result');
            listed = J.toolchain_evidence.missing;
            if isempty(listed), listed = {}; elseif ischar(listed), listed = {listed}; end
            t.verifyTrue(all(ismember(listed, keys6)));
            for key = keys6
                value = J.toolchain.(key{1});
                isNull = isempty(value);
                t.verifyEqual(isNull, any(strcmp(listed, key{1})), [key{1} ': null and listed as missing must go together']);
                t.verifyEqual(isNull, any(contains(R.warnings, ['TOOLCHAIN INCOMPLETE: ' key{1} ' is null'])), ...
                    [key{1} ': null and its warning must go together']);
                t.verifyTrue(isNull || (ischar(value) && isrow(value)), key{1});
            end
            if ~isempty(J.toolchain.matlabstan_sha256)
                t.verifyNotEmpty(regexp(J.toolchain.matlabstan_sha256, '^[0-9a-f]{64}$', 'once'), 'the MatlabStan hash is not a SHA-256');
            end
            % One recording of Stan data per fit and no other (a synthetic
            % result must not leave one behind), and it is the recording of
            % the Stan data production built, with its data file.
            t.verifyNumElements(dir(fullfile(dir16, 'record', 'gamma_difftrt_record_stratum001_*.mat')), 1);
            t.verifyEqual(C3m.fits.record_file, 'record/gamma_difftrt_record_stratum001_0001.mat');
            t.verifyTrue(C3m.fits.stan_data_available);
            t.verifyTrue(C3m.data_file.exists);
            t.verifyTrue(f.draws_match_sampler_arguments);
            % A file made through test seams says so at the top level, and the
            % scoring tools reject it for that.
            t.verifyEqual(reshape(meta.not_for_scoring, 1, []), ...
                {'test_seam:fit_fcn', 'test_seam:repo_state_fcn', 'test_seam:cmdstan_version'});
            t.verifyEqual(meta.data_sha256_generated, R.data_sha256);
            t.verifyEqual(meta.spec_role, 'S1');
            t.verifyEmpty(meta.pilot_of);
            t.verifyLessThanOrEqual(f.max_diagnostic_deviation_from_gate_record, PsyRATGamma1516Driver.DiagnosticRelTol);
            t.verifyEqual(f.recording_seconds_before_this_fit, 0);
            t.verifyEqual(f.elapsed_minutes, f.elapsed_minutes_with_recording);
            t.verifyTrue(all(arrayfun(@(x) isnumeric(x.generating_value) && isscalar(x.generating_value) && ...
                isfinite(x.generating_value), q(p16))));
            t.verifyTrue(all(arrayfun(@(x) isempty(x.generating_value), q(~p16))));
            % Every row of the gate's table is one column: for 24 participants
            % and one moderator, 106 gated rows of the gate of analysis 15
            % (gate header, COST, with 65 table rows and 2 direct correlations
            % for an analysis-16 result), 3 ungated residual SDs, and
            % 24 x 6 x 3 participant rows.
            t.verifyEqual(numel(q), 106 + 3 + 24 * 6 * 3 + double(isDiff));   % and the remainder the driver forms
            t.verifyEqual(nnz([q.in15]), 106);
            t.verifyEqual(nnz([q.in16]), 106 + 432);

            % The prior that generated is the prior that was fitted.
            t.verifyTrue(R.prior_identity.before_fit);
            t.verifyEqual(R.prior_identity.after_fit, 'holds');
            % Check 3, bound to the data file.
            C3 = jsondecode(fileread(fullfile(dir16, 'check3.json')));
            t.verifyTrue(C3.passed);
            t.verifyTrue(C3.hash_bound);
            t.verifyEqual(C3.fits.data_sha256_from_stan_data, R.data_sha256);
            t.verifyEqual(C3.data_file.data_sha256_from_data_file, R.data_sha256);
            t.verifyTrue(C3.data_file.equals_reserialized_stan_data);
            % ... and to the bytes the fit's sampler read, hashed by the
            % recording hook when the fit ended (review
            % 20261126-144350-370318522, finding 3), and the seed agrees in
            % every piece of evidence (finding 6). Both are recorded in the
            % fit entry and in the fit file.
            t.verifyTrue(C3.fits.data_bound, PsyRATGamma1516DriverHarness.text(C3.fits.data_bound_reason));
            t.verifyTrue(C3.fits.moderator_design.ok, PsyRATGamma1516DriverHarness.text(C3.fits.moderator_design.reason));
            t.verifyLessThanOrEqual(C3.fits.moderator_design.max_rel_deviation, 1e-9);
            t.verifyTrue(C3.fits.data_file_at_fit_end.available);
            t.verifyEqual(C3.fits.data_file_at_fit_end.sha256, C3.fits.stan_data_reserialized_sha256);
            t.verifyEqual(mk.schema, 4);
            t.verifyEqual(mk.data_file.sha256, C3.fits.data_file_at_fit_end.sha256);
            t.verifyTrue(f.data_binding.bound && meta.data_binding.bound);
            t.verifyEqual(f.data_sha256, R.data_sha256);
            t.verifyTrue(f.seed_check.agrees, PsyRATGamma1516DriverHarness.text(f.seed_check.reason));
            t.verifyTrue(meta.seed_check.agrees);
            t.verifyEqual([meta.seed_check.attempt_record meta.seed_check.capture_args meta.seed_check.capture_recording], ...
                repmat(meta.seed, 1, 3));
            t.verifyTrue(all(meta.seed_check.chains_echo_read) && numel(meta.seed_check.chains_echo_read) == 4);
            t.verifyEqual(state.engine_seeds, meta.seed, 'the engine was not called with the planned seed');
            t.verifyTrue(meta.check3.fit_passed && meta.check3.run_passed);

            % The driver changed neither the saved result nor the global stream
            % nor the environment, and wrote run_result.json last.
            t.verifyEqual(PsyRATGamma1516Driver.sha256File(fullfile(dir16, 'result', 'g1516_result.psyrat')), state.saved_sha);
            t.verifyEqual(R.saved_result.sha256, state.saved_sha);
            t.verifyEqual(rng, before.rng);
            t.verifyEqual(getenv('PSYRAT_GAMMA_DIFFTRT_RECORD_DIR'), '');
            t.verifyEqual(getenv('PSYRAT_GAMMA_DIFFTRT_WALLCAP_SECONDS'), '');
            t.verifyResultIsLast(dir16);
            % The recording of the final fit equals the saved result and was removed.
            t.verifyTrue(f.recording_equals_saved_result);
            t.verifyFalse(isfile(fullfile(dir16, 'record', 'gamma_difftrt_fit_attempt01_0001.mat')));

            % A copy with two chains exchanged: the same values, another
            % order. Sorted lists and printed endpoints cannot tell; the
            % ordered comparison (score_campaign.py identity) can. The copy is
            % written only when the folders are kept (it is there for the
            % printed shell line).
            [X, names, SX] = PsyRATGamma1516Driver.readFitFile(jsonFile);
            Xw = X(:, [2 1 3 4], :); SXw = SX(:, [2 1 3 4], :);
            j = find(strcmp(names, 'varcomp.s_o,1'));
            t.verifyNotEqual(Xw(:, :, j), X(:, :, j));
            t.verifyEqual(sort(reshape(Xw(:, :, j), [], 1)), sort(reshape(X(:, :, j), [], 1)));
            t.verifyNotEqual(SXw(:, :, 1), SX(:, :, 1));
            wrong = fullfile(dir16, 'wrong_order');
            if t.Keep
                mkdir(wrong);
                fid = fopen(fullfile(wrong, [meta.fit_id '.draws.bin']), 'w', 'ieee-le');
                fwrite(fid, Xw, 'float64', 0, 'ieee-le'); fwrite(fid, SXw, 'float64', 0, 'ieee-le'); fclose(fid);
                txt = strrep(fileread(jsonFile), meta.draws.sha256, ...
                    PsyRATGamma1516Driver.sha256File(fullfile(wrong, [meta.fit_id '.draws.bin'])));
                fid = fopen(fullfile(wrong, [meta.fit_id '.fit.json']), 'w'); fwrite(fid, txt, 'char'); fclose(fid);
            end

            % The validator rejects a file with not_for_scoring before it reads
            % anything else, so its other checks reach a file of this suite
            % only through the helper of the fixtures folder, which sets the
            % test-seam reasons aside in a copy it removes again. The primary
            % list of the reading is checked when the configuration given
            % fixes that reading.
            fxDir = fullfile(t.projectRoot(), 'tests', 'fixtures', 'gamma1516_driver');
            t.printLine(['python3 "%s/score_campaign.py" validate-fit "%s"   # reading %s: REJECTED, for the key ' ...
                'not_for_scoring (test seams)'], t.scoringDir(), jsonFile, Reading);
            t.printLine(['python3 "%s/validate_ignoring_test_seams.py" "%s" "%s" --config <a configuration that fixes ' ...
                'remainder_reading %s>   # must print: valid with the test seams set aside'], fxDir, t.scoringDir(), jsonFile, Reading);
            t.printLine('python3 "%s/score_campaign.py" identity "%s" "%s"   # must print SAME_VALUES_DIFFERENT_ORDER', ...
                t.scoringDir(), jsonFile, fullfile(wrong, [meta.fit_id '.fit.json']));
            t.printLine('python3 "%s/check_fit_classes.py" "%s" "%s"   # every name covered once, class as configured', ...
                fullfile(t.projectRoot(), 'tests', 'fixtures', 'gamma1516_driver'), t.scoringDir(), jsonFile);
        end

        % =================================================================
        % Refitted runs
        % =================================================================
        function testARefittedRunKeepsEveryFitApartAndInOrder(t)
            % Fit 1 passes the gate of analysis 15 and fails that of 16 through
            % an allowed criterion; the product refits; fit 2 passes both. The
            % first fit is the fit analysis 15 is scored on (Spec 5), so its
            % draws must exist as a file of their own.
            [R, d, state] = t.runS1('two_fits', {'pass15_fail16_allowed', 'pass'});
            t.assertEqual(R.status, 'completed', R.message);
            t.verifyNumElements(dir(fullfile(d, 'record', 'gamma_difftrt_record_stratum001_*.mat')), 2);
            t.assertEqual(R.n_fits, 2, 'the scripted run was meant to make exactly one refit');
            f1 = R.fits{1}; f2 = R.fits{2};
            t.assertNotEmpty(f1.fit_json, PsyRATGamma1516DriverHarness.text(f1.draws_unavailable_reason));
            t.assertNotEmpty(f2.fit_json, PsyRATGamma1516DriverHarness.text(f2.draws_unavailable_reason));
            m1 = t.checkFitFile(fullfile(d, f1.fit_json), 2000);
            m2 = t.checkFitFile(fullfile(d, f2.fit_json), 4000);
            t.verifyTrue(m1.is_first_fit && ~m1.is_refit && m1.fit_index == 1);
            t.verifyTrue(~m2.is_first_fit && m2.is_refit && m2.fit_index == 2);
            t.verifyEqual([m1.sampler.warmup m1.sampler.sampling], [1000 2000]);
            t.verifyEqual([m2.sampler.warmup m2.sampler.sampling], [2000 4000]);
            t.verifyEqual(m1.seed, m2.seed);                      % one seed for every fit of a run (Spec 3.3)
            % ... and that seed is the seed each ATTEMPT was actually made
            % with, not a copy of the specification's in both files (review
            % 20261126-144350-370318522, findings 11 and 14): the seed the
            % engine double was called with in each fit, recorded by the
            % harness's stub, is the planned seed, and every piece of the
            % fit's own seed evidence agrees with it.
            planned = PsyRATGamma1516DriverHarness.spec('x').seeds.sampler;
            t.verifyEqual(state.engine_seeds, [planned planned], 'an attempt was made with another seed');
            for mk = {m1, m2; f1, f2}
                t.verifyTrue(mk{2}.seed_check.agrees, PsyRATGamma1516DriverHarness.text(mk{2}.seed_check.reason));
                t.verifyEqual([mk{1}.seed_check.attempt_record mk{1}.seed_check.capture_args ...
                    mk{1}.seed_check.capture_recording mk{1}.seed], repmat(planned, 1, 4));
            end
            t.verifyNotEqual(m1.fit_id, m2.fit_id);
            t.verifyNotEqual(m1.draws.sha256, m2.draws.sha256);
            % The gate of each analysis, fit by fit.
            t.verifyTrue(m1.gate.x15.passed);
            t.verifyFalse(m1.gate.x16.passed);
            t.verifyEqual(m1.gate.x16.codes, {'ess_endpoint_low'});
            % The product's decision after each fit is in the fit file too.
            t.verifyEqual({m1.decision, m1.decision_reason, m2.decision, m2.decision_reason}, ...
                {'refit', 'refit_allowed_reasons', 'accept', 'gate_passed'});
            t.verifyTrue(m1.early_check_passed && m2.early_check_passed);
            % The first fit's recording has a verified compact copy; the final
            % fit's recording went, and the saved result has one.
            % (compact_result.json; in run_result.json both are pending.)
            t.verifyEqual(f1.compact.status, 'pending');
            t.verifyFalse(isfield(f2, 'compact'));
            ce = R.compact_result.entries;
            t.verifyTrue(R.compact_result.written, R.compact_result.error);
            t.verifyEqual(sort({ce.original}), {'record/gamma_difftrt_fit_attempt01_0001.mat', 'result/g1516_result.psyrat'});
            t.verifyTrue(all([ce.verified]), PsyRATGamma1516DriverHarness.text({ce.reason}));
            rec = ce(strcmp({ce.kind}, 'recording'));
            t.verifyEqual(rec.fit_index, 1);
            t.verifyEqual(rec.file, 'compact/gamma_difftrt_fit_attempt01_0001.compact.mat');
            t.verifyEqual(rec.original_sha256, PsyRATGamma1516Driver.sha256File(fullfile(d, rec.original)));
            CR = jsondecode(fileread(fullfile(d, 'compact_result.json')));
            t.verifyEqual([CR.n_originals CR.n_verified], [2 2]);
            t.verifyEqual(numel(CR.entries), 2);
            t.verifyTrue(isfile(fullfile(d, 'record', 'gamma_difftrt_fit_attempt01_0001.mat')), 'the driver deleted an original');
            t.verifyTrue(m1.gate.x16.refit_allowed);
            t.verifyTrue(m2.gate.x15.passed && m2.gate.x16.passed);
            t.verifyEqual(f1.decision, 'refit');
            t.verifyEqual(f2.decision, 'accept');
            t.verifyLessThanOrEqual(f1.elapsed_minutes, f2.elapsed_minutes);
            % The time the first fit's recording took is taken out of the
            % second fit's elapsed time, and both numbers are kept.
            t.verifyGreaterThan(f2.recording_seconds_before_this_fit, 0);
            t.verifyEqual(f2.recording_seconds_before_this_fit, f1.recording_save_seconds);
            t.verifyEqual(f2.elapsed_minutes, f2.elapsed_minutes_with_recording - f1.recording_save_seconds / 60, 'AbsTol', 1e-9);
            t.verifyEqual(m2.elapsed_minutes, f2.elapsed_minutes, 'AbsTol', 1e-12);
            % Consistent with the history the product saved: the same number
            % of fits, the same counts, and for each fit the names of the
            % gate's own table.
            L = load(fullfile(d, 'result', 'g1516_result.psyrat'), '-mat');
            H = L.psyrat_data.rel.out.conv.gamma_difftrt_refit;
            t.verifyEqual(H.n_fits, 2);
            for k = 1:2
                T = H.attempts(k).gate.strata(1).quantities;
                mk = {m1, m2};
                fromGate = setdiff({mk{k}.quantities.name}, {PsyRATGamma1516Driver.DerivedRemainderName});
                t.verifyEqual(sort(fromGate), sort(reshape(T.name, 1, [])));
                t.verifyEqual(H.attempts(k).num_samples, mk{k}.sampler.sampling);
            end
            % The first fit's recording is the only stored copy of its draws
            % and stays; the final fit's duplicated the saved result and went.
            t.verifyTrue(isfile(fullfile(d, 'record', 'gamma_difftrt_fit_attempt01_0001.mat')));
            t.verifyFalse(isfile(fullfile(d, 'record', 'gamma_difftrt_fit_attempt02_0001.mat')));
            % The chain files of BOTH fits exist, each beside its recording,
            % although the engine wrote them under the same names.
            for k = 1:2
                CJ = jsondecode(fileread(fullfile(d, 'record', 'chains', sprintf('attempt%02d', k), 'chains.json')));
                t.verifyEqual(CJ.attempt, k);
                t.verifyEqual(numel(CJ.files), 4);
                t.verifyTrue(isfile(fullfile(d, 'record', 'chains', sprintf('attempt%02d', k), 'output-3.csv')));
            end
            % Check 3 was made for both fits.
            C3 = jsondecode(fileread(fullfile(d, 'check3.json')));
            t.verifyEqual(numel(C3.fits), 2);
            t.verifyTrue(C3.passed);
            t.verifyResultIsLast(d);
        end

        function testARunStopsAfterTwoRefitsAndIsStillRecorded(t)
            % At the shipped ladder: 2,000, 4,000 and 8,000 iterations in four
            % chains. The slowest method of the class, and the only one that
            % takes a result of 32,000 draws through the driver.
            ladderOptions = t.ladder();
            [R, d] = t.runS1('three_fits', {'fail_allowed', 'fail_allowed', 'fail_allowed'}, ladderOptions{:});
            t.assertEqual(R.status, 'completed', R.message);    % the early check passed, so the result is saved (Spec 3.3)
            t.assertEqual(R.n_fits, 3);
            t.verifyEqual(cellfun(@(f) f.decision, R.fits, 'UniformOutput', false), {'refit', 'refit', 'stop'});
            t.verifyEqual(R.fits{3}.decision_reason, 'refit_limit_reached');
            t.verifyEqual(cellfun(@(f) f.num_samples, R.fits), [2000 4000 8000]);
            t.verifyTrue(all(cellfun(@(f) f.on_ladder, R.fits)));
            for k = 1:3
                t.verifyNotEmpty(R.fits{k}.fit_json, sprintf('fit %d: %s', k, PsyRATGamma1516DriverHarness.text(R.fits{k}.draws_unavailable_reason)));
            end
            t.verifyResultIsLast(d);
        end

        % =================================================================
        % Every status has its trigger, and run_result.json is always written
        % =================================================================
        function testEveryStatusIsProducedByItsTrigger(t)
            % chain_failed and wall_cap: the engine raises the product's
            % identifiers in the first fit. Nothing is saved.
            [R, d] = t.runS1('status_chain_failed', {'error:psyrat:gammaDiffTrt:chainFailed'});
            t.verifyEqual(R.status, 'chain_failed', R.message);
            t.verifyEqual(R.n_fits, 0);
            t.verifyFalse(isfile(fullfile(d, 'result', 'g1516_result.psyrat')));
            t.verifyResultIsLast(d);
            [R, d] = t.runS1('status_wall_cap', {'error:psyrat:gammaDiffTrt:wallCap'});
            t.verifyEqual(R.status, 'wall_cap', R.message);
            t.verifyResultIsLast(d);
            % A chain that fails in the REFIT: the first fit is still on record.
            sm = t.small();
            [R, d] = t.runS1('status_chain_failed_in_refit', {'fail_allowed', 'error:psyrat:gammaDiffTrt:chainFailed'}, sm{:});
            t.verifyEqual(R.status, 'chain_failed', R.message);
            t.verifyEqual(R.n_fits, 1);
            t.verifyNotEmpty(R.fits{1}.fit_json, PsyRATGamma1516DriverHarness.text(R.fits{1}.draws_unavailable_reason));
            t.verifyResultIsLast(d);
            % early_check_failed: the gate passes, the early check of every fit
            % fails, the product refits twice and then raises
            % psyrat:modelDidNotConverge. All three fits are on record.
            [R, d] = t.runS1('status_early_check', {'pass', 'pass', 'pass'}, 'Early', [false false false], sm{:});
            t.verifyEqual(R.status, 'early_check_failed', R.message);
            t.verifyEqual(R.n_fits, 3);
            t.verifyFalse(isfile(fullfile(d, 'result', 'g1516_result.psyrat')));
            t.verifyEqual(cellfun(@(f) f.early_check_passed, R.fits), [false false false]);
            t.verifyResultIsLast(d);
            % driver_error: any other error of the toolbox call ...
            d = t.folder('status_other_error');
            [spec, seams] = t.specWithHash(d, {'pass'});
            seams.fit_fcn = @(varargin) error('test:boom', 'An error the driver does not know.');
            R = PsyRATGamma1516Driver.run(PsyRATGamma1516DriverHarness.writeSpec(spec), seams);
            t.verifyEqual(R.status, 'driver_error');
            t.verifySubstring(R.message, 'test:boom');
            t.verifyResultIsLast(d);
            % ... and an error in the driver's own path.
            d = t.folder('status_driver_error');
            [spec, seams] = t.specWithHash(d, {'pass'});
            seams.repo_state_fcn = @(root) error('test:driver', 'An error inside the driver.');
            R = PsyRATGamma1516Driver.run(PsyRATGamma1516DriverHarness.writeSpec(spec), seams);
            t.verifyEqual(R.status, 'driver_error');
            t.verifySubstring(R.message, 'checking the worktree');
            t.verifyResultIsLast(d);
            % refused_to_run: a specification the driver cannot accept.
            d = t.folder('status_refused');
            spec = PsyRATGamma1516DriverHarness.spec(d, 'data_sha256', repmat('0', 1, 64));
            spec.seeds = struct('sampler', 4711);              % no generator seed
            R = PsyRATGamma1516Driver.run(PsyRATGamma1516DriverHarness.writeSpec(spec), ...
                struct('repo_state_fcn', @PsyRATGamma1516DriverHarness.cleanRepo));
            t.verifyEqual(R.status, 'refused_to_run');
            t.verifySubstring(R.message, 'seeds.generator');
            t.verifyResultIsLast(d);
        end

        function testGeneratorTablePinCatchesChangedModeratorBeforeFitting(t)
            [spec,seams] = t.specWithHash(t.folder('generator_table_mismatch'),{'pass'});
            [data,truth] = PsyRATGamma1516Generator.campaignDataset(spec.seeds.generator,spec.phase, ...
                'S1',spec.position,PsyRATGamma1516Prior.shippedSpec());
            t.assertEqual(PsyRATGamma1516Driver.dataHash(truth.index.p,truth.index.o,truth.index.e, ...
                truth.index.t,data.meas),spec.data_sha256);
            changed = data;
            changed.dim1(strcmp(data.id,data.id{1})) = changed.dim1(1) + 1;
            spec.expected_generator_table_sha256 = PsyRATGamma1516Generator.tableHash(changed);
            t.assertNotEqual(spec.expected_generator_table_sha256,truth.tableSha256);
            r = PsyRATGamma1516Driver.run(PsyRATGamma1516DriverHarness.writeSpec(spec),seams);
            t.verifyEqual(r.status,'refused_to_run');
            t.verifyFalse(r.generation_binding.verified);
            t.verifyEqual(r.generation_binding.data_sha256,spec.data_sha256);
            t.verifyEqual(r.generation_binding.generator_table_sha256,truth.tableSha256);
            state = PsyRATGamma1516DriverHarness.state();
            t.verifyEqual(state.fit_calls,0);
            spec.out_dir = t.folder('generator_table_matched');
            spec.expected_generator_table_sha256 = truth.tableSha256;
            r = PsyRATGamma1516Driver.run(PsyRATGamma1516DriverHarness.writeSpec(spec),seams);
            t.verifyEqual(r.status,'completed',r.message);
            stored = jsondecode(fileread(fullfile(spec.out_dir,'run_result.json')));
            t.verifyEqual(stored.generation_binding.verified,true);
            t.verifyEqual(stored.generation_binding.expected_generator_table_sha256,truth.tableSha256);
        end

        function testAHashMismatchRefusesToRun(t)
            d = t.folder('hash_mismatch');
            [spec, seams] = t.specWithHash(d, {'pass'});
            spec.data_sha256 = [spec.data_sha256(1:63) char(mod(spec.data_sha256(64) - 47, 10) + 48)];   % last digit changed
            if ~all(ismember(spec.data_sha256, '0123456789abcdef')), spec.data_sha256(64) = '0'; end
            R = PsyRATGamma1516Driver.run(PsyRATGamma1516DriverHarness.writeSpec(spec), seams);
            t.verifyEqual(R.status, 'refused_to_run');
            t.verifySubstring(R.message, 'not the dataset of the manifest');
            hs = PsyRATGamma1516DriverHarness.state();
            t.verifyEqual(hs.fit_calls, 0, 'nothing may be fitted after a refusal');
            t.verifyFalse(isfolder(fullfile(d, 'record')));
        end

        function testAWrongHeadOrADirtyWorktreeRefusesToRun(t)
            % Through the seam: the repository itself is not touched.
            cases = {struct('head', 'otherhead', 'dirty', false, 'detail', '', 'toolbox_under_root', true), 'expects'; ...
                struct('head', 'testhead', 'dirty', true, 'detail', '1 path(s), first: M psyrat_run.m', 'toolbox_under_root', true), 'uncommitted'; ...
                struct('head', 'testhead', 'dirty', false, 'detail', 'elsewhere', 'toolbox_under_root', false), 'not the one under worktree_root'};
            for k = 1:size(cases, 1)
                d = t.folder(sprintf('worktree_%d', k));
                [spec, seams] = t.specWithHash(d, {'pass'});
                state = cases{k, 1};
                seams.repo_state_fcn = @(root) state;
                R = PsyRATGamma1516Driver.run(PsyRATGamma1516DriverHarness.writeSpec(spec), seams);
                t.verifyEqual(R.status, 'refused_to_run');
                t.verifySubstring(R.message, cases{k, 2});
                hs = PsyRATGamma1516DriverHarness.state();
                t.verifyEqual(hs.fit_calls, 0);
            end
        end

        function testARunFolderIsUsedOnce(t)
            sm = t.small();
            [R, d] = t.runS1('used_once', {'pass'}, sm{:});
            t.assertEqual(R.status, 'completed', R.message);
            first = fileread(fullfile(d, 'run_result.json'));
            [spec, seams] = t.specWithHash(d, {'pass'}, false);
            R2 = PsyRATGamma1516Driver.run(fullfile(d, 'run_spec.json'), seams);
            t.verifyEqual(R2.status, 'refused_to_run');
            t.verifySubstring(R2.message, 'used once');
            t.verifyEqual(fileread(fullfile(d, 'run_result.json')), first, 'the result of the earlier run was overwritten');
            t.verifyEqual(spec.out_dir, d);
        end

        function testAFailedCheck3IsAStatusAndKeepsTheFilesOutOfScoring(t)
            sm = t.small();
            [R, d] = t.runS1('check3_fails', {'pass'}, 'CorruptStanData', true, sm{:});
            t.verifyEqual(R.status, 'check3_failed', R.message);
            t.verifyTrue(R.check3_failed);
            t.verifyEqual(R.status_before_check3, 'completed');
            C3 = jsondecode(fileread(fullfile(d, 'check3.json')));
            t.verifyFalse(C3.passed);
            t.verifyFalse(C3.hash_bound);
            t.verifyFalse(C3.fits.scores_equal_to_seven_digits);
            t.verifyTrue(C3.fits.rows_equal);
            t.verifyNotEqual(C3.fits.data_sha256_from_stan_data, R.data_sha256);
            t.verifyNotEqual(C3.data_file.data_sha256_from_data_file, R.data_sha256);
            t.verifyTrue(any(contains(R.warnings, 'CHECK 3 FAILED')));
            f = R.fits{1};
            t.assertNotEmpty(f.fit_json, PsyRATGamma1516DriverHarness.text(f.draws_unavailable_reason));
            t.verifyFalse(f.generating_values_written);
            t.verifyEqual(f.generating_values_withheld_reason, 'check3_not_passed');
            meta = jsondecode(fileread(fullfile(d, f.fit_json)));
            t.verifyTrue(any(strcmp(meta.not_for_scoring, 'check3_not_passed')));
            t.verifyFalse(any([meta.quantities.primary16]));
            % The hash filed with the fit is that of the data the fit was
            % given, not the generator's.
            t.verifyEqual(meta.data_sha256, C3.fits.data_sha256_from_stan_data);
            t.verifyEqual(meta.data_sha256_generated, R.data_sha256);
            t.verifyResultIsLast(d);

            % check3_failed takes the place of 'completed' ONLY. A run that
            % ended otherwise keeps the status that says how it ended (here a
            % chain that failed in the refit), and check 3 is the flag.
            [R, d] = t.runS1('check3_fails_and_chain_fails', {'fail_allowed', 'error:psyrat:gammaDiffTrt:chainFailed'}, ...
                'CorruptStanData', true, sm{:});
            t.verifyEqual(R.status, 'chain_failed', R.message);
            t.verifyTrue(R.check3_failed);
            t.verifyEqual(R.status_before_check3, 'chain_failed');
            t.assertEqual(R.n_fits, 1);
            f = R.fits{1};
            t.assertNotEmpty(f.fit_json, PsyRATGamma1516DriverHarness.text(f.draws_unavailable_reason));
            meta = jsondecode(fileread(fullfile(d, f.fit_json)));
            t.verifyTrue(any(strcmp(meta.not_for_scoring, 'check3_not_passed')));
            t.verifyFalse(any([meta.quantities.primary16]));
            t.verifyResultIsLast(d);
        end

        function testExchangedEventsYieldNoGeneratingValue(t)
            % The two event indicators exchanged: still a one-to-one
            % correspondence, so check 3 passes as the specification words it,
            % but every event-specific generating value would sit on the wrong
            % event. None is written.
            sm = t.small();
            [R, d] = t.runS1('events_exchanged', {'pass'}, 'SwapEvents', true, sm{:});
            C3 = jsondecode(fileread(fullfile(d, 'check3.json')));
            t.verifyTrue(C3.fits.event_one_to_one);
            t.verifyFalse(C3.fits.event_identical);
            t.verifyTrue(C3.fits.participant_identical);
            t.verifyTrue(C3.passed);
            t.verifyFalse(C3.hash_bound);
            t.verifyEqual(R.status, 'completed', R.message);
            f = R.fits{1};
            t.assertNotEmpty(f.fit_json, PsyRATGamma1516DriverHarness.text(f.draws_unavailable_reason));
            t.verifyFalse(f.generating_values_written);
            t.verifyEqual(f.generating_values_withheld_reason, 'participant_or_event_indices_not_identical');
            meta = jsondecode(fileread(fullfile(d, f.fit_json)));
            t.verifyFalse(any([meta.quantities.primary15]) || any([meta.quantities.primary16]));
            t.verifyFalse(meta.generating_values.written);
        end

        function testAFittedPriorThatIsNotTheGeneratingPriorYieldsNoGeneratingValue(t)
            % The fixed centers are lost on the way to the builder. The
            % product then derives the centers from the data and transmits
            % those; the synthetic result records what was transmitted. Ranks
            % against the generating prior would be wrong, so no fit of the
            % run may carry a primary flag or a generating value.
            sm = t.small();
            [R, d] = t.runS1('prior_not_fitted', {'pass15_fail16_allowed', 'pass'}, 'DropFixedCenters', true, sm{:});
            t.assertEqual(R.n_fits, 2);
            t.verifyTrue(R.prior_identity.before_fit);           % what the driver handed over was right
            t.verifyEqual(R.prior_identity.after_fit, 'does_not_hold');
            t.verifyEqual(R.prior_identity.after_fit_by_fit, {'does_not_hold', 'does_not_hold'});
            for k = 1:2
                f = R.fits{k};
                t.assertNotEmpty(f.fit_json, PsyRATGamma1516DriverHarness.text(f.draws_unavailable_reason));
                t.verifyFalse(f.prior_identity_after_fit.ok);
                t.verifyNotEqual(f.prior_identity_after_fit.transmitted_centers, PsyRATGamma1516Prior.fixedCenters());
                t.verifyFalse(f.generating_values_written);
                t.verifySubstring(f.generating_values_withheld_reason, 'fitted_prior_is_not_the_generating_prior');
                meta = jsondecode(fileread(fullfile(d, f.fit_json)));
                t.verifyFalse(any([meta.quantities.primary15]) || any([meta.quantities.primary16]));
                t.verifyTrue(all(arrayfun(@(x) isempty(x.generating_value), meta.quantities)));
                t.verifyFalse(meta.generating_values.written);
                t.verifySubstring(meta.generating_values.withheld_reason, 'fitted_prior_is_not_the_generating_prior');
            end
            t.verifyTrue(any(contains(R.warnings, 'NO GENERATING VALUE WAS WRITTEN')));
        end

        function testADamagedMarkerCostsOneFitAndNotTheRun(t)
            % The marker of the first fit's recording is unreadable. That fit
            % has no files and a reason; the second fit is processed.
            damage = @(recordDir) localWriteGarbage(fullfile(recordDir, 'gamma_difftrt_fit_attempt01_0001.done.mat'));
            sm = t.small();
            [R, d] = t.runS1('damaged_marker', {'fail_allowed', 'pass'}, 'AfterFit', damage, sm{:});
            t.verifyEqual(R.status, 'completed', R.message);
            t.assertEqual(R.n_fits, 2);
            t.verifyEmpty(R.fits{1}.fit_json);
            t.verifySubstring(R.fits{1}.draws_unavailable_reason, 'fit_not_recorded');
            t.verifyNotEmpty(R.fits{2}.fit_json, PsyRATGamma1516DriverHarness.text(R.fits{2}.draws_unavailable_reason));
            % The first fit's recording time is unknown, so the second fit's
            % elapsed time is marked as an upper bound.
            t.verifyTrue(R.fits{2}.elapsed_is_upper_bound);
            % The second fit's marker names its recording. The first fit's
            % marker cannot be read, so it names none and gives no time: the
            % one recording that is left is attributed by its counter, and
            % check3.json says so.
            t.verifyEqual(R.check3.record_matching, 'mixed');
            C3 = jsondecode(fileread(fullfile(d, 'check3.json')));
            t.verifyEqual(reshape(C3.record_matched_by, 1, []), {'counter', 'name'});
            t.verifyTrue(any(contains(localNotes(C3), 'fit 1: its marker names no recording of Stan data and the times are not all known')), ...
                strjoin(localNotes(C3), ' | '));
            % One entry per fit, and a fit that could not be read is unknown.
            t.verifyEqual(R.prior_identity.after_fit_by_fit, {'unknown', 'holds'});
            t.verifyEqual(R.prior_identity.after_fit, 'unknown');
            t.verifyResultIsLast(d);
        end

        function testARecordingOfStanDataThatIsNoFitsIsNeverTakenForOne(t)
            % The capture's recordings carry a counter and a creation time,
            % not the number of the fit; what ties one to its fit is the name
            % the capture stored in the result, which the marker carries.
            % [The defect of 2026-11-20: the test harness itself left a stray
            % recording in the folder, created first, and it was attributed
            % to fit 1 by its time.] A stray recording here is a copy of the
            % fit's own under the next counter.
            stray = @(recordDir) copyfile(fullfile(recordDir, 'gamma_difftrt_record_stratum001_0001.mat'), ...
                fullfile(recordDir, 'gamma_difftrt_record_stratum001_0002.mat'));
            sm = t.small();
            notesOf = @(folder) localNotes(jsondecode(fileread(fullfile(folder, 'check3.json'))));

            % 1. BY NAME: the stray file is not used, and check3.json names it.
            [R, d] = t.runS1('stray_by_name', {'pass'}, 'AfterFit', stray, sm{:});
            t.verifyEqual(R.status, 'completed', R.message);
            t.verifyEqual(R.check3.record_matching, 'by_name');
            C3 = jsondecode(fileread(fullfile(d, 'check3.json')));
            t.verifyEqual(C3.fits.record_file, 'record/gamma_difftrt_record_stratum001_0001.mat');
            t.verifyTrue(any(contains(notesOf(d), '1 recording(s) of Stan data in the record folder belong to no fit')), ...
                strjoin(notesOf(d), ' | '));

            % 2. NO NAME IN THE MARKER, one recording: the fallback to the
            % creation time, which check3.json states.
            [R, d] = t.runS1('no_name', {'pass'}, 'NoRecordNames', true, sm{:});
            t.verifyEqual(R.status, 'completed', R.message);
            t.verifyEqual(R.check3.record_matching, 'by_creation_time');
            t.verifyTrue(any(contains(notesOf(d), 'fit 1: its marker names no recording of Stan data; gamma_difftrt_record_stratum001_0001.mat was attributed')), ...
                strjoin(notesOf(d), ' | '));

            % 3. NO NAME AND A STRAY FILE: two recordings in the interval of
            % the only fit. The times cannot say which the fit was given, so
            % neither is used and check 3 fails; the first is not picked.
            [R, d] = t.runS1('stray_no_name', {'pass'}, 'NoRecordNames', true, 'AfterFit', stray, sm{:});
            t.verifyEqual(R.status, 'check3_failed', R.message);
            t.verifyTrue(R.check3_failed);
            C3 = jsondecode(fileread(fullfile(d, 'check3.json')));
            t.verifyFalse(C3.passed);
            t.verifyEqual(C3.record_matching, 'not_possible');
            t.verifyEmpty(C3.fits);
            t.verifyTrue(any(contains(notesOf(d), '2 recordings were created in its interval')), strjoin(notesOf(d), ' | '));
            f = R.fits{1};
            t.assertNotEmpty(f.fit_json, PsyRATGamma1516DriverHarness.text(f.draws_unavailable_reason));
            t.verifyFalse(f.generating_values_written);
            meta = jsondecode(fileread(fullfile(d, f.fit_json)));
            t.verifyTrue(any(strcmp(meta.not_for_scoring, 'check3_not_passed')));
        end

        function testARecordingThatSaysAnotherFitNumberIsNotUsed(t)
            % The recording under the name of fit 1 says that it is fit 2 (its
            % own record is changed after the run; the marker still says 1).
            % The driver reads recording k only as the recording of fit k:
            % fit 1 gets no fit file and a named reason, and the saved result
            % is not taken in its place. Fit 2 is unaffected.
            sm = t.small();
            [R, d] = t.runS1('attempt_mismatch', {'fail_allowed', 'pass'}, 'AfterFit', @(recordDir) localSetAttempt(recordDir, 1, 2), sm{:});
            t.assertEqual(R.n_fits, 2, R.message);
            t.verifyEmpty(R.fits{1}.fit_json);
            t.verifySubstring(PsyRATGamma1516DriverHarness.text(R.fits{1}.draws_unavailable_reason), ...
                'recording_attempt_mismatch:the_recording_says_2_and_its_marker_1');
            t.verifyFalse(isfile(fullfile(d, 'fits', 'S1-0001-r1.fit1.fit.json')));
            t.verifyNotEmpty(R.fits{2}.fit_json, PsyRATGamma1516DriverHarness.text(R.fits{2}.draws_unavailable_reason));
            t.verifyResultIsLast(d);
        end

        function testANamedRecordingThatIsMissingIsNotReplacedByAGuess(t)
            % The marker of the fit names the recording of its Stan data, and
            % that file is gone. Nothing else is taken for it: check 3 is not
            % made for the fit, says why, and fails.
            gone = @(recordDir) delete(fullfile(recordDir, 'gamma_difftrt_record_stratum001_0001.mat'));
            sm = t.small();
            [R, d] = t.runS1('named_recording_missing', {'pass'}, 'AfterFit', gone, sm{:});
            t.verifyEqual(R.status, 'check3_failed', R.message);
            t.verifyEqual(R.check3.record_matching, 'not_possible');
            C3 = jsondecode(fileread(fullfile(d, 'check3.json')));
            t.verifyEqual(PsyRATGamma1516DriverHarness.text(C3.record_matched_by), 'named_recording_not_usable');
            t.verifyTrue(any(contains(localNotes(C3), ...
                'fit 1: its marker names the recording gamma_difftrt_record_stratum001_0001.mat, which is not in the record folder')), ...
                strjoin(localNotes(C3), ' | '));
            meta = jsondecode(fileread(fullfile(d, R.fits{1}.fit_json)));
            t.verifyTrue(any(strcmp(meta.not_for_scoring, 'check3_not_passed')));
        end

        function testACheck3FailureOfOneFitKeepsEveryFitOfTheRunOutOfScoring(t)
            % Review 20261126-144350-370318522, finding 4. The first fit's
            % recording of its Stan data is gone after the run, so check 3
            % cannot be made for it and fails FOR THE RUN; the refit's check
            % passes on its own. Every fit file of the run is then kept out
            % of the scoring and carries no generating value; each fit's own
            % check stays in its entry. FAILS WITHOUT THE FIX: the refit's
            % file was eligible, with primary flags and generating values.
            gone = @(recordDir) delete(fullfile(recordDir, 'gamma_difftrt_record_stratum001_0001.mat'));
            sm = t.small();
            [R, d] = t.runS1('check3_one_fit', {'pass15_fail16_allowed', 'pass'}, 'AfterFit', gone, sm{:});
            t.verifyEqual(R.status, 'check3_failed', R.message);
            t.assertEqual(R.n_fits, 2);
            C3 = jsondecode(fileread(fullfile(d, 'check3.json')));
            t.verifyFalse(C3.passed);
            t.verifyEqual(cellfun(@(f) f.check3_passed, R.fits), [false true], 'the fits'' own checks are kept');
            for k = 1:2
                f = R.fits{k};
                t.assertNotEmpty(f.fit_json, PsyRATGamma1516DriverHarness.text(f.draws_unavailable_reason));
                t.verifyFalse(f.check3_run_passed, sprintf('fit %d', k));
                t.verifyFalse(f.generating_values_written, sprintf('fit %d', k));
                meta = jsondecode(fileread(fullfile(d, f.fit_json)));
                t.verifyFalse(any([meta.quantities.primary15]) || any([meta.quantities.primary16]), sprintf('fit %d', k));
                t.verifyTrue(all(arrayfun(@(x) isempty(x.generating_value), meta.quantities)), sprintf('fit %d', k));
                t.verifyFalse(meta.check3.run_passed);
            end
            m1 = jsondecode(fileread(fullfile(d, R.fits{1}.fit_json)));
            m2 = jsondecode(fileread(fullfile(d, R.fits{2}.fit_json)));
            t.verifyTrue(any(strcmp(m1.not_for_scoring, 'check3_not_passed')));
            t.verifyTrue(any(strcmp(m2.not_for_scoring, 'check3_not_passed_for_the_run')), ...
                PsyRATGamma1516DriverHarness.text(m2.not_for_scoring));
            t.verifyEqual(R.fits{2}.generating_values_withheld_reason, 'check3_not_passed_for_the_run');
            t.verifyTrue(m2.check3.fit_passed);
            t.verifyResultIsLast(d);
        end

        function testASeedOtherThanThePlannedOneKeepsTheFitOutOfScoring(t)
            % Review 20261126-144350-370318522, findings 6, 11 and 14. Three
            % runs, each with one piece of the seed evidence wrong:
            %   1. the REFIT is made with seed 12345 in place of the planned
            %      4711 (the engine double is called with it, so the attempt
            %      record, the capture's arguments and the capture's
            %      recording all say 12345);
            %   2. the capture reports chain 2's echoed seed as different;
            %   3. chain 3's header was not read (missing evidence).
            % The fit concerned carries not_for_scoring 'seed_not_verified:
            % <reason>' and no generating value; the other fit is unaffected.
            % FAILS WITHOUT THE FIX: the fit files copied the planned seed and
            % stayed eligible whatever the sampler evidence said.
            sm = t.small();
            planned = PsyRATGamma1516DriverHarness.spec('x').seeds.sampler;
            [R, d, state] = t.runS1('seed_refit_other', {'pass15_fail16_allowed', 'pass'}, 'EngineSeed', [NaN 12345], sm{:});
            t.assertEqual(R.n_fits, 2, R.message);
            t.verifyEqual(state.engine_seeds, [planned 12345], 'the premise: the refit was called with another seed');
            f1 = R.fits{1}; f2 = R.fits{2};
            t.verifyTrue(f1.seed_check.agrees, PsyRATGamma1516DriverHarness.text(f1.seed_check.reason));
            t.verifyTrue(f1.generating_values_written, PsyRATGamma1516DriverHarness.text(f1.generating_values_withheld_reason));
            t.verifyFalse(f2.seed_check.agrees);
            t.verifyEqual(f2.seed_check.attempt_record, 12345);
            t.verifySubstring(f2.seed_check.reason, 'attempt_record_seed_12345_is_not_the_planned_4711');
            t.verifyFalse(f2.generating_values_written);
            t.verifySubstring(f2.generating_values_withheld_reason, 'seed_not_verified:');
            m2 = jsondecode(fileread(fullfile(d, f2.fit_json)));
            t.verifyTrue(any(strncmp(m2.not_for_scoring, 'seed_not_verified:', 18)), PsyRATGamma1516DriverHarness.text(m2.not_for_scoring));
            t.verifyEqual(m2.seed_check.capture_args, 12345);
            t.verifyEqual(m2.seed_check.capture_recording, 12345);
            t.verifyFalse(any([m2.quantities.primary16]));
            m1 = jsondecode(fileread(fullfile(d, f1.fit_json)));
            t.verifyFalse(any(strncmp(m1.not_for_scoring, 'seed_not_verified:', 18)));
            % The echo of one chain disagrees, or one chain's echo is missing.
            cases = {'mismatch', 'chain_echo_seed_differs:seed:chain2'; 'unread', 'not_every_chain_header_was_read'};
            for c = 1:size(cases, 1)
                [R, d] = t.runS1(['seed_echo_' cases{c, 1}], {'pass'}, 'EchoSeed', cases(c, 1), sm{:});
                t.assertEqual(R.n_fits, 1, R.message);
                f = R.fits{1};
                t.verifyFalse(f.seed_check.agrees, cases{c, 1});
                t.verifyEqual(f.seed_check.reason, cases{c, 2});
                t.verifyFalse(f.generating_values_written, cases{c, 1});
                meta = jsondecode(fileread(fullfile(d, f.fit_json)));
                t.verifyTrue(any(strcmp(meta.not_for_scoring, ['seed_not_verified:' cases{c, 2}])), cases{c, 1});
            end
        end

        function testEveryFitIsBoundToTheBytesItsSamplerRead(t)
            % Review 20261126-144350-370318522, finding 3. The data file of
            % the FIRST fit holds one score that the recorded Stan data do
            % not (another job overwrote it between the capture and the
            % sampler launch); the refit's data file is right again. The
            % recorded struct passes check 3 for both fits, so check 3 and
            % the status are unaffected; but the first fit is not bound to
            % the planned dataset by the bytes its sampler read, so its file
            % is kept out of the scoring and carries no generating value,
            % and hash_bound is false. The refit is bound and eligible.
            % FAILS WITHOUT THE FIX: the after-run read of the data file saw
            % only the refit's (correct) file, hash_bound was true, and the
            % first fit carried generating values.
            sm = t.small();
            [R, d] = t.runS1('data_file_overwritten', {'pass15_fail16_allowed', 'pass'}, 'AlterDataFile', [true false], sm{:});
            t.assertEqual(R.n_fits, 2, R.message);
            t.verifyEqual(R.status, 'completed', R.message);
            C3 = jsondecode(fileread(fullfile(d, 'check3.json')));
            t.verifyTrue(C3.passed, 'the premise: the recorded struct is the generated table');
            t.verifyTrue(C3.data_file.hash_equals_generated, 'the premise: the last fit''s file is right');
            t.verifyFalse(C3.hash_bound);
            fc = C3.fits;
            if isstruct(fc), fc = num2cell(fc); end
            t.verifyFalse(fc{1}.data_bound);
            t.verifyEqual(fc{1}.data_bound_reason, 'data_file_bytes_at_fit_end_are_not_the_recorded_stan_data');
            t.verifyFalse(fc{1}.data_file_at_fit_end_equals_reserialized);
            t.verifyTrue(fc{2}.data_bound, PsyRATGamma1516DriverHarness.text(fc{2}.data_bound_reason));
            f1 = R.fits{1}; f2 = R.fits{2};
            t.verifyFalse(f1.data_binding.bound);
            t.verifyFalse(f1.generating_values_written);
            t.verifySubstring(f1.generating_values_withheld_reason, 'data_not_bound_to_the_planned_dataset:');
            m1 = jsondecode(fileread(fullfile(d, f1.fit_json)));
            t.verifyTrue(any(strcmp(m1.not_for_scoring, ...
                'data_not_bound_to_the_planned_dataset:data_file_bytes_at_fit_end_are_not_the_recorded_stan_data')), ...
                PsyRATGamma1516DriverHarness.text(m1.not_for_scoring));
            t.verifyFalse(any([m1.quantities.primary16]));
            t.verifyTrue(f2.data_binding.bound);
            t.verifyTrue(f2.generating_values_written, PsyRATGamma1516DriverHarness.text(f2.generating_values_withheld_reason));
            m2 = jsondecode(fileread(fullfile(d, f2.fit_json)));
            t.verifyFalse(any(strncmp(m2.not_for_scoring, 'data_not_bound', 14)));
        end

        function testASwapOfTwoParticipantsModeratorsIsNotBound(t)
            % Review 20261126-204417-8432331169, finding 3. The moderator
            % values of participants 1 and 2 are exchanged in the Stan data
            % the fit is given, in the recorded struct and the data file
            % alike (harness option SwapModerators). Scores, indices, the
            % data hash, the bytes against the struct, the counts and the
            % largest moderator value are all as they were, so check 3
            % passes; but the moderator design is not the generated
            % assignment, so the fit is not bound, is kept out of the
            % scoring and carries no generating value. FAILS WITHOUT THE
            % FIX: data_bound was true and the fit was eligible.
            sm = t.small();
            [R, d] = t.runS1('moderators_swapped', {'pass'}, 'SwapModerators', true, sm{:});
            t.assertEqual(R.n_fits, 1, R.message);
            t.verifyEqual(R.status, 'completed', R.message);
            C3 = jsondecode(fileread(fullfile(d, 'check3.json')));
            t.verifyTrue(C3.passed, 'the premise: scores and indices are the generated table');
            t.verifyEqual(C3.fits.data_sha256_from_stan_data, R.data_sha256, 'the premise: the data hash is unchanged');
            t.verifyTrue(C3.fits.data_file_at_fit_end_equals_reserialized, 'the premise: the file holds the swapped struct');
            t.verifyFalse(C3.fits.moderator_design.ok);
            t.verifyGreaterThan(C3.fits.moderator_design.max_rel_deviation, 1e-3);
            t.verifyFalse(C3.fits.data_bound);
            t.verifySubstring(C3.fits.data_bound_reason, 'moderator_design_is_not_the_generated_participant_assignments');
            t.verifyFalse(C3.hash_bound);
            f = R.fits{1};
            t.verifyFalse(f.data_binding.bound);
            t.verifyFalse(f.generating_values_written);
            t.verifySubstring(f.generating_values_withheld_reason, 'data_not_bound_to_the_planned_dataset:moderator_design');
            meta = jsondecode(fileread(fullfile(d, f.fit_json)));
            t.verifyTrue(any(startsWith(meta.not_for_scoring, 'data_not_bound_to_the_planned_dataset:moderator_design')), ...
                PsyRATGamma1516DriverHarness.text(meta.not_for_scoring));
            t.verifyFalse(any([meta.quantities.primary16]));
        end

        function testCompareRunsComparesCompleteDrawsOfBothStorageForms(t)
            % Review 20261126-144350-370318522, finding 12. compareRuns on two
            % run folders built here (the files it reads: the capture's
            % recording of fit 1, the recording of fit 1 and its marker),
            % with draws stored as cells of scalars (b, b_sigma) and as a
            % numeric array (r_occ):
            %   same            equal, and equal in order
            %   rows reordered  every field reordered alike: equal, not in order
            %   b columns       the two columns of b exchanged: NOT equal
            %   r_occ changed   one value of the numeric field: NOT equal
            %   b_sigma alone   only b_sigma's draws reordered: NOT equal
            % FAILS WITHOUT THE FIX: each field was sorted as one flattened
            % vector (an exchange of columns, or of one field's draw order,
            % left it equal), and numeric draw arrays were skipped.
            n = 40;
            b = [(1:n)' / 7, (1:n)' / 3 + 100];
            bs = cos((1:n)' * [1 2]);
            rocc = reshape(sin(1:(n * 3 * 2)), n, 3, 2);
            perm = [n:-1:1]'; %#ok<NBRAK2>
            variants = { ...
                'same',          b,            bs,          rocc,  true,  true; ...
                'rows_reordered', b(perm, :),  bs(perm, :), rocc(perm, :, :), true, false; ...
                'b_columns',     b(:, [2 1]),  bs,          rocc,  false, false; ...
                'r_occ_changed', b,            bs,          localBump(rocc), false, false; ...
                'b_sigma_alone', b,            bs(perm, :), rocc,  false, false; ...
                'r_occ_absent',  b,            bs,          [],    false, false};
            base = t.folder('compare_base');
            localWriteRunForCompare(base, b, bs, rocc);
            for v = 1:size(variants, 1)
                other = t.folder(['compare_' variants{v, 1}]);
                localWriteRunForCompare(other, variants{v, 2}, variants{v, 3}, variants{v, 4});
                C = PsyRATGamma1516Driver.compareRuns(base, other);
                t.verifyTrue(C.stan_data_equal && C.sampler_args_equal, variants{v, 1});
                t.verifyEqual(sort(C.fields), {'b', 'b_sigma', 'r_occ'}, [variants{v, 1} ': the numeric field was not compared']);
                t.verifyEqual(C.stored_draws_equal, variants{v, 5}, [variants{v, 1} ': ' strjoin(C.differences, ', ')]);
                t.verifyEqual(C.stored_draws_equal_in_order, variants{v, 6}, variants{v, 1});
            end
            % r_occ_absent (review 20261126-204417-8432331169, finding 6): a
            % draw field of one result only fails the comparison with its
            % name, unless the caller names it as one-sided by design, when
            % it is listed and not compared. FAILS WITHOUT THE FIX: only the
            % names of both results were visited, so the comparison was equal.
            other = fullfile(t.Root, 'compare_r_occ_absent');
            C = PsyRATGamma1516Driver.compareRuns(base, other);
            t.verifyTrue(any(strcmp(C.differences, 'stored_draws:r_occ:draw field of one result only')), strjoin(C.differences, ', '));
            C = PsyRATGamma1516Driver.compareRuns(base, other, {'r_occ'});
            t.verifyTrue(C.stored_draws_equal && C.stored_draws_equal_in_order, strjoin(C.differences, ', '));
            t.verifyEqual(C.one_sided_fields, {'r_occ'});
            t.verifyEqual(sort(C.fields), {'b', 'b_sigma'});
        end

        function testStatusesThatNeedNoFit(t)
            % driver_error: psyrat_run returns without an error and has saved
            % nothing.
            d = t.folder('returned_without_result');
            [spec, seams] = t.specWithHash(d, {'pass'});
            seams.fit_fcn = @(varargin) [];
            R = PsyRATGamma1516Driver.run(PsyRATGamma1516DriverHarness.writeSpec(spec), seams);
            t.verifyEqual(R.status, 'driver_error', R.message);
            t.verifySubstring(R.message, 'no result file was saved');
            t.verifyEqual(R.n_fits, 0);
            t.verifyResultIsLast(d);

            % builderCheck, dataset_refused: a score that is not positive.
            d = t.folder('builder_dataset_refused');
            B = PsyRATGamma1516Driver.builderCheck(PsyRATGamma1516DriverHarness.writeSpec(PsyRATGamma1516DriverHarness.spec(d)), ...
                struct('alter_table_fcn', @(y) localPlantZero(y, 11)));
            t.verifyEqual(B.status, 'dataset_refused', B.message);
            t.verifyTrue(isfile(fullfile(d, 'builder_check.json')));
            % builderCheck, check3_failed: the Stan data compared are not the
            % generated table (test seam alter_stan_data_fcn; production's
            % own Stan data pass, as the builder test shows for every role).
            d = t.folder('builder_check3_failed');
            B = PsyRATGamma1516Driver.builderCheck(PsyRATGamma1516DriverHarness.writeSpec(PsyRATGamma1516DriverHarness.spec(d)), ...
                struct('alter_stan_data_fcn', @localChangeOneScore));
            t.verifyEqual(B.status, 'check3_failed', B.message);
            t.verifyFalse(B.check3.passed);
            t.verifyFalse(B.check3.scores_equal_to_seven_digits);
            t.verifyTrue(B.check3.rows_equal);
            t.verifyEqual(B.test_seams, {'alter_stan_data_fcn'});

            % The CmdStan folder check where it cannot refuse: it says what it
            % found, as a warning, and the run goes on (to the refusal for a
            % data hash that is not the dataset's, in these three cases).
            hash = localHashOfNoDataset();
            base = struct('repo_state_fcn', @PsyRATGamma1516DriverHarness.cleanRepo, ...
                'fit_fcn', @(varargin) error('test:mustNotFit', 'Nothing may be fitted.'));
            homeVar = 'HOME';
            if ispc, homeVar = 'USERPROFILE'; end
            oldHome = getenv(homeVar);
            t.addTeardown(@() setenv(homeVar, oldHome));
            withDesktop = t.folder('home_with_desktop');
            mkdir(fullfile(withDesktop, 'Desktop'));
            withoutDesktop = t.folder('home_without_desktop');
            withBlank = fullfile(t.folder('home_blank'), 'with blank');
            mkdir(fullfile(withBlank, 'Desktop'));
            cases = { ...
                'volume_unknown', withDesktop, @(folder) '', 'home_desktop', 'could not be determined'; ...
                'no_desktop', withoutDesktop, @(folder) 'one volume', 'current_folder_fallback', 'HOME has no Desktop folder'; ...
                'blank_in_path', withBlank, @(folder) 'one volume', 'temporary_folder_fallback', 'holds white space'};
            for k = 1:size(cases, 1)
                d = t.folder(['cmdstan_folder_' cases{k, 1}]);
                spec = PsyRATGamma1516DriverHarness.spec(d, 'data_sha256', hash, 'remainder_reading', t.ReadingOfOtherTests);
                sk = base;
                sk.volume_fcn = cases{k, 3};
                setenv(homeVar, cases{k, 2});
                R = PsyRATGamma1516Driver.run(PsyRATGamma1516DriverHarness.writeSpec(spec), sk);
                setenv(homeVar, oldHome);
                t.verifyEqual(R.status, 'refused_to_run', cases{k, 1});
                t.verifySubstring(R.message, 'not the dataset of the manifest', cases{k, 1});
                t.verifyEqual(R.cmdstan_folder.resolution, cases{k, 4}, cases{k, 1});
                t.verifyTrue(any(contains(R.warnings, cases{k, 5})), [cases{k, 1} ': ' PsyRATGamma1516DriverHarness.text(R.warnings)]);
                if k == 1
                    t.verifyEmpty(R.cmdstan_folder.same_volume, cases{k, 1});
                end
            end
        end

        function testCompleteIsAnotherDatasetFromTheSameSeeds(t)
            % missing_occasions 'complete' is NOT the dataset 'as_specified'
            % with the missing rows added (driver header). For each of the
            % four designs with absences, one dataset is generated both ways
            % from the same seeds and position, and what is equal and what is
            % not is verified and printed. No fit and no call of the product.
            seed = 20261120; phase = 'development';
            prior = PsyRATGamma1516Prior.shippedSpec();
            fixedCounts = {'S2', 'three_missing'};        % the largest count cannot change
            for name = {'S2', 'S3', 'missing', 'three_missing'}
                label = name{1};
                dA = PsyRATGamma1516Generator.campaignDesign(seed, phase, label);
                dC = PsyRATGamma1516Generator.campaignDesign(seed, phase, label, struct('missingOccasions', 'complete'));
                position = 1;
                [tabA, trA] = PsyRATGamma1516Generator.campaignDataset(seed, phase, dA, position, prior);
                [tabC, trC] = PsyRATGamma1516Generator.campaignDataset(seed, phase, dC, position, prior);
                while (trA.refused || trC.refused) && position < 20
                    position = position + 1;
                    [tabA, trA] = PsyRATGamma1516Generator.campaignDataset(seed, phase, dA, position, prior);
                    [tabC, trC] = PsyRATGamma1516Generator.campaignDataset(seed, phase, dC, position, prior);
                end
                t.assertFalse(trA.refused || trC.refused, [label ': no position gave two datasets the generator keeps']);

                % THE SAME: hyperparameters, person effects, occasion effects.
                t.verifyTrue(isequal(trA.hyper, trC.hyper), [label ': the hyperparameters differ']);
                t.verifyEqual(trC.effects.person, trA.effects.person, [label ': person effects']);
                t.verifyEqual(trC.effects.occasion, trA.effects.occasion, [label ': occasion effects']);
                % THE SAME ONLY WITH THE SAME NUMBER OF TRIAL LEVELS: the trial
                % effects and the three interaction blocks.
                sameLevels = dA.ntrl == dC.ntrl;
                if any(strcmp(label, fixedCounts))
                    t.verifyTrue(sameLevels, [label ': fixed counts, so the largest count cannot change']);
                end
                for block = {'trial', 'personOccasion', 'personTrial', 'trialOccasion'}
                    t.verifyEqual(isequal(trA.effects.(block{1}), trC.effects.(block{1})), sameLevels, ...
                        sprintf('%s: effects.%s (trial levels %d as specified, %d complete)', label, block{1}, dA.ntrl, dC.ntrl));
                end

                % THE SCORES. Every row of the dataset as specified is a row of
                % the complete one; its score there is compared.
                ia = trA.index; ic = trC.index;
                [found, loc] = ismember([ia.p ia.o ia.e ia.t], [ic.p ic.o ic.e ic.t], 'rows');
                t.assertTrue(all(found), [label ': a row as specified is not a row of the complete dataset']);
                t.verifyGreaterThan(numel(ic.p), numel(ia.p), label);
                equalScore = tabA.meas == tabC.meas(loc);
                t.verifyFalse(all(equalScore), [label ': complete is the same data plus rows, which this test says it is not']);
                added = setdiff((1:numel(ic.p))', loc);
                before = loc < min(added);            % rows that come before the first added row
                shareBefore = mean(equalScore(before));
                shareAfter = mean(equalScore(~before));
                fprintf(['[TestGamma1516Driver] %s, position %d: %d rows as specified, %d complete; trial levels %d and %d; ' ...
                    'scores equal in %.1f%% of the %d rows before the first added row and in %.1f%% of the %d rows after it.\n'], ...
                    label, position, numel(ia.p), numel(ic.p), dA.ntrl, dC.ntrl, 100 * shareBefore, nnz(before), ...
                    100 * shareAfter, nnz(~before));
                % From the first added row on the rows have other draws.
                t.verifyLessThan(shareAfter, 0.5, [label ': rows after the first added row']);
                if sameLevels
                    % Before it, a row has the same Gamma parameters and the
                    % same normal draw in both; its score is the same where
                    % the first attempt was accepted in both (shape at least
                    % 1: a smaller shape takes one more uniform, which is
                    % another draw).
                    t.verifyEqual(trC.rowLogMean(loc(before)), trA.rowLogMean(before), [label ': log means before the first added row']);
                    t.verifyEqual(trC.rowLogSigma(loc(before)), trA.rowLogSigma(before), [label ': log SDs before the first added row']);
                    large = before & (trA.rowLogMean >= trA.rowLogSigma);        % shape = exp(2 (log mean - log SD)) >= 1
                    if any(large)
                        t.verifyGreaterThan(mean(equalScore(large)), 0.5, [label ': rows before the first added row, shape at least 1']);
                    end
                else
                    % More trial levels: other effects from the trial block on,
                    % so other Gamma parameters and other scores throughout.
                    t.verifyLessThan(shareBefore, 0.5, [label ': rows before the first added row, with other trial levels']);
                end
            end
        end

        % =================================================================
        % The quantity mapping (oracle name by gate name)
        % =================================================================
        function testEveryMappedGeneratingValueIsProductionsValue(t)
            % A result whose every draw is the generating parameter set: what
            % production reports for it, quantity by quantity under the gate's
            % names, must be the oracle value the driver would write as the
            % generating value. Arm S3 has unequal trial counts and absent
            % cells (both count rules of Spec 1.4 bind); arm S2 has two
            % moderators with their product and three occasions.
            % A third design has an EVEN number of occupied cells per event and
            % medians that end in one half, so that the rounding of the group
            % count (halves away from zero) and a fractional participant count
            % are exercised: 4 participants, 2 occasions, counts 10 to 17 in
            % event 1 (median 13.5) and 20 to 34 in event 2 (median 27).
            even = struct('name', 'even_cells', 'nsub', 4, 'nocc', 2, 'nmod', 1, 'nAbsent', 0, ...
                'counts', struct('rule', 'explicit', 'value', cat(3, [10 11; 12 13; 14 15; 16 17], [20 22; 24 26; 28 30; 32 34])));
            for arm = {'S3', 'S2', even}
                design = arm{1};
                label = design;
                if isstruct(design)
                    label = design.name;
                    design = PsyRATGamma1516Generator.campaignDesign(20261120, 'development', 13, design);
                end
                arm = {label}; %#ok<FXSET>
                % The first dataset from position 7 on that the generator does
                % not refuse. A refused dataset (a transmitted score that is
                % not a positive finite number, or is below realmin) has no
                % joint log likelihood:
                % the generator returns NaN for it, and oracleValues then
                % gives no generating value for the three log-likelihood
                % scalars. Such a dataset is never fitted, and it is not what
                % this test is about.
                position = 7;
                [~, truth, loglik] = PsyRATGamma1516Generator.campaignDataset(20261120, 'development', design, position, ...
                    PsyRATGamma1516Prior.realisticSpec());
                while truth.refused && position < 27
                    Vr = PsyRATGamma1516Driver.oracleValues(truth, loglik, 16);
                    t.verifyFalse(any(strncmp(Vr.names, 'loglik.', 7)), ...
                        'a refused dataset has no log likelihood and must get no generating value for one');
                    fprintf('[TestGamma1516Driver] mapping test, %s: the dataset at position %d is refused by the generator (%s); the next is used.\n', ...
                        label, position, truth.refusalReason);
                    position = position + 1;
                    [~, truth, loglik] = PsyRATGamma1516Generator.campaignDataset(20261120, 'development', design, position, ...
                        PsyRATGamma1516Prior.realisticSpec());
                end
                t.assertFalse(truth.refused, [label ': twenty datasets in a row were refused by the generator']);
                t.verifyTrue(isfinite(loglik.total) && all(isfinite(loglik.event)), ...
                    [label ': the generator kept the dataset but its log likelihood is not finite']);
                R = PsyRATGamma1516DriverHarness.constantResult(truth, 16);
                [names, prod] = PsyRATGamma1516DriverHarness.productionValues(R);
                V = PsyRATGamma1516Driver.oracleValues(truth, loglik, 16);
                [bad, unmapped] = localMappingProblems(names, prod, V);
                t.verifyEmpty(bad, sprintf('%s: %d mapped value(s) differ from production, first: %s', arm{1}, numel(bad), strjoin(bad(1:min(3, end)), ' | ')));
                % Production quantities without an oracle value: the residual
                % contrast SD of the surface only (recorded, never gated).
                t.verifyTrue(all(cellfun(@(n) endsWith(n, '.sige'), unmapped)), ...
                    ['production quantities without a generating value: ' strjoin(unmapped, ', ')]);
                % Oracle names production does not produce through the seam:
                % the directly gated correlations and the log likelihoods only.
                extra = setdiff(V.names, names);
                t.verifyEqual(sort(extra), sort({'hyper.cor_id[1,4]', 'hyper.cor_id[2,3]', 'loglik.joint', ...
                    'loglik.event1', 'loglik.event2', PsyRATGamma1516Driver.DerivedRemainderName}));
                % The remainder of the difference score: the oracle's seventh
                % difference component must be production's printed residual
                % difference variance minus its two printed observation
                % variances, which is how the driver forms the column.
                pv = containers.Map(names, prod);
                formed = pv('varcomp.sigma^2_pto,e_delta(0)') - pv('varcomp.Q_1(0)') - pv('varcomp.Q_2(0)');
                map = containers.Map(V.names, V.values);
                t.verifyEqual(formed, map(PsyRATGamma1516Driver.DerivedRemainderName), 'RelTol', 1e-8, ...
                    'the remainder formed from the printed rows is not the oracle''s difference remainder');
                if strcmp(arm{1}, 'even_cells')
                    t.verifyEqual(V.projection.group_counts, [14 27]);        % round(13.5) and 27
                    t.verifyEqual(V.projection.participant_counts(1, :), [10.5 21]);
                end
                corNames = {'hyper.cor_id[1,4]', 'hyper.cor_id[2,3]', 'varcomp.rho_sigma1,sigma2'};
                t.verifyTrue(all(isKey(map, corNames)), [label ': no generating value for ' strjoin(corNames(~isKey(map, corNames)), ', ')]);
                if all(isKey(map, corNames))
                    t.verifyEqual(cellfun(@(n) map(n), corNames), ...
                        [truth.hyper.cor_id(1, 4) truth.hyper.cor_id(2, 3) truth.hyper.cor_id(3, 4)]);
                end
                llNames = {'loglik.joint', 'loglik.event1', 'loglik.event2'};
                t.verifyTrue(all(isKey(map, llNames)), [label ': no generating value for ' strjoin(llNames(~isKey(map, llNames)), ', ')]);
                if all(isKey(map, llNames))
                    t.verifyEqual(cellfun(@(n) map(n), llNames), [loglik.total loglik.event]);
                end
                % Every primary quantity has a generating value.
                nmod = truth.design.nmod;
                for reading = PsyRATGamma1516Driver.RemainderReadings
                    prim = PsyRATGamma1516Driver.primaryNames(nmod, 16, 16, truth.design.nsub, reading{1});
                    t.verifyTrue(all(isKey(map, prim)));
                end
                prim = PsyRATGamma1516Driver.primaryNames(nmod, 16, 16, truth.design.nsub, 'event_rows');
                t.verifyTrue(all(ismember(setdiff(prim, extra), names)), 'a primary quantity is not a production quantity');
                % The projection is production's default, computed from the design.
                t.verifyEqual(V.projection.nocc, 1);

                % THE TEST CAN FAIL: exchange two generating values and it does,
                % naming exactly the exchanged quantities.
                for pair = {{'varcomp.s_o,1', 'varcomp.s_o,2'}, {'surface.CE.reference.G', 'surface.CS.reference.G'}, ...
                        {'participant.CES.P001.SEMd', 'participant.CES.P002.SEMd'}, {'varcomp.b_dim,1_1', 'varcomp.b_dim,2_1'}}
                    W = V;
                    i = find(strcmp(W.names, pair{1}{1})); j = find(strcmp(W.names, pair{1}{2}));
                    W.values([i j]) = W.values([j i]);
                    badSwap = localMappingProblems(names, prod, W);
                    got = cellfun(@(s) extractBefore(s, ' '), badSwap, 'UniformOutput', false);
                    t.verifyEqual(sort(got), sort(pair{1}), 'an exchanged pair was not caught');
                end
            end
        end

        function testPrimaryListsHaveTheStatedCountsAndClasses(t)
            % The three readings of "the highest-order remainder" (driver
            % header): one fewer than Spec 5, one more, and the counts of
            % Spec 5 itself (64, 73, 72, 81).
            n = @(nmod, a, r) numel(PsyRATGamma1516Driver.primaryNames(nmod, 16, a, 24, r));
            t.verifyEqual([n(1, 15, 'omit') n(1, 16, 'omit') n(2, 15, 'omit') n(2, 16, 'omit')], [63 72 71 80]);
            t.verifyEqual([n(1, 15, 'event_rows') n(1, 16, 'event_rows') n(2, 15, 'event_rows') n(2, 16, 'event_rows')], [65 74 73 82]);
            t.verifyEqual([n(1, 15, 'difference_from_printed') n(1, 16, 'difference_from_printed') ...
                n(2, 15, 'difference_from_printed') n(2, 16, 'difference_from_printed')], [64 73 72 81]);
            t.verifyError(@() PsyRATGamma1516Driver.primaryNames(1, 16, 16, 24, ''), 'PsyRATGamma1516Driver:reading');
            % Every primary name is covered by exactly one of the class
            % patterns of scoring_config.json (quantity_classes, copied here
            % as of configuration 1c309da1), except the column the driver
            % forms, for which the configuration has no entry yet.
            patterns = {'surface\.(CE|CS|CES)\.(reference|corner_[12]{1,2})\.(G|D|ICCg|ICCd)', 'bounded'; ...
                'surface\.(reference|corner_[12]{1,2})\.sige', 'positive'; ...
                'participant\.(CE|CS|CES)\..+\.(G|D|ICCg|ICCd)', 'bounded'; ...
                'participant\.(CE|CS|CES)\..+\.(SEMg|SEMd)', 'positive'; ...
                'hyper\.cor_id\[[1-4],[1-4]\]', 'signed'; 'loglik\.(joint|event1|event2)', 'signed'; ...
                'varcomp\.sigma\^2_(p|i|o|pt|po|io)_delta\(0\)', 'positive'; ...
                'varcomp\.sigma\^2_(p|i|o|pt|po|io),[12]\(0\)', 'positive'; ...
                'varcomp\.sigma_(p|i|o|pt|po|io),12\(0\)', 'signed'; 'varcomp\.R_[12]\(0\)', 'positive'; ...
                'varcomp\.Q_[12]\(0\)', 'positive'; 'varcomp\.sigma\^2_pto,e,[12]\(0\)', 'positive'; ...
                'varcomp\.sigma_pto,12\(0\)', 'signed'; 'varcomp\.sigma\^2_pto,e_delta\(0\)', 'positive'; ...
                'varcomp\.alpha_[12]\(0\)', 'signed'; 'varcomp\.logsigma_[12]\(0\)', 'signed'; ...
                'varcomp\.sigma_[12]\(0\)', 'positive'; 'varcomp\.s_(p|sigma|i|o|pt|po|io),[12]', 'positive'; ...
                'varcomp\.rho_(p|i|o|pt|po|io)', 'signed'; 'varcomp\.rho_ps,[12]', 'signed'; ...
                'varcomp\.rho_sigma1,sigma2', 'signed'; 'varcomp\.b_dim,[12]_[123]', 'signed'; ...
                'varcomp\.b_sigma_dim,[12]_[123]', 'signed'};
            for nmod = 1:2
                for reading = PsyRATGamma1516Driver.RemainderReadings
                    p = PsyRATGamma1516Driver.primaryNames(nmod, 16, 16, 24, reading{1});
                    t.verifyEqual(numel(unique(p)), numel(p));
                    t.verifyTrue(all(ismember(PsyRATGamma1516Driver.primaryNames(nmod, 16, 15, 24, reading{1}), p)));
                    for k = 1:numel(p)
                        hits = cellfun(@(pat) ~isempty(regexp(p{k}, ['^' pat '$'], 'once')), patterns(:, 1));
                        if strcmp(p{k}, PsyRATGamma1516Driver.DerivedRemainderName)
                            t.verifyEqual(nnz(hits), 0);
                        else
                            t.verifyEqual(nnz(hits), 1, ['class patterns that cover ' p{k}]);
                        end
                    end
                end
            end
            % The last participant, and a design of two participants.
            p = PsyRATGamma1516Driver.primaryNames(1, 16, 16, 151, 'omit');
            t.verifyTrue(any(strcmp(p, 'participant.CES.P151.SEMd')));
            t.verifyEqual(numel(PsyRATGamma1516Driver.primaryNames(1, 16, 16, 2, 'omit')), 63 + 6);
            % An analysis-15 result names the scale correlation as a sampled hyperparameter.
            p15 = PsyRATGamma1516Driver.primaryNames(1, 15, 15, 24, 'omit');
            t.verifyTrue(any(strcmp(p15, 'hyper.cor_id[3,4]')) && ~any(strcmp(p15, 'varcomp.rho_sigma1,sigma2')));
        end

        % =================================================================
        % Draw order
        % =================================================================
        function testWrittenDrawsAreInChainOrderAndADamagedColumnIsMarked(t)
            [R, truth] = PsyRATGammaGateFixture.build('Subject', true);
            G = psyrat_gamma_difftrt_gate(R, []);
            E = PsyRATGamma1516Driver.extractFit(R, G);
            t.assertTrue(E.ok, E.reason);
            niter = truth(1).niter; nch = truth(1).nchains;
            F = truth(1).fields;
            % Columns that are stored parameters must be the fixture's draws
            % chain by chain, in sampling order, bit for bit.
            pairs = {'varcomp.s_o,1', F.sd_occ(:, 1); 'varcomp.s_p,2', F.sd_id(:, 2); 'varcomp.alpha_1(0)', F.b(:, 1); ...
                'varcomp.rho_o', F.cor_o; 'hyper.cor_id[1,4]', F.cor_id(:, 1, 4); 'loglik.event2', F.joint_log_lik_event(:, 2)};
            for k = 1:size(pairs, 1)
                j = find(strcmp(E.names, pairs{k, 1}));
                t.assertNumElements(j, 1, pairs{k, 1});
                t.verifyEqual(E.X(:, :, j), reshape(pairs{k, 2}, niter, nch), [pairs{k, 1} ' is not in chain order']);
            end
            t.verifyEqual(E.samplerX(:, :, 1), reshape(F.lp__, niter, nch));
            t.verifyEqual(E.samplerX(:, :, 2), reshape(F.energy__, niter, nch));
            % The STORED order is another order of the same values: writing
            % the stored vector as it is would be the error this guards.
            stored = cell2mat(R.out.sd_occ{1});
            j = find(strcmp(E.names, 'varcomp.s_o,1'));
            t.verifyNotEqual(reshape(stored(:, 1), niter, nch), E.X(:, :, j));
            t.verifyEqual(sort(stored(:, 1)), sort(reshape(E.X(:, :, j), [], 1)));
            % One column per row of the gate's table, each exactly once, and
            % every column reproduces the gate's record of it.
            t.verifyEqual(sort(E.names), sort(reshape(G.strata(1).quantities.name, 1, [])));
            t.verifyLessThanOrEqual(E.max_rel_deviation, PsyRATGamma1516Driver.RecordRelTol);
            t.verifyLessThanOrEqual(E.max_diagnostic_deviation, PsyRATGamma1516Driver.DiagnosticRelTol);
            t.verifyTrue(all(strcmp(E.order_check, 'verified')));
            t.verifyEqual([E.n_unverified E.n_mismatch], [0 0]);

            target = 'varcomp.rho_o';
            jt = find(strcmp(E.names, target));
            diagnostics = {'mismatch:ess_bulk', 'mismatch:ess_tail', 'mismatch:mcse_mean', 'mismatch:rhat'};

            % DETECTED: the draws of ONE chain in a random order (a seeded
            % stream of its own; the global stream is not used). The mean and
            % the quantiles are those of the right column; the gate's
            % diagnostics recomputed on it are not. The column is marked, the
            % others stay verified, and the draws are still returned: the
            % caller writes the file and keeps it out of the scoring.
            before = rng;
            Ep = PsyRATGamma1516Driver.extractFit(R, G, @(name, x) localAlter(name, x, target, 'permute_chain_2', 20261120));
            t.verifyEqual(rng, before);
            t.assertTrue(Ep.ok, Ep.reason);
            t.verifyNotEqual(Ep.X(:, 2, jt), E.X(:, 2, jt));
            t.verifyNotEqual(Ep.X(:, 2, jt), flipud(E.X(:, 2, jt)));
            t.verifyEqual(sort(Ep.X(:, 2, jt)), sort(E.X(:, 2, jt)));
            t.verifyTrue(any(strcmp(Ep.order_check{jt}, diagnostics)), ['marked as: ' Ep.order_check{jt}]);
            t.verifyEqual([Ep.n_unverified Ep.n_mismatch], [1 1]);
            t.verifyEqual(nnz(strcmp(Ep.order_check, 'verified')), numel(E.names) - 1);
            % DETECTED: the column written in the stored (permuted) order,
            % which moves draws between chains.
            Es = PsyRATGamma1516Driver.extractFit(R, G, @(name, x) localAlter(name, x, target, 'stored_order', cell2mat(R.out.cor_o{1})));
            t.assertTrue(Es.ok, Es.reason);
            t.verifySubstring(Es.order_check{jt}, 'mismatch:');
            t.verifyEqual(Es.n_mismatch, 1);

            % THE TWO LIMITS, shown and not hidden (extractFit, WHAT IT CANNOT
            % DETECT). A chain written back to front and an exchange of whole
            % chains leave the mean, the quantiles and every split-chain
            % statistic of the gate as they were, so this guard passes both.
            % They are closed by the comparison with the chain files
            % (csv_column, record/chains), outside MATLAB. If one of these
            % two assertions fails, rounding alone let the guard notice; that
            % would be an accident and not a property to rely on.
            Er = PsyRATGamma1516Driver.extractFit(R, G, @(name, x) localAlter(name, x, target, 'reverse_chain_2'));
            t.assertTrue(Er.ok, Er.reason);
            t.verifyEqual(Er.X(:, 2, jt), flipud(E.X(:, 2, jt)));
            t.verifyEqual(Er.order_check{jt}, 'verified', 'a reversed chain was noticed (see the comment above)');
            t.verifyEqual(Er.n_unverified, 0);
            Ex = PsyRATGamma1516Driver.extractFit(R, G, @(name, x) localAlter(name, x, target, 'exchange_chains_1_2'));
            t.assertTrue(Ex.ok, Ex.reason);
            t.verifyEqual(Ex.X(:, [2 1], jt), E.X(:, [1 2], jt));
            t.verifyNotEqual(Ex.X(:, :, jt), E.X(:, :, jt));
            t.verifyEqual(Ex.order_check{jt}, 'verified', 'an exchange of whole chains was noticed (see the comment above)');
            t.verifyEqual(Ex.n_unverified, 0);

            % A result whose stored order is not the order its index records:
            % no chain order, no draws.
            Ru = PsyRATGammaGateFixture.build('Subject', true, 'StoreUnpermuted', true);
            Eu = PsyRATGamma1516Driver.extractFit(Ru, psyrat_gamma_difftrt_gate(Ru, []));
            t.verifyFalse(Eu.ok);
            t.verifySubstring(Eu.reason, 'chain_order_unavailable');

            % DETECTED: a gate record that belongs to OTHER draws (here the
            % first intercept was sampled otherwise). The columns that depend
            % on it are marked.
            Rp = PsyRATGammaGateFixture.build('Subject', true, 'Plant', {'signed_ar1', 'b', 1});
            Eo = PsyRATGamma1516Driver.extractFit(Rp, G);
            t.assertTrue(Eo.ok, Eo.reason);
            t.verifyGreaterThan(Eo.n_mismatch, 0);
            t.verifySubstring(Eo.order_check{strcmp(Eo.names, 'varcomp.alpha_1(0)')}, 'mismatch:');
        end

        function testAColumnThatDoesNotReproduceTheGateRecordKeepsTheFitAndLeavesTheScoring(t)
            % Through run: one column is damaged on its way to the file (test
            % seam alter_column_fcn). The fit is not discarded: its file is
            % written with every column, the damaged column says so
            % (matlab.order_check), and the file carries
            % order_unverified:<number of columns> in not_for_scoring.
            d = t.folder('order_unverified');
            sm = t.small();
            [spec, seams] = t.specWithHash(d, {'pass'}, true, sm{:});
            target = 'varcomp.rho_o';
            seams.alter_column_fcn = @(name, x) localAlter(name, x, target, 'permute_chain_2', 20261121);
            R = PsyRATGamma1516Driver.run(PsyRATGamma1516DriverHarness.writeSpec(spec), seams);
            t.assertEqual(R.status, 'completed', R.message);
            f = R.fits{1};
            t.assertNotEmpty(f.fit_json, PsyRATGamma1516DriverHarness.text(f.draws_unavailable_reason));
            t.verifyEqual([f.n_columns_order_unverified f.n_columns_order_mismatch], [1 1]);
            meta = jsondecode(fileread(fullfile(d, f.fit_json)));
            t.verifyTrue(any(strcmp(meta.not_for_scoring, 'order_unverified:1')));
            % A smaller synthetic result than the sampler arguments say: the
            % driver marks that too (it is why this run is fast).
            t.verifyFalse(f.draws_match_sampler_arguments);
            t.verifyTrue(any(strcmp(meta.not_for_scoring, 'draw_count_differs_from_sampler_arguments')));
            t.verifyEqual([meta.draws.iterations meta.sampler.sampling], [t.SmallDraws 2000]);
            t.verifyTrue(any(strcmp(meta.not_for_scoring, 'test_seam:alter_column_fcn')));
            t.verifyEqual(meta.provenance.columns_order_unverified, 1);
            q = meta.quantities;
            marks = arrayfun(@(x) x.matlab.order_check, q, 'UniformOutput', false);
            bad = find(~strcmp(marks, 'verified'));
            t.assertNumElements(bad, 1);
            t.verifyEqual(q(bad).name, target);
            t.verifySubstring(marks{bad}, 'mismatch:');
            t.verifyResultIsLast(d);
        end

        % =================================================================
        % The recording of every fit changes nothing the run does or saves
        % =================================================================
        function testTheRecordingLeavesDecisionsResultAndRandomStreamUnchanged(t)
            % The same scripted run four times through the real wrapper,
            % prefit, postfit and finalize (PsyRATGammaRefitHarness: scripted
            % gate; the engine stub of PsyRATGamma1516DriverHarness, which
            % also writes stand-in chain files and a stand-in data file and,
            % when the recording directory is set, a capture-like recording
            % that the result names, as the engine does):
            %   pass 1  the recording variable unset (every ordinary run)
            %   pass 2  the recording directory set
            %   pass 3  set, and one chain file no longer has the size the
            %           result records for it
            %   pass 4  set, and the results do not name their capture
            %           recording: no capture is BOUND to the fit, although
            %           the directory holds recordings whose chain files have
            %           the right names and sizes (review
            %           20261126-144350-370318522, finding 2)
            % WHAT THIS TEST CAN SHOW. With the recording on, the engine is
            % called with the same arguments the same number of times, the
            % gate is called as often, every decision is the same, the saved
            % result is equal field for field apart from the capture's own
            % record of its recording (out.gamma_difftrt_record, which the
            % capture writes and the hook never touches), and the global
            % random stream ends in the same state. Each fit has one complete
            % recording and marker. The chain files are moved per fit, under
            % their names, with a list, and only then: not when the variable
            % is unset, not when a size on disk differs from the size in the
            % result, and not when the result names no capture recording.
            % The data file of EACH fit is hashed when that fit ends (marker
            % data_file), before the next fit overwrites it (finding 3).
            % FAILS WITHOUT THE FIXES: pass 4 moved the chain files through
            % the "newest capture" fallback, and no marker had data_file.
            % WHAT IT CANNOT SHOW. The engine is a stub and the chain files
            % are four short text files. Nothing here establishes that no
            % code of a real run reads a chain file after postfit (that rests
            % on the reading of the wrapper recorded in section 5 of
            % psyrat_gamma_difftrt_postfit, and on the live test), what a
            % rename does to files a sampler process still holds open, the
            % time and space a recording of real size takes, or the version
            % 7.3 fallback above 2 GB (the skip on a full volume is
            % testTheRecordingNeverTakesTheRoomOfTheWrappersSave). The
            % stub engine also does not write chain files anew through
            % CmdStan; it only shows that the refit finds the names free.
            npass = 4;
            out = cell(1, npass); after = cell(1, npass); chains = cell(1, npass);
            record = {'', t.folder('hook_on_record'), t.folder('hook_on_record_size_differs'), t.folder('hook_on_record_unbound')};
            names4 = {'output-1.csv', 'output-2.csv', 'output-3.csv', 'output-4.csv'};
            PsyRATGammaRefitHarness.installStubs(t, {'gate'});
            for pass = 1:npass
                chains{pass} = t.folder(sprintf('hook_chains%d', pass));
                PsyRATGamma1516DriverHarness.installEngineOnly(t, chains{pass}, 'GrowAfterCapture', pass == 3, ...
                    'NoRecordNames', pass == 4);
                rels = {PsyRATGammaRefitHarness.rel(16, 'Token', 1), PsyRATGammaRefitHarness.rel(16, 'Token', 2)};
                gates = {PsyRATGammaRefitHarness.scriptedGate('failed_allowed', 16), PsyRATGammaRefitHarness.scriptedGate('passed', 16)};
                PsyRATGammaRefitHarness.reset(rels, gates);
                saveDir = t.folder(sprintf('hook_pass%d', pass));
                [prefs, data] = PsyRATGammaRefitHarness.gammaRun(16, saveDir);
                setenv('PSYRAT_GAMMA_DIFFTRT_RECORD_DIR', record{pass});
                rng(20261120, 'twister');
                out{pass} = PsyRATGammaRefitHarness.runWarp(prefs, data);
                after{pass} = rng;
                setenv('PSYRAT_GAMMA_DIFFTRT_RECORD_DIR', '');
            end
            for pass = 1:npass
                t.assertEmpty(out{pass}.err, sprintf('pass %d raised an error', pass));
            end
            t.verifyEqual(out{1}.calls, 2);
            t.verifyEqual(PsyRATGammaRefitHarness.argList(out{1}, 'sampling'), [2000 4000]);
            H1 = out{1}.rel.out.conv.gamma_difftrt_refit;
            t.verifyEqual({H1.attempts.decision}, {'refit', 'accept'});
            % The results name the stand-in chain files, as a capture would.
            t.verifyEqual(out{1}.rel.out.sampler_diag{1}.chain_files, names4);
            % Without the recording the stub binds nothing, as the capture
            % writes no recording.
            t.verifyFalse(isfield(out{1}.rel.out, 'gamma_difftrt_record'));
            withoutCaptureRecord = @(R) localWithoutField(R, 'gamma_difftrt_record');
            for pass = 2:npass
                t.verifyEqual(out{pass}.calls, out{1}.calls);
                for name = {'warmup', 'sampling', 'seed', 'chains'}
                    t.verifyEqual(PsyRATGammaRefitHarness.argList(out{pass}, name{1}), PsyRATGammaRefitHarness.argList(out{1}, name{1}));
                end
                t.verifyEqual(out{pass}.gate_calls, out{1}.gate_calls);
                Hp = out{pass}.rel.out.conv.gamma_difftrt_refit;
                t.verifyEqual({Hp.attempts.decision}, {H1.attempts.decision});
                t.verifyTrue(isequaln(withoutCaptureRecord(out{pass}.rel), out{1}.rel), ...
                    sprintf('pass %d: the saved result differs when the recording is on', pass));
                % The capture's record of its recording is the stub's, as the
                % engine returned it: the hook changed nothing in it.
                bound = pass ~= 4;
                t.verifyEqual(isfield(out{pass}.rel.out, 'gamma_difftrt_record'), bound);
                if bound
                    t.verifyEqual(out{pass}.rel.out.gamma_difftrt_record{1}.file, 'gamma_difftrt_record_stratum001_0002.mat');
                end
                t.verifyEqual(after{pass}, after{1});
                % One recording and one marker per fit, the marker complete,
                % no temporary name left; beside them the two capture-like
                % recordings the engine stub wrote.
                L = dir(record{pass});
                names = sort({L(~[L.isdir]).name});
                t.verifyEqual(names, {'gamma_difftrt_fit_attempt01_0001.done.mat', 'gamma_difftrt_fit_attempt01_0001.mat', ...
                    'gamma_difftrt_fit_attempt02_0001.done.mat', 'gamma_difftrt_fit_attempt02_0001.mat', ...
                    'gamma_difftrt_record_stratum001_0001.mat', 'gamma_difftrt_record_stratum001_0002.mat'});
                for k = 1:2
                    D = load(fullfile(record{pass}, sprintf('gamma_difftrt_fit_attempt%02d_0001.done.mat', k)));
                    t.verifyTrue(D.complete && D.result_recorded);
                    t.verifyEqual(D.schema, 4);
                    t.verifyEmpty(D.skipped_reason);
                    t.verifyGreaterThanOrEqual(D.save_seconds, 0);
                    t.verifyEqual(D.format, 'v7');
                    t.verifyEqual(D.format_planned, 'v7');
                    % The capture recording bound to the fit is the one its
                    % result names; pass 4's results name none.
                    capture = sprintf('gamma_difftrt_record_stratum001_%04d.mat', k);
                    if bound
                        t.verifyEqual(D.capture_record_files, {capture});
                    else
                        t.verifyEmpty(D.capture_record_files);
                    end
                    t.verifyEqual(D.chain_files_moved, pass == 2);
                    switch pass
                        case 2
                            t.verifyEqual(D.chain_files_folder, fullfile('chains', sprintf('attempt%02d', k)));
                            t.verifyEmpty(D.chain_files_reason);
                        case 3
                            t.verifyEqual(D.chain_files_reason, 'names_or_sizes_differ');
                        case 4
                            t.verifyEqual(D.chain_files_reason, 'no_bound_capture');
                    end
                    % THE DATA FILE OF THIS FIT, hashed when it ended: the
                    % bytes the stub wrote for fit k (the next fit overwrote
                    % them), through the bound capture. None without one.
                    if bound
                        t.verifyTrue(D.data_file.available, PsyRATGamma1516DriverHarness.text(D.data_file.reason));
                        t.verifyEqual(D.data_file.capture_record, capture);
                        t.verifyEqual(D.data_file.file, fullfile(chains{pass}, 'temp.data.R'));
                        t.verifyEqual(D.data_file.sha256, PsyRATGamma1516Driver.sha256Text( ...
                            sprintf('# stand-in data file of the test harness, fit %d\n', k)));
                        t.verifyLessThanOrEqual(D.data_file.hashed_posix_utc, D.gate_end_posix_utc + D.save_seconds);
                    else
                        t.verifyFalse(D.data_file.available);
                        t.verifyEqual(D.data_file.reason, 'no_bound_capture');
                    end
                    Rk = load(fullfile(record{pass}, D.file));
                    t.verifyEqual(Rk.fit_info.attempt, k);
                    t.verifyEqual(Rk.attempt.decision, H1.attempts(k).decision);
                    t.verifyEqual(Rk.REL.test_token, k);            % the result of THAT fit
                end
            end
            % PASS 1, the variable unset: no recording, and the chain files
            % stay where the engine wrote them (those of the second fit, which
            % overwrote the first's, as CmdStan does).
            t.verifyEmpty(dir(fullfile(t.Root, 'hook_pass1', 'gamma_difftrt_fit_attempt*')));
            L = dir(fullfile(chains{1}, 'output-*.csv'));
            t.verifyEqual(sort({L.name}), names4);
            t.verifySubstring(fileread(fullfile(chains{1}, 'output-2.csv')), 'fit 2, chain 2');
            % PASS 2: the files of EACH fit were moved beside its recording,
            % with their list, and the engine's folder holds none.
            t.verifyEmpty(dir(fullfile(chains{2}, 'output-*.csv')));
            for k = 1:2
                dest = fullfile(record{2}, 'chains', sprintf('attempt%02d', k));
                t.assertTrue(isfile(fullfile(dest, 'chains.json')), sprintf('fit %d: the chain files were not moved', k));
                CJ = jsondecode(fileread(fullfile(dest, 'chains.json')));
                t.verifyEqual(CJ.attempt, k);
                t.verifyEqual(CJ.original_folder, chains{2});
                t.verifyEqual({CJ.files.name}, names4);
                t.verifyEqual([CJ.files.chain], 1:4);
                for c = 1:4
                    txt = fileread(fullfile(dest, names4{c}));
                    t.verifySubstring(txt, sprintf('fit %d, chain %d', k, c));
                    t.verifyEqual(numel(txt), CJ.files(c).bytes);
                end
            end
            % PASSES 3 AND 4: nothing was moved, for either fit (a size that
            % is not the recorded one; no bound capture although the
            % directory holds capture recordings that name these very files),
            % and the recordings above are complete all the same.
            for pass = 3:4
                t.verifyFalse(isfolder(fullfile(record{pass}, 'chains')), sprintf('pass %d', pass));
                L = dir(fullfile(chains{pass}, 'output-*.csv'));
                t.verifyEqual(sort({L.name}), names4, sprintf('pass %d', pass));
            end
        end

        function testTheRecordingNeverTakesTheRoomOfTheWrappersSave(t)
            % Review 20261126-144350-370318522, finding 1.
            % 1. THE RULE, at a size no test can hold in memory: a result of
            %    60 million stored scalars at 128 bytes each in memory (7.7
            %    GB) needs MAT version 7.3, which takes about 378 bytes per
            %    scalar on disk (measured 2026-11-20). The recording and the
            %    wrapper's own save then need about 23 GB each. With 30 GB
            %    free the recording must be skipped; the rule before the fix
            %    (twice the size in memory plus 1 GiB, 16.4 GB) recorded it
            %    and left the wrapper without room.
            % 2. THE HOOK, through the real wrapper: with the free space
            %    reported as 0 bytes (the hook's test seam), no fit is
            %    recorded, the markers and .skipped.txt files say why, the
            %    fit proceeds with the same decisions and the same saved
            %    result, and the chain files are still moved (a rename needs
            %    no space).
            % FAILS WITHOUT THE FIX: the rule's call did not exist (part 1),
            % and the hook ignored the seam and recorded every fit (part 2).
            perScalarMemory = 128; perScalarV73 = 378; n = 60e6;
            Q = struct('result_bytes', n * perScalarMemory, 'other_bytes', 5e6, 'free_bytes', 30e9);
            E = psyrat_gamma_difftrt_postfit('record_space_rule', Q);
            t.verifyEqual(E.format, 'v7.3');
            t.verifyEqual(E.wrapper_format, 'v7.3');
            t.verifyGreaterThanOrEqual(E.recording_bytes, n * perScalarV73, 'the recording is counted below its size on disk');
            t.verifyGreaterThanOrEqual(E.wrapper_bytes, n * perScalarV73, 'the wrapper''s save is counted below its size on disk');
            t.verifyGreaterThanOrEqual(E.need_bytes, E.recording_bytes + E.wrapper_bytes + 2^30);
            t.verifyLessThan(2 * (Q.result_bytes + Q.other_bytes) + 2^30, Q.free_bytes, ...
                'the premise: the rule before the fix would have recorded');
            t.verifyFalse(E.records, 'a recording that leaves the wrapper too little room was allowed');
            t.verifyGreaterThanOrEqual(E.reserve_after_bytes, n * perScalarV73 + 2^30);
            % A small result in version 7: never asked for less than before.
            Q = struct('result_bytes', 1e8, 'other_bytes', 1e6, 'free_bytes', 1e12);
            E = psyrat_gamma_difftrt_postfit('record_space_rule', Q);
            t.verifyEqual(E.format, 'v7');
            t.verifyGreaterThanOrEqual(E.need_bytes, 2 * (Q.result_bytes + Q.other_bytes) + 2^30);
            t.verifyTrue(E.records);
            % The wrapper saves the FINALIZED psyrat_data in MATLAB's default
            % format, which can be version 7.3 (review
            % 20261126-204417-8432331169, finding 1): its save and the
            % recording are reserved as version 7.3 even for a result that
            % version 7 could hold, and the wrapper's payload is bounded
            % above REL (1.25 x REL + 3 x the attempt record + 512 MiB, the
            % margin the hook's header derives). FAILS WITHOUT THE FIX: the
            % wrapper was reserved as version 7, at the size of REL.
            t.verifyEqual(E.wrapper_format, 'v7.3');
            t.verifyGreaterThanOrEqual(E.wrapper_payload_bytes, 1.25 * Q.result_bytes + 3 * Q.other_bytes + 2^29);
            t.verifyGreaterThanOrEqual(E.wrapper_bytes, 3.5 * E.wrapper_payload_bytes);
            t.verifyGreaterThanOrEqual(E.recording_bytes, 3.5 * (Q.result_bytes + Q.other_bytes));
            t.verifyGreaterThanOrEqual(E.reserve_after_bytes, E.wrapper_bytes + 2^30);
            % Without a bound nothing is recorded: a size that is not a
            % number, or free space that could not be read. FAILS WITHOUT THE
            % FIX: an unknown free space recorded.
            for q = {struct('result_bytes', NaN, 'other_bytes', 1e6, 'free_bytes', 1e12), ...
                    struct('result_bytes', 1e8, 'other_bytes', 1e6, 'free_bytes', NaN)}
                E = psyrat_gamma_difftrt_postfit('record_space_rule', q{1});
                t.verifyFalse(E.records, 'a recording was allowed without a bound');
                t.verifyEqual(E.skip_reason, 'free_space_bound_unavailable');
            end

            % ---- 2. the hook, with no room -----------------------------------------
            PsyRATGammaRefitHarness.installStubs(t, {'gate'});
            chains = t.folder('nospace_chains');
            PsyRATGamma1516DriverHarness.installEngineOnly(t, chains);
            rels = {PsyRATGammaRefitHarness.rel(16, 'Token', 1), PsyRATGammaRefitHarness.rel(16, 'Token', 2)};
            gates = {PsyRATGammaRefitHarness.scriptedGate('failed_allowed', 16), PsyRATGammaRefitHarness.scriptedGate('passed', 16)};
            PsyRATGammaRefitHarness.reset(rels, gates);
            [prefs, data] = PsyRATGammaRefitHarness.gammaRun(16, t.folder('nospace_save'));
            record = t.folder('nospace_record');
            setenv('PSYRAT_GAMMA_DIFFTRT_RECORD_DIR', record);
            setenv('PSYRAT_GAMMA_DIFFTRT_RECORD_FREE_BYTES', '0');
            o = PsyRATGammaRefitHarness.runWarp(prefs, data);
            setenv('PSYRAT_GAMMA_DIFFTRT_RECORD_DIR', '');
            setenv('PSYRAT_GAMMA_DIFFTRT_RECORD_FREE_BYTES', '');
            t.assertEmpty(o.err, 'the fit did not proceed');
            t.verifyEqual(o.calls, 2);
            H = o.rel.out.conv.gamma_difftrt_refit;
            t.verifyEqual({H.attempts.decision}, {'refit', 'accept'});
            for k = 1:2
                base = fullfile(record, sprintf('gamma_difftrt_fit_attempt%02d_0001', k));
                t.verifyFalse(isfile([base '.mat']), sprintf('fit %d was recorded without room', k));
                t.verifyTrue(isfile([base '.skipped.txt']), sprintf('fit %d: no .skipped.txt', k));
                D = load([base '.done.mat']);
                t.verifyFalse(D.result_recorded || D.complete);
                t.verifyEqual(D.skipped_reason, 'free_space');
                t.verifyEqual(D.free_space_source, 'override');
                t.verifyEqual(D.free_bytes_before, 0);
                t.verifyGreaterThan(D.bytes_asked_free, 2^30);
                t.verifyTrue(D.chain_files_moved, D.chain_files_reason);
                t.verifyTrue(D.data_file.available, D.data_file.reason);
            end
            t.verifyEmpty(dir(fullfile(record, '*.tmp.mat')));
        end

        % =================================================================
        % Designs production's loader does not load
        % =================================================================
        function testTheLoadersCountRuleIsAppliedToEveryNamedDesign(t)
            % loadability applies the two coverage rules of psyrat_loadfile.m
            % (meas:mismatchedevents, meas:mismatchedoccasions) to the row
            % indices of a table. No fit and no call of the product.
            % By hand: three participants, two events, two occasions;
            % participant 3 has no row at occasion 2.
            p = [1 1 1 1 2 2 2 2 3 3]; e = [1 2 1 2 1 2 1 2 1 2]; o = [1 1 2 2 1 1 2 2 1 1];
            L = PsyRATGamma1516Driver.loadability(p, e, o, 3);
            t.verifyFalse(L.loadable);
            t.verifyEqual(L.reason, 'design_not_loadable:participants_differ_in_cell_count');
            t.verifyEqual(L.cells_per_participant, [4 4 2]);
            t.verifyEqual(L.events_per_participant, [2 2 2]);
            t.verifyEqual([L.cell_counts; L.participants_with_count], [2 4; 1 2]);
            t.verifySubstring(L.participants_by_count, '2 cells: 1 participant(s), P003 to P003');
            % The loader compares COUNTS, not which cells: every participant
            % missing one (different) occasion loads.
            L = PsyRATGamma1516Driver.loadability([1 1 2 2], [1 2 1 2], [1 1 2 2], 2);
            t.verifyTrue(L.loadable);
            t.verifyEmpty(L.reason);
            % A participant without one of the events: the loader's first rule.
            L = PsyRATGamma1516Driver.loadability([1 1 2], [1 2 1], [1 1 1], 2);
            t.verifyEqual(L.reason, 'design_not_loadable:participants_differ_in_event_count');

            % EVERY NAMED DESIGN OF THE GENERATOR, as the specification states
            % it and with nobody missing an occasion. Expected as specified:
            % the distinct cell counts and the participants with each; []
            % for a design every participant of which has the same number.
            expected = containers.Map();
            expected('S2') = [4 6; 5 19];
            expected('S3') = [2 4; 5 19];
            expected('missing') = [2 4; 16 64];
            expected('three_missing') = [4 6; 12 48];
            layout = PsyRATGamma1516Generator.campaignLayout();
            notLoadable = {};
            for k = 1:numel(layout.designNames)
                name = layout.designNames{k};
                design = PsyRATGamma1516Generator.campaignDesign(20261120, 'development', name);
                idx = PsyRATGamma1516Generator.rowIndex(design);
                L = PsyRATGamma1516Driver.loadability(idx.p, idx.e, idx.o, design.nsub);
                if ~L.loadable
                    notLoadable{end+1} = name; %#ok<AGROW>
                    fprintf('[TestGamma1516Driver] design %s is not loadable as specified: %s\n', name, L.participants_by_count);
                end
                t.verifyEqual(L.loadable, ~isKey(expected, name), name);
                if isKey(expected, name)
                    t.verifyEqual([L.cell_counts; L.participants_with_count], expected(name), name);
                    t.verifyEqual(L.reason, 'design_not_loadable:participants_differ_in_cell_count', name);
                end
                % 'complete': loadable, and the same design otherwise. The
                % moderators are the same draws, and every cell that exists
                % as specified has the same number of trials.
                full = PsyRATGamma1516Generator.campaignDesign(20261120, 'development', name, struct('missingOccasions', 'complete'));
                fidx = PsyRATGamma1516Generator.rowIndex(full);
                Lf = PsyRATGamma1516Driver.loadability(fidx.p, fidx.e, fidx.o, full.nsub);
                t.verifyTrue(Lf.loadable, [name ', complete']);
                t.verifyTrue(all(full.present(:)), [name ', complete']);
                t.verifyEqual(full.z, design.z, [name ': the moderators changed']);
                both = repmat(design.present, [1 1 2]);
                t.verifyEqual(full.counts(both), design.counts(both), [name ': a cell that exists as specified changed its count']);
                t.verifyEqual(full.stream.designIndex, design.stream.designIndex, name);
                if isKey(expected, name)
                    t.verifyEqual(full.missingOccasions, 'complete', name);
                    t.verifyGreaterThan(full.nobs, design.nobs, name);
                else
                    t.verifyTrue(isequal(full, design), [name ': a design without absences is not the same under both values']);
                end
            end
            t.verifyEqual(sort(notLoadable), sort(keys(expected)));
            % The named constructors take nothing else with a name.
            t.verifyError(@() PsyRATGamma1516Generator.campaignDesign(20261120, 'development', 'S2', struct('nAbsent', 0)), ...
                'PsyRATGamma1516Generator:design');
            t.verifyError(@() PsyRATGamma1516Generator.campaignDesign(20261120, 'development', 'S2', struct('missingOccasions', 'some')), ...
                'PsyRATGamma1516Generator:design');
            % The value is validated before any named constructor is called,
            % so the designs whose constructors never receive it refuse it as
            % well (review 20261126-144350-370318522, finding 15). FAILS
            % WITHOUT THE FIX: S1 and reference_size were built.
            for name = {'S1', 'reference_size'}
                t.verifyError(@() PsyRATGamma1516Generator.campaignDesign(20261120, 'development', name{1}, ...
                    struct('missingOccasions', 'some')), 'PsyRATGamma1516Generator:design', name{1});
            end
            % Explicit counts under 'complete' (finding 13). The last
            % participant has no trials at the second occasion. As specified
            % that is an absent cell; 'complete' cannot fill it (explicit
            % counts carry no count for it) and is refused. A nonzero nAbsent
            % beside explicit counts is refused under both values, also when
            % 'complete' would reset it. FAILS WITHOUT THE FIX: the first
            % design was returned with the cell still absent, and the second
            % passed because the check read the reset value.
            counts = 4 * ones(6, 2, 2); counts(6, 2, :) = 0;
            base = struct('name', 'custom', 'nsub', 6, 'nocc', 2, 'nmod', 1, ...
                'counts', struct('rule', 'explicit', 'value', counts), 'seed', 474);
            asSpecified = PsyRATGamma1516Generator.build(base);
            t.verifyFalse(asSpecified.present(6, 2), 'the premise: the cell is absent as specified');
            bad = base; bad.missingOccasions = 'complete';
            t.verifyError(@() PsyRATGamma1516Generator.build(bad), 'PsyRATGamma1516Generator:design');
            full = base; full.counts.value = 4 * ones(6, 2, 2);
            for value = {'as_specified', 'complete'}
                bad = full; bad.nAbsent = 1; bad.missingOccasions = value{1};
                t.verifyError(@() PsyRATGamma1516Generator.build(bad), 'PsyRATGamma1516Generator:design', value{1});
            end
            ok = full; ok.missingOccasions = 'complete';
            built = PsyRATGamma1516Generator.build(ok);
            t.verifyTrue(all(built.present(:)), 'explicit counts that give every cell a count are taken under ''complete''');
        end

        % =================================================================
        % Production's own builder, for every role (no fit)
        % =================================================================
        function testTheProductBuildsTheGeneratedTableForEveryRole(t)
            % builderCheck calls the REAL psyrat_run with the driver's real
            % arguments and table and stops it at the sampler launch. Check 3
            % is made on the Stan data PRODUCTION built (the loader, the row
            % sort and the index numbering are the product's), and the
            % transmitted prior centers are compared with what the role
            % requires: the fixed constants, or the data-derived centers.
            %
            % DESIGNS THE PRODUCT DOES NOT LOAD. Where the specification lets
            % some participants miss an occasion (arms S2 and S3, the cells
            % "missing" and "three, missing"), production's loader stops:
            % participants differ in their number of event-by-occasion cells
            % (psyrat_loadfile.m, meas:mismatchedoccasions). For those the
            % driver must end as refused_to_run, with the reason and the
            % counts, under missing_occasions 'as_specified', and build under
            % 'complete'. Fourth column: the distinct cell counts and the
            % number of participants with each, as specified ([] where every
            % participant has the same number). Every case is verified; one
            % that fails does not stop the others.
            op = struct('occasion_prior', struct('row', 'half_t3_0.10', 'family', 'halft3', 'scale', 0.10));
            cases = { ...
                'S1', {'role', 'S1'}, true, []; ...
                'S2', {'role', 'S2', 'design', 'two_moderators'}, true, [4 6; 5 19]; ...
                'S3', {'role', 'S3'}, true, [2 4; 5 19]; ...
                'S4', {'role', 'S4', 'cell', 'small'}, true, []; ...
                'S4m', {'role', 'S4', 'cell', 'missing'}, true, [2 4; 16 64]; ...
                'S4b', {'role', 'S4', 'cell', 'three, missing'}, true, [4 6; 12 48]; ...
                'S4c', {'role', 'S4', 'cell', 'two moderators', 'design', 'two_moderators'}, true, []; ...
                'P4', {'role', 'P4', 'cell', 'small'}, false, []; ...
                'P5', {'role', 'P5', 'cell', 'small', 'variant', op}, true, []; ...
                'P6', {'role', 'P6', 'cell', 'small'}, true, []; ...
                'D1', {'role', 'D1'}, false, []; ...
                'pilot', {'role', 'pilot', 'pilot_of', 'S3', 'phase', 'pilot'}, true, [2 4; 5 19]; ...
                'check', {'role', 'check', 'analysis', 15, 'variant', struct('check', struct('design_name', 'S1', ...
                    'generating_prior', 'shipped', 'fit_prior', 'shipped', 'fixed_centers', false))}, false, []};
            programs = containers.Map();
            for k = 1:size(cases, 1)
                label = cases{k, 1};
                expected = cases{k, 4};
                variants = {'as_specified'};
                if ~isempty(expected), variants = {'as_specified', 'complete'}; end
                for v = 1:numel(variants)
                    tag = [label ', ' variants{v}];
                    d = t.folder(['builder_' label '_' variants{v}]);
                    spec = PsyRATGamma1516DriverHarness.spec(d, cases{k, 2}{:}, 'missing_occasions', variants{v});
                    B = PsyRATGamma1516Driver.builderCheck(PsyRATGamma1516DriverHarness.writeSpec(spec));
                    t.verifyTrue(isfile(fullfile(d, 'builder_check.json')), tag);
                    if ~isempty(expected) && v == 1
                        % As specified: recognized before the product is called.
                        t.verifyEqual(B.status, 'refused_to_run', sprintf('%s: %s', tag, B.message));
                        t.verifySubstring(B.message, 'design_not_loadable:participants_differ_in_cell_count', tag);
                        if isfield(B, 'loadability') && isstruct(B.loadability)
                            t.verifyFalse(B.loadability.loadable, tag);
                            t.verifyEqual([B.loadability.cell_counts; B.loadability.participants_with_count], expected, tag);
                            n = sum(expected(2, :));
                            t.verifyEqual(B.loadability.cells_per_participant, ...
                                [repmat(expected(1, 2), 1, expected(2, 2)), repmat(expected(1, 1), 1, expected(2, 1))], ...
                                [tag ': the participants with fewer cells are not the last ' num2str(expected(2, 1)) ' of ' num2str(n)]);
                        else
                            t.verifyFail([tag ': the result does not hold the counts per participant']);
                        end
                        continue
                    end
                    t.verifyEqual(B.status, 'built', sprintf('%s: %s', tag, B.message));
                    if ~strcmp(B.status, 'built')
                        continue                    % verified above; the next case is still run
                    end
                    t.verifyTrue(B.loadability.loadable, tag);
                    t.verifyTrue(B.check3.passed, tag);
                    t.verifyTrue(B.check3.indices_identical, [tag ': production numbers a row otherwise than the generator']);
                    t.verifyEqual(B.check3.data_sha256_from_stan_data, B.data_sha256_generated, tag);
                    t.verifyTrue(B.centers_as_the_role_requires, sprintf('%s: transmitted %s, expected %s', tag, ...
                        mat2str(B.transmitted_centers, 8), mat2str(B.centers_expected, 8)));
                    t.verifyEqual(isequal(B.transmitted_centers, PsyRATGamma1516Prior.fixedCenters()), cases{k, 3}, tag);
                    if v == 1
                        programs(label) = B;
                    end
                end
            end
            % The alternative occasion prior of a P5 refit reaches the program,
            % and nothing else in the program differs from the S4 run of the cell.
            if all(isKey(programs, {'P5', 'S4', 'check'}))
                t.verifySubstring(programs('P5').occasion_prior_statement, 'student_t(3, 0, 0.1)');
                t.verifySubstring(programs('S4').occasion_prior_statement, 'normal(0, 0.15)');
                t.verifyNotEqual(programs('P5').program_sha256, programs('S4').program_sha256);
            else
                t.verifyFail('P5, S4 or check was not built; the programs could not be compared');
                return
            end
            % Check 2, the program: one specification under analysis 16 and
            % under analysis 15 gives byte-identical program text.
            d = t.folder('builder_check15_as16');
            spec = PsyRATGamma1516DriverHarness.spec(d, 'role', 'check', 'analysis', 16, 'variant', struct('check', ...
                struct('design_name', 'S1', 'generating_prior', 'shipped', 'fit_prior', 'shipped', 'fixed_centers', false)));
            B16 = PsyRATGamma1516Driver.builderCheck(PsyRATGamma1516DriverHarness.writeSpec(spec));
            t.assertEqual(B16.status, 'built', B16.message);
            t.verifyEqual(B16.program_sha256, programs('check').program_sha256);
            t.verifyEqual(B16.check3.data_sha256_from_stan_data, programs('check').check3.data_sha256_from_stan_data);
        end

        % =================================================================
        % Every role through run
        % =================================================================
        function testEveryRoleRunsThroughRun(t)
            % One run per role, each through the product's builder up to the
            % sampler launch and then through the real wrapper with a stub
            % engine (harness header). SLOW: the reference-size run builds and
            % gates a synthetic result with 151 participants.
            op = struct('occasion_prior', struct('row', 'half_t3_0.10', 'family', 'halft3', 'scale', 0.10));
            small = {'cell', 'small'};
            % Third column: the harness options of the run. Roles whose
            % assertions are about names, counts and flags use small synthetic
            % results. D1 (151 participants; the only run whose extraction
            % works in more than one block) and S4, the base fit of the P5
            % refit below, are run at the shipped ladder.
            sm = t.small(); full = t.ladder();
            % S2 and S3 are designs production's loader does not load as the
            % specification states them (the builder test above). Each is run
            % first as specified, where the run must end as refused with the
            % reason before anything is fitted, and then with
            % missing_occasions 'complete'. For S2 the specification also
            % says that 'complete' is the campaign's configured value; for S3
            % it does not, and the fit file must then be kept out of scoring.
            complete = {'missing_occasions', 'complete'};
            configured = {'missing_occasions_configured', 'complete'};
            roles = { ...
                'S2', [{'role', 'S2', 'design', 'two_moderators', 'dataset_id', 'S2-0001', 'run_id', 'S2-0001-r1'}, complete, configured], sm; ...
                'S3', [{'role', 'S3', 'dataset_id', 'S3-0001', 'run_id', 'S3-0001-r1'}, complete], sm; ...
                'S4', [{'role', 'S4', 'dataset_id', 'S4-small-1', 'run_id', 'S4-small-1-r1'}, small], full; ...
                'P4', [{'role', 'P4', 'dataset_id', 'P4-small', 'run_id', 'P4-small-r1', 'source_dataset_id', 'S4-small-1'}, small], sm; ...
                'P6', [{'role', 'P6', 'dataset_id', 'P6-1', 'run_id', 'P6-1-r1', 'position', 3}, small], sm; ...
                'D1', {'role', 'D1', 'dataset_id', 'D1-1', 'run_id', 'D1-1-r1', 'position', 4}, full; ...
                'pilot', {'role', 'pilot', 'pilot_of', 'S1', 'phase', 'pilot', 'dataset_id', 'pilot-S1-1', 'run_id', 'pilot-S1-1-r1'}, sm; ...
                'check', {'role', 'check', 'analysis', 15, 'dataset_id', 'check-1', 'run_id', 'check-1-r1', 'variant', ...
                    struct('check', struct('design_name', 'S1', 'generating_prior', 'shipped', 'fit_prior', 'shipped', 'fixed_centers', true))}, sm};
            % ---- as specified: refused before any fit ---------------------------
            asSpecified = { ...
                'S2', {'role', 'S2', 'design', 'two_moderators', 'dataset_id', 'S2-0001', 'run_id', 'S2-0001-r1'}, [4 6; 5 19]; ...
                'S3', {'role', 'S3', 'dataset_id', 'S3-0001', 'run_id', 'S3-0001-r1'}, [2 4; 5 19]};
            for k = 1:size(asSpecified, 1)
                tag = [asSpecified{k, 1} ', as specified'];
                [R, d] = t.runRole(['role_' asSpecified{k, 1} '_as_specified'], {'pass'}, asSpecified{k, 2}, sm{:});
                t.verifyEqual(R.status, 'refused_to_run', sprintf('%s: %s', tag, R.message));
                t.verifySubstring(R.message, 'design_not_loadable:participants_differ_in_cell_count', tag);
                t.verifyEqual(R.missing_occasions, 'as_specified', tag);
                if isstruct(R.loadability)
                    t.verifyEqual([R.loadability.cell_counts; R.loadability.participants_with_count], asSpecified{k, 3}, tag);
                else
                    t.verifyFail([tag ': the result does not hold the counts per participant']);
                end
                hs = PsyRATGamma1516DriverHarness.state();
                t.verifyEqual(hs.fit_calls, 0, [tag ': the product was called for a table it cannot load']);
                t.verifyFalse(isfolder(fullfile(d, 'record')), tag);
                t.verifyResultIsLast(d);
            end
            % ---- every role, each verified; one that fails does not stop the others
            folders = containers.Map();
            for k = 1:size(roles, 1)
                [R, d] = t.runRole(['role_' roles{k, 1}], {'pass'}, roles{k, 2}, roles{k, 3}{:});
                folders(roles{k, 1}) = d;
                t.verifyEqual(R.status, 'completed', sprintf('%s: %s', roles{k, 1}, R.message));
                if ~strcmp(R.status, 'completed') || isempty(R.fits)
                    continue
                end
                f = R.fits{1};
                t.verifyNotEmpty(f.fit_json, sprintf('%s: %s', roles{k, 1}, PsyRATGamma1516DriverHarness.text(f.draws_unavailable_reason)));
                if isempty(f.fit_json)
                    continue
                end
                meta = jsondecode(fileread(fullfile(d, f.fit_json)));
                C3 = jsondecode(fileread(fullfile(d, 'check3.json')));
                t.verifyTrue(C3.passed && C3.hash_bound, roles{k, 1});
                t.verifyTrue(C3.fits.indices_identical, roles{k, 1});
                switch roles{k, 1}
                    case {'S2', 'S3', 'S4', 'pilot'}
                        t.verifyTrue(f.prior_identity_after_fit.ok, roles{k, 1});
                        t.verifyTrue(f.generating_values_written, [roles{k, 1} ': ' PsyRATGamma1516DriverHarness.text(f.generating_values_withheld_reason)]);
                    case {'P4', 'D1'}
                        % The shipped default: no priors are passed, the centers
                        % are derived from the data, and the result says so.
                        t.verifyEqual(f.prior_identity_after_fit.state, 'not_applicable');
                        t.verifyEqual(R.prior_identity.after_fit, 'not_applicable');
                        t.verifyTrue(f.generating_values_written, [roles{k, 1} ': ' PsyRATGamma1516DriverHarness.text(f.generating_values_withheld_reason)]);
                        L = load(fullfile(d, 'result', 'g1516_result.psyrat'), '-mat');
                        Q = L.psyrat_data.rel.out.conv.gamma_difftrt_qualification;
                        t.verifyFalse(Q.dev_inputs.fixed_centers);
                    case 'check'
                        t.verifyFalse(f.generating_values_written);
                        t.verifyEqual(f.generating_values_withheld_reason, 'analysis_15_result');
                        t.verifyFalse(any([meta.quantities.in16]));
                end
                if any(strcmp(roles{k, 1}, {'S2', 'S3'}))
                    % The variant is recorded, and a variant that is not the
                    % configured one keeps the file out of the scoring.
                    t.verifyEqual(R.missing_occasions, 'complete');
                    t.verifyEqual(meta.missing_occasions, 'complete');
                    t.verifyTrue(R.loadability.loadable);
                    marked = any(strncmp(meta.not_for_scoring, 'missing_occasions_not_the_configured_value:complete', 51));
                    t.verifyEqual(marked, strcmp(roles{k, 1}, 'S3'), roles{k, 1});
                end
                if strcmp(roles{k, 1}, 'S2')
                    t.verifyEqual(nnz([meta.quantities.primary16]), 82);     % two moderators, reading 'event_rows'
                elseif strcmp(roles{k, 1}, 'pilot')
                    t.verifyEqual(meta.role, 'S1');
                    t.verifyEqual(meta.spec_role, 'pilot');
                    t.verifyEqual(meta.pilot_of, 'S1');
                elseif strcmp(roles{k, 1}, 'D1')
                    t.verifyEqual(numel(meta.quantities), 106 + 3 + 151 * 6 * 3);
                elseif strcmp(roles{k, 1}, 'P6')
                    % The predictive file, in the shape score_pd.score_p6 reads.
                    pfile = fullfile(d, 'P6-1.p6.json');
                    t.assertTrue(isfile(pfile), PsyRATGamma1516DriverHarness.text(R.warnings));
                    P6 = jsondecode(fileread(pfile));
                    t.verifyEqual(P6.n_replicates, 500);
                    t.verifyEqual(size(P6.replicated.variance), [500 40]);
                    t.verifyEqual(size(P6.replicated.skewness), [500 40]);
                    t.verifyEqual(numel(P6.observed.variance), 40);
                    t.verifyTrue(all(isfinite(P6.replicated.variance(:))) && all(P6.replicated.variance(:) > 0));
                    t.verifyTrue(P6.gate16_passed);
                    G = jsondecode(fileread(fullfile(d, 'generating_values.json')));
                    t.verifyEqual(G.score_family, 'lognormal');
                end
            end

            % ---- P5: a direct refit against the S4 run of the small cell ---------
            t.assumeTrue(exist('psyrat_gamma_difftrt_sensitivity', 'file') == 2 && ...
                exist('psyrat_gamma_difftrt_sensitivity_table', 'file') == 2, ...
                'The sensitivity engine is not in this tree; the P5 entry cannot be formed.');
            t.assertTrue(isKey(folders, 'S4') && isfile(fullfile(folders('S4'), 'run_result.json')), ...
                'The S4 run, the base fit of the P5 refit, did not end; the P5 entry cannot be formed.');
            [R, d] = t.runRole('role_P5', {'pass'}, {'role', 'P5', 'cell', 'small', 'dataset_id', 'P5-small-1-r3', ...
                'run_id', 'P5-small-1-r3-r1', 'source_dataset_id', 'S4-small-1', 'source_run_folder', folders('S4'), 'variant', op}, full{:});
            t.assertEqual(R.status, 'completed', R.message);
            for a = [15 16]
                jf = fullfile(d, sprintf('S4-small-1__half_t3_0.10.a%d.p5.json', a));
                t.assertTrue(isfile(jf), PsyRATGamma1516DriverHarness.text(R.warnings));
                E = jsondecode(fileread(jf));
                t.verifyEqual(E.schema, 'psyrat-g1516-p5/1');
                t.verifyEqual(numel(E.cells), 15);
                t.verifyEqual(nnz(strcmp({E.cells.class}, 'coefficient')), 6);
                t.verifyEqual(nnz(strcmp({E.cells.class}, 'occasion_component')), 3);
                t.verifyEqual(nnz(strcmp({E.cells.class}, 'sem')), 6);
                t.verifyTrue(E.prior_check.ok, PsyRATGamma1516DriverHarness.text(E.prior_check.differences));
                t.verifyEqual(E.base_fit_id, 'S4-small-1-r1.fit1');
                t.verifyEqual(E.refit_fit_id, 'P5-small-1-r3-r1.fit1');
                if ~isempty(E.bin)
                    info = dir(fullfile(d, E.bin.file));
                    nb = E.base.iterations * E.base.chains; nr = E.refit.iterations * E.refit.chains;
                    t.verifyEqual(info.bytes, 8 * (nb * 17 + nr * 16));
                    % The value witness is the fit file's column of the same
                    % parameter, on both sides, in order.
                    fid = fopen(fullfile(d, E.witness.file), 'r', 'ieee-le');
                    w = fread(fid, Inf, 'float64=>double', 0, 'ieee-le'); fclose(fid);
                    [Xr, nr_names] = PsyRATGamma1516Driver.readFitFile(fullfile(d, R.fits{1}.fit_json));
                    t.verifyEqual(reshape(w(nb + 1:end), E.refit.iterations, E.refit.chains), ...
                        Xr(:, :, strcmp(nr_names, 'varcomp.alpha_1(0)')));
                    Rb = jsondecode(fileread(fullfile(folders('S4'), 'run_result.json')));
                    [Xb, nb_names] = PsyRATGamma1516Driver.readFitFile(fullfile(folders('S4'), Rb.fits.fit_json));
                    t.verifyEqual(reshape(w(1:nb), E.base.iterations, E.base.chains), ...
                        Xb(:, :, strcmp(nb_names, 'varcomp.alpha_1(0)')));
                end
            end

            % ---- P5: a base fit that is not a fit of the planned source -------------
            % (review 20261126-144350-370318522, finding 5). Three more P5 runs
            % (small synthetic results); the base fit is checked from the base
            % run's own record before anything is loaded or compared:
            %   1. source_dataset_id names another dataset than the base run's
            %   2. variant.base_fits names fit 1 of a copy of the S4 run whose
            %      record says another data hash
            %   3. variant.base_fits names fit 1 of a copy of the S4 run whose
            %      record says that the gate of analysis 16 did not pass
            % FAILS WITHOUT THE FIX: in each case the base fit was loaded and
            % compared, and the entry said compared under the requested source.
            % Three more (review 20261126-204417-8432331169, finding 4): the
            % REFIT is made with another seed (seed check fails); the base
            % fit's record says its seed check failed; the base fit's record
            % says its run's check 3 failed. FAILS WITHOUT THAT FIX: the
            % seed check and the run's check 3 were not looked at, so the
            % refit was compared and the base fits were taken.
            s4 = folders('S4');
            Rs4 = jsondecode(fileread(fullfile(s4, 'run_result.json')));
            copies = struct('hash', t.folder('role_S4_copy_other_hash'), 'gate', t.folder('role_S4_copy_gate16_failed'), ...
                'seed', t.folder('role_S4_copy_seed_failed'), 'check3', t.folder('role_S4_copy_check3_failed'));
            for c = fieldnames(copies)'
                for part = {'run_result.json', 'record', 'result'}
                    copyfile(fullfile(s4, part{1}), fullfile(copies.(c{1}), part{1}));
                end
            end
            txt = strrep(fileread(fullfile(copies.hash, 'run_result.json')), Rs4.data_sha256, repmat('0', 1, 64));
            localWriteText(fullfile(copies.hash, 'run_result.json'), txt);
            localSetFirstFitField(copies.gate, @(e) setfield(e, 'gate', setfield(e.gate, 'x16', ...
                setfield(e.gate.x16, 'passed', false)))); %#ok<SFLD>
            localSetFirstFitField(copies.seed, @(e) setfield(e, 'seed_check', setfield(e.seed_check, 'agrees', false))); %#ok<SFLD>
            localSetFirstFitField(copies.check3, @(e) setfield(e, 'check3_run_passed', false)); %#ok<SFLD>
            named = @(folder) struct('a15', struct('run_folder', folder, 'fit_index', 1), ...
                'a16', struct('run_folder', folder, 'fit_index', 1));
            opHash = op; opHash.base_fits = named(copies.hash);
            opGate = op; opGate.base_fits = named(copies.gate);
            opSeed = op; opSeed.base_fits = named(copies.seed);
            opCheck3 = op; opCheck3.base_fits = named(copies.check3);
            % Fifth column: further harness options of the P5 run.
            p5cases = { ...
                'other_source', 'S4-small-9', op, {'not of the source dataset S4-small-9', 'not of the source dataset S4-small-9'}, {}; ...
                'other_hash', 'S4-small-1', opHash, {'data_sha256 is not', 'data_sha256 is not'}, {}; ...
                'gate16_failed', 'S4-small-1', opGate, {'', 'did not pass the gate of analysis 16'}, {}; ...
                'refit_seed', 'S4-small-1', op, {'the refit, did not pass the seed check', 'the refit, did not pass the seed check'}, ...
                    {'EngineSeed', 12345}; ...
                'base_seed', 'S4-small-1', opSeed, {'did not pass the seed check (seed_check)', 'did not pass the seed check (seed_check)'}, {}; ...
                'base_check3', 'S4-small-1', opCheck3, {'check 3 did not pass', 'check 3 did not pass'}, {}};
            for c = 1:size(p5cases, 1)
                tag = ['P5 ' p5cases{c, 1}];
                [R, d] = t.runRole(['role_P5_' p5cases{c, 1}], {'pass'}, {'role', 'P5', 'cell', 'small', ...
                    'dataset_id', ['P5-' p5cases{c, 1}], 'run_id', ['P5-' p5cases{c, 1} '-r1'], ...
                    'source_dataset_id', p5cases{c, 2}, 'source_run_folder', s4, 'variant', p5cases{c, 3}}, sm{:}, p5cases{c, 5}{:});
                t.assertEqual(R.status, 'completed', [tag ': ' R.message]);
                for a = [15 16]
                    E = jsondecode(fileread(fullfile(d, sprintf('%s__half_t3_0.10.a%d.p5.json', p5cases{c, 2}, a))));
                    want = p5cases{c, 4}{a - 14};
                    if isempty(want)
                        % This analysis's base fit passes the check: it was
                        % taken (whatever the comparison then found).
                        t.verifyEqual(E.base_fit_id, 'S4-small-1-r1.fit1', sprintf('%s, analysis %d', tag, a));
                    else
                        t.verifyFalse(E.compared, sprintf('%s, analysis %d', tag, a));
                        t.verifyEmpty(E.base_fit_id, sprintf('%s, analysis %d', tag, a));
                        t.verifySubstring(E.not_compared_reason, want, sprintf('%s, analysis %d', tag, a));
                    end
                end
            end
        end

        % =================================================================
        % Refusals before any work
        % =================================================================
        function testSpecificationsThatAreRefusedBeforeAnyWork(t)
            seams = struct('repo_state_fcn', @PsyRATGamma1516DriverHarness.cleanRepo, ...
                'fit_fcn', @(varargin) error('test:mustNotFit', 'Nothing may be fitted.'));
            hash = repmat('a', 1, 64);
            % A role whose ranks are scored, without a remainder reading.
            d = t.folder('refuse_reading');
            spec = PsyRATGamma1516DriverHarness.spec(d, 'data_sha256', hash, 'remainder_reading', []);
            R = PsyRATGamma1516Driver.run(PsyRATGamma1516DriverHarness.writeSpec(spec), seams);
            t.verifyEqual(R.status, 'refused_to_run');
            t.verifySubstring(R.message, 'remainder_reading');
            % So is a role whose ranks are NOT scored: every role but 'check'
            % names the reading it was run under.
            d = t.folder('refuse_reading_P4');
            spec = PsyRATGamma1516DriverHarness.spec(d, 'data_sha256', hash, 'role', 'P4', 'cell', 'small', ...
                'source_dataset_id', 'S4-small-1');
            R = PsyRATGamma1516Driver.run(PsyRATGamma1516DriverHarness.writeSpec(spec), seams);
            t.verifyEqual(R.status, 'refused_to_run');
            t.verifySubstring(R.message, 'remainder_reading');
            % 'check' is run without one (an analysis-15 result carries no
            % generating value under any reading): the refusal that follows
            % here is about the dataset, not about the reading.
            d = t.folder('no_reading_check');
            spec = PsyRATGamma1516DriverHarness.spec(d, 'data_sha256', hash, 'role', 'check', 'analysis', 15, 'variant', ...
                struct('check', struct('design_name', 'S1', 'generating_prior', 'shipped', 'fit_prior', 'shipped', 'fixed_centers', true)));
            R = PsyRATGamma1516Driver.run(PsyRATGamma1516DriverHarness.writeSpec(spec), seams);
            t.verifyEqual(R.status, 'refused_to_run');
            t.verifySubstring(R.message, 'not the dataset of the manifest');
            % The engine's CmdStan folder and the run folder on two volumes:
            % the chain files could not be moved beside the recordings, so
            % the run is refused, with both paths. HOME is pointed at a
            % folder with a Desktop for the duration, so that the folder the
            % engine would use is known here; the volumes come from the seam.
            d = t.folder('refuse_two_volumes');
            home = t.folder('home_for_the_volume_check');
            mkdir(fullfile(home, 'Desktop'));
            homeVar = 'HOME';
            if ispc, homeVar = 'USERPROFILE'; end
            oldHome = getenv(homeVar);
            t.addTeardown(@() setenv(homeVar, oldHome));
            setenv(homeVar, home);
            spec = PsyRATGamma1516DriverHarness.spec(d, 'data_sha256', hash, 'remainder_reading', t.ReadingOfOtherTests);
            two = seams;
            two.volume_fcn = @(folder) localFakeVolume(folder, d);
            R = PsyRATGamma1516Driver.run(PsyRATGamma1516DriverHarness.writeSpec(spec), two);
            setenv(homeVar, oldHome);
            t.verifyEqual(R.status, 'refused_to_run');
            t.verifySubstring(R.message, fullfile(home, 'Desktop', 'PsyRAT_CmdStan'));
            t.verifySubstring(R.message, d);
            t.verifySubstring(R.message, 'cannot be scored');
            t.verifyEqual(R.cmdstan_folder.same_volume, false);
            % One volume: the same specification gets past this check (and
            % is then refused for its data hash, which is not the dataset's).
            d = t.folder('one_volume');
            setenv(homeVar, home);
            spec = PsyRATGamma1516DriverHarness.spec(d, 'data_sha256', hash, 'remainder_reading', t.ReadingOfOtherTests);
            one = seams;
            one.volume_fcn = @(folder) 'one volume';
            R = PsyRATGamma1516Driver.run(PsyRATGamma1516DriverHarness.writeSpec(spec), one);
            setenv(homeVar, oldHome);
            t.verifyEqual(R.status, 'refused_to_run');
            t.verifySubstring(R.message, 'not the dataset of the manifest');
            t.verifyEqual(R.cmdstan_folder.same_volume, true);
            % An unknown value of missing_occasions.
            d = t.folder('refuse_missing_occasions_unknown');
            spec = PsyRATGamma1516DriverHarness.spec(d, 'data_sha256', hash, 'remainder_reading', t.ReadingOfOtherTests, ...
                'missing_occasions', 'some');
            R = PsyRATGamma1516Driver.run(PsyRATGamma1516DriverHarness.writeSpec(spec), seams);
            t.verifyEqual(R.status, 'refused_to_run');
            t.verifySubstring(R.message, 'missing_occasions must be one of');
            % An unknown reading.
            d = t.folder('refuse_reading_unknown');
            spec = PsyRATGamma1516DriverHarness.spec(d, 'data_sha256', hash, 'remainder_reading', 'both');
            R = PsyRATGamma1516Driver.run(PsyRATGamma1516DriverHarness.writeSpec(spec), seams);
            t.verifyEqual(R.status, 'refused_to_run');
            % A relative run folder, and one with a blank in its name: the
            % file of the specification is in a usable folder, out_dir is not.
            d = t.folder('refuse_out_dir');
            for bad = {'relative/folder', fullfile(d, 'with blank')}
                spec = PsyRATGamma1516DriverHarness.spec(d, 'data_sha256', hash);
                spec.out_dir = bad{1};
                file = fullfile(d, 'run_spec.json');
                fid = fopen(file, 'w'); fwrite(fid, PsyRATGamma1516Driver.toJson(spec), 'char'); fclose(fid);
                R = PsyRATGamma1516Driver.run(file, seams);
                t.verifyEqual(R.status, 'refused_to_run');
                t.verifySubstring(R.message, 'out_dir');
                delete(fullfile(d, 'run_result.json'));
            end
            % generate does not write into a folder that is in use.
            g = t.folder('generate_twice');
            file = PsyRATGamma1516DriverHarness.writeSpec(PsyRATGamma1516DriverHarness.spec(g));
            first = PsyRATGamma1516Driver.generate(file);
            t.assertEqual(first.status, 'generated', first.message);
            before = fileread(fullfile(g, 'generate_result.json'));
            second = PsyRATGamma1516Driver.generate(file);
            t.verifyEqual(second.status, 'refused_to_run');
            t.verifyEqual(fileread(fullfile(g, 'generate_result.json')), before);
            % A specification that cannot be read, in a folder that holds the
            % result of a run: that result is not overwritten.
            fid = fopen(fullfile(g, 'run_result.json'), 'w'); fwrite(fid, '{"status":"completed"}', 'char'); fclose(fid);
            fid = fopen(fullfile(g, 'broken_spec.json'), 'w'); fwrite(fid, '{not json', 'char'); fclose(fid);
            R = PsyRATGamma1516Driver.run(fullfile(g, 'broken_spec.json'), seams);
            t.verifyEqual(R.status, 'refused_to_run');
            t.verifyEqual(fileread(fullfile(g, 'run_result.json')), '{"status":"completed"}');
        end

        % =================================================================
        % The toolchain of a run
        % =================================================================
        function testToolchainIsCopiedFromTheEvidenceOfAResultAndNeverInvented(t)
            keys = PsyRATGamma1516Driver.ToolchainKeys;
            % A result WITH the evidence, in the fields of the capture and
            % the fit certificate (harness, withToolchain): every key is the
            % recorded value. The header values are those of a CmdStan 2.38.0
            % chain: version 2.38.0, 'stanc3 v2.38.0', a flag line present and
            % empty; this CmdStan has no make/local.
            [R, expected] = PsyRATGamma1516DriverHarness.withToolchain(struct());
            [T, info] = PsyRATGamma1516Driver.toolchainFromResult(R);
            t.verifyEqual(T, expected);
            t.verifyEqual(fieldnames(T)', keys);
            t.verifyEmpty(info.missing);
            t.verifyEqual(info.matlabstan_location, 'toolbox');
            % A result WITHOUT it (a toolbox before unit 9, or a stub): every
            % key null, each with its reason.
            [T, info] = PsyRATGamma1516Driver.toolchainFromResult(PsyRATGammaRefitHarness.rel(16));
            t.verifyTrue(all(structfun(@isempty, T)));
            t.verifyEqual(info.missing, keys);
            t.verifySubstring(info.why.stanc_sha256, 'has no cmdstan_build.stanc_sha256');
            t.verifySubstring(info.why.matlabstan_sha256, 'no fit certificate');
            [T, info] = PsyRATGamma1516Driver.toolchainFromResult(struct());
            t.verifyTrue(all(structfun(@isempty, T)));
            t.verifySubstring(info.why.stan_version, 'no sampler record');

            % ONE VALUE ACROSS CHAINS: a chain with another version makes the
            % key null; the other keys keep their values.
            D = R;
            D.out.sampler_diag{1}.args_echo.stan_version{3} = '2.37.0';
            [T, info] = PsyRATGamma1516Driver.toolchainFromResult(D);
            t.verifyEmpty(T.stan_version);
            t.verifySubstring(info.why.stan_version, 'differs across chains or strata (2.37.0 | 2.38.0)');
            t.verifyEqual(info.missing, {'stan_version'});
            t.verifyEqual(T.stanc_sha256, expected.stanc_sha256);
            % ... AND ACROSS STRATA: a second stratum built with another stanc.
            D = R;
            D.out.sampler_diag{2} = D.out.sampler_diag{1};
            D.out.sampler_diag{2}.cmdstan_build.stanc_sha256 = repmat('00', 1, 32);
            [T, info] = PsyRATGamma1516Driver.toolchainFromResult(D);
            t.verifyEmpty(T.stanc_sha256);
            t.verifySubstring(info.why.stanc_sha256, 'differs');
            t.verifyEqual(T.stan_version, '2.38.0');
            % The capture's marks for "not available" are never passed on as
            % values: an unreadable stanc, a version or flag line that was
            % not echoed, an empty stanc version.
            D = R;
            D.out.sampler_diag{1}.cmdstan_build.stanc_sha256 = '';
            D.out.sampler_diag{1}.args_echo.stan_version{2} = '';
            D.out.sampler_diag{1}.args_echo.stanc_version{1} = '<empty>';
            D.out.sampler_diag{1}.args_echo.stancflags{4} = '<not_echoed>';
            [T, info] = PsyRATGamma1516Driver.toolchainFromResult(D);
            t.verifyEqual(info.missing, {'stanc_sha256', 'stan_version', 'stanc_version', 'stancflags'});
            t.verifyEqual(T.make_local_sha256, 'absent');
            % Flags that were echoed are passed on as the capture stores
            % them, the hash of their text.
            D = R;
            D.out.sampler_diag{1}.args_echo.stancflags = repmat({['sha256:' repmat('9f', 1, 32)]}, 1, 4);
            T = PsyRATGamma1516Driver.toolchainFromResult(D);
            t.verifyEqual(T.stancflags, ['sha256:' repmat('9f', 1, 32)]);
            % A MatlabStan directory the certificate could not hash is null.
            D = R;
            D.out.gamma_difftrt_certificate.fit.files(2).status = 'not_running';
            D.out.gamma_difftrt_certificate.fit.files(2).sha256 = '';
            [T, info] = PsyRATGamma1516Driver.toolchainFromResult(D);
            t.verifyEmpty(T.matlabstan_sha256);
            t.verifySubstring(info.why.matlabstan_sha256, 'not_running');
        end

        function testARunReportsTheToolchainItsSavedResultRecords(t)
            % Through run: the synthetic results carry the CmdStan evidence of
            % the capture, the product's finalize adds the fit certificate,
            % the wrapper saves both with the result, and run_result.json has
            % the values and no warning about them.
            sm = t.small();
            [R, d] = t.runS1('toolchain', {'pass'}, 'WithToolchain', true, sm{:});
            t.assertEqual(R.status, 'completed', R.message);
            [~, expected] = PsyRATGamma1516DriverHarness.withToolchain(struct());
            J = jsondecode(fileread(fullfile(d, 'run_result.json')));
            % The MatlabStan hash is NOT the planted one: the product's
            % finalize writes its own fit certificate into the saved result
            % (psyrat_gamma_difftrt_finalize, out.gamma_difftrt_certificate)
            % and the driver reports what that record holds. The expected
            % value is therefore read here from the saved result itself.
            L = load(fullfile(d, 'result', 'g1516_result.psyrat'), '-mat');
            files = L.psyrat_data.rel.out.gamma_difftrt_certificate.fit.files;
            clear L
            j = find(strncmp({files.path}, 'bundled_dependents/MatlabStan-', 30) & strcmp({files.kind}, 'directory'));
            t.assertNumElements(j, 1, 'the saved result''s fit certificate has no single MatlabStan directory entry');
            t.verifyEqual(files(j).status, 'hashed');
            t.verifyNotEmpty(regexp(files(j).sha256, '^[0-9a-f]{64}$', 'once'));
            expected.matlabstan_sha256 = files(j).sha256;
            t.verifyEqual(J.toolchain, expected);
            t.verifyEqual(J.toolchain_evidence.source, 'saved_result');
            t.verifyEmpty(J.toolchain_evidence.missing);
            t.verifyFalse(any(contains(R.warnings, 'TOOLCHAIN INCOMPLETE')));
            % The fit's own entry has the CmdStan keys from its recording.
            t.verifyEqual(R.fits{1}.toolchain.stanc_sha256, expected.stanc_sha256);
            t.verifyEqual(R.fits{1}.toolchain.stan_version, '2.38.0');
            % The model binary's hash is evidence only: recorded per stratum,
            % and not a key of the toolchain (it differs from fit to fit).
            t.verifyFalse(isfield(J.toolchain, 'model_binary_sha256'));
            t.verifyEqual(PsyRATGamma1516DriverHarness.text(J.toolchain_evidence.model_binary_sha256), repmat('b1', 1, 32));
            % The compact copy of this run's saved result rebuilds the
            % original exactly (a small result, so both fit in memory).
            cp = R.compact_result.entries(strcmp({R.compact_result.entries.kind}, 'saved_result'));
            t.assertTrue(cp.verified, PsyRATGamma1516DriverHarness.text(cp.reason));
            original = load(fullfile(d, 'result', 'g1516_result.psyrat'), '-mat');
            rebuilt = PsyRATCompactResult.restoreFile(fullfile(d, cp.file));
            t.verifyTrue(isequaln(rebuilt, original), 'the compact copy does not rebuild the saved result');
            clear original rebuilt

            % A run that saves no result (a chain fails in the refit): the
            % CmdStan keys come from the recorded first fit, the MatlabStan
            % hash is null with its reason, and the run says so.
            [R, d] = t.runS1('toolchain_no_saved_result', {'fail_allowed', 'error:psyrat:gammaDiffTrt:chainFailed'}, ...
                'WithToolchain', true, sm{:});
            t.verifyEqual(R.status, 'chain_failed', R.message);
            J = jsondecode(fileread(fullfile(d, 'run_result.json')));
            t.verifyEqual(J.toolchain_evidence.source, 'fit_recordings');
            t.verifyEqual(J.toolchain.stanc_sha256, expected.stanc_sha256);
            t.verifyEqual(J.toolchain.make_local_sha256, 'absent');
            t.verifyEmpty(J.toolchain.matlabstan_sha256);
            t.verifyTrue(any(contains(R.warnings, 'TOOLCHAIN INCOMPLETE: matlabstan_sha256 is null')));
        end

        % =================================================================
        % Small pieces
        % =================================================================
        function testJsonNumbersAreExactAndNeverNaN(t)
            v = struct('a', pi, 'b', 1e-300, 'c', [1 2.5 NaN], 'd', [], 'e', {{}}, 'f', true, 'g', 'x"y\z', ...
                'h', int32(7), 'i', -0.1, 'k', 2^60, 'm', [1 2; 3 4]);
            v.map = PsyRATGamma1516Driver.jsonMap('15', struct('passed', false), '16', 1);
            txt = PsyRATGamma1516Driver.toJson(v);
            t.verifyEmpty(regexp(txt, 'NaN|Inf', 'once'));
            back = jsondecode(txt);
            t.verifyEqual(back.a, pi);
            t.verifyEqual(back.b, 1e-300);
            t.verifyEqual(back.i, -0.1);
            t.verifyEqual(back.k, 2^60);
            t.verifyEqual(back.g, 'x"y\z');
            t.verifyEqual(back.h, 7);
            t.verifyEmpty(back.d);
            t.verifyEmpty(back.e);
            t.verifyTrue(back.f);
            t.verifyEqual(back.m, [1 2; 3 4]);
            t.verifyFalse(back.map.x15.passed);
            t.verifySubstring(txt, '"c":[1,2.5,null]');
            t.verifySubstring(txt, '"15":{"passed":false}');
            t.verifySubstring(txt, '"h":7');
        end

        function testLongestRunOfIdenticalValues(t)
            t.verifyEqual(PsyRATGamma1516Driver.longestRun([1 2 3]), 1);
            t.verifyEqual(PsyRATGamma1516Driver.longestRun([1 1 2 2 2 3 2 2]), 3);
            t.verifyEqual(PsyRATGamma1516Driver.longestRun([5 5 5 5]), 4);
            t.verifyEqual(PsyRATGamma1516Driver.longestRun([]), 0);
        end

        function testRoleSettingsFollowTheSpecification(t)
            mk = @(varargin) PsyRATGamma1516Driver.roleSettings(PsyRATGamma1516DriverHarness.spec('x', varargin{:}));
            s = mk('role', 'S1');
            t.verifyEqual({s.design_name, s.generating_prior, s.fit_prior}, {'S1', 'shipped', 'shipped'});
            t.verifyTrue(s.fixed_centers && s.rank_scored);
            s = mk('role', 'S4', 'cell', 'three, missing');
            t.verifyEqual({s.design_name, s.generating_prior, s.fit_prior}, {'three_missing', 'realistic', 'realistic'});
            s = mk('role', 'P4', 'cell', 'two moderators');
            t.verifyEqual({s.design_name, s.fit_prior}, {'two_moderators', 'shipped'});
            t.verifyFalse(s.fixed_centers || s.rank_scored);
            s = mk('role', 'D1');
            t.verifyEqual({s.design_name, s.generating_prior, s.fit_prior}, {'reference_size', 'realistic', 'shipped'});
            t.verifyFalse(s.fixed_centers);
            s = mk('role', 'P6', 'cell', 'small');
            t.verifyEqual(s.family, 'lognormal');
            s = mk('role', 'P5', 'cell', 'small', 'variant', struct('occasion_prior', ...
                struct('row', 'half_t3_0.10', 'family', 'halft3', 'scale', 0.10)));
            t.verifyEqual(s.occasion_prior.scale, 0.10);
            t.verifyFalse(s.rank_scored);
            s = mk('role', 'pilot', 'pilot_of', 'S2');
            t.verifyEqual({s.design_name, s.fit_file_role}, {'S2', 'S2'});
            t.verifyError(@() mk('role', 'P5', 'cell', 'small'), 'PsyRATGamma1516Driver:refused');
            t.verifyError(@() mk('role', 'S4', 'cell', 'no such cell'), 'PsyRATGamma1516Driver:refused');
            t.verifyError(@() mk('role', 'check'), 'PsyRATGamma1516Driver:refused');
        end
    end

    % =====================================================================
    % Helpers
    % =====================================================================
    methods
        function d = folder(t, name)
            % A run folder of the current test. When the folders are not
            % kept it is removed when THAT test ends, so that the class never
            % holds more than one test's files (a fit file of the 24-participant
            % design is 35 MB, of the reference-size design 181 MB).
            d = fullfile(t.Root, name);
            mkdir(d);
            if ~t.Keep
                t.addTeardown(@() PsyRATGammaRefitHarness.removeDir(d));
            end
        end

        function o = small(t)
            % Harness options of a run whose files are not what is tested.
            o = {'DrawsPerChain', t.SmallDraws};
        end

        function o = ladder(t)
            % Harness options of a run at the shipped ladder, unless the
            % quick pass was asked for (class header).
            o = {};
            if t.Quick
                o = t.small();
            end
        end

        function s = scoringDir(~)
            s = strtrim(getenv('PSYRAT_G1516_SCORING_DIR'));
            if isempty(s), s = '<harness/scoring>'; end
        end

        function printLine(t, varargin)
            % A shell line for the files of a kept run folder.
            if t.Keep
                fprintf(['\n[TestGamma1516Driver] ' varargin{1} '\n'], varargin{2:end});
            end
        end

        function [spec, seams] = specWithHash(t, d, script, generate, varargin)
            % A specification of arm S1 in folder d with the hash of its
            % dataset, and the harness's seams for the scripted run.
            if nargin < 4, generate = true; end
            reading = t.ReadingOfOtherTests;
            k = find(strcmp(varargin(1:2:end), 'Reading'), 1);
            if ~isempty(k)
                reading = varargin{2 * k};
                varargin(2 * k - 1:2 * k) = [];
            end
            spec = PsyRATGamma1516DriverHarness.spec(d, 'remainder_reading', reading);
            if generate
                g = t.folder([char(java.util.UUID.randomUUID()) '_generate']);
                gs = PsyRATGamma1516DriverHarness.spec(g);
                gr = PsyRATGamma1516Driver.generate(PsyRATGamma1516DriverHarness.writeSpec(gs));
                t.assertEqual(gr.status, 'generated', gr.message);
                spec.data_sha256 = gr.data_sha256;
            end
            seams = PsyRATGamma1516DriverHarness.install(t, script, varargin{:});
        end

        function [R, d] = runRole(t, name, script, overrides, varargin)
            % One run of a role: its dataset is generated first for the hash.
            % Further arguments are options of the harness.
            d = t.folder(name);
            g = t.folder([name '_generate']);
            gs = PsyRATGamma1516DriverHarness.spec(g, overrides{:});
            gr = PsyRATGamma1516Driver.generate(PsyRATGamma1516DriverHarness.writeSpec(gs));
            t.assertEqual(gr.status, 'generated', gr.message);
            spec = PsyRATGamma1516DriverHarness.spec(d, 'remainder_reading', 'event_rows', overrides{:});
            spec.data_sha256 = gr.data_sha256;
            seams = PsyRATGamma1516DriverHarness.install(t, script, varargin{:});
            R = PsyRATGamma1516Driver.run(PsyRATGamma1516DriverHarness.writeSpec(spec), seams);
        end

        function [R, d, state, before] = runS1(t, name, script, varargin)
            d = t.folder(name);
            [spec, seams] = t.specWithHash(d, script, true, varargin{:});
            before = struct('rng', rng);
            R = PsyRATGamma1516Driver.run(PsyRATGamma1516DriverHarness.writeSpec(spec), seams);
            state = PsyRATGamma1516DriverHarness.state();
        end

        function verifyResultIsLast(t, d)
            % run_result.json exists, no temporary name is left, and no file
            % of the run folder is newer than it, except what is made after
            % it by design: the compact copies and compact_result.json.
            t.verifyTrue(isfile(fullfile(d, 'run_result.json')), 'run_result.json is missing');
            L = dir(fullfile(d, '**', '*'));
            L = L(~[L.isdir]);
            t.verifyFalse(any(endsWith({L.name}, '.tmp')), 'a temporary file was left behind');
            me = L(strcmp({L.name}, 'run_result.json'));     % a run folder holds one
            t.verifyNumElements(me, 1);
            others = L(~(strcmp({L.name}, 'run_result.json') | strcmp({L.name}, 'run_spec.json') | ...
                strcmp({L.name}, 'compact_result.json')) & ~contains({L.folder}, 'wrong_order') & ...
                ~endsWith({L.folder}, [filesep 'compact']));
            if ~isempty(others) && ~isempty(me)
                t.verifyGreaterThanOrEqual(me(1).datenum, max([others.datenum]), 'a file was written after run_result.json');
            end
            J = jsondecode(fileread(fullfile(d, 'run_result.json')));
            t.verifyTrue(any(strcmp(J.status, {'completed', 'check3_failed', 'dataset_refused', 'chain_failed', ...
                'wall_cap', 'early_check_failed', 'refused_to_run', 'driver_error'})));
        end

        function meta = checkFitFile(t, jsonFile, sampling)
            % What the Python validator checks, asserted here on the files as
            % written (fitfile.validate): required keys, the iteration ladder,
            % the size and hash of the binary, the nesting of the two gated
            % sets, and every printed endpoint against the quantile of its
            % own column.
            meta = jsondecode(fileread(jsonFile));
            for k = {'schema', 'fit_id', 'dataset_id', 'data_sha256', 'data_sha256_generated', 'generating_values', ...
                    'role', 'design', 'cell', 'stratum', 'run_index', ...
                    'seed', 'fit_index', 'is_first_fit', 'is_refit', 'sampler', 'draws', 'quantities', 'gate', ...
                    'elapsed_minutes', 'provenance'}
                t.verifyTrue(isfield(meta, k{1}), ['missing key ' k{1}]);
            end
            % The record of the generating values, as fitfile.py requires it:
            % two flags, a reason exactly when nothing was written, and the
            % reading; and not_for_scoring is never present and empty.
            gv = meta.generating_values;
            t.verifyTrue(all(isfield(gv, {'written', 'withheld_reason', 'required_for_ranks', 'remainder_reading'})));
            t.verifyTrue(islogical(gv.written) && islogical(gv.required_for_ranks));
            t.verifyEqual(isempty(gv.withheld_reason), gv.written, 'a reason is given exactly when no generating value was written');
            if isfield(meta, 'not_for_scoring')
                t.verifyNotEmpty(meta.not_for_scoring);
            end
            [~, stem] = fileparts(jsonFile);
            t.verifyEqual([meta.fit_id '.fit'], stem);
            t.verifyEqual(meta.schema, 'psyrat-g1516-fit/1');
            t.verifyEqual(meta.draws.iterations, sampling);
            t.verifyEqual(meta.sampler.sampling, sampling);
            t.verifyEqual(meta.sampler.chains, 4);
            t.verifyEqual(meta.draws.sampler_columns, {'lp__'; 'energy__'; 'divergent__'; 'treedepth__'});
            bin = fullfile(fileparts(jsonFile), meta.draws.file);
            info = dir(bin);
            t.verifyEqual(info.bytes, 8 * meta.draws.iterations * meta.draws.chains * (meta.draws.n_quantities + 4));
            t.verifyEqual(PsyRATGamma1516Driver.sha256File(bin), meta.draws.sha256);
            q = meta.quantities;
            t.verifyEqual(numel(q), meta.draws.n_quantities);
            t.verifyEqual(numel(unique({q.name})), numel(q));
            t.verifyTrue(all(ismember({q.class}, {'bounded', 'positive', 'signed'})));
            t.verifyFalse(any([q.in15] & ~[q.in16]), 'a quantity is gated for analysis 15 and not for 16');
            t.verifyFalse(any([q.primary15] & ~[q.primary16]));
            X = PsyRATGamma1516Driver.readFitFile(jsonFile);
            worst = 0;
            for j = 1:numel(q)
                v = q(j).matlab.values;
                t.verifyTrue(all(isfield(v, {'rhat', 'ess_bulk', 'ess_tail', 'mcse_mean', 'ess_lower', 'ess_upper', 'khat', 'mean', 'sd'})));
                if q(j).has_printed_interval
                    x = reshape(X(:, :, j), [], 1);
                    scale = max(abs(q(j).printed_lower), abs(q(j).printed_upper)) + std(x);
                    worst = max(worst, abs(q(j).printed_lower - quantile(x, 0.025)) / scale);
                    worst = max(worst, abs(q(j).printed_upper - quantile(x, 0.975)) / scale);
                else
                    t.verifyEmpty(q(j).printed_lower);
                end
            end
            t.verifyLessThanOrEqual(worst, 1e-9, 'a printed endpoint is not the quantile of its written draws');
            for a = {'x15', 'x16'}
                g = meta.gate.(a{1});
                t.verifyTrue(all(isfield(g, {'passed', 'codes', 'refit_allowed', 'sampler'})));
                t.verifyTrue(g.passed == isempty(g.codes), 'a gate passes with codes or fails without');
            end
            t.verifyFalse(meta.gate.x16.passed && ~meta.gate.x15.passed);
        end
    end
end

% =========================================================================
% local functions
% =========================================================================
function y = localPlantZero(y, row)
y(row) = 0;
end

function y = localPlantValue(y, row, value)
% Put VALUE at ROW of the transmitted scores (a refusal planted by value).
y(row) = value;
end

function localSetAttempt(recordDir, k, value)
% Make the recording of fit k say that it is fit VALUE (its marker is left).
file = fullfile(recordDir, sprintf('gamma_difftrt_fit_attempt%02d_0001.mat', k));
S = load(file);
S.fit_info.attempt = value;
save(file, '-struct', 'S', '-v7');
end

function sd = localChangeOneScore(sd)
% Stan data that are not the generated table: one score changed.
sd.meas(7) = 1.5 * sd.meas(7);
end

function h = localHashOfNoDataset()
% A well-formed data hash that is no dataset's.
h = repmat('a', 1, 64);
end

function notes = localNotes(C3)
% The notes of a decoded check3.json as a row cell of text.
notes = C3.notes;
if ischar(notes), notes = {notes}; end
notes = reshape(notes, 1, []);
end

function v = localFakeVolume(folder, runFolder)
% A volume name for the seam volume_fcn: the run folder on one volume,
% everything else on another.
v = 'volume of everything else';
if strncmp(folder, runFolder, numel(runFolder))
    v = 'volume of the run folder';
end
end

function localWriteRunForCompare(folder, b, bs, rocc)
% The files of a run folder that compareRuns reads, for fit 1: the capture's
% recording of the Stan data (the same in every folder), and the recording
% of the fit with its marker. The result stores b and b_sigma as cells of
% scalars and r_occ as a numeric array, as production does, beside fields
% that are no draw fields.
record = fullfile(folder, 'record');
mkdir(record);
cap = struct('stan_data', struct('NOBS', 3, 'meas', [1.5; 2.5; 3.5]), ...
    'sampler_args', struct('seed', 4711, 'num_samples', size(b, 1))); %#ok<NASGU>
save(fullfile(record, 'gamma_difftrt_record_stratum001_0001.mat'), '-struct', 'cap');
REL = struct();
REL.out = struct('b', {{num2cell(b)}}, 'b_sigma', {{num2cell(bs)}}, 'r_occ', {{rocc}}, ...
    'labels', {{'G1'}}, 'dimz', {{[0.5; -0.5]}}, 'nocc', 3);
if isempty(rocc)
    REL.out = rmfield(REL.out, 'r_occ');      % a result that does not store r_occ at all
end
S = struct('REL', REL, 'attempt', struct('decision', 'accept'), 'fit_info', struct('attempt', 1)); %#ok<NASGU>
file = fullfile(record, 'gamma_difftrt_fit_attempt01_0001.mat');
save(file, '-struct', 'S');
info = dir(file);
D = struct('schema', 4, 'attempt', 1, 'complete', true, 'result_recorded', true, 'bytes', info.bytes); %#ok<NASGU>
save(fullfile(record, 'gamma_difftrt_fit_attempt01_0001.done.mat'), '-struct', 'D');
end

function x = localBump(x)
% One value of an array changed.
x(5) = x(5) + 1;
end

function localSetFirstFitField(folder, change)
% Change the entry of fit 1 in the run_result.json of a copied run folder
% (CHANGE: a handle that takes the entry and returns it changed).
R = jsondecode(fileread(fullfile(folder, 'run_result.json')));
fits = R.fits;
if ~iscell(fits), fits = num2cell(fits); end
fits{1} = change(fits{1});
R.fits = fits;
localWriteText(fullfile(folder, 'run_result.json'), jsonencode(R));
end

function localWriteText(file, txt)
% Write a text file, replacing it.
fid = fopen(file, 'w');
fwrite(fid, txt, 'char');
fclose(fid);
end

function R = localWithoutField(R, name)
% A result without the field NAME of R.out (when it has one).
if isfield(R, 'out') && isfield(R.out, name)
    R.out = rmfield(R.out, name);
end
end

function localWriteGarbage(file)
fid = fopen(file, 'w');
fwrite(fid, 'this is not a MAT-file', 'char');
fclose(fid);
end

function x = localAlter(name, x, target, how, extra)
% Damage the column of one quantity (the test seam of extractFit).
%   'permute_chain_2'      the draws of chain 2 in a random order; EXTRA is
%                          the seed of a stream made here (the global stream
%                          is not touched)
%   'reverse_chain_2'      chain 2 back to front
%   'exchange_chains_1_2'  chains 1 and 2 exchanged as wholes
%   'stored_order'         EXTRA, the stored (permuted) vector, written as
%                          if it were in chain order
if ~strcmp(name, target)
    return
end
switch how
    case 'permute_chain_2'
        stream = RandStream('mt19937ar', 'Seed', extra);
        x(:, 2) = x(randperm(stream, size(x, 1)), 2);
    case 'reverse_chain_2'
        x(:, 2) = flipud(x(:, 2));
    case 'exchange_chains_1_2'
        x = x(:, [2 1 3:size(x, 2)]);
    case 'stored_order'
        x = reshape(extra(:, 1), size(x));
    otherwise
        error('test:localAlter', 'Unknown alteration %s.', how);
end
end

function [bad, unmapped] = localMappingProblems(names, prod, V)
% Production's value of each quantity against the oracle value mapped to
% the same name. Tolerance of check A2 (Spec 4): relative 1e-8, or 1e-12 in
% absolute value. bad lists '<name> production=... oracle=...'.
map = containers.Map(V.names, V.values);
bad = {};
unmapped = {};
for k = 1:numel(names)
    if ~isKey(map, names{k})
        unmapped{end+1} = names{k}; %#ok<AGROW>
        continue
    end
    a = prod(k); b = map(names{k});
    if ~(abs(a - b) <= 1e-8 * max(abs(a), abs(b)) || abs(a - b) <= 1e-12)
        bad{end+1} = sprintf('%s production=%.12g oracle=%.12g', names{k}, a, b); %#ok<AGROW>
    end
end
end

function problems = localCompareJson(a, b, where, problems)
% Two decoded JSON values: text, flags and structure exactly; numbers to a
% relative 1e-12.
if isstruct(a) && isstruct(b)
    if ~isequal(sort(fieldnames(a)), sort(fieldnames(b))) || numel(a) ~= numel(b)
        problems{end+1} = sprintf('%s: fields or sizes differ', where);
        return
    end
    f = fieldnames(a);
    for i = 1:numel(a)
        for k = 1:numel(f)
            problems = localCompareJson(a(i).(f{k}), b(i).(f{k}), sprintf('%s(%d).%s', where, i, f{k}), problems);
        end
    end
elseif iscell(a) && iscell(b)
    if numel(a) ~= numel(b)
        problems{end+1} = sprintf('%s: lengths differ', where);
        return
    end
    for i = 1:numel(a)
        problems = localCompareJson(a{i}, b{i}, sprintf('%s{%d}', where, i), problems);
    end
elseif isnumeric(a) && isnumeric(b)
    if ~isequal(size(a), size(b)) || any(abs(a(:) - b(:)) > 1e-12 * max(1, abs(a(:))))
        problems{end+1} = sprintf('%s: numbers differ', where);
    end
elseif ~isequal(a, b)
    problems{end+1} = sprintf('%s: values differ', where);
end
end
