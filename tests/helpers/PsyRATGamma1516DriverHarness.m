classdef PsyRATGamma1516DriverHarness
    %PSYRATGAMMA1516DRIVERHARNESS Drive PsyRATGamma1516Driver.run without CmdStan.
    %
    % Used by tests/TestGamma1516Driver.m. Nothing is fitted.
    %
    % HOW A RUN IS FAKED. The driver's documented test seam fit_fcn takes the
    % place of psyrat_run. The stand-in here, fit, does two things with the
    % arguments the driver built for psyrat_run:
    %   1. THE PRODUCT'S OWN PATH UP TO THE SAMPLER LAUNCH. It calls the REAL
    %      psyrat_run with those arguments and that table
    %      (PsyRATGamma1516Driver.emitStanData: the snapshot variables of
    %      psyrat_run_stan make the engine write its Stan data and program
    %      and stop before any CmdStan call). The Stan data that check 3
    %      reads in these tests, the data file, and the prior centers the
    %      synthetic result records are therefore the ones PRODUCTION built:
    %      argument parsing, the loader, the row sort, the index numbering,
    %      the prior merge and the centers are the product's, not copies.
    %   2. THE FIT, FAKED BELOW THAT. It then runs the REAL estimation
    %      wrapper (psyrat_computevarcompwarp) with the REAL prefit, postfit
    %      (and with it the recording of every fit), finalize, per-draw seam
    %      and gate, as PsyRATGammaRefitHarness does, with a stub ENGINE that
    %      returns synthetic results in the production layout
    %      (PsyRATGammaGateFixture: a real MatlabStan store and real capture
    %      records) whose participant side is that of the driver's dataset.
    %      Fit k has 2,000 * 2^(k-1) iterations per chain (the shipped
    %      ladder, specification section 3.3), unless the test asked for
    %      smaller synthetic results ('DrawsPerChain' of install): the
    %      wrapper then still asks the engine for the ladder's counts, the
    %      stub returns fewer draws, and the driver marks every fit file
    %      of such a run (draw_count_differs_from_sampler_arguments). The
    %      engine stub is on the path only for the duration of that call.
    %   gate     psyrat_gamma_difftrt_gate is replaced by a stub that calls
    %            the REAL gate (through a handle taken before the stub is put
    %            on the path) and then, when the test scripted a verdict for
    %            that fit, overwrites the VERDICT fields of the record
    %            (passed, status, codes, reasons, refit_allowed, evaluable) of
    %            each analysis. The per-quantity table stays the real gate's.
    %            Scripted verdicts: 'real' (nothing is overwritten), 'pass',
    %            'fail_allowed' (ess_endpoint_low: a code of the policy's
    %            refit-allowed list; a tail-k code is no failure code since
    %            policy version 4, owner ruling 1 of 2026-11-20), 'fail_never'
    %            (divergent_transitions), 'pass15_fail16_allowed'.
    %   capture  PsyRATGammaGateFixture.build runs the REAL capture on its fit
    %            double, and that capture's recording hook writes a file
    %            whenever PSYRAT_GAMMA_DIFFTRT_RECORD_DIR is set: a recording
    %            of the fixture's own four-count Stan data, which is no fit of
    %            the run. The synthetic results are therefore built with the
    %            variable unset (resultForTable), so that the run's record
    %            folder holds one recording of Stan data per fit and no
    %            other. [Before 2026-11-20 they were built with it set; the
    %            stray recording was created first and check 3 attributed it
    %            to fit 1.] The engine stub of this harness (engine) then
    %            writes, INSIDE the engine call as production does, what that
    %            hook writes for a fit (gamma_difftrt_record_stratum001_
    %            <n>.mat: stan_data, sampler_args, cmdstan_params, and
    %            record_info with its creation time and the full paths of
    %            the chain files), with the Stan data of step 1; and, in a
    %            folder that stands for the engine's CmdStan output folder
    %            (in production HOME/Desktop/PsyRAT_CmdStan, which MatlabStan
    %            is given as its working folder), the data file temp.data.R
    %            written with the bundled writer and four small stand-in
    %            chain files output-<c>.csv, whose base names and sizes it
    %            puts into the result as the capture does, so that the hook
    %            of postfit has chain files to move. The stand-in files hold
    %            one comment line and no draws.
    % WHAT REMAINS UNTESTED WITHOUT CMDSTAN: the sampler launch, the chain
    % files and MatlabStan's reader, the engine's extraction into REL.out,
    % the capture on a real fit (its own tests cover it on a fit double),
    % and every number a posterior would have.
    % State lives in the base-workspace variable PSYRAT_TEST_G1516DRV (the
    % stubs are separate functions and have no other shared place; the
    % convention of PsyRATGammaRefitHarness).

    methods (Static)

        % =================================================================
        % Specifications
        % =================================================================
        function spec = spec(outDir, varargin)
            % A run specification of arm S1 (analysis 16, development phase),
            % with name-value overrides. remainder_reading is null here: no
            % reading is a default anywhere, and a test that needs one names
            % it.
            spec = struct('schema', 'psyrat-g1516-run/1', 'run_id', 'S1-0001-r1', 'dataset_id', 'S1-0001', ...
                'role', 'S1', 'design', 'one_moderator', 'cell', [], 'analysis', 16, 'phase', 'development', ...
                'position', 1, 'seeds', struct('sampler', 4711, 'generator', 20261120), 'run_index', 1, ...
                'data_sha256', [], 'source_dataset_id', [], 'source_run_folder', [], 'variant', [], ...
                'cap_minutes', 600, 'worktree_root', '/not/used/with/the/seam', 'expected_head', 'testhead', ...
                'remainder_reading', [], 'out_dir', outDir);
            for k = 1:2:numel(varargin)
                spec.(varargin{k}) = varargin{k + 1};
            end
        end

        function file = writeSpec(spec)
            file = fullfile(spec.out_dir, 'run_spec.json');
            fid = fopen(file, 'w');
            fwrite(fid, PsyRATGamma1516Driver.toJson(spec), 'char');
            fclose(fid);
        end

        function txt = text(v)
            % ONE ROW OF TEXT from a value that may be anything a result or a
            % decoded JSON file holds where a reason or a message is expected:
            % an empty of any shape or class, a character row or matrix, a
            % string (scalar, array, missing), a cell of such values, a
            % number. Used wherever a test puts such a value into a
            % diagnostic, so that building the diagnostic can never be what
            % fails ('' for an empty; parts joined by '; ').
            txt = '';
            try
                if isempty(v)
                    return
                end
                if ischar(v)
                    txt = strjoin(reshape(cellstr(v), 1, []), '; ');
                elseif isstring(v)
                    v = v(~ismissing(v));
                    txt = strjoin(reshape(cellstr(v), 1, []), '; ');
                elseif iscell(v)
                    parts = cellfun(@PsyRATGamma1516DriverHarness.text, reshape(v, 1, []), 'UniformOutput', false);
                    txt = strjoin(parts(~cellfun(@isempty, parts)), '; ');
                elseif isnumeric(v) || islogical(v)
                    txt = mat2str(v);
                else
                    txt = ['<' class(v) '>'];
                end
                txt = reshape(txt, 1, []);
            catch
                txt = '<value that could not be printed>';
            end
        end

        function repo = cleanRepo(~)
            % A worktree at the expected commit with nothing uncommitted.
            repo = struct('head', 'testhead', 'dirty', false, 'detail', '', 'toolbox_under_root', true);
        end

        % =================================================================
        % Seams and stubs
        % =================================================================
        function seams = install(testCase, script, varargin)
            % Put the gate stub on the path for the rest of the test, prepare
            % the engine stub, and return the seams for
            % PsyRATGamma1516Driver.run.
            %   script   cell of verdicts or engine errors, one per fit: a
            %            scripted verdict (class header), or 'error:<id>' for a
            %            fit whose engine call raises that identifier
            % Options
            %   'Early'             logical row, one per fit: the early check of
            %                       that fit passes (default all true)
            %   'CorruptStanData'   true: one score of the RECORDED Stan data
            %                       is changed (check 3 must fail)
            %   'SwapEvents'        true: the two event indicators of the
            %                       recorded Stan data are exchanged (a
            %                       one-to-one map that is not the identity)
            %   'SwapModerators'    true: the moderator values of participants
            %                       1 and 2 are exchanged in the RECORDED
            %                       Stan data (Xdim_vec), and so in the data
            %                       file, which is written from them; scores
            %                       and indices stay as they are (review
            %                       20261126-204417-8432331169, finding 3)
            %   'DropFixedCenters'  true: the development-only fixed centers
            %                       are removed from the priors before the
            %                       product sees them, as a builder that lost
            %                       the field would behave; production then
            %                       transmits data-derived centers
            %   'AfterFit'          handle(recordDir) called after the fit and
            %                       before the driver reads the recordings
            %   'NoRecordNames'     true: the results do not name the recording
            %                       of their Stan data (as a toolbox without
            %                       that record would leave them), so the
            %                       markers name none and the driver has to
            %                       fall back to the creation times
            %   'WithToolchain'     true: every synthetic result carries the
            %                       toolchain evidence of a real fit
            %                       (withToolchain), which the results of the
            %                       fixture do not have
            %   'EngineSeed'        numeric row, one per fit: the seed the
            %                       engine double is CALLED WITH for that fit
            %                       in place of the seed the wrapper passed
            %                       (NaN: the wrapper's seed). It stands for a
            %                       wrapper or engine that substitutes a seed;
            %                       the result, the capture-like recording and
            %                       the attempt record then carry that seed,
            %                       as they would in production
            %   'EchoSeed'          cell row, one per fit: '' (the echo as the
            %                       capture made it), 'mismatch' (the capture
            %                       reports chain 2's echoed seed as different
            %                       from its arguments) or 'unread' (chain 3's
            %                       header was not read)
            %   'AlterDataFile'     logical row, one per fit: the data file of
            %                       that fit is written with one score changed
            %                       while the recorded Stan data are not, as
            %                       a file another job overwrote between the
            %                       capture and the sampler launch would be
            %   'DrawsPerChain'     iterations per chain of the FIRST fit's
            %                       synthetic result (fit k has 2^(k-1) times
            %                       as many). Default 2000, the shipped
            %                       ladder. A smaller number makes a run
            %                       faster in proportion (the gate, the
            %                       per-draw seam and every save and load of
            %                       a result scale with the draws); its fit
            %                       files then hold fewer draws than the
            %                       sampler arguments say and are marked for
            %                       it by the driver. For tests of statuses,
            %                       decisions and flags, not of the files.
            p = inputParser;
            p.addParameter('Early', true(1, numel(script)));
            p.addParameter('CorruptStanData', false);
            p.addParameter('SwapEvents', false);
            p.addParameter('SwapModerators', false);
            p.addParameter('DropFixedCenters', false);
            p.addParameter('AfterFit', []);
            p.addParameter('DrawsPerChain', 2000);
            p.addParameter('NoRecordNames', false);
            p.addParameter('WithToolchain', false);
            p.addParameter('EngineSeed', nan(1, numel(script)));
            p.addParameter('EchoSeed', repmat({''}, 1, numel(script)));
            p.addParameter('AlterDataFile', false(1, numel(script)));
            p.parse(varargin{:});
            % The handle to the REAL gate is taken once, before the stub
            % shadows the name; a second installation in the same test reuses
            % it (the name would then resolve to the stub).
            again = evalin('base', 'exist(''PSYRAT_TEST_G1516DRV'', ''var'')') == 1;
            if again
                old = PsyRATGamma1516DriverHarness.state();
                realGate = old.real_gate;
                engineFolder = old.engine_folder;
            else
                realGate = @psyrat_gamma_difftrt_gate;
                % The engine stub of PsyRATGammaRefitHarness, in a folder that
                % fit puts on the path only while the wrapper runs.
                engineFolder = tempname;
                mkdir(engineFolder);
                PsyRATGammaRefitHarness.writeText(fullfile(engineFolder, 'psyrat_computevarcomp.m'), sprintf([ ...
                    'function REL = psyrat_computevarcomp(varargin)\n' ...
                    'REL = PsyRATGamma1516DriverHarness.engine(varargin{:});\n' ...
                    'end\n']));
                testCase.addTeardown(@() PsyRATGammaRefitHarness.removeDir(engineFolder));
            end
            S = struct('script', {script}, 'early', p.Results.Early, 'corrupt', p.Results.CorruptStanData, ...
                'swap_events', p.Results.SwapEvents, 'swap_moderators', p.Results.SwapModerators, 'drop_centers', p.Results.DropFixedCenters, ...
                'after_fit', p.Results.AfterFit, 'gate_calls', 0, 'real_gate', realGate, ...
                'draws_per_chain', p.Results.DrawsPerChain, 'no_record_names', p.Results.NoRecordNames, ...
                'with_toolchain', p.Results.WithToolchain, ...
                'engine_folder', engineFolder, 'saved_sha', '', 'fit_calls', 0, 'program', '', ...
                'stan_data', [], 'data_file', '', 'chain_folder', '', 'seed', NaN, 'engine_returns', 0, ...
                'grow_after_capture', false, 'engine_seed', p.Results.EngineSeed, ...
                'echo_seed', {p.Results.EchoSeed}, 'alter_data_file', p.Results.AlterDataFile, ...
                'engine_calls', 0, 'engine_seeds', zeros(1, 0));
            assignin('base', 'PSYRAT_TEST_G1516DRV', S);
            seams = struct('fit_fcn', @PsyRATGamma1516DriverHarness.fit, ...
                'repo_state_fcn', @PsyRATGamma1516DriverHarness.cleanRepo, 'cmdstan_version', 'none (stub engine)');
            if again
                return
            end
            folder = tempname;
            mkdir(folder);
            PsyRATGammaRefitHarness.writeText(fullfile(folder, 'psyrat_gamma_difftrt_gate.m'), sprintf([ ...
                'function [G,timing] = psyrat_gamma_difftrt_gate(REL,sel,varargin)\n' ...
                '[G,timing] = PsyRATGamma1516DriverHarness.gate(REL,sel);\n' ...
                'end\n']));
            testCase.addTeardown(@() PsyRATGammaRefitHarness.removeDir(folder));
            testCase.addTeardown(@() rmpath(folder));
            testCase.addTeardown(@() evalin('base', 'clear PSYRAT_TEST_G1516DRV'));
            addpath(folder, '-begin');
            clear psyrat_gamma_difftrt_gate
        end

        function S = state()
            S = evalin('base', 'PSYRAT_TEST_G1516DRV');
        end

        function installEngineOnly(testCase, chainFolder, varargin)
            % For a test that drives the wrapper itself
            % (PsyRATGammaRefitHarness.runWarp, with that harness's results
            % and scripted gate): put the engine stub of THIS harness on the
            % path for the rest of the test, so that every fit has stand-in
            % chain files in chainFolder and, when the recording directory is
            % set, a capture-like recording. A second call in the same test
            % starts a fresh state and leaves the path as it is.
            %   'GrowAfterCapture'  true: one chain file grows after its size
            %                       was put into the result, as a file would
            %                       that another process wrote to; the hook
            %                       of postfit must then move nothing
            %   'NoRecordNames'     true: the results do not name the
            %                       capture-like recording (no bound
            %                       capture); the hook must then move
            %                       nothing and hash no data file
            % The stub writes, for every fit, a stand-in data file
            % temp.data.R in chainFolder holding one comment line that names
            % the fit, and the capture-like recording names it, so that the
            % hook has a data file of THAT fit to hash. When the recording
            % directory is set and the names are on, every result names its
            % recording (out.gamma_difftrt_record{1}), as the capture's do.
            p = inputParser;
            p.addParameter('GrowAfterCapture', false);
            p.addParameter('NoRecordNames', false);
            p.parse(varargin{:});
            again = evalin('base', 'exist(''PSYRAT_TEST_G1516DRV'', ''var'')') == 1;
            S = struct('chain_folder', chainFolder, 'stan_data', [], 'data_file', fullfile(chainFolder, 'temp.data.R'), ...
                'seed', NaN, 'engine_returns', 0, 'grow_after_capture', p.Results.GrowAfterCapture, ...
                'no_record_names', p.Results.NoRecordNames, 'engine_seed', [], 'echo_seed', {{}}, ...
                'alter_data_file', [], 'engine_calls', 0, 'engine_seeds', zeros(1, 0));
            assignin('base', 'PSYRAT_TEST_G1516DRV', S);
            if again
                return
            end
            folder = tempname;
            mkdir(folder);
            PsyRATGammaRefitHarness.writeText(fullfile(folder, 'psyrat_computevarcomp.m'), sprintf([ ...
                'function REL = psyrat_computevarcomp(varargin)\n' ...
                'REL = PsyRATGamma1516DriverHarness.engine(varargin{:});\n' ...
                'end\n']));
            testCase.addTeardown(@() PsyRATGammaRefitHarness.removeDir(folder));
            testCase.addTeardown(@() PsyRATGamma1516DriverHarness.removeEngineStub(folder));
            testCase.addTeardown(@() evalin('base', 'clear PSYRAT_TEST_G1516DRV'));
            addpath(folder, '-begin');
            clear psyrat_computevarcomp
        end

        function fit(varargin)
            % Stand-in for psyrat_run (class header).
            S = PsyRATGamma1516DriverHarness.state();
            S.fit_calls = S.fit_calls + 1;
            assignin('base', 'PSYRAT_TEST_G1516DRV', S);
            args = varargin;
            a = struct();
            for k = 1:2:numel(args)
                a.(args{k}) = args{k + 1};
            end
            if S.drop_centers && isfield(a, 'priors')
                a.priors.gamma = rmfield(a.priors.gamma, 'dynamic_trt_fixed_centers');
                args{find(strcmp(args(1:2:end), 'priors')) * 2} = a.priors;
            end
            analysis = 15 + (a.ssubjrel == 2);
            tbl = a.data;

            % ---- 1. the product's own path up to the sampler launch ------------
            [sd, program] = PsyRATGamma1516Driver.emitStanData(args, a.savepath);
            if S.corrupt
                sd.meas(7) = 1.5 * sd.meas(7);
            end
            if S.swap_events
                m1 = sd.meas1; sd.meas1 = sd.meas2; sd.meas2 = m1;
            end
            if S.swap_moderators
                sd = PsyRATGamma1516DriverHarness.swapModerators(sd, 1, 2);
            end
            S = PsyRATGamma1516DriverHarness.state();
            S.program = program;
            S.stan_data = sd;
            % The stand-in for the engine's CmdStan output folder: the chain
            % files and the data file of every fit are written there.
            S.chain_folder = fullfile(a.savepath, 'PsyRAT_CmdStan');
            S.data_file = fullfile(S.chain_folder, 'temp.data.R');
            S.seed = a.seed;                 % what the driver ASKED for; the engine's seed is recorded per call
            S.engine_returns = 0;
            S.engine_calls = 0;
            S.engine_seeds = zeros(1, 0);
            assignin('base', 'PSYRAT_TEST_G1516DRV', S);
            if ~isfolder(S.chain_folder), mkdir(S.chain_folder); end

            % ---- 2. the fit, faked below that ------------------------------------
            rels = cell(1, numel(S.script));
            for k = 1:numel(S.script)
                if strncmp(S.script{k}, 'error:', 6)
                    rels{k} = S.script{k}(7:end);         % the engine stub raises a text entry
                else
                    rels{k} = PsyRATGamma1516DriverHarness.resultForTable(tbl, analysis, ...
                        S.draws_per_chain * 2^(k - 1), S.early(k), sd);
                    if S.with_toolchain
                        rels{k} = PsyRATGamma1516DriverHarness.withToolchain(rels{k});
                    end
                end
            end
            PsyRATGammaRefitHarness.reset(rels);
            [prefs, data] = PsyRATGammaRefitHarness.gammaRun(analysis, a.savepath, 'Savename', a.savename); %#ok<ASGLU>
            prefs.proc.seed = a.seed;
            if isfield(a, 'priors')
                prefs.proc.priors = a.priors;
            end
            % The engine stub is on the path for this call only, and comes
            % off it whatever happens.
            engineFolder = S.engine_folder;
            addpath(engineFolder, '-begin');
            clear psyrat_computevarcomp
            offPath = onCleanup(@() PsyRATGamma1516DriverHarness.removeEngineStub(engineFolder));
            caught = [];
            try
                evalc('psyrat_computevarcompwarp(''psyrat_prefs'',prefs,''psyrat_data'',data);');
            catch err
                caught = err;
            end
            clear offPath

            recordDir = getenv('PSYRAT_GAMMA_DIFFTRT_RECORD_DIR');
            S = PsyRATGamma1516DriverHarness.state();
            if ~isempty(S.after_fit) && ~isempty(recordDir) && isfolder(recordDir)
                S.after_fit(recordDir);
            end
            saved = fullfile(a.savepath, a.savename);
            if isfile(saved)
                S.saved_sha = PsyRATGamma1516Driver.sha256File(saved);
                assignin('base', 'PSYRAT_TEST_G1516DRV', S);
            end
            if ~isempty(caught)
                rethrow(caught);
            end
        end

        function sd = swapModerators(sd, a, b)
            % The Stan data with the moderator values of participants A and
            % B exchanged in Xdim_vec (NOBS x KDIM, column-major; column
            % 2j-1 is term j on the rows of event 1, column 2j on the rows of
            % event 2, as production builds it). Each participant's term
            % value is read from one of its rows (the two columns of a term
            % add up to it, one of them being zero) and written to the other
            % participant's rows. Nothing else changes.
            n = double(sd.NOBS); K = double(sd.KDIM);
            X = reshape(double(sd.Xdim_vec), n, K);
            T = X(:, 1:2:end) + X(:, 2:2:end);              % rows x terms
            id = double(sd.ID(:));
            ra = find(id == a); rb = find(id == b);
            assert(~isempty(ra) && ~isempty(rb), 'PsyRATGamma1516DriverHarness:swap', 'Both participants must have rows.');
            ta = T(ra(1), :); tb = T(rb(1), :);
            assert(any(ta ~= tb), 'PsyRATGamma1516DriverHarness:swap', 'The two participants have the same moderator values.');
            T(ra, :) = repmat(tb, numel(ra), 1);
            T(rb, :) = repmat(ta, numel(rb), 1);
            m1 = double(sd.meas1(:)); m2 = double(sd.meas2(:));
            X(:, 1:2:end) = m1 .* T;
            X(:, 2:2:end) = m2 .* T;
            sd.Xdim_vec = X(:);
        end

        function removeEngineStub(folder)
            if contains([pathsep path pathsep], [pathsep folder pathsep])
                rmpath(folder);
            end
            clear psyrat_computevarcomp
        end

        function REL = engine(varargin)
            % The engine stub of this harness: the result of
            % PsyRATGammaRefitHarness.engine and then, AT THE POINT WHERE THE
            % REAL ENGINE RUNS THE CAPTURE (inside the engine call, before
            % psyrat_checkconv and postfit), what the capture's recording hook
            % writes for a fit, with the fields production writes
            % (psyrat_gamma_difftrt_capture, local_record): stan_data,
            % sampler_args, sampler_args_missing, cmdstan_params, and
            % record_info with its creation time, chain files and stratum;
            % under the first free counter, as production numbers its files.
            % It also writes the data file and four small chain files in the
            % folder that stands for the engine's CmdStan output folder, and
            % puts their base names and sizes into the result's sampler
            % record, so that the hook of postfit finds chain files to move.
            % THE SEED. The seed the engine double is CALLED WITH (REL.seed,
            % which PsyRATGammaRefitHarness.engine sets from the call's
            % arguments) is what the capture-like recording holds and what
            % engine_seeds of the state records per call; never the seed the
            % driver asked for (review 20261126-144350-370318522, finding
            % 14). The option EngineSeed of install replaces the wrapper's
            % seed in the call itself.
            S = PsyRATGamma1516DriverHarness.state();
            S.engine_calls = S.engine_calls + 1;
            call = S.engine_calls;
            assignin('base', 'PSYRAT_TEST_G1516DRV', S);
            if call <= numel(S.engine_seed) && isfinite(S.engine_seed(call))
                at = find(strcmp(varargin(1:2:end), 'seed'), 1);
                assert(~isempty(at), 'PsyRATGamma1516DriverHarness:seed', 'The engine was called without a seed argument.');
                varargin{2 * at} = S.engine_seed(call);
            end
            REL = PsyRATGammaRefitHarness.engine(varargin{:});   % raises for a scripted error
            S = PsyRATGamma1516DriverHarness.state();
            S.engine_returns = S.engine_returns + 1;
            S.engine_seeds(end+1) = double(REL.seed);
            assignin('base', 'PSYRAT_TEST_G1516DRV', S);
            if call <= numel(S.echo_seed) && ~isempty(S.echo_seed{call}) && isfield(REL, 'out') && ...
                    isfield(REL.out, 'sampler_diag') && isstruct(REL.out.sampler_diag{1}) && ...
                    isfield(REL.out.sampler_diag{1}, 'args_echo')
                ae = REL.out.sampler_diag{1}.args_echo;
                switch S.echo_seed{call}
                    case 'mismatch'
                        ae.mismatches{end+1} = 'seed:chain2';      % as local_echo_check reports it
                    case 'unread'
                        ae.checked(3) = false;                     % chain 3's header was not read
                end
                REL.out.sampler_diag{1}.args_echo = ae;
            end
            files = cell(1, 4); bytes = zeros(1, 4);
            for c = 1:4
                files{c} = fullfile(S.chain_folder, sprintf('output-%d.csv', c));
                fid = fopen(files{c}, 'w');
                fprintf(fid, '# stand-in chain file of the test harness, fit %d, chain %d\n%s\n', ...
                    S.engine_returns, c, repmat('x', 1, 10 * S.engine_returns + c));
                fclose(fid);
                info = dir(files{c});
                bytes(c) = info.bytes;
            end
            if isfield(REL, 'out') && isfield(REL.out, 'sampler_diag') && isstruct(REL.out.sampler_diag{1})
                REL.out.sampler_diag{1}.chain_files = {'output-1.csv', 'output-2.csv', 'output-3.csv', 'output-4.csv'};
                REL.out.sampler_diag{1}.chain_file_bytes = bytes;
            end
            if isfield(S, 'grow_after_capture') && S.grow_after_capture
                % The size on disk is no longer the size in the result.
                fid = fopen(files{3}, 'a');
                fprintf(fid, 'more\n');
                fclose(fid);
            end
            if isstruct(S.stan_data)
                % The data file of this fit, with the bundled writer. With
                % AlterDataFile the file holds one score that the recorded
                % Stan data do not: what the sampler would read after another
                % job overwrote the file.
                written = S.stan_data;
                if call <= numel(S.alter_data_file) && S.alter_data_file(call)
                    written.meas(7) = 1.5 * written.meas(7);
                end
                mstan.rdump(S.data_file, written);
            elseif ~isempty(S.data_file)
                % installEngineOnly: a stand-in data file that names its fit.
                fid = fopen(S.data_file, 'w');
                fprintf(fid, '# stand-in data file of the test harness, fit %d\n', S.engine_returns);
                fclose(fid);
            end
            recordDir = getenv('PSYRAT_GAMMA_DIFFTRT_RECORD_DIR');
            if isempty(recordDir) || ~isfolder(recordDir)
                return
            end
            rec = struct();
            rec.stan_data = S.stan_data;
            rec.sampler_args = struct('seed', double(REL.seed));      % the seed of the call (finding 14)
            rec.sampler_args_missing = {};
            rec.cmdstan_params = struct('data', struct('file', S.data_file));
            rec.record_info = struct('schema', 1, 'stratum', 1, ...
                'created', char(datetime('now', 'Format', 'yyyy-MM-dd''T''HH:mm:ss.SSS')), ...
                'chain_files', {files}, 'matlab_version', version, ...
                'stan_data_available', true, 'cmdstan_params_available', true);
            n = 1;
            base = sprintf('gamma_difftrt_record_stratum%03d_%04d.mat', 1, n);
            while isfile(fullfile(recordDir, base))
                n = n + 1;
                base = sprintf('gamma_difftrt_record_stratum%03d_%04d.mat', 1, n);
            end
            save(fullfile(recordDir, base), '-struct', 'rec', '-v7.3');
            % What the capture stores in the result about its recording
            % (psyrat_gamma_difftrt_capture, local_record): requested, written,
            % and the base name of the file. Only for a result that has the
            % capture's records (a fixture result).
            % A result of PsyRATGammaRefitHarness.rel has no such record; it
            % is created here, as the capture creates it for every result.
            named = ~(isfield(S, 'no_record_names') && S.no_record_names);
            if named && isfield(REL, 'out')
                if ~(isfield(REL.out, 'gamma_difftrt_record') && iscell(REL.out.gamma_difftrt_record) && ...
                        ~isempty(REL.out.gamma_difftrt_record))
                    REL.out.gamma_difftrt_record = {[]};
                end
                REL.out.gamma_difftrt_record{1} = struct('schema', 1, 'requested', true, 'written', true, ...
                    'file', base, 'reason', '');
            end
        end

        function [G, timing] = gate(REL, sel)
            % The real gate, then the scripted verdict of this fit.
            S = PsyRATGamma1516DriverHarness.state();
            S.gate_calls = S.gate_calls + 1;
            assignin('base', 'PSYRAT_TEST_G1516DRV', S);
            [G, timing] = S.real_gate(REL, sel);
            verdict = S.script{min(S.gate_calls, numel(S.script))};
            G = PsyRATGamma1516DriverHarness.forceVerdict(G, verdict);
        end

        function G = forceVerdict(G, verdict)
            % Overwrite the verdict fields of a gate record (class header).
            switch verdict
                case 'real'
                    return
                case 'pass'
                    v15 = 'pass'; v16 = 'pass';
                case 'fail_allowed'
                    v15 = 'allowed'; v16 = 'allowed';
                case 'fail_never'
                    v15 = 'never'; v16 = 'never';
                case 'pass15_fail16_allowed'
                    v15 = 'pass'; v16 = 'allowed';
                otherwise
                    error('PsyRATGamma1516DriverHarness:verdict', 'Unknown scripted verdict %s.', verdict);
            end
            which = {'analysis15', v15; 'analysis16', v16};
            for k = 1:2
                name = which{k, 1};
                if ~isfield(G, name) || ~isequal(G.(name).applicable, true)
                    continue
                end
                G.(name) = PsyRATGamma1516DriverHarness.setVerdict(G.(name), which{k, 2});
                if isfield(G, 'strata') && isstruct(G.strata) && ~isempty(G.strata) && isfield(G.strata, name)
                    G.strata(1).(name) = PsyRATGamma1516DriverHarness.setVerdict(G.strata(1).(name), which{k, 2});
                end
            end
        end

        function A = setVerdict(A, v)
            A.evaluable = true;
            switch v
                case 'pass'
                    A.passed = true; A.status = 'passed'; A.refit_allowed = false;
                    A.reasons = {}; A.codes = {};
                case 'allowed'
                    A.passed = false; A.status = 'failed'; A.refit_allowed = true;
                    A.reasons = {'ess_endpoint_low'}; A.codes = {'ess_endpoint_low'};
                case 'never'
                    A.passed = false; A.status = 'failed'; A.refit_allowed = false;
                    A.reasons = {'divergent_transitions'}; A.codes = {'divergent_transitions'};
            end
        end

        % =================================================================
        % Synthetic results that belong to a dataset
        % =================================================================
        function d = designFromTable(tbl)
            % Participants, occasions, moderator values and trial counts of a
            % long-format table, read as production reads them: participants
            % and occasions in the order of their sorted labels, one moderator
            % value per participant, counts per participant, occasion, event.
            ids = unique(tbl.id);
            occs = unique(tbl.time);
            [~, p] = ismember(tbl.id, ids);
            [~, o] = ismember(tbl.time, occs);
            e = 1 + strcmp(tbl.event, 'E2');
            d = struct();
            d.ids = ids;
            d.nsub = numel(ids);
            d.nocc = numel(occs);
            d.nmod = 1 + any(strcmp(tbl.Properties.VariableNames, 'dim2'));
            d.counts = accumarray([p o e], 1, [d.nsub d.nocc 2]);
            first = accumarray(p, (1:height(tbl))', [d.nsub 1], @min);
            d.z = tbl.dim1(first);
            if d.nmod == 2
                d.z = [d.z, tbl.dim2(first)];
            end
            d.p = p; d.o = o; d.e = e;
        end

        function [m, part, occs] = productionCounts(counts)
            % The trial counts production stores, by its own expressions
            % (psyrat_computevarcomp, the lines after "per-event trials per
            % person/occasion" and local_cellcounts): per event the median
            % number of rows per occupied participant-by-occasion cell, not
            % rounded; per participant and event the median over the
            % occasions attended; and the number of occasions attended.
            nsub = size(counts, 1);
            m = zeros(2, 1); part = zeros(nsub, 2); occs = zeros(nsub, 2);
            for e = 1:2
                layer = counts(:, :, e);
                m(e) = median(layer(layer > 0));
                for q = 1:nsub
                    row = layer(q, :);
                    part(q, e) = median(row(row > 0));
                    occs(q, e) = nnz(row > 0);
                end
            end
        end

        function [R, truth] = resultForTable(tbl, analysis, niter, early, sd)
            % A PsyRATGammaGateFixture result (healthy base draws, real capture
            % records, niter iterations in each of four chains) whose
            % participant side is that of the table, and whose transmitted
            % prior centers are those of the Stan data SD that production
            % built for the same call.
            if nargin < 4, early = true; end
            d = PsyRATGamma1516DriverHarness.designFromTable(tbl);
            % The fixture runs the REAL capture on its fit double. With the
            % recording directory set, that capture would write a recording
            % of the fixture's own Stan data (four counts) into the run's
            % record folder, where it is no fit's recording and would be
            % taken for one. Building a synthetic result is not a fit: the
            % variable is unset for the duration of the build and put back.
            recordEnv = 'PSYRAT_GAMMA_DIFFTRT_RECORD_DIR';
            recordDir = getenv(recordEnv);
            setenv(recordEnv, '');
            putBack = onCleanup(@() setenv(recordEnv, recordDir));
            [R, truth] = PsyRATGammaGateFixture.build('Subject', analysis == 16, 'NDim', d.nmod, 'NIter', niter);
            clear putBack
            R.nchains = PsyRATGammaGateFixture.Chains;
            R.priors = psyrat_default_priors();
            R.test_token = NaN;
            R.stub_stamp_args = true;
            ndraws = truth(1).ndraws;
            perm = truth(1).perm;
            % Participant log residual SDs and person effects: healthy draws,
            % one column per participant, stored in MatlabStan's permuted
            % order like every other stored field.
            Z = PsyRATGammaGateFixture.baseNormal(20261777, ndraws, 6 * d.nsub + 2 * d.nocc);
            spread = linspace(-0.1, 0.1, d.nsub);
            e1 = -0.3 + spread + 0.02 * Z(:, 1:d.nsub);
            e2 = -0.1 - spread + 0.02 * Z(:, d.nsub + 1:2 * d.nsub);
            R.out.er_var_ss1{1} = num2cell(e1(perm, :));
            R.out.er_var_ss2{1} = num2cell(e2(perm, :));
            % Person effects (draws by participants by 4) and occasion effects
            % (draws by occasions by 2), which the P6 replicator reads.
            rid = 0.05 * reshape(Z(:, 2 * d.nsub + 1:6 * d.nsub), ndraws, d.nsub, 4);
            R.out.r_id{1} = num2cell(rid(perm, :, :));
            rocc = 0.01 * reshape(Z(:, 6 * d.nsub + 1:end), ndraws, d.nocc, 2);
            R.out.r_occ{1} = rocc(perm, :, :);
            R = PsyRATGamma1516DriverHarness.setParticipantSide(R, d);
            % The centers the product's builder transmitted for this call.
            R.out.mu_prior_center = reshape(double(sd.mu_prior_center), [], 1);
            R.out.log_sigma_prior_center = reshape(double(sd.log_sigma_prior_center), [], 1);
            if ~early
                % A convergence table the early check of psyrat_checkconv fails
                % (R-hat 1.37; the table of PsyRATGammaRefitHarness.rel).
                R.out.conv.data{1} = [{'name', 'n_eff', 'r_hat'}; {'sig_id', 23.5, 1.37}];
            end
        end

        function [R, expected] = withToolchain(R)
            % The toolchain evidence a result of a real fit holds, put into a
            % result R (any struct; R.out.sampler_diag{1} is created when it
            % is missing), in the fields and forms of the capture and the fit
            % certificate written for unit 9:
            %   out.sampler_diag{1}.cmdstan_build   make_local_sha256 ('absent':
            %       this CmdStan has no make/local), stanc_sha256,
            %       make_settings_sha256, model_binary_sha256, reasons
            %   out.sampler_diag{1}.args_echo       per chain: stan_version
            %       '2.38.0', stanc_version 'stanc3 v2.38.0', stancflags
            %       '<empty>' (the header line is present and empty), as a
            %       CmdStan 2.38.0 chain header gives them
            %   out.gamma_difftrt_certificate.fit.files   the directory entry
            %       of the bundled MatlabStan with its hash, beside a file
            %       entry and the process manager's directory entry
            % EXPECTED is the "toolchain" object the driver must report. The
            % hashes are made-up digits: nothing here was hashed.
            nch = 4;
            expected = struct('make_local_sha256', 'absent', 'stanc_sha256', repmat('5a', 1, 32), ...
                'make_settings_sha256', repmat('7e', 1, 32), ...
                'matlabstan_sha256', repmat('c3', 1, 32), 'stan_version', '2.38.0', ...
                'stanc_version', 'stanc3 v2.38.0', 'stancflags', '<empty>');
            if ~(isfield(R, 'out') && isfield(R.out, 'sampler_diag') && iscell(R.out.sampler_diag) && ...
                    ~isempty(R.out.sampler_diag) && isstruct(R.out.sampler_diag{1}))
                R.out.sampler_diag = {struct()};
            end
            sdg = R.out.sampler_diag{1};
            % model_binary_sha256: recorded by the capture, different for
            % every fit, and so never a key of the toolchain (driver header).
            sdg.cmdstan_build = struct('make_local_sha256', expected.make_local_sha256, ...
                'stanc_sha256', expected.stanc_sha256, 'make_settings_sha256', expected.make_settings_sha256, ...
                'model_binary_sha256', repmat('b1', 1, 32), 'reasons', {cell(1, 0)});
            if ~(isfield(sdg, 'args_echo') && isstruct(sdg.args_echo))
                sdg.args_echo = struct();
            end
            sdg.args_echo.stan_version = repmat({expected.stan_version}, 1, nch);
            sdg.args_echo.stanc_version = repmat({expected.stanc_version}, 1, nch);
            sdg.args_echo.stancflags = repmat({expected.stancflags}, 1, nch);
            R.out.sampler_diag{1} = sdg;
            entry = @(path, kind, sha) struct('path', path, 'kind', kind, 'side', 'fit', 'sha256', sha, ...
                'bytes', 1, 'nfiles', 1, 'status', 'hashed', 'members', [], 'location', 'toolbox');
            files = [entry('psyrat_run.m', 'file', repmat('11', 1, 32)), ...
                entry('bundled_dependents/MatlabStan-2.15.1.0', 'directory', expected.matlabstan_sha256), ...
                entry('bundled_dependents/MatlabProcessManager-0.5.1', 'directory', repmat('22', 1, 32))];
            R.out.gamma_difftrt_certificate = struct('schema', 1, 'kind', 'psyrat_gamma_difftrt_certificate_record', ...
                'fit', struct('schema', 1, 'kind', 'fit', 'status', 'complete', 'files', files), ...
                'summary_at_fit', [], 'errors', {cell(1, 0)});
        end

        function R = setParticipantSide(R, d)
            % Participant table, moderator values, counts and design record of
            % a result, from a design (fields ids, nsub, nocc, nmod, z, counts).
            [m, part, occs] = PsyRATGamma1516DriverHarness.productionCounts(d.counts);
            id = reshape(d.ids, [], 1);
            id2 = (1:d.nsub)';
            z1 = d.z(:, 1);
            trls1 = part(:, 1); trls2 = part(:, 2);
            trls = round((trls1 + trls2) / 2);
            occs1 = occs(:, 1); occs2 = occs(:, 2);
            if d.nmod == 1
                T = table(id, id2, z1, trls1, trls2, trls, occs1, occs2);
            else
                z2 = d.z(:, 2);
                T = table(id, id2, z1, z2, trls1, trls2, trls, occs1, occs2);
            end
            R.out.ssinfo{1} = T;
            R.out.dimz{1} = d.z;
            R.out.ntrials = median([m(1) m(2)]);
            R.out.ntrials_ev = m;
            R.out.nocc = d.nocc;
            if isfield(R.out, 'gamma_difftrt_design') && isstruct(R.out.gamma_difftrt_design{1})
                R.out.gamma_difftrt_design{1}.NSUB = d.nsub;
                R.out.gamma_difftrt_design{1}.NOCC = d.nocc;
                R.out.gamma_difftrt_design{1}.NOBS = sum(d.counts(:));
                R.out.gamma_difftrt_design{1}.NOID = nnz(any(d.counts > 0, 3));
                R.out.gamma_difftrt_design{1}.available = true;
            end
        end

        function R = constantResult(truth, analysis)
            % A result whose every draw IS the generating parameter set of a
            % generated dataset: each stored field is constant at the
            % generator's value. Production's reported numbers for it are
            % production's values at the generating parameters, which is what
            % the oracle's generating values must equal (the quantity mapping
            % test). The values are placed by this function from the
            % generator's truth with no use of the oracle or of the driver.
            design = truth.design;
            h = truth.hyper;
            R = PsyRATGammaGateFixture.build('Subject', analysis == 16, 'NDim', design.nmod, 'NIter', 25);
            n = 25 * PsyRATGammaGateFixture.Chains;
            rep = @(v) num2cell(repmat(reshape(v, 1, []), n, 1));
            R.out.b{1} = rep(h.b);
            R.out.b_sigma{1} = rep(h.b_sigma);
            R.out.b_dim{1} = rep(h.b_dim);                  % element 2j - 2 + e: term j, event e
            R.out.b_sigma_dim{1} = rep(h.b_sigma_dim);
            R.out.sd_id{1} = rep(h.sd_id);
            R.out.cor_id{1} = num2cell(repmat(reshape(h.cor_id, 1, 4, 4), n, 1, 1));
            R.out.sd_trl{1} = rep(h.sd_trl);
            R.out.sd_occ{1} = rep(h.sd_occ);
            R.out.sd_tid{1} = rep(h.sd_tid);
            R.out.sd_oid{1} = rep(h.sd_oid);
            R.out.sd_to{1} = rep(h.sd_to);
            R.out.cor_t{1} = rep(h.cor_trl(1, 2));
            R.out.cor_o{1} = rep(h.cor_occ(1, 2));
            R.out.cor_pt{1} = rep(h.cor_tid(1, 2));
            R.out.cor_po{1} = rep(h.cor_oid(1, 2));
            R.out.cor_ot{1} = rep(h.cor_to(1, 2));
            % Participant log residual SD at z = 0: the intercept plus the
            % participant's own effect (psyrat_computevarcomp, "per-subject
            % z=0 log-residual draws").
            R.out.er_var_ss1{1} = rep(h.b_sigma(1) + truth.effects.person(:, 3));
            R.out.er_var_ss2{1} = rep(h.b_sigma(2) + truth.effects.person(:, 4));
            d = struct('ids', {arrayfun(@(k) sprintf('P%03d', k), (1:design.nsub)', 'UniformOutput', false)}, ...
                'nsub', design.nsub, 'nocc', design.nocc, 'nmod', design.nmod, 'z', design.z, 'counts', design.counts);
            R = PsyRATGamma1516DriverHarness.setParticipantSide(R, d);
        end

        function [names, values] = productionValues(R)
            % Production's value of every seam quantity of a constant result,
            % under the GATE's names: one seam call per coefficient kind, the
            % participant records renamed as the gate renames them.
            names = {}; values = [];
            tags = {'CE', 'CS', 'CES'};
            is16 = strcmp(R.analysis, 'ic_diff_dynrel_sserrvar_trt');
            ncall = 1 + 2 * is16;
            for c = 1:ncall
                Q = psyrat_gamma_difftrt_reported_draws(R, 1, struct('CI', 0.95, 'obs', [], 'nocc', [], 'reltype', c));
                assert(~isempty(Q.quantities), 'PsyRATGamma1516DriverHarness:seam', ...
                    'The seam returned no quantity: %s', strjoin(Q.reasons, '; '));
                for q = reshape(Q.quantities, 1, [])
                    isPart = strncmp(q.name, 'participant.', 12);
                    if c > 1 && ~isPart
                        continue
                    end
                    name = q.name;
                    if isPart
                        id = q.profile(numel('participant:') + 1:end);
                        lastdot = find(q.name == '.', 1, 'last');
                        name = ['participant.' tags{c} '.' id '.' q.name(lastdot + 1:end)];
                    end
                    names{end+1} = name; %#ok<AGROW>
                    values(end+1) = mean(q.draws); %#ok<AGROW>
                end
            end
        end
    end
end
