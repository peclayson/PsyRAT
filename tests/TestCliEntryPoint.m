classdef TestCliEntryPoint < PsyRATTestBase
    %Tests for the scripted entry point (psyrat_run) and the run-config sidecar
    %(psyrat_write_runconfig). These cover input handling and reproducibility
    %plumbing only; they do not launch CmdStan, so they run in the standard
    %unit suite.

    methods (Test)

        function testRunRequiresOneDataSource(testCase)
            % Neither 'file' nor 'data' supplied.
            testCase.verifyError( ...
                @() psyrat_run('savepath', tempdir, 'savename', 'x.psyrat'), ...
                'psyrat_run:datasource');
        end

        function testRunRejectsBothDataSources(testCase)
            % Both 'file' and 'data' supplied.
            testCase.verifyError( ...
                @() psyrat_run('file', 'x.csv', 'data', table(1), ...
                    'savepath', tempdir, 'savename', 'x.psyrat'), ...
                'psyrat_run:datasource');
        end

        function testRunRequiresSavepath(testCase)
            % Data source present but no output location.
            testCase.verifyError( ...
                @() psyrat_run('data', table(1)), ...
                'psyrat_run:savepath');
        end

        function testRunDetectsMissingFile(testCase)
            testCase.verifyError( ...
                @() psyrat_run('file', fullfile(tempdir, 'no_such_psyrat_input.csv'), ...
                    'savepath', tempdir, 'savename', 'x.psyrat'), ...
                'psyrat_run:filenotfound');
        end

        function testRunconfigRoundTrip(testCase)
            tdir = localTempDir(testCase);

            prefs = psyrat_defaults();
            prefs.proc.seed = 777;
            prefs.proc.nchains = 3;
            prefs.proc.nwarmup = 1000;
            prefs.proc.nsampling = 2000;

            data = struct();
            data.proc.savepath = tdir;
            data.proc.savename = 'demo.psyrat';
            data.proc.idheader = 'id';
            data.proc.measheader = 'ern_amp';
            data.proc.eventheader = 'cond';
            data.proc.groupheader = '';
            data.proc.timeheader = '';
            data.proc.whichevents = '';
            data.proc.whichgroups = '';
            data.proc.whichtimes = '';
            data.rel.analysis = 'ic';

            sidecar = psyrat_write_runconfig(data, prefs);

            % the sidecar is named <base>_runconfig.json next to the output
            testCase.verifyEqual(exist(sidecar, 'file'), 2);
            [~, nm, ext] = fileparts(sidecar);
            testCase.verifyEqual([nm ext], 'demo_runconfig.json');

            % the recorded settings round-trip through JSON
            cfg = jsondecode(fileread(sidecar));
            testCase.verifyEqual(cfg.estimation.seed, 777);
            testCase.verifyEqual(cfg.estimation.nchains, 3);
            testCase.verifyEqual(cfg.estimation.nwarmup, 1000);
            testCase.verifyEqual(cfg.estimation.nsampling, 2000);
            testCase.verifyEqual(cfg.analysis, 'ic');
            testCase.verifyEqual(cfg.columns.measheader, 'ern_amp');
            testCase.verifyEqual(cfg.columns.idheader, 'id');
            % schema 1.2.0: the source-revision field exists and is char
            % (value is machine-dependent -- a hash in a git checkout, ''
            % elsewhere -- so only presence and type are pinned)
            testCase.verifyTrue(isfield(cfg, 'source_revision'));
            testCase.verifyTrue(ischar(cfg.source_revision) || ...
                isstring(cfg.source_revision) || isempty(cfg.source_revision));
        end

        function testRunconfigRecordsBootstrapRecord(testCase)
            % Q3 (post-beta review PBA-05): the sidecar records the achieved
            % bootstrap counts beside the requested count when the engine
            % record carries them, and nothing extra otherwise.
            tdir = localTempDir(testCase);
            prefs = psyrat_defaults();
            prefs.proc.bootstrap_reps = 1000;
            data = struct();
            data.proc.savepath = tdir;
            data.proc.savename = 'boot.psyrat';
            data.rel.analysis = 'ic';
            data.rel.engine = 'fitlme';
            data.rel.engine_meta = struct('bootstrap_reps', 1000, ...
                'bootstrap_ok', 987, 'bootstrap_failed', 13);
            cfg = jsondecode(fileread(psyrat_write_runconfig(data, prefs)));
            testCase.verifyEqual(cfg.estimation.bootstrap_reps, 1000);
            testCase.verifyEqual(cfg.estimation.engine_used, 'fitlme');
            testCase.verifyEqual(cfg.estimation.bootstrap_ok, 987);
            testCase.verifyEqual(cfg.estimation.bootstrap_failed, 13);
            data.proc.savename = 'legacy.psyrat';
            data.rel = rmfield(data.rel, 'engine_meta');
            cfg2 = jsondecode(fileread(psyrat_write_runconfig(data, prefs)));
            testCase.verifyFalse(isfield(cfg2.estimation, 'bootstrap_ok'));
        end

        function testRunconfigRecordsWhatWasFitted(testCase)
            % G210: the wrapper sets ssrescor 2 to 1 for a design without it, and
            % the settings file recorded 2. G234: only CmdStan reads adapt_delta.
            prefs = psyrat_defaults();
            prefs.proc.ssrescor = 2;
            read = @(d) jsondecode(fileread(psyrat_write_runconfig(d,prefs)));
            data = localMinimalDataStruct(localTempDir(testCase),'fitted.psyrat');
            testCase.verifyEqual(read(data).design.ssrescor,2);
            data.rel.ssrescor = 1;
            testCase.verifyEqual(read(data).design.ssrescor,1);
            engines = {'cmdstan',true; 'hmc',false; 'fitlme',false};
            for k = 1:size(engines,1)
                data.rel.engine = engines{k,1};
                testCase.verifyEqual(read(data).estimation.sampler_overrides_applied, ...
                    engines{k,2},engines{k,1});
            end
        end

        function testRunconfigReplacesTheFileInOneStep(testCase)
            % G231: a write that stops half-way left a cut-off settings file.
            tdir = localTempDir(testCase);
            data = localMinimalDataStruct(tdir,'safe.psyrat');
            sidecar = psyrat_write_runconfig(data,psyrat_defaults());
            before = fileread(sidecar);
            shadow = localTempDir(testCase);
            fid = fopen(fullfile(shadow,'fileread.m'),'w');
            fprintf(fid,'function txt = fileread(varargin)\ntxt = ''cut off'';\nend\n');
            fclose(fid);
            addpath(shadow,'-begin'); rehash;
            removeShadow = onCleanup(@() rmpath(shadow));
            prefs = psyrat_defaults(); prefs.proc.seed = 999;
            testCase.verifyError(@() psyrat_write_runconfig(data,prefs), ...
                'psyrat_write_runconfig:write');
            clear removeShadow
            rehash;
            testCase.verifyEqual(fileread(sidecar),before);
            testCase.verifyNumElements(dir(fullfile(tdir,'*.json')),1);
        end

        function testRunconfigIsNotPutIntoAFolderOfItsName(testCase)
            % movefile would move the settings file into such a folder.
            tdir = localTempDir(testCase);
            data = localMinimalDataStruct(tdir,'taken.psyrat');
            taken = fullfile(tdir,'taken_runconfig.json');
            mkdir(taken);
            testCase.verifyError(@() psyrat_write_runconfig(data,psyrat_defaults()), ...
                'psyrat_write_runconfig:write');
            testCase.verifyNumElements(dir(taken),2);   % only . and ..
        end

        function testRunconfigDoesNotRecordTheRevisionOfAnotherRepository(testCase)
            % ARCH-132: git answers for a parent folder too.
            outer = localTempDir(testCase);
            [st,msg] = system(sprintf(['cd "%s" && git init -q && git -c user.name=t ' ...
                '-c user.email=t@example.org commit -q --allow-empty -m t'],outer));
            testCase.assertEqual(st,0,msg);
            tool = fullfile(outer,'tool');
            folder = fullfile(tool,'subroutines','filefunctions');
            mkdir(folder);
            copyfile(which('psyrat_write_runconfig'),folder);
            addpath(folder,'-begin'); rehash;
            removeCopy = onCleanup(@() rmpath(folder));
            testCase.assertTrue(startsWith(which('psyrat_write_runconfig'),outer));
            data = localMinimalDataStruct(localTempDir(testCase),'rev.psyrat');
            read = @() jsondecode(fileread(psyrat_write_runconfig(data,psyrat_defaults())));
            testCase.verifyEmpty(read().source_revision);
            % control: a toolbox folder that is a checkout itself
            movefile(fullfile(outer,'.git'),fullfile(tool,'.git'));
            testCase.verifyNotEmpty(read().source_revision);
        end

        function testRunconfigRecordsFamily(testCase)
            % The observation-likelihood family is recorded in the sidecar so a
            % gamma run is not silently replayed as Gaussian.
            tdir = localTempDir(testCase);

            prefs = psyrat_defaults();
            prefs.proc.family = 'gamma';
            data = struct();
            data.proc.savepath = tdir;
            data.proc.savename = 'gam.psyrat';
            data.rel.analysis = 'ic';
            cfg = jsondecode(fileread(psyrat_write_runconfig(data, prefs)));
            testCase.verifyEqual(cfg.design.family, 'gamma');

            % Default (Gaussian) prefs record 'gaussian'.
            prefs2 = psyrat_defaults();
            data.proc.savename = 'gau.psyrat';
            cfg2 = jsondecode(fileread(psyrat_write_runconfig(data, prefs2)));
            testCase.verifyEqual(cfg2.design.family, 'gaussian');
        end

        function testRunAcceptsGammaFamily(testCase)
            % A CLI/scripting user can request Gamma via psyrat_run; it threads
            % to the shared preflight, which rejects non-positive data before any
            % estimation (proving the family reaches the engine path).
            tdir = localTempDir(testCase);
            tbl = table({'s1';'s1';'s2';'s2'}, [1.1; 0.0; 0.9; 1.0], ...
                'VariableNames', {'id','meas'});
            testCase.verifyError(@() psyrat_run('data', tbl, 'family', 'gamma', ...
                'savepath', tdir, 'savename', 'x.psyrat'), 'meas:notpositive');
        end

        function testRunConfigReplaysFamily(testCase)
            % A gamma run's sidecar replays AS gamma (not silently downgraded to
            % Gaussian): family flows config -> proc -> preflight, which rejects
            % the non-positive data with the gamma positivity error.
            tdir = localTempDir(testCase);
            prefs = psyrat_defaults();
            prefs.proc.family = 'gamma';
            d = struct();
            d.proc.savepath = tdir;
            d.proc.savename = 'gam.psyrat';
            d.proc.idheader = 'id';       % recorded columns so the replay maps
            d.proc.measheader = 'meas';   % id/meas rather than empty headers
            d.rel.analysis = 'ic';
            sidecar = psyrat_write_runconfig(d, prefs);

            tbl = table({'s1';'s1';'s2';'s2'}, [1.1; 0.0; 0.9; 1.0], ...
                'VariableNames', {'id','meas'});
            testCase.verifyError(@() psyrat_run('config', sidecar, 'data', tbl, ...
                'savepath', tdir, 'savename', 'x.psyrat'), 'meas:notpositive');
        end

        function testRunconfigRecordsDataProvenance(testCase)
            % The sidecar records input-data provenance: a deterministic content
            % hash of the loaded table, the source file name + file hash (when a
            % file exists), the row count, and the detected CmdStan version.
            tdir = localTempDir(testCase);

            prefs = psyrat_defaults();

            % A small long-format table plus a real source file on disk to hash.
            tbl = table([1;1;2;2], [0.1;0.2;0.3;0.4], ...
                'VariableNames', {'id', 'meas'});
            csvpath = fullfile(tdir, 'src.csv');
            writetable(tbl, csvpath);

            data = struct();
            data.proc.savepath = tdir;
            data.proc.savename = 'demo.psyrat';
            data.proc.idheader = 'id';
            data.proc.measheader = 'meas';
            data.proc.eventheader = '';
            data.proc.groupheader = '';
            data.proc.timeheader = '';
            data.proc.whichevents = '';
            data.proc.whichgroups = '';
            data.proc.whichtimes = '';
            data.rel.analysis = 'ic';
            data.raw.filename = csvpath;
            data.raw.data = tbl;

            sidecar = psyrat_write_runconfig(data, prefs);
            cfg = jsondecode(fileread(sidecar));

            % CmdStan version field is always present and a string (the detected
            % version, or '' when CmdStan is unavailable -- environment-agnostic).
            testCase.verifyTrue(isfield(cfg, 'cmdstan_version'));
            testCase.verifyTrue(ischar(cfg.cmdstan_version));

            % Data-provenance block.
            testCase.verifyTrue(isfield(cfg, 'data'));
            testCase.verifyEqual(cfg.data.nrows, 4);
            testCase.verifyEqual(cfg.data.source_file, csvpath);
            % SHA-256 hex digests are 64 lowercase hex characters.
            testCase.verifyTrue(localIsSha256(cfg.data.table_sha256));
            testCase.verifyTrue(localIsSha256(cfg.data.file_sha256));
            % Schema 1.4.0 (second review of 999267d, finding 2): the exact
            % table hash data.table_columns_digest is written only for a Gamma
            % analysis 15/16 run, so this one-facet sidecar has no such field
            % and is otherwise what it was under 1.3.0.
            testCase.verifyEqual(cfg.schema, 'psyrat_runconfig/1.4.0');
            testCase.verifyFalse(isfield(cfg.data, 'table_columns_digest'));

            % Determinism: the same table hashes the same on a second write.
            sidecar2 = psyrat_write_runconfig(data, prefs);
            cfg2 = jsondecode(fileread(sidecar2));
            testCase.verifyEqual(cfg2.data.table_sha256, cfg.data.table_sha256);

            % Sensitivity: a changed value changes the table hash.
            data.raw.data.meas(1) = 99;
            sidecar3 = psyrat_write_runconfig(data, prefs);
            cfg3 = jsondecode(fileread(sidecar3));
            testCase.verifyNotEqual(cfg3.data.table_sha256, cfg.data.table_sha256);
        end

        function testRunconfigDataProvenanceDegradesWithoutRaw(testCase)
            % When no .raw is present (e.g. a legacy/edge struct), the provenance
            % block is written with empty defaults rather than erroring.
            tdir = localTempDir(testCase);
            prefs = psyrat_defaults();

            data = struct();
            data.proc.savepath = tdir;
            data.proc.savename = 'demo.psyrat';
            data.proc.idheader = 'id';
            data.proc.measheader = 'meas';
            data.proc.eventheader = '';
            data.proc.groupheader = '';
            data.proc.timeheader = '';
            data.proc.whichevents = '';
            data.proc.whichgroups = '';
            data.proc.whichtimes = '';
            data.rel.analysis = 'ic';

            sidecar = psyrat_write_runconfig(data, prefs);
            cfg = jsondecode(fileread(sidecar));

            testCase.verifyTrue(isfield(cfg, 'data'));
            testCase.verifyEqual(cfg.data.source_file, '');
            testCase.verifyEqual(cfg.data.table_sha256, '');
            testCase.verifyEmpty(cfg.data.nrows);
        end

        %% Residual covariance for co-occurring difference events -------------
        % 'diffrescor' and 'diffwpcov' are ONE setting under two names. The GUI
        % shows a single control and writes both; psyrat_run must do the same,
        % because psyrat_computevarcompwarp re-derives diffrescor FROM diffwpcov.
        % Before the reconciliation, psyrat_run(...,'diffrescor',2) with no
        % 'diffwpcov' was silently reset to 1 and the run fit the UNCORRELATED
        % residual model, with every difference-score coefficient, SEM and
        % cut-score computed under the wrong residual covariance structure.

        function testDiffrescorAloneReachesEstimation(testCase)
            % 'diffrescor',2 with no 'diffwpcov' must arrive at
            % psyrat_computevarcomp as BOTH names set to 2. A stub engine on the
            % path captures what the engine was actually called with, so this
            % pins the whole psyrat_run -> warp -> engine hop without CmdStan.
            args = localCaptureEngineArgs(testCase, {'diffest', 2, 'diffrescor', 2});
            testCase.verifyEqual(args.diffrescor, 2, ...
                'diffrescor=2 must survive to the engine');
            testCase.verifyEqual(args.diffwpcov, 2, ...
                'the other name for the same setting must follow');
        end

        function testDiffwpcovAloneReachesEstimation(testCase)
            % The mirror case (the one the GUI produces) must be unchanged.
            args = localCaptureEngineArgs(testCase, {'diffest', 2, 'diffwpcov', 2});
            testCase.verifyEqual(args.diffrescor, 2);
            testCase.verifyEqual(args.diffwpcov, 2);
        end

        function testDiffCovDefaultIsOff(testCase)
            % Neither name supplied -> the documented default (covariance = 0).
            args = localCaptureEngineArgs(testCase, {'diffest', 2});
            testCase.verifyEqual(args.diffrescor, 1);
            testCase.verifyEqual(args.diffwpcov, 1);
        end

        function testDiffrescorConflictErrors(testCase)
            % Two explicit arguments that disagree select structurally different
            % models, so PsyRAT must refuse rather than silently pick one.
            tdir = localTempDir(testCase);
            tbl = localDiffTable();
            testCase.verifyError(@() psyrat_run('data', tbl, 'eventcol', 'event', ...
                'diffest', 2, 'diffrescor', 2, 'diffwpcov', 1, ...
                'savepath', tdir, 'savename', 'x.psyrat'), ...
                'psyrat_run:diffrescorConflict');
            % ...in either order of disagreement.
            testCase.verifyError(@() psyrat_run('data', tbl, 'eventcol', 'event', ...
                'diffest', 2, 'diffrescor', 1, 'diffwpcov', 2, ...
                'savepath', tdir, 'savename', 'x.psyrat'), ...
                'psyrat_run:diffrescorConflict');
        end

        function testDiffrescorAgreeingArgumentsAreAccepted(testCase)
            % Passing both with the SAME value is not a conflict.
            args = localCaptureEngineArgs(testCase, ...
                {'diffest', 2, 'diffrescor', 2, 'diffwpcov', 2});
            testCase.verifyEqual(args.diffrescor, 2);
            testCase.verifyEqual(args.diffwpcov, 2);
        end

        function testDiffrescorRejectsOutOfRangeValue(testCase)
            tdir = localTempDir(testCase);
            testCase.verifyError(@() psyrat_run('data', localDiffTable(), ...
                'diffrescor', 3, 'savepath', tdir, 'savename', 'x.psyrat'), ...
                'psyrat_run:diffrescor');
        end

        function testDiffrescorConfigConflictErrors(testCase)
            % A sidecar that records the two names disagreeing is internally
            % inconsistent (PsyRAT never writes one), so which model was fit
            % cannot be recovered from it: error rather than guess.
            tdir = localTempDir(testCase);
            prefs = psyrat_defaults();
            prefs.proc.diffest = 2;
            prefs.proc.diffrescor = 2;
            prefs.proc.diffwpcov = 1;   % hand-edited / corrupt combination
            d = localMinimalDataStruct(tdir, 'conflict.psyrat');
            sidecar = psyrat_write_runconfig(d, prefs);

            testCase.verifyError(@() psyrat_run('config', sidecar, ...
                'data', localDiffTable(), 'eventcol', 'event', ...
                'savepath', tdir, 'savename', 'x.psyrat'), ...
                'psyrat_run:diffrescorConfigConflict');
        end

        %% Chain / iteration bounds (aligned with the GUI) --------------------

        function testRunRejectsSingleChain(testCase)
            % R-hat is a between-chain to within-chain variance ratio, so a
            % 1-chain run reports a convergence verdict that means nothing. The
            % GUI refuses fewer than 3 chains; the CLI must refuse them too.
            tdir = localTempDir(testCase);
            tbl = table([1;1;2;2], [0.1;0.2;0.3;0.4], 'VariableNames', {'id','meas'});
            testCase.verifyError(@() psyrat_run('data', tbl, 'chains', 1, ...
                'savepath', tdir, 'savename', 'x.psyrat'), 'psyrat_run:chains');
            testCase.verifyError(@() psyrat_run('data', tbl, 'chains', 2, ...
                'savepath', tdir, 'savename', 'x.psyrat'), 'psyrat_run:chains');
            testCase.verifyError(@() psyrat_run('data', tbl, 'chains', 3.5, ...
                'savepath', tdir, 'savename', 'x.psyrat'), 'psyrat_run:chains');
        end

        function testRunRejectsInvalidIterationsAndSeed(testCase)
            tdir = localTempDir(testCase);
            tbl = table([1;1;2;2], [0.1;0.2;0.3;0.4], 'VariableNames', {'id','meas'});
            testCase.verifyError(@() psyrat_run('data', tbl, 'warmup', -1, ...
                'savepath', tdir, 'savename', 'x.psyrat'), 'psyrat_run:warmup');
            testCase.verifyError(@() psyrat_run('data', tbl, 'sampling', 0, ...
                'savepath', tdir, 'savename', 'x.psyrat'), 'psyrat_run:sampling');
            testCase.verifyError(@() psyrat_run('data', tbl, 'seed', -5, ...
                'savepath', tdir, 'savename', 'x.psyrat'), 'psyrat_run:seed');
            testCase.verifyError(@() psyrat_run('data', tbl, 'seed', 1.5, ...
                'savepath', tdir, 'savename', 'x.psyrat'), 'psyrat_run:seed');
        end

        %% Sampler overrides on the CLI --------------------------------------
        % adapt_delta and max_treedepth change NUTS step-size adaptation during
        % warmup, so they change the draws at a FIXED seed. They were exposed in
        % the GUI and honored downstream but unreachable from psyrat_run and
        % absent from the sidecar, so a GUI run that used them replayed as a
        % different sampler under the same recorded seed.

        function testSamplerOverridesReachEstimation(testCase)
            args = localCaptureEngineArgs(testCase, ...
                {'adapt_delta', 0.97, 'max_treedepth', 13});
            testCase.verifyEqual(args.adapt_delta, 0.97);
            testCase.verifyEqual(args.max_treedepth, 13);
        end

        function testSamplerOverridesDefaultToEmpty(testCase)
            % The default must stay empty, which is what keeps default runs (and
            % the golden Stan snapshots) byte-identical to before.
            args = localCaptureEngineArgs(testCase, {});
            testCase.verifyEmpty(args.adapt_delta);
            testCase.verifyEmpty(args.max_treedepth);
        end

        function testSamplerOverridesRoundTripThroughConfig(testCase)
            % Recorded in the sidecar AND restored by a replay, all the way to
            % the engine call. Without both halves a replay silently resamples.
            tdir = localTempDir(testCase);
            prefs = psyrat_defaults();
            prefs.proc.adapt_delta = 0.97;
            prefs.proc.max_treedepth = 13;
            d = localMinimalDataStruct(tdir, 'sampler.psyrat');
            sidecar = psyrat_write_runconfig(d, prefs);

            cfg = jsondecode(fileread(sidecar));
            testCase.verifyEqual(cfg.estimation.adapt_delta, 0.97);
            testCase.verifyEqual(cfg.estimation.max_treedepth, 13);

            args = localCaptureEngineArgs(testCase, {'config', sidecar});
            testCase.verifyEqual(args.adapt_delta, 0.97);
            testCase.verifyEqual(args.max_treedepth, 13);
        end

        function testRunconfigRecordsEmptySamplerOverridesByDefault(testCase)
            tdir = localTempDir(testCase);
            d = localMinimalDataStruct(tdir, 'samplerdef.psyrat');
            cfg = jsondecode(fileread(psyrat_write_runconfig(d, psyrat_defaults())));
            testCase.verifyTrue(isfield(cfg.estimation, 'adapt_delta'));
            testCase.verifyTrue(isfield(cfg.estimation, 'max_treedepth'));
            testCase.verifyEmpty(cfg.estimation.adapt_delta);
            testCase.verifyEmpty(cfg.estimation.max_treedepth);
        end

        %% Sidecar coefficient selectors (reltype / diffgcoeff) ---------------

        function testRunconfigRecordsCoefficientSelectors(testCase)
            % reltype and diffgcoeff both determine WHICH coefficient the
            % reported numbers are, so a sidecar that omitted them could name a
            % coefficient the user never saw. Both are now recorded.
            tdir = localTempDir(testCase);

            prefs = psyrat_defaults();
            prefs.view.reltype = 3;      % equivalence and stability
            prefs.view.diffgcoeff = 2;   % generalizability on the difference row
            d = localMinimalDataStruct(tdir, 'coef.psyrat');
            cfg = jsondecode(fileread(psyrat_write_runconfig(d, prefs)));

            testCase.verifyEqual(cfg.view.reltype, 3);
            testCase.verifyEqual(cfg.view.diffgcoeff, 2);
            % the pre-existing view fields are untouched
            testCase.verifyEqual(cfg.view.gcoeff, 1);
            testCase.verifyEqual(cfg.view.noccmode, 1);

            % Defaults record the psyrat_defaults values, not nothing.
            d.proc.savename = 'coefdef.psyrat';
            cfg2 = jsondecode(fileread(psyrat_write_runconfig(d, psyrat_defaults())));
            testCase.verifyEqual(cfg2.view.reltype, 1);
            testCase.verifyEqual(cfg2.view.diffgcoeff, 1);

            % A dynamic test-retest result opens at 3 whatever that setting says,
            % and was recorded as 1 (G187). A dynamic one-session run is not
            % affected.
            prefs = psyrat_defaults();
            prefs.proc.dynrel = 2;
            d.proc.savename = 'coefdyn.psyrat';
            d.proc.timeheader = 'session';
            cfg3 = jsondecode(fileread(psyrat_write_runconfig(d, prefs)));
            testCase.verifyEqual(cfg3.view.reltype, 3);
            d.proc.timeheader = '';
            cfg4 = jsondecode(fileread(psyrat_write_runconfig(d, prefs)));
            testCase.verifyEqual(cfg4.view.reltype, 1);
        end

        function testRunconfigCoefficientSelectorsAreRecordOnly(testCase)
            % Honest scope: the view block is record-only by construction
            % (psyrat_run walks a fixed option map and exposes no viewer
            % options). This pins that a replay reads the sidecar without
            % choking on the two new fields, and that they are NOT silently
            % turned into estimation settings.
            tdir = localTempDir(testCase);
            prefs = psyrat_defaults();
            prefs.view.reltype = 2;
            prefs.view.diffgcoeff = 2;
            d = localMinimalDataStruct(tdir, 'ro.psyrat');
            sidecar = psyrat_write_runconfig(d, prefs);

            args = localCaptureEngineArgs(testCase, {'config', sidecar});
            testCase.verifyFalse(isfield(args, 'reltype'));
            testCase.verifyFalse(isfield(args, 'diffgcoeff'));
        end

        %% G113: a replay must not overwrite an output it did not name ----
        % A 'config' replay restores savepath and savename from the sidecar
        % like every other option. Before the guard, a replay that named no
        % output wrote over the recorded .psyrat AND the sidecar being
        % replayed. Each refusal test asserts its precondition (the file is
        % there to protect), so an unchanged-bytes check cannot pass merely
        % because nothing existed. Tests 4-6 and 8 are positive controls: the
        % guard must not fire when the target is free, when the caller names
        % the whole output location, on a plain call, or when a new savename
        % is written beside the recorded output.

        function testReplayRefusesInheritedExistingOutput(testCase)
            tdir = localTempDir(testCase);
            sidecar = psyrat_write_runconfig( ...
                localMinimalDataStruct(tdir, 'orig.psyrat'), psyrat_defaults());
            target = fullfile(tdir, 'orig.psyrat');
            localWriteBytes(target, uint8('recorded result'));
            testCase.assertTrue(isfile(target) && isfile(sidecar));
            before = {localReadBytes(target), localReadBytes(sidecar)};

            localInstallStubEngine(testCase);
            testCase.verifyError(@() psyrat_run('config', sidecar, ...
                'data', localDiffTable()), 'psyrat_run:replayWouldOverwrite');
            testCase.verifyFalse(localStubEngineWasCalled(), ...
                'the refused replay still reached estimation');
            testCase.verifyEqual({localReadBytes(target), localReadBytes(sidecar)}, ...
                before, 'the recorded output or its sidecar changed');
        end

        function testReplayRefusesWhenOnlyTheSidecarExists(testCase)
            % The .psyrat was moved away, but the sidecar being replayed sits
            % at the inherited target: replaying would rewrite the very file
            % that records the run.
            tdir = localTempDir(testCase);
            sidecar = psyrat_write_runconfig( ...
                localMinimalDataStruct(tdir, 'orig.psyrat'), psyrat_defaults());
            target = fullfile(tdir, 'orig.psyrat');
            testCase.assertFalse(isfile(target));
            testCase.assertTrue(isfile(sidecar));
            before = localReadBytes(sidecar);

            localInstallStubEngine(testCase);
            testCase.verifyError(@() psyrat_run('config', sidecar, ...
                'data', localDiffTable()), 'psyrat_run:replayWouldOverwrite');
            testCase.verifyFalse(localStubEngineWasCalled(), ...
                'the refused replay still reached estimation');
            testCase.verifyFalse(isfile(target), 'the refused replay wrote a .psyrat');
            testCase.verifyEqual(localReadBytes(sidecar), before, ...
                'the replayed sidecar changed');
        end

        function testReadBackWarningStillWritesTheNewSidecar(testCase)
            % Second review of 0ca2128, finding 6 (review of f807153, test
            % gap): when the rename succeeded and the target cannot be read
            % back, psyrat_save_result warns (psyrat:resultReadBackFailed)
            % and returns, so the wrapper goes on to write the run
            % configuration of the NEW result instead of leaving the earlier
            % run's sidecar beside it. The real warp runs with the stub
            % engine; a double of psyrat_save_result in this test's own
            % folder forwards to the real helper with its test seam
            % 'SimulateReadBackError',1 (psyrat_save_result is outside the
            % Gamma 15/16 certificate's closure).
            % FAILS WITHOUT THE FIX: the helper raised
            % psyrat:resultNotReplaced, psyrat_run stopped, and the earlier
            % sidecar stayed unchanged beside the new result.
            tdir = localTempDir(testCase);
            sidecar = psyrat_write_runconfig( ...
                localMinimalDataStruct(tdir, 'cap.psyrat'), psyrat_defaults());
            target = fullfile(tdir, 'cap.psyrat');
            localWriteBytes(target, uint8('earlier result'));
            before = localReadBytes(sidecar);
            localInstallStubEngine(testCase);
            dbl = tempname;
            mkdir(dbl);
            testCase.addTeardown(@() rmdir(dbl, 's'));
            fid = fopen(fullfile(dbl, 'psyrat_save_result.m'), 'w');
            fprintf(fid, [ ...
                'function psyrat_save_result(savefile, psyrat_data, varargin)\n' ...
                '%%TEST DOUBLE: the real helper with its read-back seam.\n' ...
                'f = fileparts(mfilename(''fullpath''));\n' ...
                'rmpath(f);\n' ...
                'back = onCleanup(@() addpath(f, ''-begin'')); %%#ok<NASGU>\n' ...
                'psyrat_save_result(savefile, psyrat_data, varargin{:}, ''SimulateReadBackError'', 1);\n' ...
                'end\n']);
            fclose(fid);
            addpath(dbl, '-begin');
            testCase.addTeardown(@() localRemovePath(dbl));
            clear psyrat_save_result;
            testCase.verifyWarning(@() psyrat_run('data', localDiffTable(), ...
                'eventcol', 'event', 'savepath', tdir, 'savename', 'cap.psyrat'), ...
                'psyrat:resultReadBackFailed');
            testCase.verifyTrue(localStubEngineWasCalled(), 'premise: the run reached estimation');
            testCase.assertTrue(isfile(sidecar), 'the sidecar is gone');
            testCase.verifyNotEqual(localReadBytes(sidecar), before, ...
                'the earlier run''s sidecar was left beside the new result');
            L = load(target, '-mat');
            testCase.verifyTrue(isfield(L, 'psyrat_data'), 'the new result is not at the target');
        end

        function testReplayRefusesInheritedNameInExplicitFolder(testCase)
            % Only savepath is passed. The file name still comes from the
            % sidecar, so the caller has not named the output either.
            tdir = localTempDir(testCase);
            other = localTempDir(testCase);
            sidecar = psyrat_write_runconfig( ...
                localMinimalDataStruct(tdir, 'orig.psyrat'), psyrat_defaults());
            existing = fullfile(other, 'orig.psyrat');
            localWriteBytes(existing, uint8('another result'));
            testCase.assertTrue(isfile(existing));
            before = localReadBytes(existing);

            localInstallStubEngine(testCase);
            testCase.verifyError(@() psyrat_run('config', sidecar, ...
                'data', localDiffTable(), 'savepath', other), ...
                'psyrat_run:replayWouldOverwrite');
            testCase.verifyFalse(localStubEngineWasCalled(), ...
                'the refused replay still reached estimation');
            testCase.verifyEqual(localReadBytes(existing), before, ...
                'the existing file in the named folder changed');
            testCase.verifyFalse(isfile(fullfile(other, 'orig_runconfig.json')), ...
                'the refused replay wrote a sidecar');
        end

        function testReplayInheritedTargetAbsentProceeds(testCase)
            % Positive control: nothing to protect, so the inherited name is
            % used and the run completes.
            tdir = localTempDir(testCase);
            other = localTempDir(testCase);
            sidecar = psyrat_write_runconfig( ...
                localMinimalDataStruct(tdir, 'orig.psyrat'), psyrat_defaults());
            testCase.assertFalse(isfile(fullfile(other, 'orig.psyrat')));

            localInstallStubEngine(testCase);
            psyrat_run('config', sidecar, 'data', localDiffTable(), ...
                'savepath', other);
            testCase.verifyTrue(localStubEngineWasCalled(), ...
                'the replay never reached estimation');
            testCase.verifyTrue(isfile(fullfile(other, 'orig.psyrat')), ...
                'the replay did not save under the inherited name');
        end

        function testReplayExplicitTargetMayOverwrite(testCase)
            % Positive control for the opt-out: naming BOTH savepath and
            % savename is a deliberate choice, even when they equal the
            % recorded output, and keeps the plain-call contract.
            tdir = localTempDir(testCase);
            sidecar = psyrat_write_runconfig( ...
                localMinimalDataStruct(tdir, 'orig.psyrat'), psyrat_defaults());
            target = fullfile(tdir, 'orig.psyrat');
            localWriteBytes(target, uint8('recorded result'));
            before = localReadBytes(target);

            localInstallStubEngine(testCase);
            psyrat_run('config', sidecar, 'data', localDiffTable(), ...
                'savepath', tdir, 'savename', 'orig.psyrat');
            testCase.verifyTrue(localStubEngineWasCalled(), ...
                'the replay never reached estimation');
            testCase.verifyNotEqual(localReadBytes(target), before, ...
                'the explicitly named output was not replaced');
        end

        function testPlainCallStillOverwrites(testCase)
            % Positive control: without 'config' the documented contract is
            % unchanged, and psyrat_run saves over an existing file.
            tdir = localTempDir(testCase);
            target = fullfile(tdir, 'plain.psyrat');
            localWriteBytes(target, uint8('earlier result'));
            before = localReadBytes(target);

            localInstallStubEngine(testCase);
            psyrat_run('data', localDiffTable(), 'eventcol', 'event', ...
                'savepath', tdir, 'savename', 'plain.psyrat');
            testCase.verifyTrue(localStubEngineWasCalled(), ...
                'the plain call never reached estimation');
            testCase.verifyNotEqual(localReadBytes(target), before, ...
                'the plain call did not replace the existing file');
        end

        function testReplayRefusesInheritedFolderWithExplicitName(testCase)
            % The mirror of test 3: savepath is inherited and savename is
            % passed, without an extension. The guard must refuse on the
            % folder alone, and must check the name after '.psyrat' is added.
            tdir = localTempDir(testCase);
            sidecar = psyrat_write_runconfig( ...
                localMinimalDataStruct(tdir, 'orig.psyrat'), psyrat_defaults());
            existing = fullfile(tdir, 'other.psyrat');
            localWriteBytes(existing, uint8('another result'));
            testCase.assertTrue(isfile(existing));
            testCase.assertFalse(isfile(fullfile(tdir, 'other')));
            before = localReadBytes(existing);

            localInstallStubEngine(testCase);
            testCase.verifyError(@() psyrat_run('config', sidecar, ...
                'data', localDiffTable(), 'savename', 'other'), ...
                'psyrat_run:replayWouldOverwrite');
            testCase.verifyFalse(localStubEngineWasCalled(), ...
                'the refused replay still reached estimation');
            testCase.verifyEqual(localReadBytes(existing), before, ...
                'the existing file in the inherited folder changed');
        end

        function testReplayNewNameInInheritedFolderProceeds(testCase)
            % Positive control for the remedy the error message suggests: a
            % new savename beside the recorded output. The replayed sidecar
            % sits in that folder, and that alone must not trigger a refusal.
            tdir = localTempDir(testCase);
            sidecar = psyrat_write_runconfig( ...
                localMinimalDataStruct(tdir, 'orig.psyrat'), psyrat_defaults());
            target = fullfile(tdir, 'orig.psyrat');
            localWriteBytes(target, uint8('recorded result'));
            before = {localReadBytes(target), localReadBytes(sidecar)};

            localInstallStubEngine(testCase);
            psyrat_run('config', sidecar, 'data', localDiffTable(), ...
                'savename', 'orig_replay.psyrat');
            testCase.verifyTrue(localStubEngineWasCalled(), ...
                'the replay never reached estimation');
            testCase.verifyTrue(isfile(fullfile(tdir, 'orig_replay.psyrat')), ...
                'the replay did not save under the new name');
            testCase.verifyEqual({localReadBytes(target), localReadBytes(sidecar)}, ...
                before, 'the recorded output or its sidecar changed');
        end

        %% G130: 'sserrvar' is one setting with 'ssubjrel' -----------------
        % 'sserrvar' is the legacy name for subject-level reliability. The
        % sidecar records only 'ssubjrel' (psyrat_write_runconfig), so before
        % the resolver an explicit 'sserrvar' on a 'config' replay left
        % 'ssubjrel' to be restored from the sidecar, and the restored value
        % won: the run fit the model the sidecar recorded, not the one the
        % caller asked for, with no message. Two explicit names that disagreed
        % were also resolved silently. The engine receives the setting as
        % 'sserrvar' (psyrat_computevarcompwarp), which is what these tests
        % read. Every test runs under the stub engine: before the fix the
        % conflict test does not error, and without the stub it would start
        % a real fit. Replays name both savepath and savename, so the G113
        % guard plays no part. Tests 4-9 are positive controls.

        function testReplayExplicitSserrvarBeatsRecordedSsubjrel(testCase)
            % The sidecar recorded group-level (1); the caller asks for
            % subject-level (2) through the legacy name. The explicit
            % argument wins, says so, and the new sidecar records what was fit.
            tdir = localTempDir(testCase);
            sidecar = localSsubjrelSidecar(tdir, 1);
            testCase.assertEqual(localRecordedSsubjrel(sidecar), 1);
            out = localTempDir(testCase);

            localInstallStubEngine(testCase);
            testCase.verifyWarning(@() psyrat_run('config', sidecar, ...
                'data', localDiffTable(), 'savepath', out, ...
                'savename', 'replay.psyrat', 'sserrvar', 2), ...
                'psyrat_run:ssubjrelConfigOverride');
            testCase.assertTrue(localStubEngineWasCalled(), ...
                'the replay never reached estimation');
            args = evalin('base', 'PSYRAT_TEST_ENGINE_ARGS');
            testCase.verifyEqual(args.sserrvar, 2, ...
                'the explicit sserrvar lost to the value restored from the sidecar');
            testCase.verifyEqual(localRecordedSsubjrel( ...
                fullfile(out, 'replay_runconfig.json')), 2, ...
                'the replay''s sidecar does not record the model that was fit');
        end

        function testReplayExplicitSserrvarOffBeatsRecordedOn(testCase)
            % The mirror case: the sidecar recorded subject-level (2) and the
            % caller turns it off through the legacy name.
            tdir = localTempDir(testCase);
            sidecar = localSsubjrelSidecar(tdir, 2);
            testCase.assertEqual(localRecordedSsubjrel(sidecar), 2);
            out = localTempDir(testCase);

            localInstallStubEngine(testCase);
            testCase.verifyWarning(@() psyrat_run('config', sidecar, ...
                'data', localDiffTable(), 'savepath', out, ...
                'savename', 'replay.psyrat', 'sserrvar', 1), ...
                'psyrat_run:ssubjrelConfigOverride');
            testCase.assertTrue(localStubEngineWasCalled(), ...
                'the replay never reached estimation');
            args = evalin('base', 'PSYRAT_TEST_ENGINE_ARGS');
            testCase.verifyEqual(args.sserrvar, 1, ...
                'the explicit sserrvar lost to the value restored from the sidecar');
        end

        function testSsubjrelSserrvarConflictErrors(testCase)
            % Two explicit names that disagree select different models
            % (group-level vs subject-level), so PsyRAT refuses rather than
            % pick one, in either order of disagreement, before estimation.
            tdir = localTempDir(testCase);
            localInstallStubEngine(testCase);
            testCase.verifyError(@() psyrat_run('data', localDiffTable(), ...
                'eventcol', 'event', 'ssubjrel', 1, 'sserrvar', 2, ...
                'savepath', tdir, 'savename', 'x.psyrat'), ...
                'psyrat_run:ssubjrelConflict');
            testCase.verifyFalse(localStubEngineWasCalled(), ...
                'the contradictory call still reached estimation');
            testCase.verifyError(@() psyrat_run('data', localDiffTable(), ...
                'eventcol', 'event', 'ssubjrel', 2, 'sserrvar', 1, ...
                'savepath', tdir, 'savename', 'x.psyrat'), ...
                'psyrat_run:ssubjrelConflict');
            testCase.verifyFalse(localStubEngineWasCalled(), ...
                'the contradictory call still reached estimation');
        end

        function testSsubjrelSserrvarAgreeingArgumentsAreAccepted(testCase)
            % Both names with the SAME value is not a conflict. This also
            % shows the fixture reaches the engine with subject-level on.
            args = localCaptureEngineArgs(testCase, {'ssubjrel', 2, 'sserrvar', 2});
            testCase.verifyEqual(args.sserrvar, 2);
        end

        function testReplayAgreeingSserrvarDoesNotWarn(testCase)
            % An explicit sserrvar equal to the recorded value overrides
            % nothing, so there is nothing to report.
            tdir = localTempDir(testCase);
            sidecar = localSsubjrelSidecar(tdir, 2);
            out = localTempDir(testCase);
            localInstallStubEngine(testCase);
            err = localCallWithOverrideAsError(testCase, {'config', sidecar, ...
                'data', localDiffTable(), 'savepath', out, ...
                'savename', 'replay.psyrat', 'sserrvar', 2});
            testCase.verifyEqual(err, '', 'the agreeing replay warned or failed');
            testCase.assertTrue(localStubEngineWasCalled(), ...
                'the replay never reached estimation');
            args = evalin('base', 'PSYRAT_TEST_ENGINE_ARGS');
            testCase.verifyEqual(args.sserrvar, 2);
        end

        function testReplayExplicitSsubjrelBeatsRecorded(testCase)
            % The canonical name already won over the sidecar; that stays,
            % and it is an ordinary explicit override, not the alias warning.
            tdir = localTempDir(testCase);
            sidecar = localSsubjrelSidecar(tdir, 1);
            out = localTempDir(testCase);
            localInstallStubEngine(testCase);
            err = localCallWithOverrideAsError(testCase, {'config', sidecar, ...
                'data', localDiffTable(), 'savepath', out, ...
                'savename', 'replay.psyrat', 'ssubjrel', 2});
            testCase.verifyEqual(err, '', 'the canonical override warned or failed');
            testCase.assertTrue(localStubEngineWasCalled(), ...
                'the replay never reached estimation');
            args = evalin('base', 'PSYRAT_TEST_ENGINE_ARGS');
            testCase.verifyEqual(args.sserrvar, 2);
        end

        function testReplayWithoutEitherNameRestoresRecorded(testCase)
            % Neither name passed: the recorded value is replayed.
            tdir = localTempDir(testCase);
            sidecar = localSsubjrelSidecar(tdir, 2);
            args = localCaptureEngineArgs(testCase, {'config', sidecar});
            testCase.verifyEqual(args.sserrvar, 2);
        end

        function testLoneSserrvarReachesEstimation(testCase)
            % No sidecar: the legacy name alone still selects subject-level,
            % and with nothing restored there is no override to report.
            tdir = localTempDir(testCase);
            localInstallStubEngine(testCase);
            err = localCallWithOverrideAsError(testCase, {'data', localDiffTable(), ...
                'eventcol', 'event', 'savepath', tdir, 'savename', 'x.psyrat', ...
                'sserrvar', 2});
            testCase.verifyEqual(err, '', 'the lone alias warned or failed');
            testCase.assertTrue(localStubEngineWasCalled(), ...
                'the call never reached estimation');
            args = evalin('base', 'PSYRAT_TEST_ENGINE_ARGS');
            testCase.verifyEqual(args.sserrvar, 2);
        end

        function testReplayEmptyRecordedSsubjrelDoesNotWarn(testCase)
            % A hand-edited sidecar whose ssubjrel is null restores [],
            % which is no value to override: the alias is used, silently.
            tdir = localTempDir(testCase);
            sidecar = localSsubjrelSidecar(tdir, 1);
            txt = fileread(sidecar);
            pat = '"ssubjrel"\s*:\s*1';
            testCase.assertNumElements(regexp(txt, pat), 1, ...
                'harness: the recorded ssubjrel was not found exactly once');
            localWriteBytes(sidecar, uint8(regexprep(txt, pat, '"ssubjrel": null')));
            testCase.assertEmpty(localRecordedSsubjrel(sidecar));
            out = localTempDir(testCase);
            localInstallStubEngine(testCase);
            err = localCallWithOverrideAsError(testCase, {'config', sidecar, ...
                'data', localDiffTable(), 'savepath', out, ...
                'savename', 'replay.psyrat', 'sserrvar', 2});
            testCase.verifyEqual(err, '', 'the empty recorded value warned or failed');
            testCase.assertTrue(localStubEngineWasCalled(), ...
                'the replay never reached estimation');
            args = evalin('base', 'PSYRAT_TEST_ENGINE_ARGS');
            testCase.verifyEqual(args.sserrvar, 2);
        end

        %% G131: an explicit 'dynrel',1 is a static request -----------------
        % Before the fix, a 'config' replay of a dynamic run restored the
        % recorded dimension columns, and a restored dim1col set dynrel to 2
        % whatever the caller passed: an explicit 'dynrel',1 fit the dynamic
        % model with no message. Owner ruling (2026-10-11): an explicit
        % 'dynrel',1 drops every non-empty INHERITED dimension column, with one
        % psyrat_run:dynrelConfigOverride warning naming them, and rejects any
        % EXPLICIT non-empty dim1col or dim2col with psyrat_run:dynrelConflict,
        % on a replay or a plain call, before estimation. Without an explicit
        % 'dynrel',1 the coupling is unchanged. Each test observes what reaches
        % the stub engine (dynrel and the dimension columns in its data) and
        % the sidecar the real wrapper writes. The stub is installed even where
        % an error is expected, so a regression cannot start a real fit.
        % Tests 8-16 are controls.

        function testReplayExplicitDynrel1DropsInheritedDim1(testCase)
            out = localTempDir(testCase);
            sc = localDimSidecar(localTempDir(testCase), 'dimA', '');
            call = localDimCall(out, {'config', sc, 'dynrel', 1});
            localInstallStubEngine(testCase);
            [err, msg] = localCallWithOverrideAsError(testCase, call, ...
                'psyrat_run:dynrelConfigOverride');
            testCase.verifyEqual(err, 'psyrat_run:dynrelConfigOverride', ...
                'no override warning for the inherited Dimension-1 column');
            testCase.verifyTrue(contains(msg, 'dimA'), ...
                'the warning does not name the discarded column');
            evalin('base', 'clear PSYRAT_TEST_ENGINE_ARGS');
            testCase.verifyEqual(localTryRun(call), '', 'the static replay failed');
            localVerifyDimFit(testCase, out, 1, '', '');
        end

        function testReplayExplicitDynrel1DropsBothInheritedDims(testCase)
            % One warning, naming both columns: not one per column.
            out = localTempDir(testCase);
            sc = localDimSidecar(localTempDir(testCase), 'dimA', 'dimB');
            call = localDimCall(out, {'config', sc, 'dynrel', 1});
            localInstallStubEngine(testCase);
            [err, msg] = localCallWithOverrideAsError(testCase, call, ...
                'psyrat_run:dynrelConfigOverride');
            testCase.verifyEqual(err, 'psyrat_run:dynrelConfigOverride');
            testCase.verifyTrue(contains(msg, 'dimA') && contains(msg, 'dimB'), ...
                'the warning does not name both discarded columns');
            evalin('base', 'clear PSYRAT_TEST_ENGINE_ARGS');
            testCase.verifyThat(@() psyrat_run(call{:}), ...
                matlab.unittest.constraints.IssuesWarnings( ...
                {'psyrat_run:dynrelConfigOverride'}, 'RespectingCount', true));
            localVerifyDimFit(testCase, out, 1, '', '');
        end

        function testReplayInheritedDim2DroppedAfterExplicitDim1Cleared(testCase)
            % Dim1 cleared by the caller; the inherited Dim2 must still go.
            out = localTempDir(testCase);
            sc = localDimSidecar(localTempDir(testCase), 'dimA', 'dimB');
            call = localDimCall(out, {'config', sc, 'dynrel', 1, 'dim1col', ''});
            localInstallStubEngine(testCase);
            [err, msg] = localCallWithOverrideAsError(testCase, call, ...
                'psyrat_run:dynrelConfigOverride');
            testCase.verifyEqual(err, 'psyrat_run:dynrelConfigOverride');
            testCase.verifyTrue(contains(msg, 'dimB') && ~contains(msg, 'dimA'), ...
                'the warning does not name exactly the discarded Dimension-2 column');
            evalin('base', 'clear PSYRAT_TEST_ENGINE_ARGS');
            testCase.verifyEqual(localTryRun(call), '', 'the static replay failed');
            localVerifyDimFit(testCase, out, 1, '', '');
        end

        function testReplayExplicitDynrel1WithExplicitDim1Conflicts(testCase)
            out = localTempDir(testCase);
            sc = localDimSidecar(localTempDir(testCase), 'dimA', '');
            localVerifyDynrelConflict(testCase, out, ...
                {'config', sc, 'dynrel', 1, 'dim1col', 'dimA'});
        end

        function testReplayExplicitDynrel1WithExplicitDim2Conflicts(testCase)
            out = localTempDir(testCase);
            sc = localDimSidecar(localTempDir(testCase), 'dimA', '');
            localVerifyDynrelConflict(testCase, out, ...
                {'config', sc, 'dynrel', 1, 'dim2col', 'dimB'});
        end

        function testPlainExplicitDynrel1WithDim1Conflicts(testCase)
            localVerifyDynrelConflict(testCase, localTempDir(testCase), ...
                {'eventcol', 'event', 'dynrel', 1, 'dim1col', 'dimA'});
        end

        function testPlainExplicitDynrel1WithDim2Conflicts(testCase)
            % Before the fix this raised dim2WithoutDim1; the explicit
            % static request is now the conflict reported.
            localVerifyDynrelConflict(testCase, localTempDir(testCase), ...
                {'eventcol', 'event', 'dynrel', 1, 'dim2col', 'dimB'});
        end

        function testReplayExplicitDynrel2KeepsInheritedDims(testCase)
            out = localTempDir(testCase);
            sc = localDimSidecar(localTempDir(testCase), 'dimA', '');
            localVerifyNoOverride(testCase, out, ...
                {'config', sc, 'dynrel', 2}, 2, 'dimA', '');
        end

        function testReplayWithoutDynrelRestoresDynamicRun(testCase)
            out = localTempDir(testCase);
            sc = localDimSidecar(localTempDir(testCase), 'dimA', 'dimB');
            localVerifyNoOverride(testCase, out, {'config', sc}, 2, 'dimA', 'dimB');
        end

        function testPlainDim1ImpliesDynamic(testCase)
            out = localTempDir(testCase);
            localVerifyNoOverride(testCase, out, ...
                {'eventcol', 'event', 'dim1col', 'dimA'}, 2, 'dimA', '');
        end

        function testReplayStaticSidecarExplicitDim1StaysDynamic(testCase)
            % The restored dynrel=1 is not an explicit static request.
            out = localTempDir(testCase);
            sc = localDimSidecar(localTempDir(testCase), '', '');
            localVerifyNoOverride(testCase, out, ...
                {'config', sc, 'dim1col', 'dimA'}, 2, 'dimA', '');
        end

        function testReplayStaticSidecarExplicitDynrel1DoesNotWarn(testCase)
            % Both restored columns are empty: nothing to discard.
            out = localTempDir(testCase);
            sc = localDimSidecar(localTempDir(testCase), '', '');
            localVerifyNoOverride(testCase, out, ...
                {'config', sc, 'dynrel', 1}, 1, '', '');
        end

        function testReplayEmptyInheritedDim2DoesNotWarn(testCase)
            % Dim1 cleared by the caller, and the restored Dim2 is empty.
            out = localTempDir(testCase);
            sc = localDimSidecar(localTempDir(testCase), 'dimA', '');
            localVerifyNoOverride(testCase, out, ...
                {'config', sc, 'dynrel', 1, 'dim1col', ''}, 1, '', '');
        end

        function testReplayExplicitClearOfBothDimsIsStatic(testCase)
            % The workaround: both columns explicitly empty is valid and
            % discards nothing inherited.
            out = localTempDir(testCase);
            sc = localDimSidecar(localTempDir(testCase), 'dimA', 'dimB');
            localVerifyNoOverride(testCase, out, {'config', sc, 'dynrel', 1, ...
                'dim1col', '', 'dim2col', ''}, 1, '', '');
        end

        function testDynrel2WithoutDim1StillErrors(testCase)
            call = localDimCall(localTempDir(testCase), {'eventcol', 'event', 'dynrel', 2});
            localInstallStubEngine(testCase);
            testCase.verifyError(@() psyrat_run(call{:}), 'psyrat_run:dynrelNeedsDim1');
            testCase.verifyFalse(localStubEngineWasCalled(), ...
                'the refused call still reached estimation');
        end

        function testDim2WithoutDim1StillErrors(testCase)
            call = localDimCall(localTempDir(testCase), {'eventcol', 'event', 'dim2col', 'dimB'});
            localInstallStubEngine(testCase);
            testCase.verifyError(@() psyrat_run(call{:}), 'psyrat_run:dim2WithoutDim1');
            testCase.verifyFalse(localStubEngineWasCalled(), ...
                'the refused call still reached estimation');
        end

        %% G137: a weight column with 'splits' at 1 is refused -----------------
        % Before the fix, naming 'weightcol' while 'splits' stayed at its
        % default of 1 stored the header and nothing else: the engine fit a
        % single-trial model to split means, with no message. Owner ruling
        % (option a, REFUSE): such a call stops with
        % psyrat_run:weightcolWithoutSplits before estimation, whether 'splits'
        % is the default, passed as 1, or restored as 1 by a 'config' replay.
        % On a replay, an EXPLICIT 'splits',1 drops a weight column restored
        % from the sidecar, with one psyrat_run:weightcolConfigOverride
        % warning, as G131 does for its restored dimension columns. The weight
        % column never implies Parallel. The stub is installed even where an
        % error is expected, so a regression cannot start a real fit. The last
        % four tests are controls that held before the fix and must still hold.

        function testWeightcolWithoutSplitsIsRefused(testCase)
            % The ticket's RED test: weightcol named, splits left at 1.
            out = localTempDir(testCase);
            localVerifyWeightcolRefused(testCase, out, ...
                localSplitCall(out, {'weightcol', 'nitems'}));
        end

        function testWeightcolWithExplicitSplits1IsRefused(testCase)
            out = localTempDir(testCase);
            localVerifyWeightcolRefused(testCase, out, ...
                localSplitCall(out, {'weightcol', 'nitems', 'splits', 1}));
        end

        function testReplayExplicitWeightcolWithExplicitSplits1Conflicts(testCase)
            % Both named by the caller on a replay of a splits run: still a
            % contradiction, not a drop.
            out = localTempDir(testCase);
            sc = localWeightSidecar(localTempDir(testCase), 'nitems', 2);
            localVerifyWeightcolRefused(testCase, out, localSplitCall(out, ...
                {'config', sc, 'splits', 1, 'weightcol', 'nitems'}));
        end

        function testReplayRestoredWeightcolWithRestoredSplits1IsRefused(testCase)
            % A sidecar that records a weight column with splits = 1 could only
            % come from a scripted run made before this fix (the GUI sets
            % splits to 2 or 3 whenever it records a weight column). Replaying
            % it would repeat the unlabeled single-trial fit, so it is refused.
            out = localTempDir(testCase);
            sc = localWeightSidecar(localTempDir(testCase), 'nitems', 1);
            localVerifyWeightcolRefused(testCase, out, localSplitCall(out, {'config', sc}));
        end

        function testReplayExplicitSplits1DropsInheritedWeightcol(testCase)
            out = localTempDir(testCase);
            sc = localWeightSidecar(localTempDir(testCase), 'nitems', 2);
            call = localSplitCall(out, {'config', sc, 'splits', 1});
            localInstallStubEngine(testCase);
            [err, msg] = localCallWithOverrideAsError(testCase, call, ...
                'psyrat_run:weightcolConfigOverride');
            testCase.verifyEqual(err, 'psyrat_run:weightcolConfigOverride', ...
                'no override warning for the inherited weight column');
            testCase.verifyTrue(contains(msg, 'nitems'), ...
                'the warning does not name the discarded column');
            % Run again with the warning left as a warning: exactly one is
            % issued, and the call reaches the engine as a single-trial run.
            evalin('base', 'clear PSYRAT_TEST_ENGINE_ARGS');
            testCase.verifyThat(@() psyrat_run(call{:}), ...
                matlab.unittest.constraints.IssuesWarnings( ...
                {'psyrat_run:weightcolConfigOverride'}, 'RespectingCount', true));
            localVerifySplitFit(testCase, out, 1, '');
        end

        function testWeightcolWithSplits2ReachesEngineUnchanged(testCase)
            % Control: Parallel declared, weight column named.
            out = localTempDir(testCase);
            localVerifySplitsControl(testCase, out, ...
                {'weightcol', 'nitems', 'splits', 2}, 2, 'nitems');
        end

        function testWeightcolWithSplits3ReachesEngineUnchanged(testCase)
            % Control: Nonparallel declared, weight column named.
            out = localTempDir(testCase);
            localVerifySplitsControl(testCase, out, ...
                {'weightcol', 'nitems', 'splits', 3}, 3, 'nitems');
        end

        function testNoWeightcolIsUnchanged(testCase)
            % Control: no weight column, splits at its default.
            out = localTempDir(testCase);
            localVerifySplitsControl(testCase, out, {}, 1, '');
        end

        function testReplayOfSplitsSidecarIsUnchanged(testCase)
            % Control: a replay of a Parallel splits run restores both the
            % weight column and splits = 2, and warns about neither.
            out = localTempDir(testCase);
            sc = localWeightSidecar(localTempDir(testCase), 'nitems', 2);
            localVerifySplitsControl(testCase, out, {'config', sc}, 2, 'nitems');
        end

        %% G138: every run prints one design line ------------------------------
        % A group, event or occasion column the caller does not name is pooled
        % (the documented empty default). Before the fix nothing reported the
        % design, so a call that left a facet unnamed fit one pooled
        % coefficient with no notice. Owner ruling: psyrat_run prints ONE
        % design line after the loader call, naming the column in each role
        % ("(none)" when unnamed) and the input columns present and not used.

        function testDesignLineNamesUnusedColumns(testCase)
            % The ticket's RED test: id, group, event and meas in the table,
            % only the defaults (id, meas) mapped.
            tbl = table(repelem((1:4)', 4, 1), repmat({'g1'}, 16, 1), ...
                repmat({'A';'A';'B';'B'}, 4, 1), (1:16)' / 10, ...
                'VariableNames', {'id', 'group', 'event', 'meas'});
            out = localTempDir(testCase);
            localInstallStubEngine(testCase);
            console = evalc(['psyrat_run(''data'', tbl, ''savepath'', out, ' ...
                '''savename'', ''t04.psyrat'');']);
            lines = localDesignLines(console);
            testCase.verifyNumElements(lines, 1, ...
                'expected exactly one design line in the console output');
            if isempty(lines)
                return;
            end
            testCase.verifyTrue(contains(lines{1}, ...
                'Input columns present and not used: group, event.'), ...
                'the design line does not name group and event as unused');
            testCase.verifyTrue(contains(lines{1}, 'group = (none)') && ...
                contains(lines{1}, 'event = (none)') && ...
                contains(lines{1}, 'occasion = (none)'), ...
                'the design line does not mark the unnamed roles (none)');
            testCase.verifyTrue(contains(lines{1}, 'id = ''id''') && ...
                contains(lines{1}, 'measurement = ''meas'''), ...
                'the design line does not name the id and measurement columns');
        end

        function testDesignLineWhenEveryColumnIsUsed(testCase)
            % Control on the same line: every column named, nothing unused,
            % and an optional role (items per split) is listed when named.
            out = localTempDir(testCase);
            call = localSplitCall(out, {'weightcol', 'nitems', 'splits', 2}); %#ok<NASGU>
            localInstallStubEngine(testCase);
            console = evalc('psyrat_run(call{:});');
            lines = localDesignLines(console);
            testCase.verifyNumElements(lines, 1, ...
                'expected exactly one design line in the console output');
            if isempty(lines)
                return;
            end
            testCase.verifyTrue(contains(lines{1}, ...
                'Input columns present and not used: (none).'), ...
                'the design line lists an unused column where there is none');
            testCase.verifyTrue(contains(lines{1}, 'event = ''event''') && ...
                contains(lines{1}, 'items per split = ''nitems'''), ...
                'the design line does not name the event or weight column');
        end

        %% G147: one input column may fill only one role ----------------------
        % The GUI refuses one source column assigned to two roles
        % (psyrat_startproc). Before the fix psyrat_run copied the names into
        % proc unchecked, so the loader filled both roles from one column and
        % the call reached estimation. Owner ruling (REFUSE, for parity with
        % the GUI): such a call stops with psyrat_run:duplicateRole before the
        % loader, comparing names without regard to case as the loader does.
        % On the old code none of the refused calls raises that identifier, so
        % each verifyError fails. The stub is installed even where an error is
        % expected, so a regression cannot start a real fit. The last test is
        % a control that held before the fix and must still hold.

        function testSameColumnAsGroupAndEventIsRefused(testCase)
            out = localTempDir(testCase);
            localVerifyDuplicateRefused(testCase, out, ...
                localRoleCall(out, {'groupcol', 'event', 'eventcol', 'event'}), ...
                {'groupcol', 'eventcol'});
        end

        function testMeasColumnEqualToIdIsRefused(testCase)
            % idcol is left at its default, 'id'.
            out = localTempDir(testCase);
            localVerifyDuplicateRefused(testCase, out, ...
                localRoleCall(out, {'meascol', 'id'}), {'idcol', 'meascol'});
        end

        function testCaseDifferentSpellingsOfOneColumnAreRefused(testCase)
            % 'Event' and 'event' select the same column, because the loader
            % matches headers with strcmpi.
            out = localTempDir(testCase);
            localVerifyDuplicateRefused(testCase, out, ...
                localRoleCall(out, {'groupcol', 'Event', 'eventcol', 'event'}), ...
                {'groupcol', 'eventcol'});
        end

        function testReplayRestoredRoleCollidingWithExplicitRoleIsRefused(testCase)
            % The sidecar restores eventcol = 'event'; the caller names the
            % same column as groupcol. The check runs after the run-config
            % merge, so it sees the restored name.
            out = localTempDir(testCase);
            sc = localSsubjrelSidecar(localTempDir(testCase), 1);
            localVerifyDuplicateRefused(testCase, out, ...
                localRoleCall(out, {'config', sc, 'groupcol', 'event'}), ...
                {'groupcol', 'eventcol'});
        end

        function testDistinctRolesAreUnchanged(testCase)
            % Control: every named role has its own column.
            out = localTempDir(testCase);
            localInstallStubEngine(testCase);
            err = localTryRun(localRoleCall(out, {'eventcol', 'event'}));
            testCase.verifyEqual(err, '', 'a call with distinct roles failed');
            testCase.verifyTrue(localStubEngineWasCalled(), ...
                'a call with distinct roles never reached estimation');
        end

    end

    methods (Access = private)
        function tdir = localTempDir(testCase)
            % Create a unique temp directory and remove it after the test.
            tdir = tempname;
            mkdir(tdir);
            testCase.addTeardown(@() rmdir(tdir, 's'));
        end

        function args = localCaptureEngineArgs(testCase, extraArgs)
            % Run psyrat_run end to end with a stub psyrat_computevarcomp on the
            % path, and return the name/value arguments the stub was called
            % with. This is the only headless way to prove that a psyrat_run
            % option actually REACHES estimation: the shared warp resolves
            % several settings on the way, so asserting on psyrat_run's inputs
            % alone would prove nothing about what gets fit.
            mockDir = localCreateEngineCaptureMockDir();
            testCase.addTeardown(@() rmdir(mockDir, 's'));
            cleanupPath = onCleanup(@() rmpath(mockDir)); %#ok<NASGU>
            addpath(mockDir, '-begin');
            clear psyrat_computevarcomp psyrat_checkconv;

            % Clear first, so a psyrat_run that never reached the engine cannot
            % be mistaken for a successful capture of a previous test's args.
            evalin('base', 'clear PSYRAT_TEST_ENGINE_ARGS');

            tdir = localTempDir(testCase);
            psyrat_run('data', localDiffTable(), 'eventcol', 'event', ...
                'savepath', tdir, 'savename', 'capture.psyrat', extraArgs{:});

            testCase.assertTrue(evalin('base', ...
                'exist(''PSYRAT_TEST_ENGINE_ARGS'', ''var'') == 1'), ...
                'the stub engine was never called');
            args = evalin('base', 'PSYRAT_TEST_ENGINE_ARGS');
        end

        function localInstallStubEngine(testCase)
            % Put the stub engine first on the path for the rest of the test
            % (the REAL warp still runs, so its save and sidecar write are
            % what the G113 tests observe), and clear the capture variable so
            % a run that never reaches the stub cannot inherit an earlier
            % test's capture. Unlike localCaptureEngineArgs this supplies no
            % savepath/savename, so a config replay can inherit both.
            mockDir = localCreateEngineCaptureMockDir();
            testCase.addTeardown(@() rmdir(mockDir, 's'));
            addpath(mockDir, '-begin');
            testCase.addTeardown(@() rmpath(mockDir));
            clear psyrat_computevarcomp psyrat_checkconv;
            evalin('base', 'clear PSYRAT_TEST_ENGINE_ARGS');
        end

        function [err, msg] = localCallWithOverrideAsError(testCase, callArgs, id)
            % Run psyrat_run with the G130 override warning promoted to an
            % error, and return the identifier of any error ('' only when the
            % call completed; an error without an identifier returns its
            % message). Promoting that one ID, rather than requiring the call
            % to be warning-free, keeps unrelated warnings from making the
            % controls brittle. G131 passes its own warning ID as id and reads
            % the message (msg) for the column names; the default is G130's.
            if nargin < 3
                id = 'psyrat_run:ssubjrelConfigOverride';
            end
            msg = '';
            saved = warning('query', id);
            testCase.addTeardown(@() warning(saved));
            warning('error', id);
            armed = warning('query', id);
            testCase.assertEqual(armed.state, 'error', ...
                'harness: the override warning was not set to error');
            err = '';
            try
                psyrat_run(callArgs{:});
            catch e
                err = e.identifier;
                msg = e.message;
                if isempty(err)
                    err = ['(no identifier) ' e.message];
                end
            end
            warning(saved);
        end

        function localVerifyDynrelConflict(testCase, out, extra)
            % G131: the call must stop with psyrat_run:dynrelConflict before
            % estimation and leave no output behind. The stub is installed
            % first, so a call that is wrongly accepted cannot start a fit.
            call = localDimCall(out, extra);
            localInstallStubEngine(testCase);
            testCase.verifyError(@() psyrat_run(call{:}), 'psyrat_run:dynrelConflict');
            testCase.verifyFalse(localStubEngineWasCalled(), ...
                'the conflicting call still reached estimation');
            testCase.verifyFalse(isfile(fullfile(out, 'g131.psyrat')) || ...
                isfile(fullfile(out, 'g131_runconfig.json')), ...
                'the conflicting call wrote an output');
        end

        function localVerifyNoOverride(testCase, out, extra, dynrel, dim1, dim2)
            % G131 control: the call completes WITHOUT the override warning
            % (promoted to an error, so any occurrence fails the call), and
            % the fit and its sidecar match the expected design.
            call = localDimCall(out, extra);
            localInstallStubEngine(testCase);
            err = localCallWithOverrideAsError(testCase, call, ...
                'psyrat_run:dynrelConfigOverride');
            testCase.verifyEqual(err, '', 'the call warned or failed');
            localVerifyDimFit(testCase, out, dynrel, dim1, dim2);
        end

        function localVerifyWeightcolRefused(testCase, out, call)
            % G137: the call must stop with psyrat_run:weightcolWithoutSplits
            % before estimation and leave no output behind. The stub is
            % installed first, so a call that is wrongly accepted cannot start
            % a fit.
            localInstallStubEngine(testCase);
            testCase.verifyError(@() psyrat_run(call{:}), ...
                'psyrat_run:weightcolWithoutSplits');
            testCase.verifyFalse(localStubEngineWasCalled(), ...
                'the refused call still reached estimation');
            testCase.verifyFalse(isfile(fullfile(out, 't03.psyrat')) || ...
                isfile(fullfile(out, 't03_runconfig.json')), ...
                'the refused call wrote an output');
        end

        function localVerifySplitsControl(testCase, out, extra, splits, weight)
            % G137 control: the call completes WITHOUT the override warning
            % (promoted to an error, so any occurrence fails the call), and
            % the engine and the sidecar see the expected splits design.
            call = localSplitCall(out, extra);
            localInstallStubEngine(testCase);
            err = localCallWithOverrideAsError(testCase, call, ...
                'psyrat_run:weightcolConfigOverride');
            testCase.verifyEqual(err, '', 'the call warned or failed');
            localVerifySplitFit(testCase, out, splits, weight);
        end

        function localVerifyDuplicateRefused(testCase, out, call, roles)
            % G147: the call must stop with psyrat_run:duplicateRole before
            % estimation, name both clashing roles in its message, and leave
            % no output behind. The stub is installed first, so a call that is
            % wrongly accepted cannot start a fit.
            localInstallStubEngine(testCase);
            testCase.verifyError(@() psyrat_run(call{:}), ...
                'psyrat_run:duplicateRole');
            msg = '';
            try
                psyrat_run(call{:});
            catch e
                msg = e.message;
            end
            for k = 1:numel(roles)
                testCase.verifyTrue(contains(msg, ['''' roles{k} '''']), ...
                    sprintf('the error does not name the role %s', roles{k}));
            end
            testCase.verifyFalse(localStubEngineWasCalled(), ...
                'the refused call still reached estimation');
            testCase.verifyFalse(isfile(fullfile(out, 'g147.psyrat')) || ...
                isfile(fullfile(out, 'g147_runconfig.json')), ...
                'the refused call wrote an output');
        end
    end

end

function d = localMinimalDataStruct(tdir, savename)
% The smallest psyrat_data struct psyrat_write_runconfig needs: an output
% location, the column mapping it records, and an analysis label.
d = struct();
d.proc.savepath = tdir;
d.proc.savename = savename;
d.proc.idheader = 'id';
d.proc.measheader = 'meas';
d.proc.eventheader = 'event';
d.proc.groupheader = '';
d.proc.timeheader = '';
d.proc.whichevents = '';
d.proc.whichgroups = '';
d.proc.whichtimes = '';
d.rel.analysis = 'ic_diff';
end

function sidecar = localSsubjrelSidecar(tdir, value)
% A run-config sidecar for orig.psyrat in tdir that records subject-level
% reliability as value. Both proc names are set, as psyrat_run writes them;
% the writer records only the canonical design.ssubjrel.
prefs = psyrat_defaults();
prefs.proc.ssubjrel = value;
prefs.proc.sserrvar = value;
sidecar = psyrat_write_runconfig(localMinimalDataStruct(tdir, 'orig.psyrat'), prefs);
end

function v = localRecordedSsubjrel(sidecar)
% The design.ssubjrel value a run-config sidecar records.
cfg = jsondecode(fileread(sidecar));
v = cfg.design.ssubjrel;
end

function tbl = localDiffTable()
% Long-format two-event table with within-participant pairs, which is what the
% shared preflight requires once residual covariance is requested. Values are
% arbitrary: every test using it stubs out estimation.
ids = repelem((1:4)', 4, 1);
events = repmat({'A';'A';'B';'B'}, 4, 1);
meas = (1:16)' / 10;
tbl = table(ids, meas, events, 'VariableNames', {'id', 'meas', 'event'});
end

function mockDir = localCreateEngineCaptureMockDir()
% Stub psyrat_computevarcomp that records its arguments and reports a converged
% fit, plus a pass-through psyrat_checkconv. Written to a temp folder that the
% caller puts first on the path.
mockDir = tempname;
mkdir(mockDir);

fid = fopen(fullfile(mockDir, 'psyrat_computevarcomp.m'), 'w');
fprintf(fid, [ ...
    'function REL = psyrat_computevarcomp(varargin)\n' ...
    'args = struct();\n' ...
    'for k = 1:2:numel(varargin)\n' ...
    '    if ischar(varargin{k})\n' ...
    '        args.(varargin{k}) = varargin{k+1};\n' ...
    '    end\n' ...
    'end\n' ...
    'assignin(''base'', ''PSYRAT_TEST_ENGINE_ARGS'', args);\n' ...
    'REL = struct();\n' ...
    'REL.analysis = ''ic_diff'';\n' ...
    'REL.out = struct();\n' ...
    'REL.out.conv = struct(''converged'', true);\n' ...
    'end\n']);
fclose(fid);

fid = fopen(fullfile(mockDir, 'psyrat_checkconv.m'), 'w');
fprintf(fid, [ ...
    'function RELout = psyrat_checkconv(REL)\n' ...
    'RELout = REL;\n' ...
    'end\n']);
fclose(fid);
end

function tf = localIsSha256(s)
% True when s is a 64-character lowercase hex string (a SHA-256 digest).
tf = (ischar(s) || isstring(s)) && ~isempty(regexp(char(s), '^[0-9a-f]{64}$', 'once'));
end

function tf = localStubEngineWasCalled()
% True when the stub engine ran: it assigns PSYRAT_TEST_ENGINE_ARGS in base.
tf = evalin('base', 'exist(''PSYRAT_TEST_ENGINE_ARGS'', ''var'') == 1');
end

function localWriteBytes(f, bytes)
% Write raw bytes, standing in for an earlier result the test must protect.
fid = fopen(f, 'w');
assert(fid >= 0, 'could not open %s for writing', f);
fwrite(fid, bytes, 'uint8');
fclose(fid);
end

function bytes = localReadBytes(f)
% The file's raw bytes, for an exact before/after comparison.
fid = fopen(f, 'r');
assert(fid >= 0, 'could not open %s for reading', f);
bytes = fread(fid, Inf, '*uint8')';
fclose(fid);
end

function tbl = localDimTable()
% localDiffTable plus two numeric between-person covariates, each constant
% within participant. Values are arbitrary: every G131 test stubs estimation.
tbl = localDiffTable();
tbl.dimA = tbl.id / 10;
tbl.dimB = mod(tbl.id, 2) + 0.5;
end

function sidecar = localDimSidecar(tdir, dim1, dim2)
% A run-config sidecar for orig.psyrat in tdir recording the two dimension
% headers, with dynrel coupled to them as both producers write it (2 when a
% Dimension-1 column is recorded, else 1).
d = localMinimalDataStruct(tdir, 'orig.psyrat');
d.proc.dim1header = dim1;
d.proc.dim2header = dim2;
prefs = psyrat_defaults();
prefs.proc.dynrel = 1 + ~isempty(dim1);
sidecar = psyrat_write_runconfig(d, prefs);
cfg = jsondecode(fileread(sidecar));
assert(cfg.design.dynrel == 1 + ~isempty(dim1) && ...
    strcmp(char(cfg.columns.dim1header), dim1) && ...
    strcmp(char(cfg.columns.dim2header), dim2), ...
    'harness: the sidecar does not record the requested dimensions');
end

function call = localDimCall(out, extra)
% psyrat_run arguments for a G131 test. savepath and savename are always
% explicit, so the G113 replay guard plays no part.
call = [{'data', localDimTable(), 'savepath', out, 'savename', 'g131.psyrat'}, extra];
end

function err = localTryRun(call)
% Run psyrat_run and return '' when it completes, else the error identifier,
% so a wrongly refused call is a verification failure, not an aborted test.
err = '';
try
    psyrat_run(call{:});
catch e
    err = e.identifier;
    if isempty(err)
        err = ['(no identifier) ' e.message];
    end
end
end

function localVerifyDimFit(testCase, out, dynrel, dim1, dim2)
% What reached the stub engine (dynrel, and the dimension columns the loader
% put in its data) and what the real wrapper's sidecar records. An expected
% header of '' means "no such column". Verifications only, so one wrong field
% does not hide the others.
called = localStubEngineWasCalled();
testCase.verifyTrue(called, 'the call never reached estimation');
if ~called
    return;
end
args = evalin('base', 'PSYRAT_TEST_ENGINE_ARGS');
testCase.verifyEqual(args.dynrel, dynrel, 'dynrel received by the engine');
vn = args.data.Properties.VariableNames;
testCase.verifyEqual(ismember('dim1', vn), ~isempty(dim1), ...
    'Dimension-1 column in the engine data');
testCase.verifyEqual(ismember('dim2', vn), ~isempty(dim2), ...
    'Dimension-2 column in the engine data');
f = fullfile(out, 'g131_runconfig.json');
testCase.verifyTrue(isfile(f), 'no run-config sidecar was written');
if ~isfile(f)
    return;
end
cfg = jsondecode(fileread(f));
testCase.verifyEqual(cfg.design.dynrel, dynrel, 'sidecar design.dynrel');
testCase.verifyEqual(string(char(cfg.columns.dim1header)), string(dim1), ...
    'sidecar columns.dim1header');
testCase.verifyEqual(string(char(cfg.columns.dim2header)), string(dim2), ...
    'sidecar columns.dim2header');
end

function tbl = localSplitTable()
% localDiffTable plus an items-per-split (n_i) column, nitems, with unequal
% positive whole numbers so neither splits declaration trips a preflight
% error. Values are arbitrary: every G137 test stubs estimation.
tbl = localDiffTable();
tbl.nitems = repmat([5; 10; 20; 40], 4, 1);
end

function call = localSplitCall(out, extra)
% psyrat_run arguments for a G137 test. savepath and savename are always
% explicit, so the G113 replay guard plays no part.
call = [{'data', localSplitTable(), 'eventcol', 'event', ...
    'savepath', out, 'savename', 't03.psyrat'}, extra];
end

function call = localRoleCall(out, extra)
% psyrat_run arguments for a G147 test. savepath and savename are always
% explicit, so the G113 replay guard plays no part.
call = [{'data', localDiffTable(), 'savepath', out, 'savename', 'g147.psyrat'}, extra];
end

function sidecar = localWeightSidecar(tdir, weight, splits)
% A run-config sidecar for orig.psyrat in tdir recording a weight column and a
% splits setting. splits = 1 with a weight column is the pre-fix scripted
% sidecar; the GUI never writes that pair.
d = localMinimalDataStruct(tdir, 'orig.psyrat');
d.proc.weightheader = weight;
prefs = psyrat_defaults();
prefs.proc.splits = splits;
sidecar = psyrat_write_runconfig(d, prefs);
cfg = jsondecode(fileread(sidecar));
assert(cfg.design.splits == splits && ...
    strcmp(char(cfg.columns.weightheader), weight), ...
    'harness: the sidecar does not record the requested splits design');
end

function localVerifySplitFit(testCase, out, splits, weight)
% What reached the stub engine (splits, and whether the loader put a weight
% column in its data) and what the real wrapper's sidecar records. An expected
% weight of '' means "no weight column". Verifications only, so one wrong
% field does not hide the others.
called = localStubEngineWasCalled();
testCase.verifyTrue(called, 'the call never reached estimation');
if ~called
    return;
end
args = evalin('base', 'PSYRAT_TEST_ENGINE_ARGS');
testCase.verifyEqual(args.splits, splits, 'splits received by the engine');
testCase.verifyEqual(ismember('weight', args.data.Properties.VariableNames), ...
    ~isempty(weight), 'weight column in the engine data');
f = fullfile(out, 't03_runconfig.json');
testCase.verifyTrue(isfile(f), 'no run-config sidecar was written');
if ~isfile(f)
    return;
end
cfg = jsondecode(fileread(f));
testCase.verifyEqual(cfg.design.splits, splits, 'sidecar design.splits');
testCase.verifyEqual(string(char(cfg.columns.weightheader)), string(weight), ...
    'sidecar columns.weightheader');
end

function lines = localDesignLines(console)
% The console lines that begin with the G138 design-line prefix.
parts = strsplit(console, newline);
lines = parts(startsWith(strtrim(parts), 'PsyRAT design:'));
end

function localRemovePath(d)
% Take a test double's folder off the path and forget the double.
if contains([pathsep path pathsep], [pathsep d pathsep])
    rmpath(d);
end
clear psyrat_save_result;
end
