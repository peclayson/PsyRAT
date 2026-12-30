classdef TestRunCmdstanFolder < PsyRATTestBase
    %Each run gets a CmdStan folder of its own (G168).
    %
    %CmdStan's data file and draw files have fixed names (temp.data.R,
    %output-<k>.csv). While every run used one folder, two runs at the same time
    %could read or overwrite each other's files, and one could save the other's
    %draws as its own. psyrat_computevarcompwarp now passes the engine a folder
    %named after the run, inside the same Desktop folder, and deletes it once the
    %result is saved. The files of a run that was not saved stay, and the run
    %says where they are, because they hold its scores and its draws.
    %
    %NO MODEL IS FITTED. The real psyrat_run and the real wrapper run, with a
    %stand-in for psyrat_computevarcomp that records its arguments and writes the
    %files a CmdStan fit leaves behind. Real chains that overlap are not tested
    %here. The home folder is a temporary one, so the user's Desktop is not used.

    properties (Access = private)
        Ctx
        Shared     %<home>/Desktop/PsyRAT_CmdStan of the temporary home
    end

    methods (TestMethodSetup)
        function useTemporaryHome(testCase)
            root = tempname;
            mkdir(root);
            testCase.addTeardown(@() rmdir(root, 's'));
            root = char(java.io.File(root).getCanonicalPath());
            testCase.Ctx = OutputNameFixture.install(testCase, root);
            mkdir(fullfile(root, 'home', 'Desktop'));
            testCase.Shared = fullfile(root, 'home', 'Desktop', 'PsyRAT_CmdStan');
            localSetenv(testCase, localHomeVariable(), fullfile(root, 'home'));
            for name = {'PSYRAT_KEEP_CMDSTAN_FILES', 'PSYRAT_GAMMA_DIFFTRT_RECORD_DIR', ...
                    'PSYRAT_TEST_ENGINE_MODE', 'PSYRAT_TEST_FAIL_SAVE'}
                localSetenv(testCase, name{1}, '');
            end
            localWriteEngine(testCase.Ctx.shadow);
            testCase.addTeardown(@() clear('global', 'PSYRAT_TEST_CMDSTAN_FOLDERS'));
            localFolders({});
            %files of something else in the shared folder, which no run may touch
            mkdir(fullfile(testCase.Shared, 'psyrat_stan_other'));
            OutputNameFixture.writeLines(fullfile(testCase.Shared, 'output-1.csv'), {'not mine'});
            OutputNameFixture.writeLines( ...
                fullfile(testCase.Shared, 'psyrat_stan_other', 'output-1.csv'), {'not mine'});
        end
    end

    methods (Test)
        function testEachRunHasItsOwnFolder(testCase)
            testCase.analyze('a.psyrat');
            testCase.analyze('b.psyrat');
            used = localFolders();
            testCase.assertNumElements(used, 2);
            testCase.verifyNotEqual(used{1}, used{2}, 'two runs share a CmdStan folder');
            for k = 1:2
                [parent, name] = fileparts(used{k});
                testCase.verifyEqual(parent, testCase.Shared);
                testCase.verifyTrue(startsWith(name, 'psyrat_stan_'), name);
            end
        end

        function testEveryFitOfOneRunUsesTheSameFolder(testCase)
            %a run that is fitted again after a failed check goes on in its folder
            setenv('PSYRAT_TEST_ENGINE_MODE', 'convergeonsecond');
            testCase.analyze('a.psyrat');
            used = localFolders();
            testCase.assertNumElements(used, 2, 'the first fit should fail the check and be repeated');
            testCase.verifyEqual(used{2}, used{1});
            testCase.verifyEqual(testCase.leftovers(), {});
        end

        function testFolderIsDeletedOnceTheResultIsSaved(testCase)
            console = testCase.analyze('a.psyrat');
            testCase.verifyTrue(isfile(fullfile(testCase.Ctx.save, 'a.psyrat')));
            testCase.verifyEqual(testCase.leftovers(), {});
            testCase.verifyFalse(contains(console, testCase.Shared), console);
        end

        function testKeepSettingLeavesTheFolderAndNamesIt(testCase)
            setenv('PSYRAT_KEEP_CMDSTAN_FILES', '1');
            testCase.verifyKept(testCase.analyze('a.psyrat'));
        end

        function testOtherValuesOfTheKeepSettingDoNotKeep(testCase)
            setenv('PSYRAT_KEEP_CMDSTAN_FILES', '0');
            testCase.analyze('a.psyrat');
            testCase.verifyEqual(testCase.leftovers(), {});
        end

        function testRecordedGammaRunKeepsItsFolder(testCase)
            %the recording of a Gamma 15/16 run names files in this folder
            setenv('PSYRAT_GAMMA_DIFFTRT_RECORD_DIR', testCase.Ctx.root);
            testCase.verifyKept(testCase.analyze('a.psyrat'));
        end

        function testFolderStaysWhenEstimationFails(testCase)
            setenv('PSYRAT_TEST_ENGINE_MODE', 'error');
            [console, id] = testCase.analyze('a.psyrat');
            testCase.verifyEqual(id, 'TestRunCmdstanFolder:engine');
            testCase.verifyKept(console);
        end

        function testFolderStaysWhenTheChainsDoNotConverge(testCase)
            setenv('PSYRAT_TEST_ENGINE_MODE', 'neverconverge');
            [console, id] = testCase.analyze('a.psyrat');
            testCase.verifyEqual(id, 'psyrat:modelDidNotConverge');
            testCase.verifyKept(console);
        end

        function testFolderStaysWhenTheSaveFails(testCase)
            setenv('PSYRAT_TEST_FAIL_SAVE', '1');
            [console, id] = testCase.analyze('a.psyrat');
            testCase.verifyEqual(id, 'TestRunCmdstanFolder:save');
            testCase.verifyKept(console);
        end

        function testEmptyFolderNeverStays(testCase)
            %the native engine writes no CmdStan files, but the engine makes the folder
            setenv('PSYRAT_TEST_ENGINE_MODE', 'nofiles');
            for keep = {'', '1'}
                setenv('PSYRAT_KEEP_CMDSTAN_FILES', keep{1});
                console = testCase.analyze('a.psyrat');
                testCase.verifyEqual(testCase.leftovers(), {});
                testCase.verifyFalse(contains(console, testCase.Shared), console);
            end
            setenv('PSYRAT_TEST_FAIL_SAVE', '1');
            testCase.analyze('b.psyrat');
            testCase.verifyEqual(testCase.leftovers(), {});
        end

        function testWithoutADesktopTheEngineChooses(testCase)
            %the default is then inside this run's temporary folder already
            rmdir(fullfile(testCase.Ctx.root, 'home', 'Desktop'), 's');
            testCase.analyze('a.psyrat');
            testCase.verifyEqual(localFolders(), {''});
        end

        function testTheFolderIsInsideTheEnginesOwnDefault(testCase)
            %the wrapper repeats the engine's rule for the Desktop folder; both
            %must name the same place, or a cleanup of one would miss the other
            testCase.analyze('a.psyrat');
            used = localFolders();
            rmdir(testCase.Shared, 's');
            rmpath(testCase.Ctx.shadow);   %the real engine, stopped before CmdStan
            localSetenv(testCase, 'PSYRAT_EMIT_MODEL_FILE', fullfile(testCase.Ctx.root, 'm.stan'));
            data = table({'s1'; 's1'; 's2'; 's2'}, [1.1; 1.4; .9; 1], 'VariableNames', {'id', 'meas'});
            testCase.verifyError(@() psyrat_computevarcomp('data', data, 'chains', 3, ...
                'warmup', 1, 'sampling', 1, 'verbose', 1, 'showgui', 1), 'PsyRAT:emitModelOnly');
            testCase.verifyTrue(isfolder(fileparts(used{1})), ...
                'the engine makes its default folder somewhere else');
        end

        function testStartValuesOfGamma17GoIntoTheRunsFolder(testCase)
            %Paired gamma analysis 17 also writes a file of start values before
            %the fit. It belongs in the run's folder like the other files. The
            %real engine runs here and is stopped before CmdStan starts.
            testCase.assumeTrue(license('test', 'Statistics_Toolbox') == 1 && ...
                exist('gaminv', 'file') > 0, 'preflight refuses this design without the toolbox');
            rmpath(testCase.Ctx.shadow);
            argfile = fullfile(testCase.Ctx.root, 'args.mat');
            localSetenv(testCase, 'PSYRAT_EMIT_MODEL_FILE', fullfile(testCase.Ctx.root, 'm.stan'));
            localSetenv(testCase, 'PSYRAT_EMIT_ARGS_FILE', argfile);
            [~, person, event] = ndgrid(1:4, 1:6, 1:2);
            data = table(compose('s%d', person(:)), compose('e%d', event(:)), person(:), ...
                3 + sin(1:48)', 'VariableNames', {'id', 'event', 'age', 'meas'});
            testCase.verifyError(@() psyrat_run('data', data, 'eventcol', 'event', ...
                'dim1col', 'age', 'diffest', 2, 'diffrescor', 2, 'family', 'gamma', ...
                'savepath', testCase.Ctx.save, 'savename', 'a.psyrat', 'verbose', 1), ...
                'PsyRAT:emitModelOnly');
            args = load(argfile).sampler_args;
            start = args{2 * find(strcmp(args(1:2:end), 'init'), 1)};
            testCase.assertTrue(isfile(start), 'the start values were not written');
            [folder, name, ext] = fileparts(start);
            [parent, run] = fileparts(folder);
            testCase.verifyTrue(endsWith([name ext], '-init.json'), start);
            testCase.verifyEqual(parent, testCase.Shared);
            testCase.verifyTrue(startsWith(run, 'psyrat_stan_'), start);
            testCase.verifyTrue(contains(fileread(fullfile(testCase.Ctx.root, 'm.stan')), 'b_nu_dim'), ...
                'another program than that of analysis 17 was built');
        end
    end

    methods (Access = private)
        function [console, id] = analyze(testCase, savename)
            %One psyrat_run on made-up scores. ID is the identifier of its error.
            id = '';
            data = table(repelem(compose('s%d', 1:6)', 4), sin(1:24)', ...
                'VariableNames', {'id', 'meas'}); %#ok<NASGU>
            console = evalc(['try, psyrat_run(''data'', data, ''meascol'', ''meas'', ' ...
                '''savepath'', testCase.Ctx.save, ''savename'', savename); ' ...
                'catch err, id = err.identifier; disp(err.message); end']);
        end

        function names = leftovers(testCase)
            %folders in the shared folder that were not there before. A run
            %that was given no folder of its own leaves none, so ask that first.
            used = localFolders();
            testCase.assertNotEmpty(used{end}, 'the engine was given no folder for this run');
            d = dir(testCase.Shared);
            names = setdiff({d([d.isdir]).name}, {'.', '..', 'psyrat_stan_other'});
            names = names(:)';
            if isempty(names), names = {}; end
            testCase.verifyEqual(strtrim(fileread(fullfile(testCase.Shared, 'output-1.csv'))), 'not mine');
            testCase.verifyEqual(strtrim(fileread( ...
                fullfile(testCase.Shared, 'psyrat_stan_other', 'output-1.csv'))), 'not mine');
        end

        function verifyKept(testCase, console)
            %exactly this run's folder is left, with its files, and is named
            names = testCase.leftovers();
            used = localFolders();
            testCase.assertNumElements(names, 1, console);
            folder = fullfile(testCase.Shared, names{1});
            testCase.verifyEqual(folder, used{end});
            testCase.verifyTrue(isfile(fullfile(folder, 'temp.data.R')));
            testCase.verifyTrue(isfile(fullfile(folder, 'output-1.csv')));
            testCase.verifyTrue(contains(console, folder), console);
        end
    end
end

function name = localHomeVariable()
name = 'HOME';
if ispc, name = 'USERPROFILE'; end
end

function localSetenv(testCase, name, value)
old = getenv(name);
testCase.addTeardown(@() setenv(name, old));
setenv(name, value);
end

function folders = localFolders(value)
%The CmdStan folder each call of the stand-in engine was given.
global PSYRAT_TEST_CMDSTAN_FOLDERS %#ok<GVMIS>
if nargin, PSYRAT_TEST_CMDSTAN_FOLDERS = value; end
folders = PSYRAT_TEST_CMDSTAN_FOLDERS;
end

function localWriteEngine(folder)
%Stand-ins for the engine, for the convergence check and for the save.
OutputNameFixture.writeLines(fullfile(folder, 'psyrat_computevarcomp.m'), {
    'function REL = psyrat_computevarcomp(varargin)'
    '% TEST SHADOW (TestRunCmdstanFolder): records the folder it is given, makes it as the real'
    '% engine does, and leaves the files of a CmdStan fit in it. Nothing is fitted.'
    'global PSYRAT_TEST_CMDSTAN_FOLDERS'
    'k = find(strcmp(varargin(1:2:end), ''cmdstanoutdir''), 1);'
    'given = '''';'
    'if ~isempty(k), given = varargin{2*k}; end'
    'PSYRAT_TEST_CMDSTAN_FOLDERS{end + 1} = given;'
    'mode = getenv(''PSYRAT_TEST_ENGINE_MODE'');'
    'if ~isempty(given)'
    '    if ~isfolder(given), mkdir(given); end'
    '    if ~strcmp(mode, ''nofiles'')'
    '        for f = {''temp.data.R'', ''output-1.csv''}'
    '            fid = fopen(fullfile(given, f{1}), ''w''); fprintf(fid, ''mine''); fclose(fid);'
    '        end'
    '    end'
    'end'
    'if strcmp(mode, ''error''), error(''TestRunCmdstanFolder:engine'', ''planted''); end'
    'ok = ~strcmp(mode, ''neverconverge'') && ...'
    '    ~(strcmp(mode, ''convergeonsecond'') && numel(PSYRAT_TEST_CMDSTAN_FOLDERS) == 1);'
    'REL = struct(''analysis'', ''stub'', ''out'', struct(''conv'', struct(''converged'', double(ok))));'
    'end'});
OutputNameFixture.writeLines(fullfile(folder, 'psyrat_checkconv.m'), {
    'function REL = psyrat_checkconv(REL, varargin)'
    '% TEST SHADOW (TestRunCmdstanFolder): keeps the verdict of the stand-in engine.'
    'REL.out.conv.invalid = {};'
    'end'});
OutputNameFixture.writeLines(fullfile(folder, 'psyrat_save_result.m'), {
    'function varargout = psyrat_save_result(varargin)'
    '% TEST SHADOW (TestRunCmdstanFolder): the real save, or a planted failure.'
    'if strcmp(getenv(''PSYRAT_TEST_FAIL_SAVE''), ''1'')'
    '    error(''TestRunCmdstanFolder:save'', ''planted'');'
    'end'
    'here = fileparts(mfilename(''fullpath''));'
    'rmpath(here);'
    'readd = onCleanup(@() addpath(here, ''-begin''));'
    '[varargout{1:nargout}] = psyrat_save_result(varargin{:});'
    'end'});
clear psyrat_computevarcomp psyrat_checkconv psyrat_save_result;
rehash;
end
