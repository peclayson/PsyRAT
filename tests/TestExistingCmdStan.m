classdef TestExistingCmdStan < matlab.unittest.TestCase
    % Existing CmdStan migration controls using disposable roots only.
    properties (Access = private)
        Work
    end

    methods (TestMethodSetup)
        function isolate(test)
            root = fileparts(fileparts(mfilename('fullpath')));
            oldPath = path;
            test.addTeardown(@() path(oldPath));
            restoredefaultpath;
            addpath(fullfile(root,'tests'),root,genpath(fullfile(root,'bundled_dependents')), ...
                fullfile(root,'subroutines','installation'), ...
                fullfile(root,'subroutines','importworkflow'),'-begin');
            fixture = test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            test.Work = char(java.io.File(fixture.Folder).getCanonicalPath());
            oldFolder = pwd;
            test.addTeardown(@() cd(oldFolder));
            cd(test.Work);
            test.assertEqual(which('TestExistingCmdStan'), ...
                fullfile(root,'tests','TestExistingCmdStan.m'));
            names = {'PSYRAT_TEST_CMDSTAN_PATH','STAN_HOME','CMDSTAN_HOME','CMDSTAN'};
            for k = 1:numel(names)
                name = names{k};
                value = getenv(name);
                test.addTeardown(@() setenv(name,value));
                setenv(name,'');
            end
            property = char(java.lang.System.getProperty('user.home'));
            test.addTeardown(@() java.lang.System.setProperty('user.home',property));
            java.lang.System.setProperty('user.home',test.Work);
        end
    end

    methods (Test)
        function testUnmarkedExternalIsCandidateOnly(test)
            root = test.copyExternal(true);
            local = fullfile(root,'make','local');
            test.writeText(local,'CXX := /intentionally-unusable-external-compiler');
            ran = fullfile(root,'external-summary-ran');
            if ~ispc
                summary = fullfile(root,'bin','stansummary');
                q = char(39);
                literal = [q strrep(ran,q,[q '"' q '"' q]) q];
                test.writeText(summary,sprintf('#!/bin/sh\nprintf ran > %s\nexit 1\n',literal));
                test.assertTrue(java.io.File(summary).setExecutable(true,true));
            end
            before = test.inventory(root);
            setenv('STAN_HOME',root);
            [eligible,detail,source] = psyrat_cmdstan_external_build(root);
            test.verifyTrue(eligible,detail);
            test.verifyEqual(source,root);
            [located,version,ranok] = mstan.stan_home('passive');
            test.verifyEqual(located,root);
            test.verifyEqual(version,'2.40.0');
            test.verifyFalse(ranok);
            [home,version,ranok,why,selector,state,migration] = psyrat_locate_ready_cmdstan();
            test.verifyEmpty(home);
            test.verifyEmpty(version);
            test.verifyFalse(ranok);
            test.verifySubstring(why,'receipt');
            test.verifyEqual(selector,'STAN_HOME');
            test.verifyEqual(state,'incomplete');
            test.verifyEqual(migration,root);
            test.verifyFalse(psyrat_cmdstan_install_ready(root));
            test.verifyFalse(isfile(ran));
            test.verifyEqual(test.inventory(root),before);
        end

        function testCompilerOnlyWrongAndStaleLayoutsAreRejected(test)
            compilerOnly = test.copyExternal(false);
            [eligible,detail] = psyrat_cmdstan_external_build(compilerOnly);
            test.verifyFalse(eligible);
            test.verifySubstring(detail,'build product');
            [~,~,ranok] = mstan.cmdstan_pin(compilerOnly,'passive');
            test.verifyFalse(ranok);

            root = test.copyExternal(true);
            version = fullfile(root,'stan','src','stan','version.hpp');
            test.writeText(version,'synthetic wrong release source');
            [eligible,detail] = psyrat_cmdstan_external_build(root);
            test.verifyFalse(eligible);
            test.verifySubstring(detail,'version.hpp');
            setenv('STAN_HOME',root);
            setenv('CMDSTAN_HOME',test.realRoot());
            [home,~,~,~,selector,state,migration] = psyrat_locate_ready_cmdstan();
            test.verifyEmpty(home);
            test.verifyEmpty(migration);
            test.verifyEqual(selector,'STAN_HOME');
            test.verifyEqual(state,'invalidpin');

            root = test.copyExternal(true);
            file = fullfile(root,'bin','cmdstan','stansummary.o');
            test.assertTrue(java.io.File(file).setLastModified(int64(1)));
            [eligible,detail] = psyrat_cmdstan_external_build(root);
            test.verifyFalse(eligible);
            test.verifySubstring(detail,'predates');
        end

        function testMarkedPendingAndReceiptRemnantsStayIneligible(test)
            root = test.copyExternal(true);
            marker = fullfile(root,'.psyrat-build-pending');
            mkdir(marker);
            test.verifyFalse(psyrat_cmdstan_external_build(root));
            test.verifyEmpty(mstan.cmdstan_pin(root,'passive'));
            rmdir(marker);

            if ~ispc
                empty = javaArray('java.nio.file.attribute.FileAttribute',0);
                java.nio.file.Files.createSymbolicLink(java.io.File(marker).toPath(),...
                    java.io.File(fullfile(root,'missing-pending-target')).toPath(),empty);
                test.verifyFalse(psyrat_cmdstan_external_build(root));
                test.verifyEmpty(mstan.cmdstan_pin(root,'passive'));
                java.nio.file.Files.delete(java.io.File(marker).toPath());
            end

            marker = fullfile(root,'.psyrat-managed-install');
            mkdir(marker);
            test.verifyFalse(psyrat_cmdstan_external_build(root));
            test.verifyFalse(psyrat_cmdstan_install_ready(root));
            rmdir(marker);
            test.writeText(fullfile(root,'.psyrat-install-receipt.json'),'{}');
            test.verifyFalse(psyrat_cmdstan_external_build(root));
            test.verifyFalse(psyrat_cmdstan_install_ready(root));
        end

        function testMigrationRejectsOverlappingOrOccupiedDestination(test)
            root = test.copyExternal(true,fullfile(test.Work,'cmdstan-2.40.0'));
            nested = fullfile(root,'nested');
            mkdir(nested);
            before = test.inventory(root);
            invalid = fullfile(test.Work,'not-the-release.tar.gz');
            test.writeText(invalid,'fixture archive');
            test.verifyError(@() psyrat_migrate_cmdstan240(root,nested,invalid), ...
                'CmdStan:migrationDestination');
            test.verifyError(@() psyrat_migrate_cmdstan240(root,test.Work,invalid), ...
                'CmdStan:migrationDestination');
            test.verifyError(@() psyrat_migrate_cmdstan240(root,'.',invalid), ...
                'CmdStan:installDirectory');

            parent = fullfile(test.Work,'another-folder');
            existing = fullfile(parent,'cmdstan-2.40.0');
            mkdir(existing);
            kept = fullfile(existing,'leave-in-place');
            test.writeText(kept,'original');
            test.verifyError(@() psyrat_migrate_cmdstan240(root,parent,invalid), ...
                'CmdStan:installExists');
            test.verifyEqual(fileread(kept),'original');
            test.verifyFalse(isfolder([existing '.psyrat-install']));
            another = fullfile(test.Work,'other-available-parent');
            mkdir(another);
            oldPath = getenv('PATH');
            test.addTeardown(@() setenv('PATH',oldPath));
            sourceBin = fullfile(root,'bin');
            setenv('PATH',[sourceBin pathsep oldPath]);
            test.verifyError(@() psyrat_migrate_cmdstan240(root,another,invalid), ...
                'CmdStan:migrationToolchain');
            test.verifyEqual(getenv('PATH'),[sourceBin pathsep oldPath]);
            test.verifyFalse(isfolder(fullfile(another,'cmdstan-2.40.0')));
            test.verifyFalse(isfolder(fullfile(another,'cmdstan-2.40.0.psyrat-install')));
            test.verifyEqual(test.inventory(root),before);
        end

        function testSuccessfulHandoffReplacesOnlyActiveSelector(test)
            source = test.copyExternal(true);
            installed = test.realRoot();
            oldPath = path;
            oldSystemPath = getenv('PATH');
            before = test.inventory(source);
            setenv('CMDSTAN_HOME','lower-priority-home');
            setenv('CMDSTAN','lower-priority-root');
            setenv('STAN_HOME',source);
            test.verifyEqual(psyrat_select_migrated_cmdstan240(installed,source,'STAN_HOME'),installed);
            test.verifyEqual(getenv('STAN_HOME'),installed);
            test.verifyEqual(getenv('CMDSTAN_HOME'),'lower-priority-home');
            test.verifyEqual(getenv('CMDSTAN'),'lower-priority-root');

            setenv('STAN_HOME','');
            setenv('CMDSTAN_HOME',source);
            test.verifyEqual(psyrat_select_migrated_cmdstan240(installed,source,'CMDSTAN_HOME'),installed);
            test.verifyEmpty(getenv('STAN_HOME'));
            test.verifyEqual(getenv('CMDSTAN_HOME'),installed);
            test.verifyEqual(getenv('CMDSTAN'),'lower-priority-root');
            test.verifyEqual(path,oldPath);
            test.verifyEqual(getenv('PATH'),oldSystemPath);
            test.verifyEqual(test.inventory(source),before);
        end

        function testAmbientHandoffRecognizesOnlyNewCopyAsExtra(test)
            source = test.copyExternal(true);
            installed = test.realRoot();
            copyfile(fullfile(installed,'runCmdStanTests.py'),fullfile(source,'runCmdStanTests.py'));
            setenv('STAN_HOME','');
            addpath(source,installed);
            [~,~,~,~,~,state] = psyrat_locate_cmdstan('passive');
            test.assertEqual(state,'ambiguous');
            another = test.copyExternal(false);
            copyfile(fullfile(installed,'runCmdStanTests.py'),fullfile(another,'runCmdStanTests.py'));
            addpath(another);
            test.verifyError(@() psyrat_select_migrated_cmdstan240(installed,source,''), ...
                'CmdStan:migrationSelector');
            test.verifyEmpty(getenv('STAN_HOME'));
            rmpath(another);
            test.verifyEqual(psyrat_select_migrated_cmdstan240(installed,source,''),installed);
            test.verifyEqual(getenv('STAN_HOME'),installed);
        end

        function testInvalidOverrideAndHandoffFailureLeaveSettings(test)
            source = test.copyExternal(true);
            installed = test.realRoot();
            setenv('STAN_HOME',source);
            setenv('PSYRAT_TEST_CMDSTAN_PATH','unavailable-override');
            test.verifyError(@() psyrat_select_migrated_cmdstan240(installed,source,'STAN_HOME'), ...
                'CmdStan:migrationSelector');
            test.verifyEqual(getenv('PSYRAT_TEST_CMDSTAN_PATH'),'unavailable-override');
            test.verifyEqual(getenv('STAN_HOME'),source);
            test.verifyError(@() psyrat_select_migrated_cmdstan240(installed,source,'PSYRAT_TEST_CMDSTAN_PATH'), ...
                'CmdStan:migrationSelector');
            setenv('PSYRAT_TEST_CMDSTAN_PATH','');

            % Fail only the final selection check, after the verified managed
            % destination was checked and the selector has been assigned.
            folder = fullfile(test.Work,'selection-seam');
            mkdir(folder);
            probe = fullfile(folder,'psyrat_locate_ready_cmdstan.m');
            test.writeText(probe,sprintf(['function [home,v,r,d,s] = psyrat_locate_ready_cmdstan()\n' ...
                'home = ''''; v = ''''; r = false; d = ''forced selection failure''; s = ''STAN_HOME'';\n' ...
                'end\n']));
            addpath(folder,'-begin');
            rehash;
            test.assertEqual(which('psyrat_locate_ready_cmdstan'),probe);
            before = path;
            test.verifyError(@() psyrat_select_migrated_cmdstan240(installed,source,'STAN_HOME'), ...
                'CmdStan:installedSelection');
            test.verifyEqual(getenv('STAN_HOME'),source);
            test.verifyEqual(path,before);
        end

        function testInvalidArchiveAndBuildFailurePreserveSource(test)
            test.assumeFalse(ispc,'The failed build fixture uses a Unix Make shim.');
            archive = getenv('PSYRAT_V240_TEST_ARCHIVE');
            test.assumeNotEmpty(archive,'Set PSYRAT_V240_TEST_ARCHIVE to the official archive.');
            test.assertTrue(isfile(archive));
            source = test.copyExternal(true);
            test.writeText(fullfile(source,'make','local'),'CXX := /original-preferences');
            before = test.inventory(source);
            setenv('STAN_HOME',source);
            parent = fullfile(test.Work,'attempt');
            mkdir(parent);
            target = fullfile(parent,'cmdstan-2.40.0');

            wrong = fullfile(test.Work,'wrong.tar.gz');
            test.writeText(wrong,'synthetic invalid archive');
            test.verifyError(@() psyrat_migrate_cmdstan240(source,parent,wrong),'CmdStan:archivePin');
            test.verifyFalse(isfolder(target));

            % The real pinned archive must stage. The fake Make returns
            % success without producing runtime, so final verification fails.
            bin = fullfile(test.Work,'fake-bin');
            mkdir(bin);
            fake = fullfile(bin,'make');
            test.writeText(fake,sprintf('#!/bin/sh\nexit 0\n'));
            test.assertTrue(java.io.File(fake).setExecutable(true,true));
            oldPath = getenv('PATH');
            test.addTeardown(@() setenv('PATH',oldPath));
            setenv('PATH',[bin pathsep oldPath]);
            test.verifyError(@() psyrat_migrate_cmdstan240(source,parent,archive), ...
                'CmdStan:finalVerification');
            test.verifyTrue(isfolder(fullfile(target,'.psyrat-build-pending')));
            test.verifyFalse(isfile(fullfile(target,'make','local')));
            test.verifyFalse(isfile(fullfile(target,'.psyrat-install-receipt.json')));
            test.verifyFalse(isfolder([target '.psyrat-install']));
            test.verifyFalse(psyrat_cmdstan_install_ready(target));
            test.verifyEqual(getenv('STAN_HOME'),source);
            test.verifyEqual(test.inventory(source),before);
        end

        function testGuidedCancelLeavesSettingsAndSource(test)
            test.checkGuidedRollback(false);
        end

        function testGuidedErrorRestoresPathWithoutCleanupWarning(test)
            test.checkGuidedRollback(true);
        end
    end

    methods (Access = private)
        function checkGuidedRollback(test,forceError)
            source = test.copyExternal(true);
            setenv('STAN_HOME',source);
            folder = fullfile(test.Work,'dialog-seam');
            mkdir(folder);
            if forceError
                reply = 'error(''TestExistingCmdStan:guidedError'',''Forced guided failure.'');';
            else
                reply = 'answer = ''Cancel'';';
            end
            prompt = fullfile(folder,'questdlg.m');
            test.writeText(prompt,sprintf(['function answer = questdlg(varargin)\n' ...
                'assert(strcmp(varargin{2},''Existing CmdStan Installation''));\n' ...
                'assert(strcmp(varargin{5},''Cancel''));\n' ...
                'assert(psyrat_cmdstan_bundle_active());\n' ...
                'fid = fopen(''guided-prompt-hit'',''w''); assert(fid > 0); fclose(fid);\n' ...
                '%s\nend\n'],reply));
            test.writeText(fullfile(folder,'uigetdir.m'),sprintf( ...
                'function r = uigetdir(varargin)\nerror(''TestExistingCmdStan:unexpectedDialog'',''Unexpected directory dialog.'');\nend\n'));
            addpath(folder,'-begin');
            rehash;
            test.assertEqual(which('questdlg'),prompt);
            test.assertTrue(psyrat_cmdstan_bundle_active());
            rmpath(fileparts(which('mcmc')));
            test.assertFalse(psyrat_cmdstan_bundle_active());
            beforePath = path;
            before = test.inventory(source);

            warningSettings = warning;
            restoreWarning = onCleanup(@() warning(warningSettings)); %#ok<NASGU>
            [oldMessage,oldId] = lastwarn;
            restoreLast = onCleanup(@() lastwarn(oldMessage,oldId)); %#ok<NASGU>
            warning('on','all');
            lastwarn('','');
            failure = [];
            output = evalc('try, psyrat_installdependents; catch failure, end');
            [warningText,warningId] = lastwarn;

            test.verifyTrue(isfile(fullfile(test.Work,'guided-prompt-hit')));
            test.verifyFalse(contains([output,newline,warningText,newline,warningId],...
                {'onCleanup','already-destroyed','cleanup destructor'},'IgnoreCase',true),output);
            if forceError
                test.assertNotEmpty(failure);
                test.verifyEqual(failure.identifier,'TestExistingCmdStan:guidedError');
            else
                test.verifyEmpty(failure);
            end
            test.verifyEqual(getenv('STAN_HOME'),source);
            test.verifyEqual(path,beforePath);
            test.verifyFalse(psyrat_cmdstan_bundle_active());
            test.verifyEqual(test.inventory(source),before);
        end

        function root = realRoot(test)
            root = getenv('PSYRAT_V240_READY_ROOT');
            test.assumeNotEmpty(root,'Set PSYRAT_V240_READY_ROOT to the complete managed 2.40.0 build.');
            test.assertTrue(isfolder(root));
            root = char(java.io.File(root).getCanonicalPath());
        end

        function root = copyExternal(test,complete,root)
            if nargin < 3
                root = tempname(test.Work);
            end
            original = test.realRoot();
            pin = mstan.cmdstan_release_pin();
            files = [pin.sources(:,1); {pin.stanc}; strrep({...
                'stan/lib/stan_math/make/dependencies';'src/cmdstan/command.hpp'; ...
                'src/cmdstan/main.cpp';'src/cmdstan/stansummary.cpp'; ...
                'src/cmdstan/stansummary_helper.hpp';'make/command'; ...
                'stan/src/stan/model/model_header.hpp'; ...
                'stan/lib/stan_math/make/compiler_flags'; ...
                'stan/lib/stan_math/make/libraries'},'/',filesep)];
            if complete
                receipt = jsondecode(fileread(fullfile(original,'.psyrat-install-receipt.json')));
                products = {receipt.files.path}';
                files = [files; products(~contains(products,'model_header.hpp.gch'))];
            end
            for k = 1:numel(files)
                target = fullfile(root,files{k});
                if ~isfolder(fileparts(target))
                    mkdir(fileparts(target));
                end
                test.assertTrue(logical(copyfile(fullfile(original,files{k}),target)));
                test.assertTrue(java.io.File(target).setLastModified(int64(1700000000000)));
            end
            if ~ispc
                programs = {pin.stanc};
                if complete
                    programs = [programs, {fullfile('bin','stansummary'), ...
                        fullfile('bin','print'), fullfile('bin','diagnose')}];
                end
                for k = 1:numel(programs)
                    test.assertTrue(java.io.File(fullfile(root,programs{k})).setExecutable(true,true));
                end
            end
        end

        function entries = inventory(~,root)
            files = dir(fullfile(root,'**','*'));
            files = files(~ismember({files.name},{'.','..'}));
            entries = cell(numel(files),3);
            for k = 1:numel(files)
                file = fullfile(files(k).folder,files(k).name);
                entries{k,1} = file(numel(root)+2:end);
                entries{k,2} = java.io.File(file).lastModified();
                entries{k,3} = '';
                if ~files(k).isdir
                    entries{k,3} = psyrat_hash_file(file);
                end
            end
            entries = sortrows(entries,1);
        end

        function writeText(test,file,body)
            fid = fopen(file,'w');
            test.assertGreaterThan(fid,0);
            closed = onCleanup(@() fclose(fid)); %#ok<NASGU>
            fprintf(fid,'%s',body);
        end
    end
end
