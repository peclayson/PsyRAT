classdef TestCmdStanInstallReady < matlab.unittest.TestCase
    % Runtime readiness checks with no Stan model compilation or sampling.
    properties (Access = private)
        work
    end
    methods (TestMethodSetup)
        function isolate(test)
            source = fileparts(fileparts(mfilename('fullpath')));
            oldPath = path;
            test.addTeardown(@() path(oldPath));
            restoredefaultpath;
            addpath(fullfile(source,'tests'),genpath(fullfile(source,'bundled_dependents')), ...
                fullfile(source,'subroutines','installation'), ...
                fullfile(source,'subroutines','estimation'), ...
                fullfile(source,'subroutines','importworkflow'),'-begin');
            fixture = test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            test.work = char(java.io.File(fixture.Folder).getCanonicalPath());
            oldFolder = pwd;
            test.addTeardown(@() cd(oldFolder));
            cd(test.work);
            names = {'PSYRAT_TEST_CMDSTAN_PATH','STAN_HOME','CMDSTAN_HOME','CMDSTAN'};
            for k = 1:numel(names)
                name = names{k};
                value = getenv(name);
                test.addTeardown(@() setenv(name,value));
                setenv(name,'');
            end
        end
    end
    methods (Test)
        function genuineManagedBuildIsReady(test)
            root = test.realRoot();
            test.assertTrue(isfile(fullfile(root,'.psyrat-install-receipt.json')));
            setenv('STAN_HOME',root);
            [ok,detail] = psyrat_cmdstan_install_ready(root);
            test.verifyTrue(ok,detail);
            [selected,version] = psyrat_locate_ready_cmdstan();
            test.verifyEqual(selected,root);
            test.verifyEqual(version,'2.40.0');
            versions = psyrat_checkversionsofdeps();
            avail = psyrat_estimation_engines_available();
            test.verifyEqual(versions.cmdstan,1);
            test.verifyTrue(avail.cmdstan);
            [ok,selected] = psyrat_require_min_cmdstan();
            test.verifyTrue(ok);
            test.verifyEqual(selected,root);
        end

        function compilerFixtureNeverMeansReady(test)
            root = test.copyFixture(false);
            setenv('STAN_HOME',root);
            test.verifyEqual(psyrat_locate_cmdstan(),root);
            [selected,version,~,detail,selector,state] = psyrat_locate_ready_cmdstan();
            test.verifyEmpty(selected);
            test.verifyEmpty(version);
            test.verifySubstring(detail,'incomplete');
            test.verifyEqual(selector,'STAN_HOME');
            test.verifyEqual(state,'incomplete');
            versions = psyrat_checkversionsofdeps();
            test.verifyEqual(versions.cmdstan,0);
            avail = psyrat_estimation_engines_available();
            test.verifyFalse(avail.cmdstan);
            test.verifyEqual(avail.cmdstan_status,'incomplete');
            test.verifyError(@() psyrat_resolve_engine(0,[],avail),'PsyRAT:cmdstanVersion');
            test.verifyError(@() psyrat_require_min_cmdstan(),'PsyRAT:cmdstanVersion');
        end

        function pendingAndMissingReceiptFailClosed(test)
            root = test.copyFixture(true);
            mkdir(fullfile(root,'.psyrat-managed-install'));
            pending = fullfile(root,'.psyrat-build-pending');
            mkdir(pending);
            [ok,detail] = psyrat_cmdstan_install_ready(root);
            test.verifyFalse(ok);
            test.verifySubstring(detail,'did not complete');
            test.verifyEmpty(mstan.cmdstan_pin(root));
            rmdir(pending);
            test.verifyEqual(mstan.cmdstan_pin(root),root);
            [ok,detail] = psyrat_cmdstan_install_ready(root);
            test.verifyFalse(ok);
            test.verifySubstring(detail,'receipt');
        end

        function unverifiedSummaryAndMissingCommandAreRejected(test)
            root = test.copyFixture(true);
            [ok,why] = psyrat_cmdstan_install_ready(root);
            test.verifyFalse(ok);
            test.verifySubstring(why,'receipt');
            test.verifyEqual(mstan.cmdstan_pin(root),root);
            command = fullfile(root,'src','cmdstan','command.hpp');
            delete(command);
            [ok,why] = psyrat_cmdstan_install_ready(root);
            test.verifyFalse(ok);
            test.verifySubstring(why,'command.hpp');
        end

        function missingAndMismatchedSummaryAreRejected(test)
            test.assumeFalse(ispc,'This fixture uses a Unix shell executable.');
            root = test.copyFixture(true);
            summary = fullfile(root,'bin','stansummary');
            delete(summary);
            [ok,detail] = psyrat_cmdstan_install_ready(root);
            test.verifyFalse(ok);
            test.verifySubstring(detail,'stansummary');
            test.writeText(summary,sprintf('#!/bin/sh\nprintf "Allowed options\\n"\n'));
            test.assertTrue(java.io.File(summary).setExecutable(true,true));
            % Even a matching test receipt must not excuse the wrong CLI.
            mkdir(fullfile(root,'.psyrat-managed-install'));
            receipt = jsondecode(fileread(fullfile(test.realRoot(),'.psyrat-install-receipt.json')));
            receipt.root = root;
            receipt.files = receipt.files(~contains({receipt.files.path},'model_header.hpp.gch'));
            at = strcmp({receipt.files.path},fullfile('bin','stansummary'));
            receipt.files(at).sha256 = psyrat_hash_file(summary);
            test.writeText(fullfile(root,'.psyrat-install-receipt.json'),jsonencode(receipt));
            [ok,detail] = psyrat_cmdstan_install_ready(root);
            test.verifyFalse(ok);
            test.verifySubstring(detail,'different utility');
            copyfile(fullfile(root,'bin','diagnose'),summary,'f');
            [ok,detail] = psyrat_cmdstan_install_ready(root);
            test.verifyFalse(ok);
            test.verifySubstring(detail,'stansummary');
        end

        function staleAndReplacedBuildProductsAreRejected(test)
            root = test.copyFixture(true);
            main = fullfile(root,'src','cmdstan','main.o');
            test.assertTrue(java.io.File(main).setLastModified(int64(1)));
            [ok,detail] = psyrat_cmdstan_install_ready(root);
            test.verifyFalse(ok);
            test.verifySubstring(detail,'predates');
            mkdir(fullfile(root,'.psyrat-managed-install'));
            original = fileread(fullfile(test.realRoot(),'.psyrat-install-receipt.json'));
            receipt = jsondecode(original);
            receipt.root = root;
            % The archive counterpart of the runtime structure has no PCH
            % in this copy. The main-object hash comes from the real build.
            receipt.files = receipt.files(~contains({receipt.files.path},'model_header.hpp.gch'));
            test.writeText(fullfile(root,'.psyrat-install-receipt.json'),jsonencode(receipt));
            test.writeText(main,'inert altered build object');
            [ok,detail] = psyrat_cmdstan_install_ready(root);
            test.verifyFalse(ok);
            test.verifySubstring(detail,'main.o has changed');
        end

        function offlineRejectionPreservesExistingTarget(test)
            archive = fullfile(test.work,'wrong.tar.gz');
            test.writeText(archive,'inert archive');
            test.verifyError(@() psyrat_install_cmdstan240(test.work,archive),'CmdStan:archivePin');
            target = fullfile(test.work,'cmdstan-2.40.0');
            test.verifyFalse(isfolder(target));
            mkdir(target);
            saved = fullfile(target,'user-file');
            test.writeText(saved,'preserve');
            test.verifyError(@() psyrat_install_cmdstan240(test.work,archive),'CmdStan:installExists');
            test.verifyEqual(fileread(saved),'preserve');
        end

        function failedFinalVerificationRetainsPendingBuild(test)
            test.assumeFalse(ispc,'This fixture uses a Unix shell executable.');
            archive = getenv('PSYRAT_V240_TEST_ARCHIVE');
            test.assumeNotEmpty(archive,'Set PSYRAT_V240_TEST_ARCHIVE to the official archive.');
            test.assertTrue(isfile(archive));
            bin = fullfile(test.work,'fixture-bin');
            mkdir(bin);
            fakeMake = fullfile(bin,'make');
            % Report Make success without creating runtime products. The
            % installer must still fail in final verification.
            test.writeText(fakeMake,sprintf('#!/bin/sh\nexit 0\n'));
            test.assertTrue(java.io.File(fakeMake).setExecutable(true,true));
            previous = getenv('PATH');
            test.addTeardown(@() setenv('PATH',previous));
            setenv('PATH',[bin pathsep previous]);
            first = fullfile(test.work,'first');
            second = fullfile(test.work,'second');
            mkdir(first);
            mkdir(second);
            target = fullfile(first,'cmdstan-2.40.0');
            test.verifyError(@() psyrat_install_cmdstan240(first,archive),'CmdStan:finalVerification');
            test.verifyTrue(isfolder(fullfile(target,'.psyrat-build-pending')));
            test.verifyFalse(isfile(fullfile(target,'.psyrat-install-receipt.json')));
            test.verifyFalse(psyrat_cmdstan_install_ready(target));
            test.verifyEmpty(mstan.cmdstan_pin(target));
            test.verifyError(@() psyrat_install_cmdstan240(first,archive),'CmdStan:installExists');
            test.verifyError(@() psyrat_install_cmdstan240(second,archive),'CmdStan:finalVerification');
            test.verifyTrue(isfolder(fullfile(second,'cmdstan-2.40.0','.psyrat-build-pending')));
        end
    end
    methods (Access = private)
        function root = realRoot(test)
            root = getenv('PSYRAT_V240_READY_ROOT');
            test.assumeNotEmpty(root,'Set PSYRAT_V240_READY_ROOT to the complete managed 2.40.0 build.');
            test.assertTrue(isfolder(root));
            root = char(java.io.File(root).getCanonicalPath());
        end

        function root = copyFixture(test,includeRuntime)
            source = test.realRoot();
            root = fullfile(test.work,'fixture');
            pin = mstan.cmdstan_release_pin();
            files = [pin.sources(:,1); {pin.stanc}];
            if includeRuntime
                saved = jsondecode(fileread(fullfile(source,'.psyrat-install-receipt.json')));
                products = {saved.files.path}';
                products = products(~contains(products,'model_header.hpp.gch'));
                files = [files; products; strrep({ ...
                    'stan/lib/stan_math/make/dependencies';'src/cmdstan/command.hpp'; ...
                    'src/cmdstan/main.cpp';'src/cmdstan/stansummary.cpp'; ...
                    'src/cmdstan/stansummary_helper.hpp';'make/command'; ...
                    'stan/src/stan/model/model_header.hpp'; ...
                    'stan/lib/stan_math/make/compiler_flags'; ...
                    'stan/lib/stan_math/make/libraries'},'/',filesep)];
            end
            for k = 1:numel(files)
                relative = files{k};
                destination = fullfile(root,relative);
                if ~isfolder(fileparts(destination))
                    mkdir(fileparts(destination));
                end
                copyfile(fullfile(source,relative),destination);
                % Equal fixture times make the later stale-product check
                % independent of copy order and filesystem clock precision.
                test.assertTrue(java.io.File(destination).setLastModified(int64(1700000000000)));
            end
            if ~ispc
                test.assertTrue(java.io.File(fullfile(root,pin.stanc)).setExecutable(true,true));
            end
        end

        function writeText(test,file,body)
            fid = fopen(file,'w');
            test.assertGreaterThan(fid,0);
            closeFile = onCleanup(@() fclose(fid)); %#ok<NASGU>
            fprintf(fid,'%s',body);
        end
    end
end
