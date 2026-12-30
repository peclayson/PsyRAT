classdef TestV240Pin < matlab.unittest.TestCase
    % No compilation or fit. The positive probe uses a real release install.
    properties (Access = private)
        work
        javaHome
    end
    methods (TestMethodSetup)
        function isolateSelection(test)
            source = fileparts(fileparts(mfilename('fullpath')));
            oldPath = path;
            test.addTeardown(@() path(oldPath));
            restoredefaultpath;
            % Keep the running class accessible after changing folders.
            addpath(fullfile(source,'tests'),genpath(fullfile(source,'bundled_dependents')), ...
                fullfile(source,'subroutines','installation'), ...
                fullfile(source,'subroutines','estimation'), ...
                fullfile(source,'subroutines','importworkflow'),'-begin');
            fixture = test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            test.work = fixture.Folder;
            cwd = pwd;
            test.addTeardown(@() cd(cwd));
            cd(test.work);
            test.assertEqual(which('TestV240Pin'),fullfile(source,'tests','TestV240Pin.m'));

            originalHome = java.lang.System.getProperty('user.home');
            test.addTeardown(@() java.lang.System.setProperty('user.home',originalHome));
            test.javaHome = fullfile(test.work,'java-home');
            mkdir(test.javaHome);
            java.lang.System.setProperty('user.home',test.javaHome);
            selectors = {'PSYRAT_TEST_CMDSTAN_PATH','STAN_HOME','CMDSTAN_HOME','CMDSTAN'};
            for k = 1:numel(selectors)
                name = selectors{k};
                previous = getenv(name);
                test.addTeardown(@() setenv(name,previous));
                setenv(name,'');
            end
        end
    end
    methods (Test)
        function strictBanner(test)
            test.verifyEqual(mstan.cmdstan_banner_version(0,'stanc3 v2.40.0 (Unix)'),'2.40.0');
            test.verifyEqual(mstan.cmdstan_banner_version(0,'stanc3 v2.40.0 (Win32)'),'2.40.0');
            invalid = {'', 'library v2.40.0', 'stanc3 v2.40.0-rc.1', ...
                'stanc3 v2.40.0 (unexpected)', sprintf('warning\nstanc3 v2.40.0 (Unix)')};
            for k = 1:numel(invalid)
                test.verifyEmpty(mstan.cmdstan_banner_version(0,invalid{k}));
            end
            test.verifyEmpty(mstan.cmdstan_banner_version(1,'stanc3 v2.40.0 (Unix)'));
        end

        function inertOldAndIncompleteRootsAreRejected(test)
            old = fullfile(test.javaHome,'Documents','MATLAB','PsyRATDependents','cmdstan-2.38.0');
            mkdir(fullfile(old,'bin'));
            olderMarker = fopen(fullfile(old,'runCmdStanTests.py'),'w');
            test.assertGreaterThan(olderMarker,0);
            fclose(olderMarker);
            addpath(old);
            incomplete = fullfile(test.javaHome,'cmdstan-2.40.0');
            mkdir(fullfile(incomplete,'bin'));
            [version,home,ranok] = psyrat_detect_cmdstan_version();
            test.verifyEmpty(version);
            test.verifyEmpty(home);
            test.verifyFalse(ranok);
            test.verifyError(@() psyrat_require_min_cmdstan('2.26.0','error'),'PsyRAT:cmdstanVersion');
            avail = psyrat_estimation_engines_available();
            test.verifyFalse(avail.cmdstan);
        end

        function anOlderReleaseAloneCountsAsAbsent(test)
            % Manual Section 14.5: with only another version present, an
            % automatic run falls back to a native engine. So the status must
            % be 'absent', not one of the four that stop the run.
            old = fullfile(test.javaHome,'Documents','MATLAB','PsyRATDependents','cmdstan-2.38.0');
            mkdir(fullfile(old,'bin'));
            avail = psyrat_estimation_engines_available();
            test.verifyFalse(avail.cmdstan);
            test.verifyEqual(avail.cmdstan_status,'absent');
            test.assumeTrue(avail.fitlme, ...
                'The one-facet fallback needs the Statistics and Machine Learning Toolbox.');
            spec = struct('engine',0,'design',struct('key','sing'));
            chosen = test.verifyWarning(@() psyrat_resolve_engine(0,spec,avail), ...
                'PsyRAT:fallbackFitlme');
            test.verifyEqual(chosen,'fitlme');
        end

        function selectedGenuineRootMustMatch(test)
            root = test.realRoot();
            setenv('STAN_HOME',root);
            [home,v,ok,~,selector] = psyrat_locate_cmdstan();
            test.verifyEqual(home,root);
            test.verifyEqual(v,'2.40.0');
            test.verifyTrue(ok);
            test.verifyEqual(selector,'STAN_HOME');
            [ok,checked] = psyrat_require_min_cmdstan();
            test.verifyTrue(ok);
            test.verifyEqual(checked,root);

            % An authoritative invalid selector cannot fall through to a
            % lower valid selector, or to any path or managed candidate.
            setenv('PSYRAT_TEST_CMDSTAN_PATH',fullfile(test.work,'missing'));
            [home,v,ranok,~,selector] = psyrat_locate_cmdstan();
            test.verifyEmpty(home);
            test.verifyEmpty(v);
            test.verifyFalse(ranok);
            test.verifyEqual(selector,'PSYRAT_TEST_CMDSTAN_PATH');
            avail = psyrat_estimation_engines_available();
            test.verifyFalse(avail.cmdstan);
            test.verifyEqual(avail.cmdstan_status,'invalidpin');
            test.verifyError(@() psyrat_resolve_engine(0,[],avail),'PsyRAT:cmdstanVersion');
        end

        function managedSelectionSkipsHistoricalRoot(test)
            test.assumeFalse(ispc,'The directory-alias test requires Unix symlinks.');
            root = test.realRoot();
            old = fullfile(test.javaHome,'Documents','MATLAB','PsyRATDependents','cmdstan-2.38.0');
            mkdir(fullfile(old,'bin'));
            alias = java.io.File(fullfile(test.javaHome,'cmdstan-2.40.0'));
            attributes = javaArray('java.nio.file.attribute.FileAttribute',0);
            java.nio.file.Files.createSymbolicLink(alias.toPath(),java.io.File(root).toPath(),attributes);
            unlink = onCleanup(@() java.nio.file.Files.deleteIfExists(alias.toPath())); %#ok<NASGU>
            test.verifyEqual(psyrat_locate_cmdstan(),root);
            setenv('STAN_HOME',old);
            test.verifyEmpty(psyrat_locate_cmdstan());
        end

        function pinnedBytesWithoutExecutePermissionAreRejected(test)
            test.assumeFalse(ispc,'The permission test requires Unix mode bits.');
            root = test.realRoot();
            pin = mstan.cmdstan_release_pin();
            fixture = fullfile(test.work,'inert-copy');
            files = [pin.sources(:,1); {pin.stanc}];
            for k = 1:numel(files)
                to = fullfile(fixture,files{k});
                parent = fileparts(to);
                if ~isfolder(parent)
                    mkdir(parent);
                end
                copyfile(fullfile(root,files{k}),to);
            end
            compiler = fullfile(fixture,pin.stanc);
            test.assertTrue(java.io.File(compiler).setExecutable(false,false));
            [home,v,ranok] = mstan.cmdstan_pin(fixture);
            test.verifyEmpty(home);
            test.verifyEmpty(v);
            test.verifyFalse(ranok);
        end

        function pendingRootCannotBeSelected(test)
            root = test.realRoot();
            pin = mstan.cmdstan_release_pin();
            dest = fullfile(test.work,'interrupted');
            files = [pin.sources(:,1); {pin.stanc}];
            for k = 1:numel(files)
                to = fullfile(dest,files{k});
                if ~isfolder(fileparts(to)), mkdir(fileparts(to)); end
                copyfile(fullfile(root,files{k}),to);
            end
            if ~ispc
                test.assertTrue(java.io.File(fullfile(dest,pin.stanc)).setExecutable(true,true));
            end
            marker = fullfile(dest,'.psyrat-build-pending');
            mkdir(marker);
            [home,~,ran,detail] = mstan.cmdstan_pin(dest);
            test.verifyEmpty(home);
            test.verifyFalse(ran);
            test.verifySubstring(detail,'did not complete');
            rmdir(marker);
            test.verifyEqual(mstan.cmdstan_pin(dest),char(java.io.File(dest).getCanonicalPath()));
        end

        function installerRejectsOtherBytes(test)
            fakeArchive = fullfile(test.work,'cmdstan.tar.gz');
            fid = fopen(fakeArchive,'w');
            test.assertGreaterThan(fid,0);
            fwrite(fid,'inert hash-mismatch fixture');
            fclose(fid);
            test.verifyError(@() psyrat_verify_cmdstan_archive(fakeArchive),'CmdStan:archivePin');

            archive = getenv('PSYRAT_V240_TEST_ARCHIVE');
            if ~isempty(archive)
                test.assertTrue(isfile(archive),'PSYRAT_V240_TEST_ARCHIVE is missing.');
                psyrat_verify_cmdstan_archive(archive);
            end
        end

        function foreignResolverIsRejected(test)
            shadow = fullfile(test.work,'+mstan');
            mkdir(shadow);
            fid = fopen(fullfile(shadow,'stan_home.m'),'w');
            test.assertGreaterThan(fid,0);
            fprintf(fid,'function d = stan_home\nerror(''unexpected:resolverCall'',''Shadow called'');\nend\n');
            fclose(fid);
            test.verifyFalse(psyrat_cmdstan_bundle_active());
            [home,v,ok,detail] = psyrat_locate_cmdstan();
            test.verifyEmpty(home);
            test.verifyEmpty(v);
            test.verifyFalse(ok);
            test.verifySubstring(detail,'mstan.stan_home');
        end
    end
    methods (Access = private)
        function root = realRoot(test)
            root = getenv('PSYRAT_V240_TEST_ROOT');
            test.assumeNotEmpty(root,'Set PSYRAT_V240_TEST_ROOT to the genuine built CmdStan 2.40.0 release.');
            test.assertTrue(isfolder(root));
            root = char(java.io.File(root).getCanonicalPath());
        end
    end
end
