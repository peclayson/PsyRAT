classdef TestCmdstanDiscovery < PsyRATTestBase
    % The archived method names identify the discovery and update regressions.
    % Compiler eligibility, managed readiness and migration are distinct checks.

    properties (Access = private)
        Fixture
    end

    methods (TestMethodSetup)
        function isolate(testCase)
            testCase.Fixture = PsyRATCmdStanDiscoveryFixture(testCase);
        end
    end

    methods (Test)
        function testEnvOverrideWinsAndValidates(testCase)
            f = testCase.Fixture;
            lower = f.makeRoot(fullfile(f.Work,'lower'),'ready');
            upper = f.makeRoot(fullfile(f.Work,'upper with spaces'),'ready');
            setenv('STAN_HOME',lower);
            setenv('PSYRAT_TEST_CMDSTAN_PATH',fullfile(upper,'..','upper with spaces'));
            [home,version,ran,~,selector,state] = psyrat_locate_cmdstan('passive');
            testCase.verifyEqual({home,version,selector,state}, ...
                {upper,'2.40.0','PSYRAT_TEST_CMDSTAN_PATH','ok'});
            testCase.verifyFalse(ran);
            testCase.verifyFalse(isfile(f.ProbeLog));
            setenv('PSYRAT_TEST_CMDSTAN_PATH','');
            testCase.verifyEqual(psyrat_locate_ready_cmdstan(),lower);
        end

        function testInvalidEnvRootIsRejected(testCase)
            f = testCase.Fixture;
            lower = f.makeRoot(fullfile(f.Work,'lower'),'ready');
            bad = fullfile(f.Work,'legacy-marker-only');
            mkdir(fullfile(bad,'bin'));
            f.write(fullfile(bad,'makefile'),'marker');
            addpath(lower);
            for k = 1:numel(f.Selectors)
                name = f.Selectors{k};
                if k < numel(f.Selectors)
                    setenv(f.Selectors{k+1},lower);
                end
                setenv(name,bad);
                [home,version,ran,detail,selector,state,migration] = psyrat_locate_ready_cmdstan();
                testCase.verifyEqual({home,version,selector,state,migration}, ...
                    {'','',name,'invalidpin',''});
                testCase.verifyFalse(ran);
                testCase.verifySubstring(detail,[name '=' bad]);
                setenv(name,'');
            end
            testCase.verifyFalse(isfile(f.ProbeLog));
        end

        function testManagedGlobPrefersNewestVersion(testCase)
            f = testCase.Fixture;
            parent = fullfile(f.UserHome,'Documents','MATLAB','PsyRATDependents');
            f.makeRoot(fullfile(parent,'cmdstan-9.9.9'),'ready');
            f.makeRoot(fullfile(parent,'cmdstan-2.40.0'),'spoof');
            testCase.verifyEmpty(psyrat_locate_cmdstan('passive'));
            exact = f.makeRoot(fullfile(f.UserHome,'cmdstan-2.40.0'),'ready');
            testCase.verifyEqual(psyrat_locate_cmdstan('passive'),exact);
            addpath(fullfile(exact,'..','cmdstan-2.40.0'));
            testCase.verifyEqual(psyrat_locate_cmdstan('passive'),exact);
            alternate = f.makeRoot(fullfile(f.Work,'second'),'ready');
            addpath(alternate);
            [home,version,ran,detail,selector,state] = psyrat_locate_cmdstan('passive');
            testCase.verifyEqual({home,version,selector,state},{'','','','ambiguous'});
            testCase.verifyFalse(ran);
            testCase.verifySubstring(detail,exact);
            testCase.verifySubstring(detail,alternate);
            testCase.verifyFalse(isfile(f.ProbeLog));
        end

        function testDetectVersionSeesAnEnvOnlyInstall(testCase)
            f = testCase.Fixture;
            spoof = f.makeRoot(fullfile(f.Work,'spoof'),'spoof');
            setenv('STAN_HOME',spoof);
            [version,home,ran,detail,selector,state] = psyrat_detect_cmdstan_version();
            testCase.verifyEqual({version,home,selector,state},{'','','STAN_HOME','invalidpin'});
            testCase.verifyFalse(ran);
            testCase.verifySubstring(detail,'official release file');
            testCase.verifyFalse(isfile(f.ProbeLog));

            compiler = f.makeRoot(fullfile(f.Work,'diagnostic with spaces'),'compiler');
            testCase.verifyFalse(any(strcmp(strsplit(path,pathsep),compiler)));
            setenv('STAN_HOME',compiler);
            [version,home,ran,~,selector,state] = psyrat_detect_cmdstan_version();
            testCase.verifyEqual({version,home,selector,state},{'2.40.0',compiler,'STAN_HOME','ok'});
            testCase.verifyTrue(ran);
            testCase.verifyEqual(strtrim(fileread(f.ProbeLog)),'stanc --version');
            delete(f.ProbeLog);
            [ready,~,~,~,~,state,migration] = psyrat_locate_ready_cmdstan();
            testCase.verifyEqual({ready,state,migration},{'','incomplete',''});
            testCase.verifyFalse(isfile(f.ProbeLog));
        end

        function testCheckversionsofdepsQuietOnAnEnvOnlyInstall(testCase)
            f = testCase.Fixture;
            spoof = f.makeRoot(fullfile(f.Work,'spoof'),'spoof');
            setenv('CMDSTAN',spoof);
            versions = testCase.verifyWarningFree(@psyrat_checkversionsofdeps);
            testCase.verifyEqual(versions.cmdstan,0);
            testCase.verifyFalse(isfile(f.ProbeLog));

            ready = f.makeRoot(fullfile(f.Work,'ready'),'ready');
            testCase.verifyFalse(any(strcmp(strsplit(path,pathsep),ready)));
            setenv('CMDSTAN',ready);
            versions = testCase.verifyWarningFree(@psyrat_checkversionsofdeps);
            testCase.verifyEqual([versions.cmdstan,versions.matlabstan, ...
                versions.matlabprocessmanager],[1,1,1]);
            testCase.verifyEqual(regexp(strtrim(fileread(f.ProbeLog)),'\r?\n','split'), ...
                {'stanc --version','stansummary --help'});
        end

        function testInjectionHelperConsultsTheResolverFirst(testCase)
            f = testCase.Fixture;
            ready = f.makeRoot(fullfile(f.Work,'selected'),'ready');
            setenv('STAN_HOME',fullfile(ready,'..','selected'));
            [ok,home] = psyrat_require_min_cmdstan();
            testCase.verifyTrue(ok);
            testCase.verifyEqual(home,ready);
            source = fileread(fullfile(testCase.projectRoot(),'subroutines', ...
                'estimation','psyrat_computevarcomp.m'));
            localInOrder(testCase,source,{'function fit = psyrat_run_stan(', ...
                'psyrat_require_min_cmdstan([], ''error'')', ...
                'psyrat_pin_stan_home(varargin,stan_home)', ...
                'checkBundle = @psyrat_cmdstan_bundle_active;', ...
                'origdir = cd(cmdstan_model_dir);','[active,detail] = checkBundle();', ...
                'error(''PsyRAT:cmdstanProvider''','fit = stan(stan_args{:});'});
            localInOrder(testCase,source,{'function args = psyrat_pin_stan_home(', ...
                'candidate = mstan.cmdstan_pin(args{2*idx});', ...
                'if ~strcmp(candidate,home)','error(''PsyRAT:cmdstanVersion''', ...
                'args{2*idx} = home;'});
            % Simulate a different provider supplied by the model output folder.
            output = fullfile(f.Work,'model output');
            f.write(fullfile(output,'stan.m'),'error(''Fixture:wrongProvider'',''Unexpected dispatch'');');
            checkBundle = @psyrat_cmdstan_bundle_active;
            cd(output);
            [active,detail] = checkBundle();
            testCase.verifyFalse(active);
            testCase.verifySubstring(detail,'dependency stan');
        end

        function testInstallerAndSweepGatesConsultTheResolver(testCase)
            f = testCase.Fixture;
            ready = f.makeRoot(fullfile(f.Work,'ready'),'ready');
            setenv('STAN_HOME',ready);
            testCase.assertEqual(which('psyrat_installdependents'),fullfile(f.Project, ...
                'subroutines','installation','psyrat_installdependents.m'));
            psyrat_installdependents('depvercheck',struct('cmdstan',0));
            testCase.verifyEqual(strtrim(fileread(f.EventLog)),'psyrat_start');
            testCase.verifyTrue(isfolder(ready));
            testCase.verifyEqual(getenv('STAN_HOME'),ready);
            sweep = fileread(fullfile(testCase.projectRoot(),'runExhaustiveWorkflowBugSweep.m'));
            testCase.verifySubstring(sweep,'psyrat_locate_ready_cmdstan()');
            testCase.verifyEmpty(regexp(sweep,'setenv\s*\(\s*''PSYRAT_TEST_CMDSTAN_PATH''','once'));
            testCase.verifyEmpty(regexp(sweep,'psyrat_locate_cmdstan\s*\(','once'));
        end

        function testUpdateFlowHardeningWelds(testCase)
            f = testCase.Fixture;
            psyrat_installdependents('depvercheck',struct('cmdstan',0));
            testCase.verifyEqual(regexp(strtrim(fileread(f.EventLog)),'\r?\n','split'), ...
                {'uiputfile','psyrat_start','errordlg'});
            delete(f.EventLog);
            source = f.makeRoot(fullfile(f.Work,'external'),'migration');
            setenv('STAN_HOME',source);
            before = path;
            psyrat_installdependents('depvercheck',struct('cmdstan',0));
            testCase.verifyEqual(strtrim(fileread(f.EventLog)),'questdlg');
            testCase.verifyEqual(path,before);
            delete(f.EventLog);
            setenv('PSYRAT_FIXTURE_DIALOG','Build Verified Copy');
            psyrat_installdependents('depvercheck',struct('cmdstan',0));
            testCase.verifyEqual(regexp(strtrim(fileread(f.EventLog)),'\r?\n','split'), ...
                {'questdlg','uigetdir'});
            testCase.verifyEqual(getenv('STAN_HOME'),source);
            testCase.verifyEqual(path,before);
            testCase.verifyTrue(isfile(fullfile(source,'makefile')));
            testCase.verifyFalse(isfile(f.ProbeLog));
            installer = fileread(fullfile(testCase.projectRoot(),'subroutines', ...
                'installation','psyrat_installdependents.m'));
            testCase.verifyEmpty(regexp(installer,'\<(rmolddeps|psyrat_safe_rmdepdir|rmdir|delete)\>\s*\(','once'));
        end

        function testEnvpinUpdateGateWelds(testCase)
            f = testCase.Fixture;
            ready = f.makeRoot(fullfile(f.Work,'ready'),'ready');
            external = f.makeRoot(fullfile(f.Work,'external'),'migration');
            bad = f.makeRoot(fullfile(f.Work,'spoof'),'spoof');
            for k = 1:numel(f.Selectors)
                name = f.Selectors{k};
                setenv(name,bad);
                [~,~,~,~,selector,state] = psyrat_locate_ready_cmdstan();
                testCase.verifyEqual({selector,state},{name,'invalidpin'});
                psyrat_installdependents('depvercheck',struct('cmdstan',0));
                testCase.verifyEqual(strtrim(fileread(f.EventLog)),'errordlg');
                delete(f.EventLog);
                setenv(name,external);
                [home,~,~,~,selector,state,migration] = psyrat_locate_ready_cmdstan();
                testCase.verifyEqual({home,selector,state},{'',name,'incomplete'});
                if k == 1
                    testCase.verifyEmpty(migration);
                    testCase.verifyError(@() psyrat_select_migrated_cmdstan240(ready,external,name), ...
                        'CmdStan:migrationSelector');
                else
                    testCase.verifyEqual(migration,external);
                    testCase.verifyError(@() psyrat_select_migrated_cmdstan240(bad,external,name), ...
                        'CmdStan:installedSelection');
                    testCase.verifyEqual(getenv(name),external);
                    testCase.verifyFalse(isfile(f.ProbeLog));
                    testCase.verifyEqual(psyrat_select_migrated_cmdstan240(ready,external,name),ready);
                    delete(f.ProbeLog);
                end
                testCase.verifyTrue(isfile(fullfile(external,'makefile')));
                if k == 1
                    setenv(name,ready);
                end
                testCase.verifyEqual(getenv(name),ready);
                testCase.verifyEqual(psyrat_locate_ready_cmdstan(),ready);
                delete(f.ProbeLog);
                setenv(name,'');
            end
        end
    end
end

function localInOrder(testCase,text,anchors)
for k = 1:numel(anchors)
    positions = strfind(text,anchors{k});
    testCase.assertNotEmpty(positions,sprintf('Missing dispatch step %s.',anchors{k}));
    text = text(positions(1)+numel(anchors{k}):end);
end
end
