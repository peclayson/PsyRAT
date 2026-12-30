classdef TestCmdStanDependencySetupDiscovery < PsyRATTestBase
    % Integration setup must return exactly the root the estimator can use.

    properties (Access = private)
        Fixture
    end

    methods (TestMethodSetup)
        function isolate(testCase)
            testCase.Fixture = PsyRATCmdStanDiscoveryFixture(testCase);
        end
    end

    methods (Test)
        function testResolvePathsPackageTierFindsUserHomeInstall(testCase)
            f = testCase.Fixture;
            parent = fullfile(f.UserHome,'Documents','MATLAB','PsyRATDependents');
            f.makeRoot(fullfile(parent,'cmdstan-9.9.9'),'ready');
            paths = PsyRATCmdStanDependencySetup.resolvePaths(f.Project);
            testCase.verifyEmpty(paths.cmdstan);
            testCase.verifyFalse(isfile(f.ProbeLog));
            ready = f.makeRoot(fullfile(parent,'cmdstan-2.40.0'),'ready');
            paths = PsyRATCmdStanDependencySetup.resolvePaths(f.Project);
            testCase.verifyEqual(paths.cmdstan,ready);
            testCase.verifyEqual(paths.matlabstan,f.StanBundle);
            testCase.verifyEqual(paths.mpm,f.MpmBundle);
            localVerifyProviders(testCase,f);
        end

        function testConfigureFindsInstallAfterAddingBundledMatlabStan(testCase)
            f = testCase.Fixture;
            ready = f.makeRoot(fullfile(f.UserHome,'cmdstan-2.40.0'),'ready');
            dependencies = fullfile(f.Work,'alternate');
            alternate = fullfile(dependencies,'MatlabProcessManager-9.9.9');
            f.write(fullfile(alternate,'processManager.m'),sprintf([ ...
                'function processManager()\nerror(''Fixture:unexpectedProvider'',''Alternate provider invoked'');\nend\n']));
            setenv('PSYRAT_DEPENDENTS',dependencies);
            rmpath(f.StanBundle,f.MpmBundle, ...
                fullfile(f.Project,'subroutines','installation'), ...
                fullfile(f.Project,'subroutines','importworkflow'));
            project = testCase.projectRoot();
            for subdir = {'installation','importworkflow'}
                original = fullfile(project,'subroutines',subdir{1});
                if any(strcmp(original,strsplit(path,pathsep)))
                    rmpath(original);
                end
            end
            testCase.assertEmpty(which('psyrat_locate_ready_cmdstan'));
            testCase.assertEmpty(which('psyrat_hash_file'));
            testCase.assertEmpty(which('mstan.stan_home'));
            testCase.assertEmpty(which('processManager'));
            testCase.assertEmpty(which('processState'));
            beforePath = path;
            before = cellfun(@getenv,f.Selectors,'UniformOutput',false);
            sink = struct('assumeTrue',@localRequire);

            paths = PsyRATCmdStanDependencySetup.resolvePaths(f.Project);
            testCase.verifyEqual(paths.cmdstan,ready);
            testCase.verifyEqual(paths.mpm,f.MpmBundle);
            testCase.verifyEqual(paths.matlabstan,f.StanBundle);
            testCase.verifyEqual(path,beforePath);
            testCase.verifyEmpty(which('mstan.stan_home'));
            testCase.assertTrue(isfile(f.ProbeLog));
            testCase.verifySubstring(fileread(f.ProbeLog),'stanc --version');
            testCase.verifySubstring(fileread(f.ProbeLog),'stansummary --help');

            probeText = fileread(f.ProbeLog);
            setenv('PSYRAT_TEST_MPM_PATH',alternate);
            paths = PsyRATCmdStanDependencySetup.resolvePaths(f.Project);
            testCase.verifyEmpty(paths.cmdstan);
            testCase.verifyError(@() PsyRATCmdStanDependencySetup.configure(sink,f.Project), ...
                'Fixture:configureAssumptionFailed');
            testCase.verifyEqual(path,beforePath);
            testCase.verifyEqual(fileread(f.ProbeLog),probeText);
            setenv('PSYRAT_TEST_MPM_PATH','');

            addpath(alternate,'-begin');
            testCase.assertEqual(which('processManager'),fullfile(alternate,'processManager.m'));
            root = PsyRATCmdStanDependencySetup.configure(sink,f.Project);
            testCase.verifyEqual(root,ready);
            localVerifyProviders(testCase,f);
            testCase.verifyEqual(cellfun(@getenv,f.Selectors,'UniformOutput',false),before);
        end

        function testThrowingPackageResolverIsReachedAndContained(testCase)
            f = testCase.Fixture;
            shadow = fullfile(f.Work,'shadow');
            marker = fullfile(f.Work,'unexpected-provider-call');
            resolver = fullfile(shadow,'+mstan','stan_home.m');
            f.write(resolver,sprintf([ ...
                'function varargout = stan_home(varargin)\n' ...
                'fid = fopen(''%s'',''w''); fclose(fid);\n' ...
                'error(''Fixture:throwingProvider'',''Unexpected invocation'');\nend\n'], ...
                strrep(marker,'''','''''')));
            addpath(shadow,'-begin');
            testCase.assertEqual(which('mstan.stan_home'),resolver);
            paths = PsyRATCmdStanDependencySetup.resolvePaths(f.Project);
            testCase.verifyEmpty(paths.cmdstan);
            testCase.verifyFalse(isfile(marker));
            testCase.verifyFalse(isfile(f.ProbeLog));
        end

        function testStanHomeKeepsPrecedenceOverPackageTier(testCase)
            f = testCase.Fixture;
            f.makeRoot(fullfile(f.UserHome,'cmdstan-2.40.0'),'ready');
            ready = f.makeRoot(fullfile(f.Work,'explicit'),'ready');
            setenv('STAN_HOME',ready);
            paths = PsyRATCmdStanDependencySetup.resolvePaths(f.Project);
            testCase.verifyEqual(paths.cmdstan,ready);
            testCase.verifyEqual(paths.matlabstan,f.StanBundle);
            setenv('PSYRAT_TEST_CMDSTAN_PATH',fullfile(f.Work,'missing'));
            paths = PsyRATCmdStanDependencySetup.resolvePaths(f.Project);
            testCase.verifyEmpty(paths.cmdstan);
        end

        function testHomeRootKeepsPrecedenceOverPackageTier(testCase)
            f = testCase.Fixture;
            homeInstall = f.makeRoot(fullfile(f.Home,'Documents','MATLAB', ...
                'PsyRATDependents','cmdstan-2.40.0'),'ready');
            managed = f.makeRoot(fullfile(f.UserHome,'cmdstan-2.40.0'),'ready');
            paths = PsyRATCmdStanDependencySetup.resolvePaths(f.Project);
            testCase.verifyEqual(paths.cmdstan,managed);
            setenv('PSYRAT_TEST_CMDSTAN_PATH',homeInstall);
            paths = PsyRATCmdStanDependencySetup.resolvePaths(f.Project);
            testCase.verifyEqual(paths.cmdstan,homeInstall);
            testCase.verifyEqual(paths.matlabstan,f.StanBundle);
        end

        function testEmptyDiscoveryReturnsEmptyWithoutError(testCase)
            f = testCase.Fixture;
            paths = PsyRATCmdStanDependencySetup.resolvePaths(f.Project);
            testCase.verifyEmpty(paths.cmdstan);
            testCase.verifyEqual(paths.matlabstan,f.StanBundle);
            testCase.verifyEqual(paths.mpm,f.MpmBundle);
            testCase.verifyFalse(isfile(f.ProbeLog));
        end
    end
end

function localRequire(condition,detail)
if ~condition
    error('Fixture:configureAssumptionFailed','%s',detail);
end
end

function localVerifyProviders(testCase,f)
testCase.verifyEqual(which('mstan.stan_home'),fullfile(f.StanBundle,'+mstan','stan_home.m'));
testCase.verifyEqual(which('stan'),fullfile(f.StanBundle,'stan.m'));
testCase.verifyEqual(which('processManager'),fullfile(f.MpmBundle,'processManager.m'));
testCase.verifyEqual(which('processState'),fullfile(f.MpmBundle,'processState.m'));
end
