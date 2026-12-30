classdef TestInstallerBundledCopyNames < PsyRATTestBase
    % The installed providers resolve directly from the two dotted bundle
    % folders. Guided setup must preserve other dependency folders.

    methods (Test)

        function testBothCopyHelpersKeepTheDottedVersion(testCase)
            fixture = PsyRATCmdStanDiscoveryFixture(testCase);
            root = fixture.makeRoot(fullfile(fixture.Work,'ready'),'ready');
            setenv('STAN_HOME',root);
            alternatives = fullfile(fixture.Work,'providers');
            mkdir(alternatives);
            fixture.write(fullfile(alternatives,'StanModel.m'),sprintf('function StanModel\nend\n'));
            fixture.write(fullfile(alternatives,'processManager.m'),sprintf('function processManager\nend\n'));
            addpath(alternatives,'-begin');
            rehash;
            testCase.assertEqual(which('StanModel.m'),fullfile(alternatives,'StanModel.m'));
            testCase.assertEqual(which('processManager.m'),fullfile(alternatives,'processManager.m'));
            [active,~] = psyrat_cmdstan_bundle_active();
            testCase.assertFalse(active);

            psyrat_installdependents();
            testCase.verifyEqual(which('StanModel.m'),fullfile(fixture.StanBundle,'StanModel.m'));
            testCase.verifyEqual(which('processManager.m'),fullfile(fixture.MpmBundle,'processManager.m'));
            [active,detail] = psyrat_cmdstan_bundle_active();
            testCase.verifyTrue(active,detail);
            testCase.verifyEqual(strtrim(fileread(fixture.EventLog)),'psyrat_start', ...
                'an already ready installation relaunches once without any install or choice dialog');
        end

        function testTheNamingRuleReconstructsThePinnedFolders(testCase)
            %The demonstration behind the pin: on the version strings the
            %installer actually pins, the old expression truncates and the new
            %one reconstructs the bundled folder name exactly.
            depvers = psyrat_dependentsversions;
            names = {['MatlabStan-' depvers.matlabstan], ...
                ['MatlabProcessManager-' depvers.matlabprocessmanager]};
            for k = 1:numel(names)
                bundledsrc = fullfile(tempdir, 'bundled_dependents', names{k});
                [~, old] = fileparts(bundledsrc);
                [~, n, e] = fileparts(bundledsrc);
                testCase.verifyEqual([n e], names{k}, ...
                    'name plus extension must give back the bundled folder name');
                testCase.verifyTrue(contains(names{k}, '.'), ...
                    'the pinned versions are dotted, which is what makes the old expression truncate');
                testCase.verifyNotEqual(old, names{k}, ...
                    'the old NAME-only expression must be shown to truncate this pin');
            end
            %the bundled folders themselves carry the pinned names
            root = testCase.projectRoot();
            for k = 1:numel(names)
                testCase.verifyEqual(exist(fullfile(root, 'bundled_dependents', names{k}), 'dir'), 7, ...
                    sprintf('bundled_dependents/%s must exist', names{k}));
            end
        end

        function testTheRmolddepsCommentNoLongerClaimsIdenticalNames(testCase)
            fixture = PsyRATCmdStanDiscoveryFixture(testCase);
            parent = fullfile(fixture.UserHome,'PsyRATDependents');
            names = {'MatlabStan-2.15.1.0','MatlabStan-2.15.1', ...
                'MatlabProcessManager-0.5.1','MatlabProcessManager-0.5'};
            for k = 1:numel(names)
                fixture.write(fullfile(parent,names{k},'keep.txt'),names{k});
            end
            invalid = fixture.makeRoot(fullfile(fixture.Work,'invalid'),'spoof');
            ready = fixture.makeRoot(fullfile(fixture.Work,'ready'),'ready');
            fields = struct('cmdstan',0,'matlabstan',0,'matlabprocessmanager',0);
            setenv('STAN_HOME',invalid);
            [~,~,~,~,selector,state] = psyrat_locate_ready_cmdstan();
            testCase.assertEqual({selector,state},{'STAN_HOME','invalidpin'});
            psyrat_installdependents('depvercheck',fields);
            testCase.verifyEqual(strtrim(fileread(fixture.EventLog)),'errordlg');
            testCase.verifyEqual(getenv('STAN_HOME'),invalid);

            setenv('STAN_HOME',ready);
            psyrat_installdependents('depvercheck',fields);
            testCase.verifyEqual(strsplit(strtrim(fileread(fixture.EventLog)),newline), ...
                {'errordlg','psyrat_start'});
            testCase.verifyEqual(getenv('STAN_HOME'),ready);
            entries = dir(parent);
            testCase.verifyEqual(sort(setdiff({entries.name},{'.','..'})),sort(names));
            for k = 1:numel(names)
                testCase.verifyEqual(fileread(fullfile(parent,names{k},'keep.txt')),names{k});
            end
        end

    end
end
