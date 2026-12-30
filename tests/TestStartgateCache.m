classdef TestStartgateCache < PsyRATTestBase
    %TESTSTARTGATECACHE The launcher reuses its dependency and release
    %verdicts within one MATLAB session (G91, owner ruling 2026-09-15).
    %
    % Each launch verifies live managed CmdStan readiness. The session
    % store reuses other dependency and release verdicts when the verified
    % root, compiler stamp, toolbox and active providers are unchanged.
    % Cache mechanics use explicitly supplied roots at the post-readiness
    % boundary. The launcher controls count readiness separately and shadow
    % the release request and saved-path writer to keep the test offline.

    properties (Access = private)
        SavedEnv
    end

    properties (Constant, Access = private)
        EnvNames = {'PSYRAT_TEST_CMDSTAN_PATH','STAN_HOME','CMDSTAN_HOME','CMDSTAN'};
        CounterKey = 'psyrat_test_gatecalls';
        HelperName = 'psyrat_startgate_cache';
    end

    methods (TestMethodSetup)
        function saveEnvAndClearStore(testCase)
            testCase.SavedEnv = cellfun(@getenv, testCase.EnvNames, ...
                'UniformOutput', false);
            %the resolver (mstan.stan_home) and the launcher's MatlabStan /
            %MatlabProcessManager exist() gate both need the bundled tree,
            %which PsyRATTestBase does not add; the base class restores the
            %path after each method.
            addpath(genpath(fullfile(testCase.projectRoot(), 'bundled_dependents')));
            %every test starts from an empty store. Guarded so that the RED
            %run (helper absent) fails on the assertions, not in setup.
            if exist([testCase.HelperName '.m'], 'file') == 2
                psyrat_startgate_cache('clear');
            end
            setappdata(0, testCase.CounterKey, struct('deps', 0, 'release', 0, 'detect', 0, 'passive', 0, 'ready', 0));
        end
    end

    methods (TestMethodTeardown)
        function restoreEnvAndClearStore(testCase)
            for k = 1:numel(testCase.EnvNames)
                setenv(testCase.EnvNames{k}, testCase.SavedEnv{k});
            end
            if exist([testCase.HelperName '.m'], 'file') == 2
                psyrat_startgate_cache('clear');
            end
            if isappdata(0, testCase.CounterKey)
                rmappdata(0, testCase.CounterKey);
            end
        end
    end

    methods (Test)

        % ---------------------------------------------------------------
        % 1. Helper contract
        % ---------------------------------------------------------------

        function testLookupMissesOnAFreshStore(testCase)
            root = testCase.makeCacheRoot('cmdstan-fresh');
            [hit, cached, key, why] = psyrat_startgate_cache('lookup',root);
            testCase.verifyFalse(hit, 'an empty store must miss');
            testCase.verifyEmpty(cached);
            testCase.verifyTrue(isstruct(key) && ~isempty(fieldnames(key)), ...
                'lookup must still hand back the fingerprint it computed');
            testCase.verifyEqual(why, 'no earlier check this MATLAB session');
            testCase.verifyEmpty(psyrat_startgate_cache('get'));
        end

        function testStoreThenLookupHitsAndIsInspectable(testCase)
            root = testCase.makeCacheRoot('cmdstan-hit');
            dv = struct('cmdstan', 1, 'matlabstan', 3, 'matlabprocessmanager', 1);
            [~, ~, key] = psyrat_startgate_cache('lookup',root);
            psyrat_startgate_cache('store', key, dv, true, 1, 'current_stable');

            [hit, cached, key2, why] = psyrat_startgate_cache('lookup',root);
            testCase.assertTrue(hit, 'the same machine state must hit');
            testCase.verifyEqual(cached.depvercheck, dv);
            testCase.verifyTrue(cached.mincmdstan_ok);
            testCase.verifyEqual(cached.psyratvercheck, 1);
            testCase.verifyEqual(cached.release_status, 'current_stable');
            testCase.verifyEqual(key2, key);
            testCase.verifyEqual(why, '');

            rec = psyrat_startgate_cache('get');
            testCase.verifyTrue(isstruct(rec), 'get must expose the record for inspection');
            testCase.verifyEqual(rec.depvercheck, dv);
            testCase.verifyEqual(rec.key, key);
            testCase.verifyTrue(ischar(rec.checked_at) && ...
                ~isempty(regexp(rec.checked_at, '^\d\d:\d\d:\d\d$', 'once')), ...
                'checked_at is the wall-clock time of the fresh check, HH:mm:ss');
        end

        function testKeyFollowsTheResolvedCmdstanHome(testCase)
            fixture = PsyRATCmdStanDiscoveryFixture(testCase);
            rootA = fixture.makeRoot(fullfile(fixture.Work,'cmdstan-a'),'ready');
            rootB = fixture.makeRoot(fullfile(fixture.Work,'cmdstan-b'),'ready');
            setenv('STAN_HOME',rootA);
            testCase.assertEqual(psyrat_locate_ready_cmdstan(),rootA);
            testCase.storeAllCurrent(rootA);
            testCase.assertTrue(psyrat_startgate_cache('lookup'), 'control: same resolved root hits');

            setenv('STAN_HOME',rootB);
            testCase.assertEqual(psyrat_locate_ready_cmdstan(),rootB);
            [hit, ~, key, why] = psyrat_startgate_cache('lookup');
            testCase.verifyFalse(hit, 'a different resolved CmdStan home must miss');
            testCase.assertNotEmpty(key);
            testCase.verifyEqual(key.cmdstanhome,rootB);
            testCase.verifyTrue(contains(why,'CmdStan location'));

            setenv('STAN_HOME',rootA);
            testCase.storeAllCurrent(rootA);
            testCase.verifyTrue(psyrat_startgate_cache('lookup'), ...
                'after a fresh store under root A the lookup must hit again');
        end

        function testKeyFollowsTheStancBytes(testCase)
            fixture = PsyRATCmdStanDiscoveryFixture(testCase);
            root = fixture.makeRoot(fullfile(fixture.Work,'cmdstan-stanc'),'ready');
            setenv('STAN_HOME',root);
            testCase.assertEqual(psyrat_locate_ready_cmdstan(),root);
            testCase.storeAllCurrent(root);
            testCase.assertTrue(psyrat_startgate_cache('lookup'), 'control: unchanged stanc hits');

            % A different byte length also invalidates the fingerprint when
            % exercising the root-bearing cache API in isolation.
            pin = mstan.cmdstan_release_pin();
            fixture.write(fullfile(root,pin.stanc),'stanc-rebuilt');
            [hit, ~, ~, why] = psyrat_startgate_cache('lookup',root);
            testCase.verifyFalse(hit, 'an in-place stanc rebuild must miss');
            testCase.verifyTrue(contains(why,'CmdStan compiler'));

            probes = fileread(fixture.ProbeLog);
            [selected,~,~,~,selector,state] = psyrat_locate_ready_cmdstan();
            testCase.verifyEmpty(selected);
            testCase.verifyEqual({selector,state},{'STAN_HOME','invalidpin'});
            testCase.verifyEqual(fileread(fixture.ProbeLog),probes, ...
                'changed compiler bytes must be refused before execution');
            [hit, ~, key] = psyrat_startgate_cache('lookup');
            testCase.verifyFalse(hit);
            testCase.verifyEmpty(key);
        end

        function testKeyFollowsAMatlabStanShadow(testCase)
            root = testCase.makeCacheRoot('cmdstan-ms');
            testCase.storeAllCurrent(root);
            testCase.assertTrue(psyrat_startgate_cache('lookup',root), 'control: hits before the shadow');
            [active,detail] = psyrat_cmdstan_bundle_active();
            testCase.assertTrue(active,detail);

            depvers = psyrat_dependentsversions;
            testCase.addShadow({ ...
                'StanModel.m', {'function m = StanModel(varargin)', 'm = struct();', 'end'}; ...
                'PSYRAT_PATCHLEVEL.txt', {'PsyRAT vendored-bundle stamp', '', ...
                    ['    upstream_version = ' depvers.matlabstan], ...
                    ['    patch_level = ' depvers.matlabstanpatch]}});
            [active,detail] = psyrat_cmdstan_bundle_active();
            testCase.assertFalse(active);
            testCase.verifySubstring(detail,'StanModel');
            [hit, ~, ~, why] = psyrat_startgate_cache('lookup',root);
            testCase.verifyFalse(hit, 'a different MatlabStan first on the path must miss');
            testCase.verifyTrue(contains(why, 'MatlabStan'), ...
                sprintf('why must name MatlabStan, got "%s"', why));
        end

        function testKeyFollowsAProcessManagerShadow(testCase)
            root = testCase.makeCacheRoot('cmdstan-mpm');
            testCase.storeAllCurrent(root);
            testCase.assertTrue(psyrat_startgate_cache('lookup',root), 'control: hits before the shadow');
            [active,detail] = psyrat_cmdstan_bundle_active();
            testCase.assertTrue(active,detail);

            testCase.addShadow({'processManager.m', ...
                {'function p = processManager(varargin)', 'version = ''0.5.1''; %#ok<NASGU>', ...
                 'p = struct();', 'end'}});
            [active,detail] = psyrat_cmdstan_bundle_active();
            testCase.assertFalse(active);
            testCase.verifySubstring(detail,'processManager');
            [hit, ~, ~, why] = psyrat_startgate_cache('lookup',root);
            testCase.verifyFalse(hit, 'a different MatlabProcessManager first on the path must miss');
            testCase.verifyTrue(contains(why, 'MatlabProcessManager'), ...
                sprintf('why must name MatlabProcessManager, got "%s"', why));
        end

        function testMismatchDropsTheStaleEntry(testCase)
            rootA = testCase.makeCacheRoot('cmdstan-drop-a');
            testCase.storeAllCurrent(rootA);
            testCase.assertTrue(psyrat_startgate_cache('lookup',rootA),'control: A hits');
            rootB = testCase.makeCacheRoot('cmdstan-drop-b');
            testCase.assertFalse(psyrat_startgate_cache('lookup',rootB), 'control: B misses');

            [hit, ~, ~, why] = psyrat_startgate_cache('lookup',rootA);
            testCase.verifyFalse(hit, ...
                'the entry stored under A must have been DROPPED by the B miss, not shelved');
            testCase.verifyEqual(why, 'no earlier check this MATLAB session');
            testCase.verifyEmpty(psyrat_startgate_cache('get'));
        end

        function testClearForgets(testCase)
            root = testCase.makeCacheRoot('cmdstan-clear');
            testCase.storeAllCurrent(root);
            testCase.assertTrue(psyrat_startgate_cache('lookup',root), 'control: stored');
            psyrat_startgate_cache('clear');
            testCase.verifyFalse(psyrat_startgate_cache('lookup',root), 'the clear verb must empty the store');
            testCase.verifyEmpty(psyrat_startgate_cache('get'));
            %clearing an empty store is not an error
            psyrat_startgate_cache('clear');

            %the console line tells users a plain MATLAB clear works too
            testCase.storeAllCurrent(root);
            testCase.assertTrue(psyrat_startgate_cache('lookup',root), 'control: stored again');
            clear psyrat_startgate_cache
            testCase.verifyFalse(psyrat_startgate_cache('lookup',root), ...
                'clear <helper> must reset the persistent store');
        end

        function testStoreRefusesAnEmptyKey(testCase)
            root = testCase.makeCacheRoot('cmdstan-nokey');
            testCase.storeAllCurrent(root);
            testCase.assertTrue(psyrat_startgate_cache('lookup',root));
            dv = struct('cmdstan', 1, 'matlabstan', 1, 'matlabprocessmanager', 1);
            psyrat_startgate_cache('store', [], dv, true, 1, 'current_stable');
            testCase.verifyEmpty(psyrat_startgate_cache('get'), ...
                'an empty key means the fingerprint failed: never store against it');
            testCase.verifyFalse(psyrat_startgate_cache('lookup',root));
            %positive control: the same store with a real key is kept
            testCase.storeAllCurrent(root);
            testCase.verifyTrue(psyrat_startgate_cache('lookup',root));
        end

        function testBadActionAndBadInputError(testCase)
            testCase.verifyError(@() psyrat_startgate_cache('bogus'), ...
                'psyrat_startgate_cache:badAction');
            testCase.verifyError(@() psyrat_startgate_cache(), ...
                'psyrat_startgate_cache:badAction');
            testCase.verifyError(@() psyrat_startgate_cache('store', struct('a', 1)), ...
                'psyrat_startgate_cache:badInput');
        end

        function testKeyBuildsWithoutAnyCmdstan(testCase)
            % An absent or refused root cannot key a reusable record.
            fixture = PsyRATCmdStanDiscoveryFixture(testCase);

            [hit, cached, key, why] = psyrat_startgate_cache('lookup');
            testCase.verifyFalse(hit);
            testCase.verifyEmpty(cached);
            testCase.verifyEmpty(key);
            testCase.verifyEqual(why, 'no earlier check this MATLAB session');

            root = fullfile(fixture.Work,'cache-only');
            fixture.write(fullfile(root,'makefile'),'# old inert root');
            fixture.write(fullfile(root,'bin',localCompilerName()),'arbitrary compiler');
            testCase.storeAllCurrent(root);
            [hit, ~, validKey] = psyrat_startgate_cache('lookup',root);
            testCase.assertTrue(hit);
            testCase.verifyTrue(all(isfield(validKey, {'toolboxroot', 'psyratver', ...
                'cmdstanhome', 'stanc', 'matlabstan', 'stamp', 'resolver', 'mpm', 'mpmstamp'})));

            % The makefile/bin shape cannot pass the actual passive resolver.
            setenv('PSYRAT_TEST_CMDSTAN_PATH',root);
            [hit, cached, key, why] = psyrat_startgate_cache('lookup');
            testCase.verifyFalse(hit);
            testCase.verifyEmpty(cached);
            testCase.verifyEmpty(key);
            testCase.verifyEqual(why, 'the fingerprint could not be built');
            testCase.verifyEmpty(psyrat_startgate_cache('get'));
            testCase.verifyFalse(psyrat_startgate_cache('lookup',root));
        end

        function testKeyBuildingLeavesTheRngUntouched(testCase)
            root = testCase.makeCacheRoot('cmdstan-rng');
            s0 = rng;
            testCase.storeAllCurrent(root);
            testCase.assertTrue(psyrat_startgate_cache('lookup',root));
            s1 = rng;
            testCase.verifyEqual(s1.Type, s0.Type);
            testCase.verifyEqual(s1.State, s0.State, ...
                'the cache must never draw from the RNG (bit-reproducibility guard)');

            % Exercise the public no-root lookup as well. Build the fixture
            % before taking the snapshot so only the cache calls are measured.
            psyrat_startgate_cache('clear');
            fixture = PsyRATCmdStanDiscoveryFixture(testCase);
            ready = fixture.makeRoot(fullfile(fixture.Work,'rng-ready'),'ready');
            setenv('PSYRAT_TEST_CMDSTAN_PATH',ready);
            dv = struct('cmdstan',1,'matlabstan',1,'matlabprocessmanager',1);
            before = rng;
            [hit,~,key] = psyrat_startgate_cache('lookup');
            [~,~,storeKey] = psyrat_startgate_cache('lookup');
            psyrat_startgate_cache('store',storeKey,dv,true,1,'current_stable');
            [reused,~,checked] = psyrat_startgate_cache('lookup');
            after = rng;
            testCase.verifyEqual(after.Type,before.Type);
            testCase.verifyEqual(after.State,before.State, ...
                'Passive discovery and session cache operations must leave RNG state unchanged');
            testCase.assertFalse(hit);
            testCase.assertNotEmpty(key);
            testCase.verifyEqual(key.cmdstanhome,ready);
            testCase.verifyEqual(storeKey,key);
            testCase.assertTrue(reused);
            testCase.verifyEqual(checked,key);
            testCase.verifyFalse(isfile(fixture.ProbeLog));
        end

        function testKeyBuildingSpawnsNothing(testCase)
            root = testCase.makeCacheRoot('cmdstan-spawn');
            setenv('PSYRAT_TEST_CMDSTAN_PATH',root);
            testCase.addShadow({ ...
                'psyrat_locate_cmdstan.m', {'function home = psyrat_locate_cmdstan(mode)', ...
                    'assert(nargin == 1 && strcmp(mode, ''passive''), ''TestStartgateCache:compilerProbe'', ''Cache must only resolve passively'');', ...
                    'n = getappdata(0, ''psyrat_test_gatecalls''); n.passive = n.passive + 1;', ...
                    'setappdata(0, ''psyrat_test_gatecalls'', n);', ...
                    'home = getenv(''PSYRAT_TEST_CMDSTAN_PATH'');', 'end'}; ...
                'psyrat_locate_ready_cmdstan.m', {'function varargout = psyrat_locate_ready_cmdstan(varargin)', ...
                    'error(''TestStartgateCache:readinessProbe'', ''Cache must not run readiness'');', 'end'}; ...
                'psyrat_detect_cmdstan_version.m', {'function [verstr, home, ranok] = psyrat_detect_cmdstan_version()', ...
                    'n = getappdata(0, ''psyrat_test_gatecalls''); n.detect = n.detect + 1;', ...
                    'setappdata(0, ''psyrat_test_gatecalls'', n);', ...
                    'verstr = ''''; home = ''''; ranok = false;', 'end'}; ...
                'psyrat_checkversionsofdeps.m', localDepsShadowLines([1 1 1])});
            psyrat_detect_cmdstan_version();
            psyrat_checkversionsofdeps();
            n = getappdata(0, testCase.CounterKey);
            testCase.assertEqual([n.detect n.deps], [1 1], 'control: shadows must count');
            testCase.assertError(@() psyrat_locate_cmdstan('probe'), 'TestStartgateCache:compilerProbe');
            testCase.assertError(@() psyrat_locate_ready_cmdstan(), 'TestStartgateCache:readinessProbe');

            [~, ~, key] = psyrat_startgate_cache('lookup');
            testCase.assertNotEmpty(key);
            testCase.verifyEqual(key.cmdstanhome,root);
            testCase.storeAllCurrent(root);
            testCase.assertTrue(psyrat_startgate_cache('lookup',root));
            testCase.assertTrue(psyrat_startgate_cache('lookup'));
            n = getappdata(0, testCase.CounterKey);
            testCase.verifyEqual([n.detect n.deps n.passive], [1 1 2], ...
                'direct lookups resolve passively and root-bearing lookups use the supplied root');
        end

        % ---------------------------------------------------------------
        % 2. The launcher end to end (no CmdStan, no network)
        % ---------------------------------------------------------------

        function testRelaunchReusesTheChecksWithinASession(testCase)
            testCase.installLauncherShadows([1 1 1], 1, 'current_stable');
            out1 = testCase.launch();
            testCase.assertNotEmpty(findall(groot, 'Type', 'figure', 'Tag', 'psyrat_gui'), ...
                'control: the launcher must have built the home screen');
            testCase.assertFalse(contains(out1, 'reused from this MATLAB session'), ...
                'the first launch of a session is a fresh check');
            testCase.assertTrue(contains(out1, 'CmdStan 2.40.0 verified at'), ...
                'control: the verdict lines print on the fresh launch');

            out2 = testCase.launch();
            n = getappdata(0, testCase.CounterKey);
            testCase.verifyEqual([n.deps n.release n.ready], [1 1 2], ...
                ['both launches check live readiness, and the second reuses the dependency ' ...
                'and release verdicts']);
            testCase.verifyTrue(contains(out2, 'reused from this MATLAB session'), ...
                'the relaunch must say on the console that it reused the checks');
            testCase.verifyTrue(contains(out2, 'psyrat_startgate_cache(''clear'')'), ...
                'the reuse line must name the recheck command');
            testCase.verifyTrue(contains(out2, 'CmdStan 2.40.0 verified at'), ...
                'the three verdict lines must still print from the cached struct');
            testCase.verifyTrue(contains(out2, 'current_stable'), ...
                'the reuse line must name the release status it is reusing');
        end

        function testRelaunchRechecksAfterTheResolverMoves(testCase)
            testCase.installLauncherShadows([1 1 1], 1, 'current_stable');
            testCase.launch();
            rootB = testCase.makeCacheRoot('cmdstan-moved');
            testCase.registerReadyRoot(rootB);
            out2 = testCase.launch();
            n = getappdata(0, testCase.CounterKey);
            testCase.verifyEqual([n.deps n.release n.ready], [2 2 2], ...
                'a changed CmdStan location must force a fresh check');
            testCase.verifyTrue(contains(out2, 'checks rerun:') && contains(out2, 'CmdStan location'), ...
                'the relaunch must say why it rechecked');
        end

        function testClearForcesAFreshCheckOnRelaunch(testCase)
            testCase.installLauncherShadows([1 1 1], 1, 'current_stable');
            testCase.launch();
            psyrat_startgate_cache('clear');
            out2 = testCase.launch();
            n = getappdata(0, testCase.CounterKey);
            testCase.verifyEqual([n.deps n.release n.ready], [2 2 2], ...
                'after the clear verb the relaunch must recheck');
            testCase.verifyFalse(contains(out2, 'reused from this MATLAB session'));
        end

        function testGateFailureIsNeverStored(testCase)
            testCase.installLauncherShadows([1 1 1], 1, 'current_stable');
            root = getenv('PSYRAT_TEST_CMDSTAN_PATH');
            testCase.launch();
            testCase.assertTrue(psyrat_startgate_cache('lookup',root));
            testCase.addShadow({'errordlg.m', { ...
                'function errordlg(~,title,mode)', ...
                'assert(strcmp(title,''CmdStan selection'') && strcmp(mode,''modal''));', ...
                'end'}});
            setenv('PSYRAT_TEST_CMDSTAN_PATH',testCase.makeCacheRoot('invalid'));
            out = testCase.launch();
            testCase.assertTrue(contains(out, 'PsyRAT could not select a ready CmdStan installation.'));
            n = getappdata(0, testCase.CounterKey);
            testCase.verifyEqual([n.deps n.release n.ready], [1 1 2], ...
                'invalid readiness refuses before dependency and release checks');
            testCase.verifyEmpty(psyrat_startgate_cache('get'), ...
                'invalid startup must discard even a previously stored verdict');

            setenv('PSYRAT_TEST_CMDSTAN_PATH',root);
            out = testCase.launch();
            n = getappdata(0, testCase.CounterKey);
            testCase.verifyEqual([n.deps n.release n.ready], [2 2 3]);
            testCase.verifyFalse(contains(out,'reused from this MATLAB session'));
        end

        function testOfflineReleaseVerdictIsReused(testCase)
            %ruling 3 (2026-09-15): an "unable to check" release outcome is
            %reused like any other, so an offline or firewalled user pays the
            %timeout once per session rather than on every Back click.
            testCase.installLauncherShadows([1 1 1], -1, 'unable_to_check');
            testCase.launch();
            out2 = testCase.launch();
            n = getappdata(0, testCase.CounterKey);
            testCase.verifyEqual([n.deps n.release], [1 1], ...
                'a -1 release verdict must be reused, not retried');
            testCase.verifyTrue(contains(out2, 'unable_to_check'), ...
                'the reuse line must show that the reused release check could not complete');
            testCase.verifyEmpty(findall(groot, 'Type', 'figure', 'Tag', 'psyrat_gui_update'), ...
                'control: no update prompt from a -1 verdict');
        end

        function testCachedVerdictStillRaisesTheUpdatePrompt(testCase)
            %ruling 1 (2026-09-15): the modal update prompts keep firing on
            %every relaunch (B44/G87). The cached verdict must reach the
            %prompt gate exactly as a fresh one does.
            testCase.installLauncherShadows([1 1 1], 0, 'update_available');
            testCase.launch();
            testCase.assertNotEmpty(findall(groot, 'Type', 'figure', 'Tag', 'psyrat_gui_update'), ...
                'control: a fresh 0 verdict raises the toolbox update prompt');
            close all force
            testCase.launch();
            n = getappdata(0, testCase.CounterKey);
            testCase.verifyEqual([n.deps n.release], [1 1], 'control: the relaunch reused the checks');
            testCase.verifyNotEmpty(findall(groot, 'Type', 'figure', 'Tag', 'psyrat_gui_update'), ...
                'the cached 0 verdict must raise the prompt again (ruling 1: no silent suppression)');
        end

        function testCachedZeroVerdictStillRaisesTheDepsPrompt(testCase)
            % Fresh and cached non-CmdStan zeros still reach the dependency
            % prompt. Live readiness supersedes a stale cached CmdStan code.
            testCase.installLauncherShadows([1 0 0], 1, 'current_stable');
            testCase.launch();
            [txt, nfig] = localDepsPromptText();
            testCase.assertEqual(nfig, 1);
            testCase.assertTrue(contains(txt, 'update the dependents'));
            testCase.assertTrue(contains(txt, 'MatlabStan, MatlabProcessManager'));
            testCase.verifyFalse(contains(txt, 'CmdStan'));
            rec = psyrat_startgate_cache('get');
            stale = rec.depvercheck;
            stale.cmdstan = 0;
            psyrat_startgate_cache('store',rec.key,stale,true,1,'current_stable');
            close(findall(groot, 'Type', 'figure', 'Tag', 'psyrat_gui_update'));
            testCase.launch();
            n = getappdata(0, testCase.CounterKey);
            testCase.verifyEqual([n.deps n.release n.ready], [1 1 2]);
            [txt2, nfig2] = localDepsPromptText();
            testCase.verifyEqual(nfig2, 1);
            testCase.verifyTrue(contains(txt2, 'update the dependents'));
            testCase.verifyTrue(contains(txt2, 'MatlabStan, MatlabProcessManager'));
            testCase.verifyFalse(contains(txt2, 'CmdStan'), ...
                'a previously cached CmdStan zero must not drive the prompt');

            % Accepting repair instructions closes the toolbox windows and
            % clears the verdict. The modal diagnostic leaves other figures.
            testCase.addShadow({'errordlg.m', { ...
                'function errordlg(message,title,mode)', ...
                'n = getappdata(0,''psyrat_test_gatecalls'');', ...
                'n.bundledDialog = {message,title,mode};', ...
                'setappdata(0,''psyrat_test_gatecalls'',n);', ...
                'end'}});
            foreign = figure('Visible','off','Tag','f');
            prompt = findall(groot,'Type','figure','Tag','psyrat_gui_update');
            yes = findall(prompt,'Style','pushbutton','String','Yes');
            testCase.assertNumElements(yes,1);
            callback = get(yes,'Callback');
            feval(callback,yes,[]);
            testCase.verifyTrue(isgraphics(foreign,'figure'));
            testCase.verifyEmpty(findall(groot,'Type','figure','Tag','psyrat_gui_update'));
            testCase.verifyEmpty(psyrat_startgate_cache('get'));
            n = getappdata(0,testCase.CounterKey);
            testCase.assertTrue(isfield(n,'bundledDialog'));
            testCase.verifyEqual(n.bundledDialog(2:3),{'Bundled dependencies','modal'});
            testCase.verifySubstring(strjoin(n.bundledDialog{1},' '),'Existing directories are preserved');
            testCase.verifyEqual([n.deps n.release n.ready],[1 1 2]);
        end

        % ---------------------------------------------------------------
        % 3. Source welds
        % ---------------------------------------------------------------

        function testLauncherWelds(testCase)
            code = localCode(fullfile(testCase.projectRoot(), 'psyrat_start.m'));

            iReady = strfind(code, '= psyrat_locate_ready_cmdstan();');
            testCase.assertEqual(numel(iReady), 1, 'control: exactly one initial readiness call');
            iLookup = regexp(code, 'psyrat_startgate_cache\(''lookup''\s*,\s*cmdstanhome\)', 'start');
            testCase.verifyEqual(numel(iLookup), 1, 'lookup must receive the live root');
            testCase.verifyTrue(~isempty(iLookup) && iReady(1) < iLookup(1), ...
                'live readiness must precede the cache lookup');
            iDeps = strfind(code, 'depvercheck = psyrat_checkversionsofdeps;');
            testCase.assertEqual(numel(iDeps), 1, 'control: exactly one live version check');
            testCase.verifyTrue(~isempty(iLookup) && iLookup(1) < iDeps(1), ...
                'the lookup must precede the version check it can skip');

            iStore = strfind(code, 'psyrat_startgate_cache(''store''');
            iRelease = strfind(code, 'psyrat_checkgithubreleases(');
            testCase.assertEqual(numel(iRelease), 1, 'control: exactly one release check call');
            testCase.verifyEqual(numel(iStore), 1, 'exactly one store in the launcher');
            testCase.verifyTrue(~isempty(iStore) && iStore(1) > iRelease(1), ...
                'the store must follow the release check, so only a completed gate is stored');

            %the first figure built in the file is the home screen (the
            %prompts' figures are built by local functions further down)
            iGui = strfind(code, 'psyrat_gui= psyrat_newfigure(');
            testCase.assertGreaterThanOrEqual(numel(iGui), 1, 'control: the home-screen figure is built');
            testCase.verifyTrue(~isempty(iStore) && iStore(1) < iGui(1), ...
                'the store must land before the GUI, so no callback can fire on an unstored launch');

            %one clear as the first statement of each callback that leads
            %into the installer or the updater (the fingerprint is the
            %primary guard for ordinary reuse).
            blocks = strsplit(code, sprintf('\nfunction '));
            for name = {'updatepsyrat', 'updatedeps', 'installdeps'}
                hits = blocks(startsWith(blocks, [name{1} '(']));
                testCase.assertEqual(numel(hits), 1, ...
                    sprintf('control: exactly one local function %s', name{1}));
                testCase.verifyEqual(numel(strfind(hits{1}, 'psyrat_startgate_cache(''clear'');')), 1, ...
                    sprintf('%s must clear the session store exactly once', name{1}));
            end
            testCase.verifyEqual(numel(regexp(code, ...
                'if isempty\(cmdstanhome\)\s+psyrat_startgate_cache\(''clear''\);', 'start')), 1, ...
                'live readiness refusal must invalidate the old record before any GUI handling');
            testCase.verifyEqual(numel(strfind(code, 'psyrat_startgate_cache(''clear'');')), 4, ...
                'only startup refusal and the three callbacks invalidate the session cache');

            testCase.verifyEqual(numel(strfind(code, 'exist(''psyrat_startgate_cache.m'',''file'') ~= 2')), 1, ...
                'the helper must be in the sentinel chain (a stale saved path must not die on it)');
            testCase.verifyEqual(numel(strfind(code, 'reused from this MATLAB session')), 1, ...
                'the reuse line is printed by exactly one statement');
        end

        function testLeafFunctionsCarryNoMemo(testCase)
            root = testCase.projectRoot();
            leaves = { ...
                fullfile(root, 'subroutines', 'installation', 'psyrat_locate_cmdstan.m'), ...
                fullfile(root, 'subroutines', 'installation', 'psyrat_checkversionsofdeps.m'), ...
                fullfile(root, 'subroutines', 'installation', 'psyrat_detect_cmdstan_version.m'), ...
                fullfile(root, 'subroutines', 'installation', 'psyrat_require_min_cmdstan.m'), ...
                fullfile(root, 'subroutines', 'installation', 'psyrat_checkgithubreleases.m'), ...
                fullfile(root, 'subroutines', 'installation', 'psyrat_updatecheck.m'), ...
                fullfile(root, 'bundled_dependents', 'MatlabStan-2.15.1.0', '+mstan', 'stan_home.m')};
            for k = 1:numel(leaves)
                code = localCode(leaves{k});
                testCase.assertGreaterThan(numel(code), 0, ...
                    sprintf('control: %s was read non-empty', leaves{k}));
                testCase.verifyEqual(numel(regexp(code, '\<persistent\>', 'start')), 0, ...
                    sprintf('%s must stay stateless', leaves{k}));
                testCase.verifyEqual(numel(strfind(code, 'appdata(')), 0, ...
                    sprintf('%s must not keep root appdata', leaves{k}));
                testCase.verifyEqual(numel(strfind(code, testCase.HelperName)), 0, ...
                    sprintf('%s must not consult the session store', leaves{k}));
            end
            %positive controls for the three forbid pins above: the persistent
            %detector fires on the helper, the appdata detector fires on this
            %very file (its counters live in root appdata), the name detector
            %fires on the launcher
            helper = localCode(fullfile(root, 'subroutines', 'installation', [testCase.HelperName '.m']));
            testCase.verifyEqual(numel(regexp(helper, '\<persistent\>', 'start')), 1, ...
                'the helper is where the one persistent store lives');
            self = localCode(fullfile(root, 'tests', 'TestStartgateCache.m'));
            testCase.verifyGreaterThan(numel(strfind(self, 'appdata(')), 0, ...
                'control: the appdata detector must fire on a file that uses it');
            launcher = localCode(fullfile(root, 'psyrat_start.m'));
            testCase.verifyGreaterThan(numel(strfind(launcher, testCase.HelperName)), 0, ...
                'the launcher is what consults the store');

            %estimation never touches the store: a fit must see the live install
            est = dir(fullfile(root, 'subroutines', 'estimation', '**', '*.m'));
            testCase.assertNotEmpty(est, 'control: the estimation tree was found');
            for k = 1:numel(est)
                src = fileread(fullfile(est(k).folder, est(k).name));
                testCase.verifyEqual(numel(strfind(src, testCase.HelperName)), 0, ...
                    sprintf('%s must not consult the session store', est(k).name));
            end
        end
    end

    methods (Access = private)

        function d = sandbox(testCase)
            d = tempname;
            mkdir(d);
            testCase.addTeardown(@() localRmdirIfExists(d));
        end

        function root = makeCacheRoot(testCase, name)
            % Disposable files for the fingerprint API's verified-root input.
            % The real resolver must reject this fixture if called directly.
            folder = testCase.sandbox();
            root = char(java.io.File(fullfile(folder,name)).getCanonicalPath());
            mkdir(fullfile(root,'bin'));
            localWriteText(fullfile(root,'makefile'),'# synthetic cache fixture');
            localWriteText(fullfile(root,'bin',localCompilerName()),'inert compiler bytes');
        end

        function storeAllCurrent(~, root)
            [~, ~, key] = psyrat_startgate_cache('lookup',root);
            dv = struct('cmdstan', 1, 'matlabstan', 1, 'matlabprocessmanager', 1);
            psyrat_startgate_cache('store', key, dv, true, 1, 'current_stable');
        end

        function registerReadyRoot(testCase, root)
            counter = getappdata(0,testCase.CounterKey);
            if ~isfield(counter,'readyRoots')
                counter.readyRoots = {};
            end
            counter.readyRoots{end+1} = root;
            setappdata(0,testCase.CounterKey,counter);
            setenv('PSYRAT_TEST_CMDSTAN_PATH',root);
        end

        function addShadow(testCase, files)
            %FILES is an n-by-2 cell: {name, cellstr of lines}. The directory
            %goes FIRST on the path so it shadows the toolbox and the bundle;
            %rehash so the function cache cannot serve the previous
            %definition (the repo pairs every shadow addpath with rehash).
            d = testCase.sandbox();
            for k = 1:size(files, 1)
                localWriteLines(fullfile(d, files{k, 1}), files{k, 2});
            end
            addpath(d, '-begin');
            rehash;
            testCase.addTeardown(@() localRmpathQuiet(d));
        end

        function installLauncherShadows(testCase, depcodes, statusCode, statusLabel)
            % Register only the roots intended to pass the readiness double.
            testCase.registerReadyRoot(testCase.makeCacheRoot('cmdstan-launch'));
            testCase.addShadow({ ...
                'psyrat_checkversionsofdeps.m', localDepsShadowLines(depcodes); ...
                'psyrat_locate_ready_cmdstan.m', { ...
                    'function [home,version,ranok,detail,selector,state,migrationSource] = psyrat_locate_ready_cmdstan()', ...
                    'n = getappdata(0, ''psyrat_test_gatecalls''); n.ready = n.ready + 1;', ...
                    'setappdata(0, ''psyrat_test_gatecalls'', n);', ...
                    'selector = ''PSYRAT_TEST_CMDSTAN_PATH''; selected = getenv(selector);', ...
                    'home = ''''; version = ''''; ranok = false; migrationSource = '''';', ...
                    'state = ''invalidpin''; detail = ''The selected test root was not registered.'';', ...
                    'if any(strcmp(n.readyRoots,selected))', ...
                    '    home = selected; version = ''2.40.0''; ranok = true; state = ''selected''; detail = '''';', ...
                    'end', 'end'}; ...
                'psyrat_checkgithubreleases.m', { ...
                    'function info = psyrat_checkgithubreleases(varargin)', ...
                    'n = getappdata(0, ''psyrat_test_gatecalls''); n.release = n.release + 1;', ...
                    'setappdata(0, ''psyrat_test_gatecalls'', n);', ...
                    sprintf('info = struct(''statusCode'', %d, ''status'', ''%s'', ''currentVersion'', '''', ''latestReleaseAssetURL'', '''');', statusCode, statusLabel), ...
                    'end'}; ...
                'psyrat_savepath_safe.m', {'function ok = psyrat_savepath_safe(varargin)', 'ok = true;', 'end'}});
            %the launcher must be the repository's own, not a worktree copy
            testCase.assertTrue(startsWith(which('psyrat_start'), testCase.projectRoot()), ...
                sprintf('control: psyrat_start resolves outside the checkout: %s', which('psyrat_start')));
        end

        function out = launch(~)
            %evalc captures the console; the launcher builds its figure(s)
            %and returns (no uiwait), so this is a plain function call
            out = evalc('psyrat_start');
        end
    end
end

function lines = localDepsShadowLines(codes)
lines = { ...
    'function versions = psyrat_checkversionsofdeps', ...
    'n = getappdata(0, ''psyrat_test_gatecalls''); n.deps = n.deps + 1;', ...
    'setappdata(0, ''psyrat_test_gatecalls'', n);', ...
    sprintf('versions = struct(''cmdstan'', %d, ''matlabstan'', %d, ''matlabprocessmanager'', %d);', codes(1), codes(2), codes(3)), ...
    'end'};
end

function localWriteLines(file, lines)
fid = fopen(file, 'w');
assert(fid > 0, 'could not create %s', file);
fprintf(fid, '%s\n', lines{:});
fclose(fid);
end

function localWriteText(file, text)
fid = fopen(file, 'w');
assert(fid > 0, 'could not create %s', file);
fwrite(fid, text);
fclose(fid);
end

function name = localCompilerName()
name = 'stanc';
if ispc
    name = 'stanc.exe';
end
end

function localRmdirIfExists(d)
if exist(d, 'dir') == 7
    rmdir(d, 's');
end
end

function localRmpathQuiet(d)
warning('off', 'MATLAB:rmpath:DirNotFound');
rmpath(d);
warning('on', 'MATLAB:rmpath:DirNotFound');
rehash;
end

function [txt, nfig] = localDepsPromptText()
%the joined text of every update prompt currently up, and how many there
%are. Both launcher prompts share the Tag psyrat_gui_update (B45), so the
%text is what tells the dependents prompt from the toolbox prompt.
figs = findall(groot, 'Type', 'figure', 'Tag', 'psyrat_gui_update');
nfig = numel(figs);
txt = '';
for k = 1:nfig
    h = findall(figs(k), 'Style', 'text');
    for j = 1:numel(h)
        s = get(h(j), 'String');
        if ischar(s) || isstring(s)
            s = cellstr(s);
        end
        txt = [txt ' ' strjoin(reshape(s, 1, []), ' ')]; %#ok<AGROW>
    end
end
end

function code = localCode(file)
%the file with whole-line comments removed (the launcher's ruling comments
%discuss the helper by name; only code may count)
lines = strsplit(fileread(file), newline);
keep = ~cellfun(@(l) startsWith(strtrim(l), '%'), lines);
code = strjoin(lines(keep), newline);
end
