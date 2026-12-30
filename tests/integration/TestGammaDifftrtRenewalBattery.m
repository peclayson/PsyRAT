classdef TestGammaDifftrtRenewalBattery < PsyRATTestBase
    %TESTGAMMADIFFTRTRENEWALBATTERY The renewal battery of the Gamma 15/16 certificate.
    %
    % RUNS ONLY WHEN ASKED. This class is under tests/integration, which
    % runAllUnitTests leaves out unless that folder or this class is
    % selected, and it runs only when the environment variable
    % PSYRAT_RUN_RENEWAL_BATTERY is '1'; otherwise every test is filtered by
    % an assumption (reported as not run, never as passed), also inside
    % runFeatureValidationSuite. From the repository root, in MATLAB:
    %     setenv('PSYRAT_RUN_RENEWAL_BATTERY','1');
    %     [ok,r] = runAllUnitTests('Select','TestGammaDifftrtRenewalBattery','Verbose',true);
    %     setenv('PSYRAT_RUN_RENEWAL_BATTERY','');
    % To run it against pins written elsewhere (before the freeze), also set
    % PSYRAT_RENEWAL_PIN_DIR to that folder (PsyRATRenewalBattery.pinFolder,
    % the one place the pins are read from) AND PSYRAT_RENEWAL_TRIAL to 1: a
    % trial prints that it is not a renewal pass. A RENEWAL PASS (unit 9b)
    % requires PSYRAT_RENEWAL_MANIFEST_SHA256, the manifest hash of the
    % freeze record, and refuses the pin-folder override
    % (PsyRATRenewalBattery.renewalMode).
    %
    % WHAT IT IS FOR. Owner Ruling 3 of 2026-11-19 and the release
    % specification (R4_SPEC_CONSOLIDATED.md, revision of 2026-11-19, section
    % 3.4, last paragraphs): after a certificate has been issued, an edit to a
    % closure file may be followed by re-issue WITHOUT REFITTING only when "a
    % fixed deterministic battery passes: byte-identical emitted programs and
    % Stan data on fixtures, and identical seam, gate, and calculator outputs
    % on stored draws", identical meaning equal with no tolerance. It applies
    % only after a certificate has been issued; before that, the frozen-item
    % rules of section 10 govern, and the pins do not exist.
    %
    % This class recomputes every entry of the battery
    % (tests/helpers/PsyRATRenewalBattery.m, which also defines the canonical
    % serialization) and requires its digest to equal its pin in the pin
    % folder. The pins, the stored draws, the pinned closure and the
    % self-manifest are written ONCE, at the freeze, by
    % tests/fixtures/gamma_difftrt_renewal/generate_renewal_battery.m (its
    % header says how), and committed then.
    %
    % IT NEVER PASSES VACUOUSLY. When asked to run and a pin is absent,
    % every test that needs it FAILS with a message that names the
    % generation script. The set of recomputed entries must equal the set of
    % pinned entries, name for name, and must hold every kind of entry the
    % ruling names.
    %
    % THE BATTERY CHECKS ITSELF. Its own code (the helper, the generator,
    % this class) and every pin file are compared with the self-manifest the
    % generator wrote (battery_manifest.txt); the manifest's SHA-256 is
    % printed for comparison with the freeze record, and compared when
    % PSYRAT_RENEWAL_MANIFEST_SHA256 is set.
    %
    % WHAT A PASS DOES NOT ESTABLISH (PsyRATRenewalBattery header): nothing
    % before a certificate has been issued; nothing across platforms or
    % MATLAB versions (the pins are exact on the machine and version of the
    % freeze record); nothing about paths the small fixtures do not reach;
    % nothing about CmdStan; nothing about presentation text.
    %
    % A RE-ISSUE through the battery also requires that every closure file
    % that changed since the pins were written is on the battery's covered
    % list (PsyRATRenewalBattery.CoveredFiles; the rule is a reading of the
    % orchestrating session of 2026-11-20, to be confirmed by the
    % maintainer; testReissueIsRefusedOutsideTheCoveredFiles).
    %
    % No CmdStan. Not part of the scored validation. The machinery on
    % synthetic inputs is tested in the unit suite
    % (tests/TestGammaDifftrtRenewalMachinery.m).

    properties
        %The path, current folder, DefaultFigureVisible and open figures at class setup
        %(PsyRATSessionGuard); the class teardown requires all of them again.
        SessionAtSetup
        %The same at each test's setup; the test's teardown requires it again.
        SessionAtTest
    end

    methods (TestClassSetup)
        function addBundledMatlabStanAndRecordSession(t)
            %The roots of both bundled dependencies, as the certificate's
            %closure needs them (never a genpath of bundled_dependents), once
            %for the class; then the session state is recorded.
            %WHY CLASS LEVEL. A teardown registered with addTeardown in a
            %TestMethodSetup method runs AFTER every TestMethodTeardown method
            %(matlab.unittest.TestRunner: setupTestMethod evaluates the setup
            %methods and only then registers the TestMethodTeardown methods as
            %teardown elements, TestRunner.m:1513-1514 and 1263-1267; the stack
            %runs last-in first-out). A path snapshot restored from method
            %setup therefore ran after PsyRATTestBase.teardownEnvironment had
            %restored the path, and re-applied the path as the base class's
            %setup had left it (the toolbox root, subroutines and tests/helpers
            %moved to the front): the order leak of run u09x-cert-then-rfd.
            %Here the path is changed once for the class and restored by a
            %class-level teardown, which runs after the class teardown methods
            %(the leak check), at the end of the class.
            p0 = path;
            t.addTeardown(@path,p0);
            bd = fullfile(t.projectRoot(),'bundled_dependents');
            addpath(fullfile(bd,'MatlabStan-2.15.1.0'),fullfile(bd,'MatlabProcessManager-0.5.1'));
            t.SessionAtSetup = PsyRATSessionGuard.snapshot();
        end

        function onlyWhenAsked(t)
            t.assumeEqual(getenv(PsyRATRenewalBattery.RunEnv),'1', ...
                ['The renewal battery runs only when asked: set ' ...
                PsyRATRenewalBattery.RunEnv ' to 1 (class header).']);
        end
    end

    methods (TestMethodTeardown)
        function testLeftTheSessionAsItFoundIt(t)
            %PER-TEST LEAK CHECK (see TestGammaDifftrtCertificate): figures the
            %test opened are closed; the path, current folder and
            %DefaultFigureVisible must be as at this test's setup.
            S = t.SessionAtTest;
            opened = setdiff(findall(groot,'Type','figure'),S.figures(isvalid(S.figures)));
            if ~isempty(opened)
                close(opened,'force');
            end
            [leaked,msg] = PsyRATSessionGuard.compare(S);
            if leaked
                PsyRATSessionGuard.restore(S);
            end
            t.verifyFalse(leaked,['This test left the session changed: ' msg]);
        end
    end

    methods (TestClassTeardown)
        function sessionStateIsAsAtSetup(t)
            %LEAK CHECK: fails loudly, names what differs, and restores the
            %recorded state for the later classes of the session.
            [leaked,msg] = PsyRATSessionGuard.compare(t.SessionAtSetup);
            if leaked
                PsyRATSessionGuard.restore(t.SessionAtSetup);
            end
            t.verifyFalse(leaked,['TestGammaDifftrtRenewalBattery left the session changed: ' msg]);
            %unit 9b, round 2: the class's own summary line says TRIAL
            if strcmp(localMode(),'trial')
                fprintf(['TestGammaDifftrtRenewalBattery SUMMARY: TRIAL RUN (%s=1). Whatever the ' ...
                    'results above say, this is NOT a renewal pass.\n'],PsyRATRenewalBattery.TrialEnv);
            end
        end
    end

    methods (TestMethodSetup)
        function sayTrialEveryTest(t)
            %Unit 9b, round 2: every test of a trial run says so, in the test
            %log and on the console.
            if strcmp(localMode(),'trial')
                msg = sprintf(['TRIAL RUN (%s=1): this test is not part of a renewal ' ...
                    'pass.'],PsyRATRenewalBattery.TrialEnv);
                t.log(matlab.unittest.Verbosity.Terse,msg);
                fprintf('%s\n',msg);
            end
        end

        function recordTestSession(t)
            %The state each test must leave as it found it, recorded after
            %PsyRATTestBase's setup.
            t.SessionAtTest = PsyRATSessionGuard.snapshot();
        end

        function clearRecordDir(t)
            name = 'PSYRAT_GAMMA_DIFFTRT_RECORD_DIR';
            old = getenv(name);
            t.addTeardown(@() setenv(name,old));
            setenv(name,'');
        end
    end

    methods (Test)

        function testThePinFilesExist(t)
            %Fails, with the instruction, until the battery has been pinned.
            folder = PsyRATRenewalBattery.pinFolder();
            fprintf('Renewal battery pin folder: %s\n',folder);
            names = [PsyRATRenewalBattery.pinFileNames() {'battery_manifest.txt'}];
            for k = 1:numel(names)
                t.verifyTrue(isfile(fullfile(folder,names{k})),sprintf(['%s is absent from ' ...
                    'the pin folder %s. Run tests/fixtures/gamma_difftrt_renewal/' ...
                    'generate_renewal_battery.m (see its header) at the freeze, and commit ' ...
                    'what it writes.'],names{k},folder));
            end
        end

        function testTheBatteryIsTheBatteryOfItsManifest(t)
            %The battery's own code and every pin, against the self-manifest.
            file = PsyRATRenewalBattery.manifestFile();
            t.assertTrue(isfile(file),sprintf(['The self-manifest %s is absent; run ' ...
                'generate_renewal_battery at the freeze.'],file));
            hex = PsyRATRenewalBattery.sha256File(file);
            fprintf('Renewal battery manifest SHA-256 (compare with the freeze record): %s\n',hex);
            %Unit 9b (external review u09, finding 7): a RENEWAL PASS names the
            %freeze record's manifest hash and reads the committed pins; a
            %pre-freeze TRIAL (PSYRAT_RENEWAL_TRIAL=1) says that it is not one.
            expected = getenv(PsyRATRenewalBattery.ManifestHashEnv);
            [mode,why] = PsyRATRenewalBattery.renewalMode( ...
                getenv(PsyRATRenewalBattery.TrialEnv),expected, ...
                getenv(PsyRATRenewalBattery.PinDirEnv));
            switch mode
                case 'trial'
                    fprintf(['TRIAL RUN (%s=1): the manifest is not compared with a freeze ' ...
                        'record; this is NOT a renewal pass.\n'],PsyRATRenewalBattery.TrialEnv);
                case 'renewal'
                    t.verifyEqual(hex,lower(expected), ...
                        'The self-manifest is not the one the freeze record names.');
                otherwise
                    t.verifyFail(why);
            end
            recorded = PsyRATRenewalBattery.readManifest(file);
            now = PsyRATRenewalBattery.manifestRows(PsyRATRenewalBattery.pinFolder());
            [differ,missing,extra] = PsyRATRenewalBattery.compareManifest(recorded,now);
            t.verifyEmpty(differ,['Changed since the manifest was written: ' ...
                strjoin(reshape(differ,1,[]),', ')]);
            t.verifyEmpty(missing,['Not in the manifest: ' strjoin(reshape(missing,1,[]),', ')]);
            t.verifyEmpty(extra,['In the manifest, no longer expected: ' ...
                strjoin(reshape(extra,1,[]),', ')]);
        end

        function testEveryOutputEqualsItsPinnedDigest(t)
            %The battery itself: every entry recomputed and compared exactly.
            pinned = PsyRATRenewalBattery.pinnedFile();
            t.assertTrue(isfile(pinned),sprintf(['The renewal battery is not pinned (%s ' ...
                'absent); this test cannot pass until generate_renewal_battery has been run.'], ...
                pinned));
            [P,meta] = PsyRATRenewalBattery.readPinned(pinned);
            t.assertGreaterThan(size(P,1),0,'The pinned file holds no entry.');
            t.verifyTrue(any(contains(meta,sprintf('schema %d',PsyRATRenewalBattery.Schema))), ...
                'The pinned file was written for another schema of the battery.');

            scratch = t.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
            E = PsyRATRenewalBattery.compute('saved',PsyRATRenewalBattery.pinFolder(),scratch);

            %Name for name: no entry dropped, none added.
            t.verifyEqual(sort(E(:,1)),sort(P(:,1)), ...
                'The recomputed entries are not the pinned entries.');
            [found,where] = ismember(E(:,1),P(:,1));
            for k = 1:size(E,1)
                if ~found(k)
                    continue
                end
                t.verifyEqual(E{k,2},P{where(k),2},sprintf(['Battery entry %s differs from ' ...
                    'its pin: the closure change alters this output, so the certificate may ' ...
                    'not be re-issued without the validation the change voids (Ruling 3).'], ...
                    E{k,1}));
            end
        end

        function testThePinnedBatteryHoldsEveryDefinedEntry(t)
            %Every entry the definition names is pinned (the definition's
            %kinds are tested in the unit suite).
            pinned = PsyRATRenewalBattery.pinnedFile();
            t.assertTrue(isfile(pinned),sprintf('The renewal battery is not pinned (%s absent).',pinned));
            P = PsyRATRenewalBattery.readPinned(pinned);
            names = PsyRATRenewalBattery.definitionEntryNames();
            absent = names(~ismember(names,P(:,1)));
            t.verifyEmpty(absent,['Defined but not pinned: ' strjoin(reshape(absent,1,[]),', ')]);
        end

        function testReissueIsRefusedOutsideTheCoveredFiles(t)
            %The re-issue rule (a reading of the orchestrating session of
            %2026-11-20, to be confirmed by the maintainer): a re-issue
            %through the battery is refused when a closure file outside the
            %covered list changed since the pins were written, whatever the
            %digests say.
            file = PsyRATRenewalBattery.closureFile();
            t.assertTrue(isfile(file),sprintf(['The pinned closure %s is absent; run ' ...
                'generate_renewal_battery at the freeze.'],file));
            pinned = PsyRATRenewalBattery.readClosure(file);
            t.assertNotEmpty(pinned,'The pinned closure holds no file.');
            %Unit 9b, round 2: closures are compared only when both
            %certificate sides of the installed code are complete.
            [cok,cwhy] = PsyRATRenewalBattery.certificatesComplete( ...
                psyrat_gamma_difftrt_certificate('fit_files'), ...
                psyrat_gamma_difftrt_certificate('summary'));
            t.assertTrue(cok,cwhy);
            installed = PsyRATRenewalBattery.closureTable();
            [changed,uncovered] = PsyRATRenewalBattery.reissueCheck(pinned,installed);
            t.verifyEmpty(uncovered,sprintf(['Re-issue refused: closure files outside ' ...
                'the battery''s covered list changed since the pins: %s. Their effect is ' ...
                'not observed by the battery, so they need the validation the change ' ...
                'voids (Ruling 3; specification section 10).'],strjoin(reshape(uncovered,1,[]),', ')));
            if ~isempty(changed)
                fprintf('Changed closure files, all covered by the battery: %s\n', ...
                    strjoin(reshape(changed,1,[]),', '));
            end
        end

        function testEmittedProgramsAreTheCommittedGoldens(t)
            %A cross-check that the emission half emits what the snapshot
            %test pins: the one-moderator programs of both analyses are the
            %committed golden file byte for byte (the two goldens are equal).
            golden = fullfile(t.projectRoot(),'tests','golden','stan', ...
                'dynrel_gamma_ls_diff_trt_onefacet.stan');
            fid = fopen(golden,'r');
            t.assertGreaterThan(fid,0,['Cannot open ' golden]);
            bytes = fread(fid,Inf,'*uint8')';
            fclose(fid);
            for analysis = [15 16]
                tbl = PsyRATRenewalBattery.inputTable(analysis,1,1);
                [~,emitted,~,errid] = PsyRATRenewalBattery.emit(tbl,analysis);
                t.assertEqual(errid,'PsyRAT:emitModelOnly');
                t.verifyEqual(PsyRATRenewalBattery.sha256Bytes(emitted), ...
                    PsyRATRenewalBattery.sha256Bytes(bytes), ...
                    sprintf('Analysis %d does not emit the golden program.',analysis));
            end
        end
    end
end

function mode = localMode()
%The run's mode from the environment (PsyRATRenewalBattery.renewalMode).
mode = PsyRATRenewalBattery.renewalMode(getenv(PsyRATRenewalBattery.TrialEnv), ...
    getenv(PsyRATRenewalBattery.ManifestHashEnv),getenv(PsyRATRenewalBattery.PinDirEnv));
end
