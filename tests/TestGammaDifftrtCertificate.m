classdef TestGammaDifftrtCertificate < PsyRATTestBase
    %TESTGAMMADIFFTRTCERTIFICATE Certificates, label table and label resolver of
    %the Gamma analyses 15/16 (unit 9).
    %
    % Files under test: subroutines/estimation/psyrat_gamma_difftrt_certificate.m,
    % psyrat_gamma_difftrt_label_table.m, psyrat_gamma_difftrt_qualification.m,
    % the certificate and sensitivity steps of psyrat_gamma_difftrt_finalize.m,
    % and the carriers psyrat_gamma_difftrt_lines.m and psyrat_startview_dynrel.m.
    % The authority is the release specification R4_SPEC_CONSOLIDATED.md
    % (revision of 2026-11-19), sections 3.4 and 3.5, and owner Ruling 3.
    %
    % NO CmdStan. Results are synthetic (tests/helpers/PsyRATGammaGateFixture:
    % real MatlabStan mcmc stores and the production capture records), made to
    % look like a shipped fit (localAsShippedFit), then given the run-time
    % record and the certificate by the REAL psyrat_gamma_difftrt_finalize.
    %
    % TEST SEAMS USED, all documented in the files under test, none editing a
    % repository file:
    %   - a TEST label table passed to the resolver (opts.label_table), so a
    %     label can be given to an analysis without editing the shipped table;
    %   - a COPIED closure root (opts.root of the certificate and the
    %     resolver), so that one byte of a copy can be changed;
    %   - a counting gate (opts.gate_fn), to count gate evaluations;
    %   - SHADOW functions written to a temporary folder put first on the
    %     path (a filled label table; a sensitivity or certificate step that
    %     fails), removed after the test.
    %
    % WHAT THESE TESTS DO NOT ESTABLISH. That the closure lists are complete
    % (they were built by reading the call graph; the profiler-trace
    % completeness test of specification section 15, item 6 is not in force);
    % that the CmdStan version is recorded by a real fit (it needs the
    % one-line capture addition of the unit-9 report; the fixtures plant it);
    % anything about a real fit or the click-through.
    %
    % ORDER (instruction of the orchestrating session of 2026-11-20, to be
    % confirmed by the maintainer): (1) merge unit 8b, (2) rebase the unit-9
    % branch, (3) apply unit09_existing_files.diff, (4) run this class. No
    % test here reads the renewal battery's pins; the battery itself is
    % tests/integration/TestGammaDifftrtRenewalBattery.m, run only when asked.
    %
    % PATH HYGIENE. Every change to the MATLAB path is undone after the test
    % by restoring the whole path as it was before the change (localAddPath,
    % localShadowFunction), registered BEFORE the change, so that an error
    % between the two leaks nothing. Only the roots of the two bundled
    % dependencies are added, never a genpath of bundled_dependents (which
    % would bring MatlabStan's Tests and Examples folders onto the path).
    %
    % SEVERAL TESTS NEED FILES THAT ARRIVE BY MERGE (unit 8b:
    % psyrat_gamma_difftrt_sensitivity.m and _sensitivity_table.m, both on the
    % summary side). Until they are present the installed summary certificate
    % is 'unavailable' and those tests fail with the missing file named. The
    % stale-record test needs the sensitivity-table hunk, and the two
    % carrier-hunk tests need the summary, caption, provenance and report
    % hunks of unit09_existing_files.diff.

    properties
        %Fixtures and gate records built once per run of the class (a handle,
        %never kept between runs).
        Store
        %The path, current folder, DefaultFigureVisible and open figures at class setup
        %(PsyRATSessionGuard); the class teardown requires all of them again.
        SessionAtSetup
        %The same at each test's setup; the test's teardown requires it again.
        SessionAtTest
    end

    methods (TestClassSetup)
        function createStore(t)
            t.Store = containers.Map('KeyType','char','ValueType','any');
        end

        function addBundledMatlabStanAndRecordSession(t)
            %The roots of both bundled dependencies (their run-time code; the
            %+mstan package resolves through MatlabStan's root): the
            %certificate hashes the copy MATLAB runs and needs every run-time
            %file of it to resolve. Then the session state is recorded, so
            %that the class-level and per-test checks compare with the state
            %these roots are part of.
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
    end

    methods (TestMethodTeardown)
        function testLeftTheSessionAsItFoundIt(t)
            %PER-TEST LEAK CHECK. Runs after the test's own teardowns (they
            %were registered during the test, so they run first) and before
            %PsyRATTestBase.teardownEnvironment, which would hide a path leak.
            %Figures the test opened are closed first (they are not a leak:
            %the base class closes them too); then the path, the current
            %folder and DefaultFigureVisible must be as at this test's setup.
            %A failure is reported against THIS test, by name, and the state
            %is restored.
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
            %LEAK CHECK. Every test undoes its path and folder changes in its
            %own teardown. If any change survived, this fails loudly, names
            %what differs, and then restores the state so that later classes
            %of the same session are not run under it.
            [leaked,msg] = PsyRATSessionGuard.compare(t.SessionAtSetup);
            if leaked
                PsyRATSessionGuard.restore(t.SessionAtSetup);
            end
            t.verifyFalse(leaked,['TestGammaDifftrtCertificate left the session changed: ' msg]);
        end
    end

    methods (TestMethodSetup)
        function recordTestSession(t)
            %The state each test must leave as it found it (path, current
            %folder, DefaultFigureVisible, open figures), recorded after
            %PsyRATTestBase's setup (base-class setup methods run first).
            t.SessionAtTest = PsyRATSessionGuard.snapshot();
        end

        function clearRecordDir(t)
            name = 'PSYRAT_GAMMA_DIFFTRT_RECORD_DIR';
            old = getenv(name);
            t.addTeardown(@() setenv(name,old));
            setenv(name,'');
        end
    end

    % =====================================================================
    % The certificate
    % =====================================================================
    methods (Test)

        function testListsAreTheDocumentedClosure(t)
            E = psyrat_gamma_difftrt_certificate('lists');
            paths = {E.path};
            t.verifyEqual(numel(unique(paths)),numel(paths),'A path is listed twice.');
            t.verifyTrue(all(ismember({E.side},{'fit','summary','both'})));
            t.verifyTrue(all(ismember({E.kind},{'file','directory'})));
            side = @(p) E(strcmp(paths,p)).side;
            %Spec 3.5 and the header's rules
            t.verifyEqual(side('subroutines/estimation/psyrat_computevarcomp.m'),'fit');
            t.verifyEqual(side('subroutines/estimation/psyrat_computevarcompwarp.m'),'fit');
            t.verifyEqual(side('psyrat_run.m'),'fit');
            %the wrapper asks this file before it refits (G219)
            t.verifyTrue(any(strcmp(paths,'subroutines/estimation/psyrat_gamma_ssrho_norerun.m')));
            t.verifyEqual(side('subroutines/calculation/psyrat_dynrel_summary.m'),'both');
            t.verifyEqual(side('subroutines/estimation/psyrat_gamma_difftrt_policy.m'),'both');
            t.verifyEqual(side('subroutines/estimation/psyrat_gamma_difftrt_gate.m'),'both');
            t.verifyEqual(side('subroutines/estimation/psyrat_gamma_difftrt_certificate.m'),'both');
            t.verifyEqual(side('subroutines/estimation/psyrat_gamma_difftrt_qualification.m'),'summary');
            t.verifyEqual(side('subroutines/calculation/psyrat_gamma_difftrt_sensitivity.m'),'summary');
            t.verifyEqual(side('bundled_dependents/MatlabStan-2.15.1.0'),'fit');
            t.verifyEqual(side('bundled_dependents/MatlabProcessManager-0.5.1'),'fit');
            %m4: the summary's label helpers (certificate header, TWO LABEL
            %HELPERS) and the canonical serializer of the gate-input digest
            t.verifyEqual(side('subroutines/calculation/psyrat_dod_labels.m'),'both');
            t.verifyEqual(side('subroutines/tables/psyrat_d_occasion_notice.m'),'both');
            t.verifyFalse(any(strcmp(paths,'subroutines/calculation/psyrat_copula_labels.m')));
            t.verifyEqual(side('subroutines/importworkflow/psyrat_canonical_digest.m'),'both');
            %unit 9b: the compiler identity is read by a fit-side file
            t.verifyEqual(side('subroutines/estimation/psyrat_cmdstan_make_settings.m'),'fit');
            %outside both: the label table and every carrier (Spec 3.4)
            for p = localPresentationFiles()
                t.verifyFalse(any(strcmp(paths,p{1})),[p{1} ' must be outside the closure.']);
            end
            %every listed path exists in the repository, except the two files
            %unit 8b brings by merge (they make the summary side unavailable
            %until then, never silently shorter)
            root = t.projectRoot();
            pending = {'subroutines/calculation/psyrat_gamma_difftrt_sensitivity.m', ...
                'subroutines/calculation/psyrat_gamma_difftrt_sensitivity_table.m'};
            for k = 1:numel(E)
                full = fullfile(root,E(k).path);
                there = exist(full,'file') == 2 || exist(full,'dir') == 7;
                if ~ismember(E(k).path,pending)
                    t.verifyTrue(there,['Listed but absent: ' E(k).path]);
                end
            end
        end

        function testInstalledCertificatesAreCompleteReproducibleAndIndependentlyRecomputable(t)
            [C,timing] = psyrat_gamma_difftrt_certificate('summary');
            t.assertEqual(C.status,'complete',localJoin(C.reasons));
            t.verifyEqual(C.root_source,'installed');
            again = psyrat_gamma_difftrt_certificate('summary');
            t.verifyEqual(again.digest,C.digest,'Two hashings of the same code must agree.');
            %The digest is the SHA-256 of the manifest, recomputed here.
            t.verifyEqual(C.digest,localSha256Text(C.manifest));
            %Every file hash is what psyrat_hash_file gives for the file.
            root = t.projectRoot();
            for k = 1:numel(C.files)
                f = C.files(k);
                if strcmp(f.kind,'file')
                    t.verifyEqual(f.sha256,psyrat_hash_file(fullfile(root,f.path)),f.path);
                    t.verifyTrue(contains(C.manifest,sprintf('file\t%s\t%s\n',f.path,f.sha256)));
                end
            end
            %The fit side of a healthy result, and the cost of each side.
            REL = localHealthy(t,true);
            [F,ftiming] = psyrat_gamma_difftrt_certificate('fit',REL);
            t.assertEqual(F.status,'complete',localJoin(F.reasons));
            t.verifyEqual(F.digest,REL.out.gamma_difftrt_certificate.fit.digest, ...
                'The certificate finalize stored is the certificate of the installed code.');
            fprintf('Certificate cost on this machine: fit side %.3f s, summary side %.3f s.\n', ...
                ftiming.seconds,timing.seconds);
        end

        function testFitCertificateRecordsWhatIsNotAFile(t)
            REL = localHealthy(t,true);
            F = REL.out.gamma_difftrt_certificate.fit;
            t.assertEqual(F.status,'complete',localJoin(F.reasons));
            I = F.items;
            t.verifyEqual(I.engine,'cmdstan');
            t.verifyEqual(I.cmdstan_version,'2.38.0');
            t.verifyEqual(I.emitted_program_set,{localGoldenProgramHash(t)});
            t.verifyEqual(I.sampler_args{1}.adapt_delta,0.95);
            t.verifyEqual(I.policy.version,psyrat_gamma_difftrt_policy().version);
            t.verifyEqual(I.policy.sampler,psyrat_gamma_difftrt_policy().sampler);
            t.verifyTrue(I.qualification.sampler_matches_shipped);
            t.verifyEqual(I.priors_gamma,psyrat_default_priors().gamma);
            t.verifyEqual(I.matlabstan.patch_level,psyrat_dependentsversions().matlabstanpatch);
            t.verifyEqual(I.refit_as_applied.counts,[1000 2000]);
            %the items in the digest, in their fixed order; the build identity
            %ends with the make-settings hash the fixture's capture record
            %carries (unit 9b: localAsShippedFit plants repmat('c',1,64))
            t.verifyTrue(contains(F.manifest,sprintf(['item\tengine\tcmdstan\n' ...
                'item\tcmdstan_version\t2.38.0\n' ...
                'item\tcmdstan_build\tstanc_version=stanc3 v2.38.0;stancflags=<empty>;' ...
                'make_local=absent;stanc=%s;make_settings=%s\n' ...
                'item\temitted_program\t%s\n'],repmat('e',1,64),repmat('c',1,64), ...
                localGoldenProgramHash(t))),F.manifest);
            t.verifyEqual(I.draws_fingerprint{1},REL.out.draw_index{1}.fingerprint);
            t.verifyNotEmpty(F.files_digest);
            %An item that is unavailable makes the certificate unavailable.
            R = REL;
            R.out.sampler_diag{1}.args_echo.stan_version = {'2.38.0','2.38.0','2.37.0','2.38.0'};
            G = psyrat_gamma_difftrt_certificate('fit',R);
            t.verifyEqual(G.status,'unavailable');
            t.verifyEmpty(G.digest);
            t.verifyTrue(any(strcmp(G.reasons,'cmdstan_version_unavailable:stratum1')));
            R = REL;
            R.out.conv.data{1}{1,8} = rmfield(R.out.conv.data{1}{1,8},'model_source_hash');
            G = psyrat_gamma_difftrt_certificate('fit',R);
            t.verifyTrue(any(strcmp(G.reasons,'emitted_program_unavailable:stratum1')));
            R = REL;
            R.engine = 'stan_native';
            G = psyrat_gamma_difftrt_certificate('fit',R);
            t.verifyTrue(any(strcmp(G.reasons,'engine_not_cmdstan:stan_native')));
        end

        function testMissingClosureFileMakesTheCertificateUnavailable(t)
            root = localFreshRoot(t);
            ok = psyrat_gamma_difftrt_certificate('summary',struct('root',root));
            t.assertEqual(ok.status,'complete',['Control: ' localJoin(ok.reasons)]);
            t.verifyEqual(ok.root_source,'test_override');
            gone = 'subroutines/calculation/psyrat_gamma_difftrt_contrast.m';
            delete(fullfile(root,gone));
            C = psyrat_gamma_difftrt_certificate('summary',struct('root',root));
            t.verifyEqual(C.status,'unavailable');
            t.verifyEmpty(C.digest,'An incomplete certificate has no digest.');
            t.verifyTrue(any(strcmp(C.reasons,['file_missing:' gone])));
            F = psyrat_gamma_difftrt_certificate('fit',localHealthy(t,true),struct('root',root));
            t.verifyEqual(F.status,'unavailable','The file is on both sides.');
            %a missing directory
            rmdir(fullfile(root,'bundled_dependents','MatlabProcessManager-0.5.1'),'s');
            F = psyrat_gamma_difftrt_certificate('fit',localHealthy(t,true),struct('root',root));
            t.verifyTrue(any(strcmp(F.reasons, ...
                'directory_missing:bundled_dependents/MatlabProcessManager-0.5.1')));
            %and the resolver withholds the label
            REL = localHealthy(t,true);
            L = psyrat_gamma_difftrt_qualification(REL,[],struct('root',root, ...
                'label_table',localTestTable(REL,'supported','supported')));
            t.verifyEqual(L.analysis15.label,'development_only');
            t.verifyTrue(any(strcmp(L.analysis15.reasons,'summary_certificate_unavailable')));
        end

        function testDirectoryIsHashedAsItsSortedMemberList(t)
            root = localFreshRoot(t);
            REL = localHealthy(t,true);
            base = psyrat_gamma_difftrt_certificate('fit',REL,struct('root',root));
            t.assertEqual(base.status,'complete',localJoin(base.reasons));
            dirpath = fullfile(root,'bundled_dependents','MatlabStan-2.15.1.0');
            %a hidden file (an operating system's or an editor's) changes nothing
            localWrite(fullfile(dirpath,'.DS_Store'),'x');
            same = psyrat_gamma_difftrt_certificate('fit',REL,struct('root',root));
            t.verifyEqual(same.digest,base.digest);
            %one byte of a member changes the directory and the fit digest
            localFlipByte(fullfile(dirpath,'StanFit.m'));
            changed = psyrat_gamma_difftrt_certificate('fit',REL,struct('root',root));
            t.verifyNotEqual(changed.digest,base.digest);
            %a visible file added to the directory changes it too
            root2 = localFreshRoot(t);
            localWrite(fullfile(root2,'bundled_dependents','MatlabStan-2.15.1.0','extra.m'),'%');
            added = psyrat_gamma_difftrt_certificate('fit',REL,struct('root',root2));
            t.verifyNotEqual(added.digest,base.digest);
            %members are recorded in sorted order
            d = base.files(strcmp({base.files.path},'bundled_dependents/MatlabStan-2.15.1.0'));
            t.verifyEqual({d.members.path},sort({d.members.path}));
            t.verifyFalse(any(startsWith({d.members.path},'.')));
        end

        function testUnknownOptionIsRefusedByName(t)
            C = psyrat_gamma_difftrt_certificate('summary',struct('rooot','x'));
            t.verifyEqual(C.status,'unavailable');
            t.verifyTrue(any(strcmp(C.reasons,'bad_option:rooot')));
            C = psyrat_gamma_difftrt_certificate('nonsense');
            t.verifyEqual(C.status,'unavailable');
        end
    end

    % =====================================================================
    % Finalize
    % =====================================================================
    methods (Test)

        function testFinalizeStoresTheCertificateAndTheSensitivityRecords(t)
            REL = localHealthy(t,true);
            t.assertTrue(isfield(REL.out,'gamma_difftrt_certificate'));
            C = REL.out.gamma_difftrt_certificate;
            t.verifyEqual(C.schema,1);
            t.verifyEqual(C.kind,'psyrat_gamma_difftrt_certificate_record');
            t.verifyEmpty(C.errors,localJoin(C.errors));
            t.verifyEqual(C.fit.status,'complete',localJoin(C.fit.reasons));
            t.verifyEqual(C.summary_at_fit.status,'complete',localJoin(C.summary_at_fit.reasons));
            %the digest of the gate's non-draw inputs, recomputable from REL
            t.verifyEqual(C.gate_inputs.status,'complete',localJoin(C.gate_inputs.reasons));
            again = psyrat_gamma_difftrt_certificate('gate_inputs',REL);
            t.verifyEqual(again.digest,C.gate_inputs.digest);
            %the label is not stored, and the target stamp is untouched
            t.verifyFalse(isfield(REL.out,'gamma_difftrt_label'));
            t.verifyEqual(REL.out.gamma_difftrt_target.version,2);
            t.verifyFalse(isfield(REL.out.gamma_difftrt_target,'maturity'));
            %one sensitivity record per stratum, carrying the summary digest
            S = REL.out.gamma_difftrt_sensitivity;
            t.assertTrue(iscell(S));
            t.verifyNumElements(S,numel(REL.out.labels));
            for s = 1:numel(S)
                t.verifyEqual(S{s}.stratum,s);
                t.verifyEqual(S{s}.summary_closure_hash,C.summary_at_fit.digest);
            end
        end

        function testFinalizeSurvivesAFailingSensitivityStep(t)
            raw = localRaw(t,true);
            G = localGate(t,true);
            good = localFinalize(raw,G);
            [~,unshadow] = localShadowFunction(t,'psyrat_gamma_difftrt_sensitivity', ...
                ['function varargout = psyrat_gamma_difftrt_sensitivity(varargin)' newline ...
                'error(''TestGammaDifftrtCertificate:planted'',''Planted failure.'');' newline 'end' newline]);
            bad = localFinalize(raw,G);
            %the real sensitivity engine again (the table below calls it)
            unshadow();
            t.assertEqual(which('psyrat_gamma_difftrt_sensitivity'), ...
                fullfile(t.projectRoot(),'subroutines','calculation','psyrat_gamma_difftrt_sensitivity.m'), ...
                'Control: the real sensitivity engine is back.');
            t.verifyEqual(bad.out.gamma_difftrt_sensitivity,{});
            t.verifyTrue(any(strcmp(bad.out.gamma_difftrt_certificate.errors, ...
                'sensitivity:TestGammaDifftrtCertificate:planted')));
            t.verifyEqual(bad.out.gamma_difftrt_certificate.fit.digest, ...
                good.out.gamma_difftrt_certificate.fit.digest,'The certificate step still ran.');
            t.verifyTrue(isequaln(bad.out.conv.gamma_difftrt_qualification, ...
                good.out.conv.gamma_difftrt_qualification),'The qualification is unchanged.');
            %a table without a record is never a completed analysis
            T = psyrat_gamma_difftrt_sensitivity_table(bad,1,[],[]);
            t.verifyEqual(T.status,'record_missing');
            t.verifyFalse(T.complete);
        end

        function testFinalizeSurvivesAFailingCertificateStep(t)
            raw = localRaw(t,true);
            G = localGate(t,true);
            good = localFinalize(raw,G);
            [~,unshadow] = localShadowFunction(t,'psyrat_gamma_difftrt_certificate', ...
                ['function varargout = psyrat_gamma_difftrt_certificate(varargin)' newline ...
                'error(''TestGammaDifftrtCertificate:planted'',''Planted failure.'');' newline 'end' newline]);
            bad = localFinalize(raw,G);
            %the real certificate again (the resolver below calls it)
            unshadow();
            t.assertEqual(which('psyrat_gamma_difftrt_certificate'), ...
                fullfile(t.projectRoot(),'subroutines','estimation','psyrat_gamma_difftrt_certificate.m'), ...
                'Control: the real certificate is back.');
            C = bad.out.gamma_difftrt_certificate;
            t.verifyTrue(any(strcmp(C.errors,'certificate:TestGammaDifftrtCertificate:planted')));
            t.verifyEmpty(C.fit);
            t.verifyTrue(isequaln(bad.out.conv.gamma_difftrt_qualification, ...
                good.out.conv.gamma_difftrt_qualification));
            %the sensitivity records are still made, marked "not certified"
            S = bad.out.gamma_difftrt_sensitivity;
            t.verifyNumElements(S,numel(bad.out.labels));
            t.verifyEmpty(S{1}.summary_closure_hash);
            %and the resolver shows Development-only with the reason
            L = psyrat_gamma_difftrt_qualification(bad,[],struct('label_table', ...
                localTestTable(good,'supported','supported')));
            t.verifyEqual(L.analysis15.label,'development_only');
            t.verifyTrue(any(strcmp(L.analysis15.reasons,'fit_certificate_missing')));
        end
    end

    % =====================================================================
    % The resolver
    % =====================================================================
    methods (Test)

        function testShippedTableHasNoMaturityLabels(t)
            %A PIN OF THE FREEZE STATE (Spec 3.4; Spec 13, item 13). It must be
            %edited, deliberately, in the commit that fills the table.
            T = psyrat_gamma_difftrt_label_table();
            for name = {'analysis15','analysis16'}
                e = T.(name{1});
                t.verifyEmpty(e.label);
                t.verifyEmpty(e.text);
                t.verifyEmpty(e.validated_fit_digest);
                t.verifyEmpty(e.validated_summary_digest);
                for f = fieldnames(e.region)'
                    t.verifyEmpty(e.region.(f{1}),f{1});
                end
            end
            L = psyrat_gamma_difftrt_qualification(localHealthy(t,true));
            t.verifyEmpty(L.analysis15.label);
            t.verifyEmpty(L.analysis16.label);
            t.verifyEqual(L.analysis15.status,'not_assigned');
            t.verifyEmpty(L.analysis15.reasons);
            t.verifyEqual(L.table_source,'shipped');
            t.verifyEmpty(L.test_seams);
        end

        function testLegacyResultLoadsSummarizesWithoutMaturityLabel(t)
            %A result saved before these changes: no run-time record, no
            %certificate record, no sensitivity record.
            legacy = PsyRATGammaGateFixture.build('Subject',true);
            t.assertFalse(isfield(legacy.out,'gamma_difftrt_certificate'));
            file = [tempname '.mat'];
            t.addTeardown(@() localDelete(file));
            psyrat_data = struct('rel',legacy);
            save(file,'psyrat_data');
            loaded = load(file,'psyrat_data');
            REL = loaded.psyrat_data.rel;
            s = psyrat_dynrel_summary(REL,'ngrid',3);
            lines = psyrat_gamma_difftrt_lines(s,true);
            t.verifyEqual(lines{1},localExpectedFirstLine());
            L = psyrat_gamma_difftrt_qualification(REL);
            t.verifyEmpty(L.analysis16.label);
            t.verifyEmpty(L.analysis16.reasons);
            %even with a table that names a label, a legacy result does not
            %inherit it (Spec 3.4, "Legacy and non-validated results")
            [fn,counter] = localCountingGate(localGate(t,true));
            L = psyrat_gamma_difftrt_qualification(REL,[],struct('gate_fn',fn, ...
                'label_table',localTestTable(localHealthy(t,true),'supported','supported')));
            for name = {'analysis15','analysis16'}
                A = L.(name{1});
                t.verifyEqual(A.label,'development_only',name{1});
                t.verifyTrue(any(strcmp(A.reasons,'qualification_record_missing')),name{1});
                t.verifyTrue(any(strcmp(A.reasons,'fit_certificate_missing')),name{1});
            end
            t.verifyEqual(counter('n'),0,'No gate evaluation for a result without provenance.');
            %an older schema of either record
            R = localHealthy(t,true);
            R.out.gamma_difftrt_certificate.schema = 0;
            L = psyrat_gamma_difftrt_qualification(R,[],struct('label_table', ...
                localTestTable(localHealthy(t,true),'supported','supported')));
            t.verifyTrue(any(strcmp(L.analysis15.reasons,'fit_certificate_schema_unsupported')));
            R = localHealthy(t,true);
            R.out.conv.gamma_difftrt_qualification.schema = 2;
            L = psyrat_gamma_difftrt_qualification(R,[],struct('label_table', ...
                localTestTable(localHealthy(t,true),'supported','supported')));
            t.verifyTrue(any(strcmp(L.analysis15.reasons,'qualification_record_missing')));
        end

        function testHealthyResultShowsTheTestTableLabel(t)
            REL = localHealthy(t,true);
            T = localTestTable(REL,'supported','experimental');
            [fn,counter] = localCountingGate(localGate(t,true));
            L = psyrat_gamma_difftrt_qualification(REL,[],struct('label_table',T,'gate_fn',fn));
            t.verifyEqual(L.analysis15.label,'supported',localJoin(L.analysis15.reasons));
            t.verifyEqual(L.analysis15.status,'validated_label');
            t.verifyEqual(L.analysis15.text,'TEST LINE analysis15');
            t.verifyEqual(L.analysis16.label,'experimental',localJoin(L.analysis16.reasons));
            t.verifyEqual(L.analysis16.text,'TEST LINE analysis16');
            t.verifyEqual(L.analysis16.numerically_qualified,true);
            t.verifyEqual(L.analysis16.qualification_source,'stored_fit_verdict');
            t.verifyEqual(L.analysis16.refitted,false);
            t.verifyEqual(L.gate_calls,0);
            t.verifyEqual(counter('n'),0,'The stored verdict is reused at the default selection.');
            t.verifyEqual(L.table_source,'test_override');
            t.verifyTrue(all(ismember({'label_table','gate_fn'},L.test_seams)));
            t.verifyEqual(L.certificates.summary_changed_since_fit,false);
            %an analysis-15 result has no analysis 16
            R15 = localHealthy(t,false);
            L = psyrat_gamma_difftrt_qualification(R15,[],struct('label_table', ...
                localTestTable(R15,'supported','supported')));
            t.verifyEqual(L.analysis15.label,'supported',localJoin(L.analysis15.reasons));
            t.verifyFalse(L.analysis16.applicable);
            t.verifyEqual(L.analysis16.status,'not_applicable');
        end

        function testOneByteInACalculatorWithdrawsTheLabel(t)
            REL = localHealthy(t,true);
            T = localTestTable(REL,'supported','supported');
            root = localFreshRoot(t);
            control = psyrat_gamma_difftrt_qualification(REL,[],struct('label_table',T,'root',root));
            t.assertEqual(control.analysis15.label,'supported', ...
                ['Control on the unmodified copy: ' localJoin(control.analysis15.reasons)]);
            localFlipByte(fullfile(root,'subroutines','calculation','psyrat_gamma_difftrt_metrics.m'));
            L = psyrat_gamma_difftrt_qualification(REL,[],struct('label_table',T,'root',root));
            for name = {'analysis15','analysis16'}
                A = L.(name{1});
                t.verifyEqual(A.label,'development_only',name{1});
                t.verifyTrue(any(strcmp(A.reasons,'summary_certificate_not_validated')),name{1});
                t.verifyFalse(any(strcmp(A.reasons,'fit_certificate_not_validated')),name{1});
            end
            t.verifyEqual(L.certificates.summary_changed_since_fit,true);
            t.verifyEqual(L.gate_calls,0);
        end

        function testOneByteInThePolicyWithdrawsTheLabelOnBothSides(t)
            REL = localHealthy(t,true);
            T = localTestTable(REL,'supported','supported');
            root = localFreshRoot(t);
            localFlipByte(fullfile(root,'subroutines','estimation','psyrat_gamma_difftrt_policy.m'));
            %viewed under the edited policy
            L = psyrat_gamma_difftrt_qualification(REL,[],struct('label_table',T,'root',root));
            t.verifyTrue(any(strcmp(L.analysis15.reasons,'summary_certificate_not_validated')));
            %fitted under the edited policy
            R = REL;
            R.out.gamma_difftrt_certificate = psyrat_gamma_difftrt_certificate('record',REL, ...
                struct('root',root));
            t.verifyNotEqual(R.out.gamma_difftrt_certificate.fit.digest,T.analysis15.validated_fit_digest);
            L = psyrat_gamma_difftrt_qualification(R,[],struct('label_table',T,'root',root));
            for name = {'analysis15','analysis16'}
                A = L.(name{1});
                t.verifyEqual(A.label,'development_only',name{1});
                t.verifyTrue(any(strcmp(A.reasons,'fit_certificate_not_validated')),name{1});
            end
            %Both analyses fail a check that needs no hashing, so the
            %installed code is not hashed (step 2 of the resolver) and no
            %installed-code reason is reported; the summary side's edit was
            %shown on the first call above.
            t.verifyFalse(L.certificates.checked,'Nothing is hashed for this result.');
            t.verifyFalse(any(strcmp(L.analysis15.reasons,'summary_certificate_not_validated')));
        end

        function testOneByteOnTheBuilderSideWithdrawsTheLabelOfANewFit(t)
            %A result fitted after an edit to the builder (Spec 8.1, "Stale
            %qualification"): its stored fit certificate is not the validated one.
            REL = localHealthy(t,true);
            T = localTestTable(REL,'supported','supported');
            %Control: a record made from an UNMODIFIED copy has the validated
            %digest; it is refused only as a test-tree certificate.
            root = localFreshRoot(t);
            R = REL;
            R.out.gamma_difftrt_certificate = psyrat_gamma_difftrt_certificate('record',REL, ...
                struct('root',root));
            t.assertEqual(R.out.gamma_difftrt_certificate.fit.digest,T.analysis15.validated_fit_digest);
            L = psyrat_gamma_difftrt_qualification(R,[],struct('label_table',T));
            t.verifyEqual(L.analysis15.reasons,{'fit_certificate_test_override'});
            for target = {{'subroutines','estimation','psyrat_gamma_trt_cellcoord.m'}, ...
                    {'subroutines','estimation','psyrat_computevarcomp.m'}, ...
                    {'bundled_dependents','MatlabStan-2.15.1.0','StanModel.m'}}
                root = localFreshRoot(t);
                localFlipByte(fullfile(root,target{1}{:}));
                R = REL;
                R.out.gamma_difftrt_certificate = psyrat_gamma_difftrt_certificate('record',REL, ...
                    struct('root',root));
                L = psyrat_gamma_difftrt_qualification(R,[],struct('label_table',T));
                what = strjoin(target{1},'/');
                t.verifyNotEqual(R.out.gamma_difftrt_certificate.fit.digest, ...
                    T.analysis15.validated_fit_digest,what);
                t.verifyEqual(L.analysis15.label,'development_only',what);
                t.verifyEqual(sort(L.analysis15.reasons), ...
                    sort({'fit_certificate_not_validated','fit_certificate_test_override'}),what);
                t.verifyEqual(sort(L.analysis16.reasons), ...
                    sort({'fit_certificate_not_validated','fit_certificate_test_override'}),what);
            end
        end

        function testFailedGateAtTheDisplayedSelectionIsUnqualified(t)
            REL = localHealthy(t,true);
            T = localTestTable(REL,'supported','supported');
            Gfail = localFailedGate(localGate(t,true),'both');
            %(a) the stored fit-time verdict failed, viewed at the default selection
            R = localFinalize(localRaw(t,true),Gfail,'Category','allowed');
            L = psyrat_gamma_difftrt_qualification(R,[],struct('label_table',T));
            for name = {'analysis15','analysis16'}
                A = L.(name{1});
                t.verifyEqual(A.label,'development_only',name{1});
                t.verifyEqual(A.status,'unqualified',name{1});
                t.verifyEqual(A.numerically_qualified,false,name{1});
                t.verifyEqual(A.qualification_source,'stored_fit_verdict',name{1});
                t.verifyTrue(any(strcmp(A.reasons,'gate_not_passed_for_selection')),name{1});
                t.verifyTrue(any(strcmp(A.reasons,'mcse_rel_mean_high')),name{1});
            end
            t.verifyEqual(L.gate_calls,0);
            %(b) a passing fit-time verdict, a selection where the gate fails
            [fn,counter] = localCountingGate(Gfail);
            L = psyrat_gamma_difftrt_qualification(REL,struct('CI',0.90), ...
                struct('label_table',T,'gate_fn',fn));
            t.verifyEqual(counter('n'),1);
            t.verifyEqual(L.gate_calls,1);
            t.verifyEqual(L.analysis16.status,'unqualified');
            t.verifyEqual(L.analysis16.qualification_source,'gate_evaluated');
            %(c) the same selection, gate passing: the label is shown
            [fn,counter] = localCountingGate(localGate(t,true));
            L = psyrat_gamma_difftrt_qualification(REL,struct('CI',0.90), ...
                struct('label_table',T,'gate_fn',fn));
            t.verifyEqual(counter('n'),1,'One evaluation is shared by both analyses.');
            t.verifyEqual(L.analysis15.label,'supported');
            t.verifyEqual(L.analysis16.label,'supported');
            %(d) without permission to evaluate, the verdict is unknown
            L = psyrat_gamma_difftrt_qualification(REL,struct('CI',0.90), ...
                struct('label_table',T,'allow_gate',false));
            t.verifyEqual(L.analysis16.label,'development_only');
            t.verifyEqual(L.analysis16.reasons,{'gate_not_evaluated_for_selection'});
            t.verifyEmpty(L.analysis16.numerically_qualified);
        end

        function testRunTimePreclusionsWithdrawTheLabel(t)
            %A development-only input, a non-default prior, a non-shipped
            %sampler argument (Spec 3.4; engineering default).
            T = localTestTable(localHealthy(t,true),'supported','supported');
            G = localGate(t,true);
            cases = {'fixed centers','development_only_input:fixed_centers'; ...
                     'tail scale','user_supplied_priors'; ...
                     'adapt_delta','sampler_setting_not_shipped'};
            for k = 1:size(cases,1)
                raw = localRaw(t,true);
                extra = {};
                switch cases{k,1}
                    case 'fixed centers'
                        extra = {'FixedCenters',true};
                    case 'tail scale'
                        raw.priors.gamma.dynamic_trt_tail_scale = ...
                            2 * raw.priors.gamma.dynamic_trt_tail_scale;
                    case 'adapt_delta'
                        raw.out.sampler_diag{1}.args.adapt_delta = 0.90;
                end
                R = localFinalize(raw,G,extra{:});
                [fn,counter] = localCountingGate(G);
                L = psyrat_gamma_difftrt_qualification(R,[],struct('label_table',T,'gate_fn',fn));
                for name = {'analysis15','analysis16'}
                    A = L.(name{1});
                    t.verifyEqual(A.label,'development_only',[cases{k,1} ' ' name{1}]);
                    t.verifyTrue(any(strcmp(A.reasons,['label_precluded:' cases{k,2}])), ...
                        [cases{k,1} ': ' localJoin(A.reasons)]);
                end
                t.verifyEqual(counter('n'),0,cases{k,1});
                %numerically the fit is still qualified: the preclusion is about
                %provenance, not about the numbers
                t.verifyTrue(R.out.conv.gamma_difftrt_qualification.qualified,cases{k,1});
            end
        end

        function testMissingCaptureWithdrawsTheLabel(t)
            raw = localRaw(t,true);
            raw.out = rmfield(raw.out,{'sampler_diag','draw_index'});
            R = localFinalize(raw,localGate(t,true));
            t.verifyEqual(R.out.gamma_difftrt_certificate.fit.status,'unavailable');
            L = psyrat_gamma_difftrt_qualification(R,[],struct('label_table', ...
                localTestTable(localHealthy(t,true),'supported','supported')));
            A = L.analysis16;
            t.verifyEqual(A.label,'development_only');
            t.verifyTrue(any(strcmp(A.reasons,'fit_certificate_unavailable')),localJoin(A.reasons));
            t.verifyTrue(any(strcmp(A.reasons,'label_precluded:sampler_setting_not_shipped')));
            t.verifyEqual(L.gate_calls,0);
        end

        function testFitCertificateFromOtherCodeWithdrawsTheLabel(t)
            REL = localHealthy(t,true);
            T = localTestTable(REL,'supported','supported');
            R = REL;
            R.out.gamma_difftrt_certificate.fit.digest = repmat('a',1,64);
            L = psyrat_gamma_difftrt_qualification(R,[],struct('label_table',T));
            t.verifyEqual(L.analysis15.reasons,{'fit_certificate_not_validated'});
            t.verifyEqual(L.analysis16.reasons,{'fit_certificate_not_validated'});
            %a table that names a label but no digest shows Development-only
            T2 = T;
            T2.analysis15.validated_fit_digest = '';
            T2.analysis15.validated_summary_digest = '';
            L = psyrat_gamma_difftrt_qualification(REL,[],struct('label_table',T2));
            t.verifyTrue(any(strcmp(L.analysis15.reasons,'label_table_fit_digest_missing')));
            t.verifyTrue(any(strcmp(L.analysis15.reasons,'label_table_summary_digest_missing')));
            t.verifyEqual(L.analysis16.label,'supported','Analysis 16 keeps its own entry.');
        end

        function testSummaryChangedSinceFitReevaluatesTheGate(t)
            REL = localHealthy(t,true);
            T = localTestTable(REL,'supported','supported');
            R = REL;
            R.out.gamma_difftrt_certificate.summary_at_fit.digest = repmat('b',1,64);
            for sel = {[],struct('CI',0.90)}
                [fn,counter] = localCountingGate(localGate(t,true));
                L = psyrat_gamma_difftrt_qualification(R,sel{1},struct('label_table',T,'gate_fn',fn));
                t.verifyEqual(counter('n'),1,'The stored verdict may not be reused.');
                t.verifyEqual(L.analysis16.qualification_source,'gate_evaluated');
                t.verifyEqual(L.analysis16.label,'supported');
                t.verifyEqual(L.certificates.summary_changed_since_fit,true);
            end
            %control: the same summary code at fit and at view, default selection
            [fn,counter] = localCountingGate(localGate(t,true));
            psyrat_gamma_difftrt_qualification(REL,[],struct('label_table',T,'gate_fn',fn));
            t.verifyEqual(counter('n'),0);
            %a gate record computed elsewhere is not accepted (it carries no
            %fingerprint of the draws it was computed from)
            L = psyrat_gamma_difftrt_qualification(R,[],struct('label_table',T, ...
                'gate_record',localGate(t,true)));
            t.verifyEqual(L.analysis16.reasons,{'bad_option:gate_record'});
        end

        function testOutsideRegionNoticeAppearsExactlyWhenOutside(t)
            REL = localHealthy(t,true);
            d = REL.out.gamma_difftrt_design{1};
            t.assertTrue(isequal(d.available,true),'Fixture control: the design counts are stored.');
            inside = struct('participants',[1 5],'occasions',[2 3],'moderators',[1 2], ...
                'trials_per_cell',[1 400],'missing_cell_share',[0 0],'scores',[d.NOBS d.NOBS], ...
                'strata',[1 1]);
            T = localTestTable(REL,'supported','supported');
            T.analysis15.region = inside;
            T.analysis16.region = inside;
            T.analysis16.region.participants = [40 151];
            L = psyrat_gamma_difftrt_qualification(REL,[],struct('label_table',T));
            t.verifyEqual(L.analysis15.outside_region,false);
            t.verifyEmpty(L.analysis15.region_notice.entries);
            t.verifyEqual(L.analysis16.outside_region,true);
            e = L.analysis16.region_notice.entries;
            t.assertNumElements(e,1);
            t.verifyEqual(e.quantity,'participants');
            t.verifyEqual(e.value,d.NSUB);
            t.verifyEqual(L.analysis16.label,'supported','Outside the region keeps the label and adds a notice.');
            %bounds not set: not evaluated, no notice (pre-freeze review, C2:
            %and since that review such an entry is incomplete, so it shows
            %Development-only; testAnIncompleteLabelEntryIsDevelopmentOnly)
            Tn = localTestTable(REL,'supported','supported');
            Tn.analysis15.region = T.analysis15.region;
            Tn.analysis15.region.participants = [];
            Tn.analysis15.region.occasions = [];
            Tn.analysis15.region.moderators = [];
            Tn.analysis15.region.trials_per_cell = [];
            Tn.analysis15.region.missing_cell_share = [];
            Tn.analysis15.region.scores = [];
            Tn.analysis15.region.strata = [];
            L = psyrat_gamma_difftrt_qualification(REL,[],struct('label_table',Tn));
            t.verifyEmpty(L.analysis15.outside_region);
            t.verifyEqual(L.analysis15.region_notice.reason,'region_bounds_not_set');
            %the carrier prints the notice exactly when outside
            summ = struct('gamma_difftrt_target',REL.out.gamma_difftrt_target, ...
                'gamma_difftrt_label',psyrat_gamma_difftrt_qualification(REL,[], ...
                struct('label_table',T)));
            lines = psyrat_gamma_difftrt_lines(summ,true);
            t.verifyEqual(nnz(startsWith(lines,'Outside the tested region')),1);
            T.analysis16.region.participants = [1 5];
            summ.gamma_difftrt_label = psyrat_gamma_difftrt_qualification(REL,[], ...
                struct('label_table',T));
            lines = psyrat_gamma_difftrt_lines(summ,true);
            t.verifyEqual(nnz(startsWith(lines,'Outside the tested region')),0);
        end

        function testAnIncompleteLabelEntryIsDevelopmentOnly(t)
            %PRE-FREEZE REVIEW, C2. An entry above Development-only was honored
            %with an empty text, with no region bound (no notice of any kind)
            %and with an empty record. Now each missing part alone gives
            %Development-only with 'label_entry_incomplete:<part>', before
            %anything is hashed, and the carriers say why the table's label is
            %not shown. strata stays optional.
            %FAILS WITHOUT THE FIX: every incomplete variant below shows its
            %label ('experimental' or 'supported', status 'validated_label').
            REL = localHealthy(t,true);
            T = localTestTable(REL,'supported','experimental');
            t.assertEmpty(T.analysis16.region.strata,'premise: strata is left unset');
            L = psyrat_gamma_difftrt_qualification(REL,[],struct('label_table',T));
            t.assertEqual(L.analysis16.status,'validated_label', ...
                ['Control, the complete entry: ' localJoin(L.analysis16.reasons)]);
            t.assertEqual(L.analysis16.label,'experimental');
            noText = T;
            noText.analysis16.text = '';
            blankText = T;
            blankText.analysis16.text = '   ';
            noScores = T;
            noScores.analysis16.region.scores = [];
            noGrid = T;
            noGrid.analysis16.region.missing_cell_share = [];
            noRecord = T;
            noRecord.record = '';
            cases = {noText,'text'; blankText,'text'; noScores,'region.scores'; ...
                noGrid,'region.missing_cell_share'; noRecord,'record'};
            phrases = {'scope text','scope text','tested bounds for scores', ...
                'tested bounds for missing cell share','validation record'};
            for k = 1:size(cases,1)
                what = cases{k,2};
                [fn,counter] = localCountingGate(localGate(t,true));
                L = psyrat_gamma_difftrt_qualification(REL,[],struct('label_table',cases{k,1}, ...
                    'gate_fn',fn));
                A = L.analysis16;
                t.verifyEqual(A.label,'development_only',what);
                t.verifyEqual(A.status,'development_only',what);
                t.verifyEmpty(A.text,what);
                t.verifyEqual(A.reasons,{['label_entry_incomplete:' what]},what);
                t.verifyEqual(A.table_label,'experimental',what);
                t.verifyEqual(counter('n'),0,[what ': no gate for an incomplete entry']);
                %the carriers: the Development-only line and the reason
                summ = struct('gamma_difftrt_target',REL.out.gamma_difftrt_target, ...
                    'gamma_difftrt_label',L);
                lines = psyrat_gamma_difftrt_lines(summ,true);
                t.verifyEqual(lines{1},localExpectedFirstLine(),what);
                t.verifyTrue(any(strcmp(lines,['Not shown as Experimental: the label table is missing ' ...
                    phrases{k} '.'])),[what ': ' strjoin(lines,' | ')]);
            end
            %A filled entry must describe the complete grids used in validation.
            invalid = { 'missing_cell_share',[0 .10]; 'scores',[1 NaN]; ...
                'occasions',[3 2] };
            for k = 1:size(invalid,1)
                dim = invalid{k,1};
                malformed = T;
                malformed.analysis16.region.(dim) = invalid{k,2};
                L = psyrat_gamma_difftrt_qualification(REL,[],struct('label_table',malformed));
                t.verifyEqual(L.analysis16.label,'development_only',dim);
                t.verifyTrue(any(strcmp(L.analysis16.reasons,['region_bound_malformed:' dim])));
                t.verifyEqual(L.analysis15.status,'validated_label');
            end
            %With two analyses in one report, give the reason for the
            %secondary entry even when both resolved labels are Development-only.
            secondary = T;
            secondary.analysis15.text = '';
            R = psyrat_gamma_difftrt_qualification(REL,[],struct('label_table',secondary));
            summ.gamma_difftrt_label = R;
            lines = psyrat_gamma_difftrt_lines(summ,true);
            t.verifyTrue(any(contains(lines,'no maturity label assigned. Not shown as Supported: the label table is missing scope text.')));
            secondary.analysis16.region.scores = [];
            summ.gamma_difftrt_label = psyrat_gamma_difftrt_qualification(REL,[],struct('label_table',secondary));
            lines = psyrat_gamma_difftrt_lines(summ,true);
            t.verifyTrue(any(contains(lines,'no maturity label assigned. Not shown as Supported: the label table is missing scope text.')));
            t.verifyTrue(any(contains(lines,'Not shown as Experimental: the label table is missing tested bounds for scores.')));
            %a missing record withdraws both analyses, and nothing is hashed
            L = psyrat_gamma_difftrt_qualification(REL,[],struct('label_table',noRecord));
            t.verifyEqual(L.analysis15.reasons,{'label_entry_incomplete:record'});
            t.verifyFalse(L.certificates.checked,'an incomplete table needs no hashing');
            %a text alone missing withdraws only that analysis
            L = psyrat_gamma_difftrt_qualification(REL,[],struct('label_table',noText));
            t.verifyEqual(L.analysis15.status,'validated_label',localJoin(L.analysis15.reasons));
            %all missing parts are named, one reason each
            shipped = psyrat_gamma_difftrt_label_table();
            none = noRecord;
            none.analysis16.text = '';
            none.analysis16.region = shipped.analysis16.region;
            L = psyrat_gamma_difftrt_qualification(REL,[],struct('label_table',none));
            t.verifyEqual(L.analysis16.reasons,strcat('label_entry_incomplete:', ...
                {'text','record','region.participants','region.occasions','region.moderators', ...
                'region.trials_per_cell','region.missing_cell_share','region.scores'}));
            %the reason has words
            t.verifyEqual(psyrat_gamma_difftrt_gate_lines('code_words','label_entry_incomplete:text'), ...
                'the label table is missing scope text');
        end

        function testACompleteEntryPrintsItsTextAndRegionOnEveryCarrier(t)
            %PRE-FREEZE REVIEW, C2, C3 AND C8. A complete entry resolves to its
            %label, and every line set prints that entry's text line and its
            %tested-region notice: the estimand lines (also for the secondary
            %analysis-15 label of an analysis-16 result, C3), the 'evaluated'
            %qualification line (C8), and the viewer's main note (C8).
            %FAILS WITHOUT THE FIX: the analysis-15 line ends at its general
            %clause with neither 'TEST LINE analysis15' nor its notice; the
            %'evaluated' line has no text and no notice; the viewer's note has
            %no notice.
            REL = localHealthy(t,true);
            d = REL.out.gamma_difftrt_design{1};
            t.assertLessThan(d.NSUB,40,'premise: the fixture is outside [40 151] participants');
            T = localTestTable(REL,'experimental','supported');
            T.analysis15.region.participants = [40 151];
            T.analysis16.region.participants = [40 151];
            clause = psyrat_gamma_difftrt_lines('general_clause');
            %the estimand lines, from the stored verdict at the default selection
            L = psyrat_gamma_difftrt_qualification(REL,[],struct('label_table',T));
            t.assertEqual(L.analysis16.status,'validated_label',localJoin(L.analysis16.reasons));
            t.assertEqual(L.analysis15.status,'validated_label',localJoin(L.analysis15.reasons));
            t.assertEqual([L.analysis15.outside_region L.analysis16.outside_region],[true true]);
            summ = struct('gamma_difftrt_target',REL.out.gamma_difftrt_target,'gamma_difftrt_label',L);
            lines = psyrat_gamma_difftrt_lines(summ,true);
            t.verifyEqual(lines{1},['Supported Gamma dynamic two-facet difference: TEST LINE ' ...
                'analysis16 ' clause]);
            t.verifyEqual(nnz(strcmp(lines,'Outside the tested region of the validation: participants.')),1, ...
                strjoin(lines,' | '));
            t.verifyEqual(nnz(strcmp(lines,['Analysis-15 quantities of this result (group surface ' ...
                'and variance components): Experimental. TEST LINE analysis15 ' clause])),1, ...
                strjoin(lines,' | '));
            t.verifyEqual(nnz(strcmp(lines, ...
                'Outside the tested region of the validation of analysis 15: participants.')),1, ...
                strjoin(lines,' | '));
            %the line builder's service, which the other carriers use
            t.verifyEqual(psyrat_gamma_difftrt_lines('region_notice',L.analysis16), ...
                {'Outside the tested region of the validation: participants.'});
            same = T;
            same.analysis16.label = 'experimental';
            same.analysis16.region.participants = [1 40];
            sameLabel = psyrat_gamma_difftrt_qualification(REL,[],struct('label_table',same));
            t.assertFalse(sameLabel.analysis16.outside_region);
            t.verifyEmpty(psyrat_gamma_difftrt_lines('region_notice',sameLabel.analysis16));
            summ.gamma_difftrt_label = sameLabel;
            lines = psyrat_gamma_difftrt_lines(summ,true);
            t.verifyTrue(any(contains(lines,'Experimental. TEST LINE analysis15')));
            t.verifyTrue(any(contains(lines,'validation of analysis 15: participants.')));
            t.verifyError(@() psyrat_gamma_difftrt_lines('region_notice', ...
                rmfield(L.analysis16,'outside_region')),'psyrat:gammaDifftrt:regionUnreadable');
            inconsistent = L.analysis16;
            inconsistent.outside_region = false;
            t.verifyError(@() psyrat_gamma_difftrt_lines('region_notice',inconsistent), ...
                'psyrat:gammaDifftrt:regionUnreadable');
            %the 'evaluated' qualification line, after a gate evaluated on request
            sel = struct('CI',0.90);
            [fn,counter] = localCountingGate(localGate(t,true));
            Le = psyrat_gamma_difftrt_qualification(REL,sel,struct('label_table',T,'gate_fn',fn));
            t.assertEqual(counter('n'),1,'premise: the gate was evaluated');
            t.assertEqual(Le.analysis16.status,'validated_label',localJoin(Le.analysis16.reasons));
            Q = psyrat_gamma_difftrt_gate_lines('evaluated',REL,Le,sel,'view');
            t.verifyEqual(Q.lines{end},['Label for this selection: Supported (validated for this ' ...
                'selection). TEST LINE analysis16 ' clause ' Outside the tested region of the ' ...
                'validation: participants.']);
            %the viewer's main note, through a filled table shadowing the shipped one
            localShadowLabelTable(t,T);
            pd = struct('rel',REL,'ver','test','proc',struct('savename',REL.filename));
            psyrat_startview_dynrel('psyrat_prefs',psyrat_defaults(),'psyrat_data',pd);
            fig = findall(0,'Type','figure','Name','Dynamic Reliability: View Results');
            t.assertNumElements(fig,1);
            note = findobj(fig,'Tag','psyrat_dynrel_restriction_note');
            localPress(t,fig,'Plot reliability surface');
            t.verifyEqual(char(note.String),['Supported Gamma difference model: TEST LINE ' ...
                'analysis16 ' clause ' Outside the tested region of the validation: participants.']);
            t.verifyEqual(char(note.TooltipString),char(note.String));
            close(fig,'force');
        end

        function testLabelCurrentChecksTheInstalledFitSideUnderTheSwitch(t)
            %PRE-FREEZE REVIEW, A1. With the reading switch on, the full
            %resolver requires the installed fit side to be a validated one,
            %but 'label_current' checked only the result key, the installed
            %summary side and the binding digest, so a carrier that reuses a
            %label resolved earlier printed it after a fit-side edit. The edit
            %here is the one testTheMatlabStanThatRunsIsTheOneHashed uses: a
            %copy of the bundled MatlabStan (fit side only) first on the path,
            %one byte changed. Restoring the path makes the label current again.
            %FAILS WITHOUT THE FIX: 'label_current' stays true after the edit.
            REL = localHealthy(t,true);
            installed = psyrat_gamma_difftrt_certificate('fit_files');
            t.assertEqual(installed.status,'complete',localJoin(installed.reasons));
            T = localTestTable(REL,'supported','supported');
            T.require_installed_fit_side = true;
            T.analysis15.validated_fit_files_digest = installed.files_digest;
            T.analysis16.validated_fit_files_digest = installed.files_digest;
            L = psyrat_gamma_difftrt_qualification(REL,[],struct('label_table',T));
            t.assertEqual(L.analysis16.status,'validated_label',localJoin(L.analysis16.reasons));
            t.assertEqual(L.certificates.installed_fit_files_digest,installed.files_digest);
            t.assertEqual(psyrat_gamma_difftrt_qualification('label_current',L,REL),true, ...
                'Control: the label is current before the edit.');
            %a label resolved with the switch off, for the control below
            Toff = T;
            Toff.require_installed_fit_side = false;
            Loff = psyrat_gamma_difftrt_qualification(REL,[],struct('label_table',Toff));
            t.assertEqual(Loff.analysis16.status,'validated_label',localJoin(Loff.analysis16.reasons));
            t.assertEmpty(Loff.certificates.installed_fit_files_digest);
            %the edit after the fit
            copy = fullfile(tempname,'MatlabStan-2.15.1.0');
            t.addTeardown(@() localRemoveFolder(fileparts(copy)));
            mkdir(fileparts(copy));
            copyfile(fullfile(t.projectRoot(),'bundled_dependents','MatlabStan-2.15.1.0'),copy);
            restoreCopy = localAddPath(t,copy);
            localFlipByte(fullfile(copy,'StanFit.m'));
            t.assertNotEqual(psyrat_gamma_difftrt_certificate('fit_files').files_digest, ...
                installed.files_digest,'Fixture control: the fit side changed.');
            Cs = psyrat_gamma_difftrt_certificate('summary');
            t.assertEqual(Cs.digest,L.certificates.summary_digest, ...
                'Fixture control: the summary side did not change.');
            t.verifyEqual(psyrat_gamma_difftrt_qualification('label_current',L,REL),false, ...
                'A label resolved under the switch survived a fit-side edit.');
            t.verifyEqual(psyrat_gamma_difftrt_qualification('label_current',Loff,REL),true, ...
                'A label resolved with the switch off is not checked against the fit side.');
            %a label that cannot be compared is not current
            Lbad = L;
            Lbad.certificates = rmfield(L.certificates,'installed_fit_files_digest');
            t.verifyFalse(psyrat_gamma_difftrt_qualification('label_current',Lbad,REL));
            Lbad.certificates.installed_fit_files_digest = 7;
            t.verifyEqual(psyrat_gamma_difftrt_qualification('label_current',Lbad,REL),false);
            %the edit undone
            restoreCopy();
            t.verifyEqual(psyrat_gamma_difftrt_qualification('label_current',L,REL),true, ...
                'With the installed fit side restored, the label is current again.');
        end

        function testAnEvaluatedGateRespectsTheStoredRunRecord(t)
            %PRE-FREEZE REVIEW, A3. On a selection whose gate is evaluated on
            %request, the verdict read only the gate record and the stored
            %early check. A run record that says the result is not qualified
            %for a reason that holds at every selection (the final fit was not
            %categorized as passed; an error while finalize built the record)
            %was ignored there, so such a result could show a validated label.
            %FAILS WITHOUT THE FIX: both variants show 'supported' at CI 0.90.
            REL = localHealthy(t,true);
            T = localTestTable(REL,'supported','supported');
            sel = struct('CI',0.90);
            [fn,~] = localCountingGate(localGate(t,true));
            L = psyrat_gamma_difftrt_qualification(REL,sel,struct('label_table',T,'gate_fn',fn));
            t.assertEqual(L.analysis16.status,'validated_label', ...
                ['Control: ' localJoin(L.analysis16.reasons)]);
            t.assertEqual(L.analysis16.qualification_source,'gate_evaluated');
            %(a) the driving analysis's final fit was not categorized as passed
            R = REL;
            q = R.out.conv.gamma_difftrt_qualification;
            q.qualified = false;
            q.analysis16.qualified = false;
            q.analysis16.codes = [reshape(q.analysis16.codes,1,[]) {'final_fit_category_not_passed'}];
            R.out.conv.gamma_difftrt_qualification = q;
            [fn,counter] = localCountingGate(localGate(t,true));
            L = psyrat_gamma_difftrt_qualification(R,sel,struct('label_table',T,'gate_fn',fn));
            t.verifyEqual(counter('n'),1);
            t.verifyEqual(L.analysis16.label,'development_only');
            t.verifyEqual(L.analysis16.status,'unqualified');
            t.verifyEqual(L.analysis16.numerically_qualified,false);
            t.verifyTrue(any(strcmp(L.analysis16.reasons,'final_fit_category_not_passed')), ...
                localJoin(L.analysis16.reasons));
            %the code is the driving analysis's only (finalize); analysis 15 keeps its label
            t.verifyEqual(L.analysis15.status,'validated_label',localJoin(L.analysis15.reasons));
            %(b) an error recorded while finalize built the record
            R = REL;
            R.out.conv.gamma_difftrt_qualification.errors = {'finalize_error:gate_record:test'};
            [fn,~] = localCountingGate(localGate(t,true));
            L = psyrat_gamma_difftrt_qualification(R,sel,struct('label_table',T,'gate_fn',fn));
            for name = {'analysis15','analysis16'}
                A = L.(name{1});
                t.verifyEqual(A.status,'unqualified',name{1});
                t.verifyTrue(any(strcmp(A.reasons,'finalize_error')),[name{1} ': ' localJoin(A.reasons)]);
            end
            %An incomplete saved record may retain only the analysis-level error.
            q = REL.out.conv.gamma_difftrt_qualification;
            q.analysis16.codes = {'finalize_error'};
            R.out.conv.gamma_difftrt_qualification = rmfield(q,'errors');
            L = psyrat_gamma_difftrt_qualification(R,sel,struct('label_table',T,'gate_fn',fn));
            t.verifyEqual(L.analysis16.status,'unqualified');
            t.verifyTrue(any(strcmp(L.analysis16.reasons,'finalize_error')));
            q.errors = {};
            q.analysis16 = rmfield(q.analysis16,'codes');
            R.out.conv.gamma_difftrt_qualification = q;
            L = psyrat_gamma_difftrt_qualification(R,sel,struct('label_table',T,'gate_fn',fn));
            t.verifyEqual(L.analysis16.status,'unqualified');
            t.verifyEqual(L.analysis15.status,'validated_label');
        end

        function testAnalysesOfAnAnalysis16ResultResolveSeparately(t)
            REL = localHealthy(t,true);
            T = localTestTable(REL,'supported','supported');
            %the analysis-16 gate fails at the displayed selection, the 15 gate passes
            [fn,counter] = localCountingGate(localFailedGate(localGate(t,true),'analysis16'));
            L = psyrat_gamma_difftrt_qualification(REL,struct('CI',0.90), ...
                struct('label_table',T,'gate_fn',fn));
            t.verifyEqual(counter('n'),1);
            t.verifyEqual(L.analysis15.label,'supported',localJoin(L.analysis15.reasons));
            t.verifyEqual(L.analysis15.qualification_source,'gate_evaluated');
            t.verifyEqual(L.analysis16.label,'development_only');
            t.verifyEqual(L.analysis16.status,'unqualified');
            %the table names a label for 15 only
            T2 = localTestTable(REL,'supported','development_only');
            L = psyrat_gamma_difftrt_qualification(REL,[],struct('label_table',T2));
            t.verifyEqual(L.analysis15.label,'supported');
            t.verifyEqual(L.analysis16.reasons,{'label_table:development_only'});
            %and the carrier says so for an analysis-16 result
            summ = struct('gamma_difftrt_target',REL.out.gamma_difftrt_target, ...
                'gamma_difftrt_label',L);
            lines = psyrat_gamma_difftrt_lines(summ,true);
            t.verifyEqual(lines{1},localExpectedFirstLine());
            %second review of 999267d, finding 11: a validated secondary
            %analysis-15 label carries the general tail-k clause
            %pre-freeze review, C3: and the analysis-15 entry's own text line
            t.verifyEqual(lines{end},['Analysis-15 quantities of this result (group surface ' ...
                'and variance components): Supported. TEST LINE analysis15 ' ...
                psyrat_gamma_difftrt_lines('general_clause')]);
        end

        function testGateIsNotEvaluatedForAnUnassignedOrLegacyDevelopmentLabel(t)
            REL = localHealthy(t,true);
            T = localTestTable(REL,'development_only','development_only');
            for opts = {struct(),struct('label_table',T)}
                for sel = {[],struct('CI',0.90,'reltype',3),struct('nocc','observed')}
                    [fn,counter] = localCountingGate(localGate(t,true));
                    o = opts{1};
                    o.gate_fn = fn;
                    L = psyrat_gamma_difftrt_qualification(REL,sel{1},o);
                    t.verifyEqual(counter('n'),0);
                    t.verifyEqual(L.gate_calls,0);
                    t.verifyFalse(L.certificates.checked,'Nothing is hashed either.');
                    if isfield(o,'label_table')
                        t.verifyEqual(L.analysis16.reasons,{'label_table:development_only'});
                    else
                        t.verifyEmpty(L.analysis16.label);
                        t.verifyEmpty(L.analysis16.reasons);
                    end
                end
            end
        end

        function testStoredVerdictIsNotReusedWhenTheGateWouldNowFail(t)
            %A result whose stored design record was damaged after the fit.
            %The analysis-16 gate reads that record (psyrat_gamma_difftrt_gate.m,
            %check (5): NSUB from out.gamma_difftrt_design), so it would now
            %fail analysis 16 (participant_design_count_unavailable). The
            %digest of the gate's non-draw inputs no longer equals the one
            %finalize stored, so the stored verdicts are NOT reused: the gate
            %is evaluated once, analysis 15 passes it and keeps its label,
            %analysis 16 fails it.
            good = localHealthy(t,true);
            T = localTestTable(good,'supported','supported');
            bad = localSetPath(good,{'out','gamma_difftrt_design'},{'x'});
            G = psyrat_gamma_difftrt_gate(bad,struct('ngrid',2));
            t.assertTrue(G.analysis15.passed,'Control: the analysis-15 gate passes on the damaged result.');
            t.assertFalse(G.analysis16.passed,'Control: the analysis-16 gate fails on the damaged result.');
            [fn,counter] = localCountingGate(G);
            L = psyrat_gamma_difftrt_qualification(bad,[],struct('label_table',T,'gate_fn',fn));
            t.verifyEqual(counter('n'),1,'The gate is evaluated once, shared by both analyses.');
            t.verifyEqual(L.certificates.gate_inputs_same,false);
            t.verifyEqual(L.analysis15.label,'supported',localJoin(L.analysis15.reasons));
            t.verifyEqual(L.analysis15.qualification_source,'gate_evaluated');
            t.verifyEqual(L.analysis16.label,'development_only');
            t.verifyEqual(L.analysis16.status,'unqualified');
            t.verifyTrue(any(strcmp(L.analysis16.reasons,'stored_verdict_gate_inputs_changed')), ...
                localJoin(L.analysis16.reasons));
            %where the gate may not be evaluated (the summary), the verdict is
            %unknown: Development-only for both, with the reason
            L = psyrat_gamma_difftrt_qualification(bad,[],struct('label_table',T,'allow_gate',false));
            for name = {'analysis15','analysis16'}
                A = L.(name{1});
                t.verifyEqual(A.label,'development_only',name{1});
                t.verifyTrue(any(strcmp(A.reasons,'gate_not_evaluated_for_selection')),name{1});
                t.verifyTrue(any(strcmp(A.reasons,'stored_verdict_gate_inputs_changed')),name{1});
            end
            %each listed kind of non-draw input is seen: sampler arguments,
            %convergence tables, trial counts, the participant table
            for where = {{'out','ntrials_ev'},{'out','conv','data'},{'out','ssinfo'}}
                R = localSetPath(good,where{1},'replaced');
                Gn = psyrat_gamma_difftrt_certificate('gate_inputs',R);
                t.verifyNotEqual(Gn.digest,good.out.gamma_difftrt_certificate.gate_inputs.digest, ...
                    strjoin(where{1},'.'));
            end
            R = good;
            R.out.sampler_diag{1}.args.adapt_delta = 0.5;
            Gn = psyrat_gamma_difftrt_certificate('gate_inputs',R);
            t.verifyNotEqual(Gn.digest,good.out.gamma_difftrt_certificate.gate_inputs.digest, ...
                'sampler arguments');
        end

        function testAPerDrawFieldRemovedOrReshapedBlocksReuse(t)
            %C1 (third review): the gate reads per-draw fields other than b
            %(joint_log_lik, joint_log_lik_event, cor_id, the SDs and
            %correlations; psyrat_gamma_difftrt_gate.m:1183, 1233, 1575). Their
            %VALUES are not bound, but their presence, class and size are part
            %of the gate-input digest, so a stored pass is not reused for a
            %result from which one was removed or reshaped.
            good = localHealthy(t,true);
            T = localTestTable(good,'supported','supported');
            t.assertTrue(isfield(good.out,'joint_log_lik'),'Fixture control: joint_log_lik is stored.');
            removed = good;
            removed.out = rmfield(removed.out,'joint_log_lik');
            reshaped = good;
            reshaped.out.sd_trl{1} = reshaped.out.sd_trl{1}(1:end-1,:);
            cases = {removed,'joint_log_lik removed'; reshaped,'sd_trl cut by one draw'};
            for k = 1:size(cases,1)
                L = psyrat_gamma_difftrt_qualification(cases{k,1},[], ...
                    struct('label_table',T,'allow_gate',false));
                t.verifyEqual(L.certificates.gate_inputs_same,false,cases{k,2});
                for name = {'analysis15','analysis16'}
                    A = L.(name{1});
                    t.verifyEqual(A.label,'development_only',[cases{k,2} ', ' name{1}]);
                    t.verifyNotEqual(A.qualification_source,'stored_fit_verdict',[cases{k,2} ', ' name{1}]);
                    t.verifyTrue(any(strcmp(A.reasons,'stored_verdict_gate_inputs_changed')), ...
                        [cases{k,2} ', ' name{1} ': ' localJoin(A.reasons)]);
                end
            end
            %Unit 9b (external review u09, finding 1): the VALUES are bound as
            %well. A reordering of the same shape, and a single NaN in a joint
            %log-likelihood draw (stored as a numeric array per stratum by the
            %capture), change the digest, so the stored pass is not reused.
            same = good;
            v = same.out.sd_trl{1};
            same.out.sd_trl{1} = v(end:-1:1,:);
            G = psyrat_gamma_difftrt_certificate('gate_inputs',same);
            t.verifyNotEqual(G.digest,good.out.gamma_difftrt_certificate.gate_inputs.digest, ...
                'A reordered per-draw field must change the gate-input digest.');
            t.assertTrue(isnumeric(good.out.joint_log_lik{1}) && ~isempty(good.out.joint_log_lik{1}), ...
                'Fixture control: joint_log_lik{1} is a numeric array of draws.');
            nan1 = good;
            nan1.out.joint_log_lik{1}(1) = NaN;
            L = psyrat_gamma_difftrt_qualification(nan1,[],struct('label_table',T,'allow_gate',false));
            t.verifyEqual(L.certificates.gate_inputs_same,false);
            t.verifyNotEqual(L.analysis16.qualification_source,'stored_fit_verdict');
            t.verifyTrue(any(strcmp(L.analysis16.reasons,'stored_verdict_gate_inputs_changed')), ...
                localJoin(L.analysis16.reasons));
            %a field that cannot be turned into one numeric array per stratum
            %fails closed, with a named reason
            odd = good;
            odd.out.sd_trl{1}{1} = 'x';
            G = psyrat_gamma_difftrt_certificate('gate_inputs',odd);
            t.verifyEqual(G.status,'unavailable');
            t.verifyTrue(any(strcmp(G.reasons,'gate_inputs_values_unconvertible:sd_trl:stratum1')), ...
                localJoin(G.reasons));
        end

        function testALabelOfAnotherResultIsNeverPrinted(t)
            %Unit 9b (external review u09, finding 2): a label is never read
            %from the saved result, and a label carried on psyrat_data is
            %printed only when its result_key is the key of the result being
            %exported.
            REL = localHealthy(t,true);
            T = localTestTable(REL,'supported','supported');
            localShadowLabelTable(t,T);
            s = psyrat_dynrel_summary(REL,'ngrid',3);
            t.assertEqual(s.gamma_difftrt_label.analysis16.status,'validated_label');
            key = psyrat_gamma_difftrt_qualification('result_key',REL);
            t.verifyEqual(s.gamma_difftrt_label.result_key,key);
            t.verifyEqual(numel(key),64);
            pd = struct('rel',REL,'ver','test','proc',struct('savename',REL.filename));
            ok = pd;
            ok.gamma_difftrt_label = s.gamma_difftrt_label;
            t.verifyTrue(any(startsWith(psyrat_provenance_lines(ok),'Supported Gamma')), ...
                'Control: the label of this result is printed.');
            %another result: no draw index (legacy), another fingerprint
            legacy = ok;
            legacy.rel.out = rmfield(legacy.rel.out,'draw_index');
            other = ok;
            other.rel.out.draw_index{1}.fingerprint = other.rel.out.draw_index{1}.fingerprint + 1;
            %a label stored in the saved result, none on psyrat_data
            saved = pd;
            saved.rel.out.gamma_difftrt_label = s.gamma_difftrt_label;
            %a label without a result key
            nokey = ok;
            nokey.gamma_difftrt_label = rmfield(nokey.gamma_difftrt_label,'result_key');
            cases = {legacy,'legacy result'; other,'another result'; ...
                saved,'label in the saved result'; nokey,'label without a key'};
            for k = 1:size(cases,1)
                prov = psyrat_provenance_lines(cases{k,1});
                t.verifyFalse(any(startsWith(prov,'Supported Gamma')),cases{k,2});
                t.verifyTrue(any(strcmp(prov,localExpectedFirstLine())),cases{k,2});
            end
        end

        function testACachedGateInputRecordOfAChangedResultIsNotTrusted(t)
            %SECOND REVIEW OF 999267d, FINDING 3. The label form used a
            %caller-supplied 'gate_inputs' record instead of computing it, and
            %nothing compared that record with REL. A record kept from before
            %a joint log-likelihood draw changed therefore let the stored
            %verdict stand and gave a validated label. The label form now
            %ignores the option and computes the record from REL. WITHOUT THE
            %FIX the second call below reports gate_inputs_same true and a
            %validated label, because the supplied record is the unchanged
            %result's.
            good = localHealthy(t,true);
            T = localTestTable(good,'supported','supported');
            gi = psyrat_gamma_difftrt_certificate('gate_inputs',good);
            t.assertEqual(gi.status,'complete',localJoin(gi.reasons));
            opts = struct('label_table',T,'allow_gate',false,'gate_inputs',gi);
            %Control: the unchanged result with its own record keeps its label.
            L = psyrat_gamma_difftrt_qualification(good,[],opts);
            t.assertEqual(L.analysis16.status,'validated_label',localJoin(L.analysis16.reasons));
            t.verifyEqual(L.certificates.gate_inputs_same,true);
            %findings 4 and 7: the validated label is bound to the result it
            %was resolved for (a binding digest, 64 hexadecimal characters)
            t.verifyTrue(ischar(L.bound_gate_inputs_digest) && ...
                ~isempty(regexp(L.bound_gate_inputs_digest,'^[0-9a-f]{64}$','once')), ...
                'a validated label carries its binding digest');
            %One joint log-likelihood draw becomes NaN after the record was
            %computed; the stale record is passed again.
            t.assertTrue(iscell(good.out.joint_log_lik) && isnumeric(good.out.joint_log_lik{1}), ...
                'Fixture control: joint_log_lik{1} is a numeric array of draws.');
            nan1 = good;
            nan1.out.joint_log_lik{1}(1) = NaN;
            L = psyrat_gamma_difftrt_qualification(nan1,[],opts);
            t.verifyEqual(L.certificates.gate_inputs_same,false, ...
                'a supplied record must not stand for the result as it is now');
            for name = {'analysis15','analysis16'}
                A = L.(name{1});
                t.verifyEqual(A.label,'development_only',name{1});
                t.verifyNotEqual(A.status,'validated_label',name{1});
                t.verifyTrue(any(strcmp(A.reasons,'stored_verdict_gate_inputs_changed')), ...
                    [name{1} ': ' localJoin(A.reasons)]);
            end
            %no validated label, so nothing is bound
            t.verifyEqual(L.bound_gate_inputs_digest,'');
        end

        function testACarriedLabelIsWithdrawnWhenItsInputsChange(t)
            %SECOND REVIEW OF 999267d, FINDINGS 4 AND 7. A label carried on
            %psyrat_data is printed by psyrat_provenance_lines when its
            %result_key matches, and that key covers the b draws only. A label
            %that shows a validated label is now printed only while the
            %resolver's service 'label_current' says it may be: (1) the
            %installed summary certificate is complete and equals the digest
            %the label was resolved with, and (2) the binding digest of the
            %exported result (its gate-input record and its stored
            %qualification and certificate records; the independent review of
            %the fix, m4) equals the one bound into the label. WITHOUT THE FIX
            %every variant below prints 'Supported Gamma', because the key is
            %unchanged; without the m4 fold the two stored-record variants
            %still print it, because neither record is a gate input; and
            %without the service the calls of 'label_current' return a
            %label struct (the resolver's label form), not true or false.
            REL = localHealthy(t,true);
            T = localTestTable(REL,'supported','supported');
            localShadowLabelTable(t,T);
            s = psyrat_dynrel_summary(REL,'ngrid',3);
            t.assertEqual(s.gamma_difftrt_label.analysis16.status,'validated_label', ...
                localJoin(s.gamma_difftrt_label.analysis16.reasons));
            G0 = psyrat_gamma_difftrt_certificate('gate_inputs',REL);
            t.assertEqual(G0.status,'complete',localJoin(G0.reasons));
            t.verifyNumElements(s.gamma_difftrt_label.bound_gate_inputs_digest,64, ...
                'the label resolved by the summary is bound to REL');
            pd = struct('rel',REL,'ver','test','proc',struct('savename',REL.filename));
            ok = pd;
            ok.gamma_difftrt_label = s.gamma_difftrt_label;
            t.assertEqual(psyrat_gamma_difftrt_qualification('label_current', ...
                ok.gamma_difftrt_label,ok.rel),true, ...
                'Control: the service accepts the label for the result it was resolved for.');
            t.assertTrue(any(startsWith(psyrat_provenance_lines(ok),'Supported Gamma')), ...
                'Control: the label of this result, as it was resolved, is printed.');
            %Per-draw fields are stored as num2cell of the extract (a cell of
            %scalars per stratum); the sampler arrays are numeric.
            t.assertTrue(iscell(REL.out.sd_occ{1}) && iscell(REL.out.sd_trl{1}), ...
                'Fixture control: the per-draw fields are cells of scalars.');
            t.assertEqual(nnz(REL.out.sampler_diag{1}.divergent),0, ...
                'Fixture control: the fit has no divergence.');
            occ = ok;
            occ.rel.out.sd_occ{1}{1} = occ.rel.out.sd_occ{1}{1} + 1;
            trl = ok;
            trl.rel.out.sd_trl{1}{1} = trl.rel.out.sd_trl{1}{1} + 1;
            div = ok;
            div.rel.out.sampler_diag{1}.divergent(5,2) = 1;
            other = ok;
            other.gamma_difftrt_label.certificates.summary_digest = repmat('0',1,64);
            unbound = ok;
            unbound.gamma_difftrt_label.bound_gate_inputs_digest = '';
            %m4: the stored verdict and the stored certificate record are
            %bound too. Neither is a gate input, so the gate-input digest alone
            %does not see these two changes.
            qrec = ok;
            t.assertEqual(qrec.rel.out.conv.gamma_difftrt_qualification.analysis16.qualified,true, ...
                'Fixture control: the stored analysis-16 verdict is a pass.');
            qrec.rel.out.conv.gamma_difftrt_qualification.analysis16.qualified = false;
            crec = ok;
            crec.rel.out.gamma_difftrt_certificate.fit.digest = repmat('d',1,64);
            t.assertEqual(psyrat_gamma_difftrt_certificate('gate_inputs',qrec.rel).digest,G0.digest, ...
                'Fixture control: the stored verdict is not a gate input.');
            t.assertEqual(psyrat_gamma_difftrt_certificate('gate_inputs',crec.rel).digest,G0.digest, ...
                'Fixture control: the stored certificate record is not a gate input.');
            cases = {occ,'an sd_occ draw changed'; trl,'an sd_trl draw changed'; ...
                div,'a divergence added'; other,'resolved with other summary code'; ...
                unbound,'a label without a bound digest'; ...
                qrec,'the stored verdict changed'; crec,'the stored certificate record changed'};
            for k = 1:size(cases,1)
                %the key still matches: the premise of the finding
                t.assertEqual(psyrat_gamma_difftrt_qualification('result_key',cases{k,1}.rel), ...
                    s.gamma_difftrt_label.result_key,['Fixture control, ' cases{k,2}]);
                t.verifyEqual(psyrat_gamma_difftrt_qualification('label_current', ...
                    cases{k,1}.gamma_difftrt_label,cases{k,1}.rel),false,['service: ' cases{k,2}]);
                prov = psyrat_provenance_lines(cases{k,1});
                t.verifyFalse(any(startsWith(prov,'Supported Gamma')),cases{k,2});
                t.verifyTrue(any(strcmp(prov,localExpectedFirstLine())),cases{k,2});
            end
            %The installed summary code changes after the label was resolved: a
            %byte-identical copy of a summary-side calculator first on the path
            %makes the installed summary certificate unavailable (see
            %testShadowedFunctionMakesTheCertificateUnavailable).
            src = fullfile(t.projectRoot(),'subroutines','calculation','psyrat_gamma_difftrt_metrics.m');
            [~,unshadow] = localShadowFunction(t,'psyrat_gamma_difftrt_metrics',fileread(src));
            t.assertEqual(psyrat_gamma_difftrt_certificate('summary').status,'unavailable', ...
                'Fixture control: the summary certificate is unavailable.');
            t.verifyEqual(psyrat_gamma_difftrt_qualification('label_current', ...
                ok.gamma_difftrt_label,ok.rel),false,'service: the summary closure changed');
            prov = psyrat_provenance_lines(ok);
            t.verifyFalse(any(startsWith(prov,'Supported Gamma')),'the summary closure changed');
            t.verifyTrue(any(strcmp(prov,localExpectedFirstLine())),'the summary closure changed');
            unshadow();
            t.assertTrue(any(startsWith(psyrat_provenance_lines(ok),'Supported Gamma')), ...
                'Control: with the installed code back, the label is printed again.');
            %anything that is not a label gives false, never an error
            for bad = {[], 'x', struct('junk',1), 7}
                t.verifyEqual(psyrat_gamma_difftrt_qualification('label_current',bad{1},REL),false);
            end
        end

        function testALabelThatCannotBeBoundIsNotShownAsValidated(t)
            %THE INDEPENDENT REVIEW OF THE FIX, M1(b). A validated label from
            %an EVALUATED gate whose result has no complete gate-input record
            %(here a per-draw entry that cannot be turned into one numeric
            %array, as in testAPerDrawFieldRemovedOrReshapedBlocksReuse) cannot
            %be bound. Before the fix it was shown as validated with an empty
            %bound digest, so the screen, the caption and the estimand lines
            %said Supported while provenance said Development-only. Now every
            %validated label of such a call is Development-only with the reason
            %'label_binding_unavailable', and the verdict itself is kept.
            %WITHOUT THE FIX both calls below give the label 'supported'.
            good = localHealthy(t,true);
            T = localTestTable(good,'supported','supported');
            odd = good;
            odd.out.sd_trl{1}{1} = 'x';
            Godd = psyrat_gamma_difftrt_certificate('gate_inputs',odd);
            t.assertEqual(Godd.status,'unavailable','Fixture control: no complete gate-input record.');
            %(a) a selection that is not the default: no reuse is tried, the
            %gate is evaluated, and the binding computes the record itself.
            %(b) the default selection: the reuse attempt finds the record
            %unreadable, the gate is evaluated, and the binding uses the
            %record that attempt computed.
            sels = {struct('CI',0.90),'selection CI 0.90'; [],'default selection'};
            for k = 1:size(sels,1)
                %Control: the same call on the healthy result shows the label.
                [fn,~] = localCountingGate(localGate(t,true));
                L0 = psyrat_gamma_difftrt_qualification(good,sels{k,1}, ...
                    struct('label_table',T,'gate_fn',fn));
                t.assertEqual(L0.analysis16.status,'validated_label',[sels{k,2} ': control']);
                [fn,counter] = localCountingGate(localGate(t,true));
                L = psyrat_gamma_difftrt_qualification(odd,sels{k,1}, ...
                    struct('label_table',T,'gate_fn',fn));
                t.verifyEqual(counter('n'),1,[sels{k,2} ': the verdict comes from an evaluated gate']);
                t.verifyEqual(L.bound_gate_inputs_digest,'',sels{k,2});
                for name = {'analysis15','analysis16'}
                    A = L.(name{1});
                    ctx = [sels{k,2} ', ' name{1}];
                    t.verifyEqual(A.label,'development_only',ctx);
                    t.verifyEqual(A.status,'development_only',ctx);
                    t.verifyEmpty(A.text,ctx);
                    t.verifyEqual(A.reasons{1},'label_binding_unavailable',[ctx ': ' localJoin(A.reasons)]);
                    t.verifyEqual(A.numerically_qualified,true,[ctx ': the verdict is kept']);
                    t.verifyEqual(A.qualification_source,'gate_evaluated',ctx);
                end
                %no carrier can show it: the service has nothing validated to
                %check, and the carriers print the Development-only wording
                summ = struct('gamma_difftrt_target',odd.out.gamma_difftrt_target,'gamma_difftrt_label',L);
                lines = psyrat_gamma_difftrt_lines(summ,true);
                t.verifyEqual(lines{1},localExpectedFirstLine(),sels{k,2});
            end
        end

        function testACarriedLabelWithoutAValidatedLabelIsCarriedAsBefore(t)
            %SECOND REVIEW OF 999267d, FINDINGS 4 AND 7, the other side. A label
            %in which no analysis shows a validated label claims nothing a
            %later change could make false: it is carried as before (its "Not
            %shown as" line is printed), and nothing is hashed for it. A
            %certificate that throws stands in for the hashing: if provenance
            %asked it for anything, the label would be withheld and the line
            %would be missing. This test passes before and after the fix; it
            %guards the fix against withholding more than it must.
            REL = localHealthy(t,true);
            T = localTestTable(REL,'supported','supported');
            localShadowLabelTable(t,T);
            s = psyrat_dynrel_summary(REL,'ngrid',3,'CI',0.90);
            L = s.gamma_difftrt_label;
            t.assertEqual(L.analysis16.status,'development_only',localJoin(L.analysis16.reasons));
            t.assertEqual(L.analysis15.status,'development_only',localJoin(L.analysis15.reasons));
            t.verifyEqual(L.bound_gate_inputs_digest,'','nothing is bound without a validated label');
            pd = struct('rel',REL,'ver','test','proc',struct('savename',REL.filename));
            pd.gamma_difftrt_label = L;
            %a draw changed since: the label is still carried
            pd.rel.out.sd_occ{1}{1} = pd.rel.out.sd_occ{1}{1} + 1;
            line = 'Not shown as Supported: gate_not_evaluated_for_selection.';
            t.assertTrue(any(strcmp(psyrat_provenance_lines(pd),line)), ...
                'Control: the carried label prints its reason.');
            localShadowFunction(t,'psyrat_gamma_difftrt_certificate', ...
                ['function varargout = psyrat_gamma_difftrt_certificate(varargin)' newline ...
                'error(''TestGammaDifftrtCertificate:planted'',''Planted failure.'');' newline 'end' newline]);
            t.verifyEqual(psyrat_gamma_difftrt_qualification('label_current',L,pd.rel),true, ...
                'the service accepts a label without a validated label, without any hashing');
            prov = psyrat_provenance_lines(pd);
            t.verifyTrue(any(strcmp(prov,line)), ...
                'a label without a validated label must be carried without any hashing');
        end

        function testTheBuildIdentityRequiresTheMakeSettings(t)
            %Unit 9b (finding 3): the build settings as make evaluates them
            %(psyrat_cmdstan_make_settings) are part of the build identity; a
            %result without them has no fit certificate.
            REL = localHealthy(t,true);
            F0 = psyrat_gamma_difftrt_certificate('fit',REL);
            t.assertEqual(F0.status,'complete',localJoin(F0.reasons));
            R = REL;
            R.out.sampler_diag{1}.cmdstan_build.make_settings_sha256 = repmat('a',1,64);
            F = psyrat_gamma_difftrt_certificate('fit',R);
            t.verifyEqual(F.status,'complete');
            t.verifyNotEqual(F.digest,F0.digest,'Another compiler or flags is another build.');
            R = REL;
            R.out.sampler_diag{1}.cmdstan_build = rmfield(R.out.sampler_diag{1}.cmdstan_build, ...
                'make_settings_sha256');
            F = psyrat_gamma_difftrt_certificate('fit',R);
            t.verifyEqual(F.status,'unavailable');
            t.verifyTrue(any(strcmp(F.reasons,'cmdstan_build_unavailable:stratum1:make_settings_unavailable')), ...
                localJoin(F.reasons));
            R = REL;
            R.out.sampler_diag{1}.cmdstan_build.make_settings_sha256 = '';
            F = psyrat_gamma_difftrt_certificate('fit',R);
            t.verifyTrue(any(strcmp(F.reasons,'cmdstan_build_unavailable:stratum1:make_settings_unavailable')));
        end

        function testMakeSettingsAreReadAsMakeEvaluatesThem(t)
            %Unit 9b (finding 3): psyrat_cmdstan_make_settings runs make in a
            %CmdStan home, as MatlabStan's StanModel.compile does, reads the
            %print-<VAR> lines, puts <home> for the home's path, and hashes
            %the text. A fake home with CmdStan's print rule stands in for
            %CmdStan. Needs make on the system path.
            [st,~] = system('make --version');
            t.assumeEqual(st,0,'make is not available on this machine.');
            mk = ['CXX = fake++' newline 'CXX_VERSION = 1.2.3' newline ...
                'CXXFLAGS = -O3 -I$(CURDIR)/include' newline 'CPPFLAGS =' newline ...
                'LDFLAGS =' newline 'LDLIBS =' newline 'STAN_THREADS =' newline ...
                'STAN_NO_RANGE_CHECKS =' newline 'STAN_CPP_OPTIMS =' newline 'O = 3' newline ...
                'print-%  : ; @echo $* = $($*)' newline];
            homes = cell(1,2);
            for k = 1:2
                homes{k} = tempname;
                t.addTeardown(@() localRemoveFolder(homes{k}));
                mkdir(homes{k});
                localWrite(fullfile(homes{k},'makefile'),mk);
            end
            A = psyrat_cmdstan_make_settings(homes{1});
            t.assertEqual(A.status,'complete',localJoin(A.reasons));
            t.verifyEqual(numel(A.sha256),64);
            t.verifyTrue(contains(A.text,'CXXFLAGS = -O3 -I<home>/include'),A.text);
            t.verifyFalse(contains(A.text,homes{1}),'The home path is not stored.');
            B = psyrat_cmdstan_make_settings(homes{2});
            t.verifyEqual(B.sha256,A.sha256,'The same settings in another folder hash the same.');
            localWrite(fullfile(homes{2},'makefile'),strrep(mk,'fake++','other++'));
            B = psyrat_cmdstan_make_settings(homes{2});
            t.verifyNotEqual(B.sha256,A.sha256,'Another compiler is another build.');
            %Round 2: the binary that ran must have been compiled in this run
            %(not older than the program StanModel wrote before compiling).
            prog = fullfile(homes{1},'m.stan');
            bin = fullfile(homes{1},'m');
            localWrite(prog,'program');
            pause(1.1);
            localWrite(bin,'binary');
            C = psyrat_cmdstan_make_settings(homes{1},struct('binary',bin,'program',prog));
            t.verifyEqual(C.status,'complete',localJoin(C.reasons));
            t.verifyEqual(C.sha256,A.sha256,'The binary check does not change the settings hash.');
            t.verifyEqual(C.binary_sha256,psyrat_hash_file(bin));
            pause(1.1);
            localWrite(prog,'program written after the binary');
            C = psyrat_cmdstan_make_settings(homes{1},struct('binary',bin,'program',prog));
            t.verifyEqual(C.status,'unavailable');
            t.verifyEqual(C.reasons,{'model_binary_predates_program'});
            C = psyrat_cmdstan_make_settings(homes{1},struct('binary',[bin 'x'],'program',prog));
            t.verifyEqual(C.reasons,{'model_binary_unavailable'});
            C = psyrat_cmdstan_make_settings(homes{1},struct('binary',bin,'program',[prog 'x']));
            t.verifyEqual(C.reasons,{'model_program_unavailable'});
            %no makefile, or no home: unavailable with a reason, never an error
            empty = tempname;
            t.addTeardown(@() localRemoveFolder(empty));
            mkdir(empty);
            for h = {empty,fullfile(empty,'absent'),''}
                M = psyrat_cmdstan_make_settings(h{1});
                t.verifyEqual(M.status,'unavailable');
                t.verifyEmpty(M.sha256);
                t.verifyNotEmpty(M.reasons);
            end
        end

        function testMakeSettingsKeepArgumentBoundaries(t)
            %SECOND REVIEW OF 999267d, FINDING 6. CmdStan's print rule hands a
            %value to the shell unquoted, so a CXXFLAGS with one quoted
            %argument and one with the same words as two arguments printed
            %the same line, and the build digest could not tell the two
            %builds apart although the second defines STAN_NO_RANGE_CHECKS.
            %psyrat_cmdstan_make_settings now prints each value single-quoted
            %through a command-line definition (PSYRAT_Q_<NAME>). WITHOUT THE
            %FIX the first two homes give the same SHA-256, and the third
            %prints its value with the quotes removed, the backslash taken as
            %an escape and $HOME expanded. Needs make on the system path.
            [st,~] = system('make --version');
            t.assumeEqual(st,0,'make is not available on this machine.');
            flags = { ...
                '-DPSYRAT_UNUSED="x -DSTAN_NO_RANGE_CHECKS=1"'; ...   %one argument
                '-DPSYRAT_UNUSED=x -DSTAN_NO_RANGE_CHECKS=1'; ...     %two arguments
                '-DQ=''x'' -DP=a\b $$HOME'};                          %quote, backslash, $
            M = cell(1,numel(flags));
            for k = 1:numel(flags)
                home = tempname;
                t.addTeardown(@() localRemoveFolder(home));
                mkdir(home);
                mk = ['CXX = fake++' newline 'CXX_VERSION = 1.2.3' newline ...
                    'CXXFLAGS = ' flags{k} newline 'CPPFLAGS =' newline ...
                    'LDFLAGS =' newline 'LDLIBS =' newline 'STAN_THREADS =' newline ...
                    'STAN_NO_RANGE_CHECKS =' newline 'STAN_CPP_OPTIMS =' newline 'O = 3' newline ...
                    'print-%  : ; @echo $* = $($*)' newline];
                localWrite(fullfile(home,'makefile'),mk);
                M{k} = psyrat_cmdstan_make_settings(home);
                t.assertEqual(M{k}.status,'complete',localJoin(M{k}.reasons));
                t.verifyTrue(startsWith(M{k}.text,['psyrat_cmdstan_make_settings schema=3' newline]), ...
                    'the hashed text names its definition');
            end
            t.verifyNotEqual(M{1}.sha256,M{2}.sha256, ...
                'Values that differ only in argument boundaries must hash differently.');
            t.verifyTrue(contains(M{1}.text, ...
                'PSYRAT_Q_CXXFLAGS = -DPSYRAT_UNUSED="x -DSTAN_NO_RANGE_CHECKS=1"'),M{1}.text);
            t.verifyTrue(contains(M{2}.text, ...
                'PSYRAT_Q_CXXFLAGS = -DPSYRAT_UNUSED=x -DSTAN_NO_RANGE_CHECKS=1'),M{2}.text);
            %The third value as make holds it ($$ is make's escape for $): the
            %quotes, the backslash and $HOME survive. Depending on whether the
            %shell's echo reads backslash escapes, the backslash prints doubled
            %or single (the doubled form was seen by hand with GNU make 3.81 on
            %this macOS machine); either line is the value, unchanged.
            held = '-DQ=''x'' -DP=a\b $HOME';
            lines = strsplit(M{3}.text,newline);
            hit = lines(startsWith(lines,'PSYRAT_Q_CXXFLAGS = '));
            t.assertNumElements(hit,1,M{3}.text);
            t.verifyTrue(any(strcmp(hit{1},{['PSYRAT_Q_CXXFLAGS = ' held], ...
                ['PSYRAT_Q_CXXFLAGS = ' strrep(held,'\','\\')]})), ...
                ['The value was not captured unchanged: ' hit{1}]);
        end

        function testMakeSettingsKeepATrailingSpace(t)
            %SECOND REVIEW OF 0ca2128, FINDING 1. After a final backslash a
            %trailing space decides whether the shell joins the next word to
            %the value (one compiler argument) or not (two). The capture
            %trimmed each printed line before hashing, so two CXXFLAGS that
            %differ only in that trailing space gave one digest. WITHOUT THE
            %FIX the two SHA-256 are equal. The makefile line cannot end in
            %the backslash itself (make would read a continuation), so the
            %value is closed by an empty variable, $(E). Needs make.
            [st,~] = system('make --version');
            t.assumeEqual(st,0,'make is not available on this machine.');
            flags = {'-DQ=foo\$(E)'; '-DQ=foo\ $(E)'};     %no trailing space; one
            M = cell(1,numel(flags));
            for k = 1:numel(flags)
                home = tempname;
                t.addTeardown(@() localRemoveFolder(home));
                mkdir(home);
                mk = ['E :=' newline 'CXX = fake++' newline 'CXX_VERSION = 1.2.3' newline ...
                    'CXXFLAGS = ' flags{k} newline 'CPPFLAGS =' newline ...
                    'LDFLAGS =' newline 'LDLIBS =' newline 'STAN_THREADS =' newline ...
                    'STAN_NO_RANGE_CHECKS =' newline 'STAN_CPP_OPTIMS =' newline 'O = 3' newline ...
                    'print-%  : ; @echo $* = $($*)' newline];
                localWrite(fullfile(home,'makefile'),mk);
                M{k} = psyrat_cmdstan_make_settings(home);
                t.assertEqual(M{k}.status,'complete',localJoin(M{k}.reasons));
            end
            t.verifyNotEqual(M{1}.sha256,M{2}.sha256, ...
                'Values that differ only in a trailing space must hash differently.');
            lines = strsplit(M{2}.text,newline);
            hit = lines(startsWith(lines,'PSYRAT_Q_CXXFLAGS = '));
            t.assertNumElements(hit,1,M{2}.text);
            t.verifyTrue(endsWith(hit{1},'\ '),['The trailing space was lost: [' hit{1} ']']);
        end

        function testTheReportEvaluatesTheGateOnlyWhenAsked(t)
            %Unit 9b (finding 4; round 2, Majors 2 and 3, minor c):
            %psyrat_report's 'evaluate_gate' (default false) evaluates the gate
            %at the report's selection when the result's own label lacks
            %nothing but a gate verdict there. The line states the verdict the
            %gate actually returns, the estimand note keeps its suffix, and a
            %non-logical value is an error.
            REL = localHealthy(t,true);
            T = localTestTable(REL,'supported','supported');
            localShadowLabelTable(t,T);
            pd = struct('rel',REL,'ver','test','proc',struct('savename',REL.filename));
            before = psyrat_report(pd,'ngrid',3,'CI',0.90);
            t.verifyTrue(any(strcmp(before.provenance, ...
                'Not shown as Supported: gate_not_evaluated_for_selection.')),'Control: off by default.');
            %the verdict the gate returns at the report's own selection
            s = psyrat_dynrel_summary(REL,'ngrid',3,'CI',0.90,'reltype',3);
            Lexp = psyrat_gamma_difftrt_qualification(REL,s.gamma_difftrt_label.selection);
            t.assertEqual(Lexp.gate_calls,1,'Control: the expected verdict comes from a gate evaluation.');
            A = Lexp.analysis16;
            %unit 10c round 2: the expected line is built from the gate record
            %the evaluation returned, not by the function that words it
            %(psyrat_gamma_difftrt_gate_lines): a literal prefix and suffix,
            %and between them the verdict of that record.
            G16 = Lexp.gate_record.analysis16;
            prefix = ['Fit qualification at this selection: the sampler and precision ' ...
                'gate was evaluated at report time for this selection and '];
            suffix = '; this verdict is not stored with the result.';
            after = psyrat_report(pd,'ngrid',3,'CI',0.90,'evaluate_gate',true);
            hit = after.provenance(startsWith(after.provenance,prefix));
            t.assertNumElements(hit,1,['one evaluated line | got: ' strjoin(after.provenance,' | ')]);
            t.verifyTrue(endsWith(hit{1},suffix),hit{1});
            middle = hit{1}(numel(prefix) + 1:end - numel(suffix));
            if isequal(G16.evaluable,true) && isequal(G16.passed,true)
                n = G16.mean_not_certified.count_at_kind(3);   %the report's kind: 3
                if n == 0
                    t.verifyEqual(middle,'passed');
                else
                    t.verifyTrue(startsWith(middle,sprintf('was met; %d reported quantit',n)),middle);
                end
            elseif ~isequal(G16.evaluable,true)
                t.verifyTrue(startsWith(middle,'could not be evaluated ('),middle);
            else
                t.verifyTrue(startsWith(middle,'was not met ('),middle);
            end
            %a validated label needs that verdict to be a pass
            if strcmp(A.status,'validated_label')
                t.verifyTrue(isequal(G16.evaluable,true) && isequal(G16.passed,true), ...
                    'A validated label from a gate record that did not pass.');
            end
            t.verifyEqual(any(startsWith(after.provenance,'Supported Gamma')), ...
                strcmp(A.status,'validated_label'),'The provenance label is the evaluated one.');
            %the estimand note: only its label part changes; the suffix the
            %report appends (coefficient, occasion n') is kept
            k0 = strfind(before.estimand_note,'; coefficient: ');
            k1 = strfind(after.estimand_note,'; coefficient: ');
            t.assertNotEmpty(k0,'Control: the note has the coefficient suffix.');
            t.assertNotEmpty(k1,'The evaluation dropped the estimand note''s suffix.');
            t.verifyEqual(after.estimand_note(k1(end):end),before.estimand_note(k0(end):end));
            %a non-logical value is an error, not silently off
            t.verifyError(@() psyrat_report(pd,'ngrid',3,'evaluate_gate',1),'psyrat_report:evaluateGate');
            t.verifyError(@() psyrat_report(pd,'ngrid',3,'evaluate_gate','yes'),'psyrat_report:evaluateGate');
        end

        function testAFailedDigestReadsUnreadableNotEarlierDefinition(t)
            %Unit 9b, round 4: when the gate-input digest cannot be computed
            %now (the certificate fails), the reason is
            %stored_verdict_gate_inputs_unreadable, never
            %..._earlier_definition. A stand-in certificate throws for
            %'gate_inputs' and reports an unavailable summary side otherwise.
            good = localHealthy(t,true);
            localShadowFunction(t,'psyrat_gamma_difftrt_certificate', ...
                ['function C = psyrat_gamma_difftrt_certificate(mode,varargin)' newline ...
                'if strcmp(mode,''gate_inputs'')' newline ...
                '    error(''TestGammaDifftrtCertificate:planted'',''Planted failure.'');' newline ...
                'end' newline ...
                'C = struct(''status'',''unavailable'',''digest'','''',''reasons'',{{''planted''}});' newline ...
                'end' newline]);
            C = psyrat_gamma_difftrt_qualification('stored_record_check',good);
            t.verifyTrue(any(strcmp(C.reasons,'stored_verdict_gate_inputs_unreadable')), ...
                localJoin(C.reasons));
            t.verifyFalse(any(strcmp(C.reasons,'stored_verdict_gate_inputs_earlier_definition')));
            t.verifyEqual(C.gate_inputs_same,false);
        end

        function testAGateInputRecordOfAnEarlierDefinitionIsNotChanged(t)
            %Unit 9b, round 2 (minor b): the gate-input record's definition
            %changed (schema 2: the per-draw values). A stored schema-1 record
            %reads as recorded under an earlier definition, never as changed,
            %and its verdict is not reused.
            good = localHealthy(t,true);
            t.verifyEqual(good.out.gamma_difftrt_certificate.gate_inputs.schema,2);
            old = good;
            old.out.gamma_difftrt_certificate.gate_inputs.schema = 1;
            T = localTestTable(good,'supported','supported');
            L = psyrat_gamma_difftrt_qualification(old,[],struct('label_table',T,'allow_gate',false));
            t.verifyTrue(any(strcmp(L.analysis16.reasons,'stored_verdict_gate_inputs_earlier_definition')), ...
                localJoin(L.analysis16.reasons));
            t.verifyFalse(any(strcmp(L.analysis16.reasons,'stored_verdict_gate_inputs_changed')));
            C = psyrat_gamma_difftrt_qualification('stored_record_check',old);
            t.verifyTrue(any(strcmp(C.reasons,'stored_verdict_gate_inputs_earlier_definition')));
            %the option gate_inputs: a record computed once is reused, same answer
            gi = psyrat_gamma_difftrt_certificate('gate_inputs',good);
            C1 = psyrat_gamma_difftrt_qualification('stored_record_check',good);
            C2 = psyrat_gamma_difftrt_qualification('stored_record_check',good,struct('gate_inputs',gi));
            t.verifyEqual(C2,C1);
        end

        function testTheViewerAsksTheResolverAgainOnACacheHit(t)
            %Unit 9b (finding 8): a label withdrawn during a session (here the
            %label table changes) is not kept by the viewer's summary cache.
            REL = localHealthy(t,true);
            T = localTestTable(REL,'supported','supported');
            localShadowLabelTable(t,T);
            pd = struct('rel',REL,'ver','test','proc',struct('savename',REL.filename));
            psyrat_startview_dynrel('psyrat_prefs',psyrat_defaults(),'psyrat_data',pd);
            fig = findall(0,'Type','figure','Name','Dynamic Reliability: View Results');
            t.assertNumElements(fig,1);
            note = findobj(fig,'Tag','psyrat_dynrel_restriction_note');
            localPress(t,fig,'Plot reliability surface');
            %unit 10c round 2 (ruling 2a): the general clause follows the label
            t.assertEqual(char(note.String),['Supported Gamma difference model: TEST LINE ' ...
                'analysis16 A result can carry this label while one or more of its reported ' ...
                'quantities have a mean marked not certified (tail k).']);
            localShadowLabelTable(t,localTestTable(REL,'development_only','development_only'));
            localPress(t,fig,'Plot reliability surface');
            t.verifyEqual(char(note.String),localExpectedScreen(), ...
                'The cached Supported label survived a withdrawal.');
            close(fig,'force');
        end


        function testTheSameFileComparisonFollowsASymbolicLink(t)
            %m3 (third review): the folder test is filtered on macOS (MATLAB
            %resolves links on the path and in the current folder), so the
            %java.nio.file.Files.isSameFile expression of local_same_path
            %never ran. Here the SAME expression, read from the certificate's
            %source so that the two cannot drift, is evaluated on a link.
            t.assumeFalse(ispc,'Symbolic links are not created on Windows here.');
            src = fileread(fullfile(t.projectRoot(),'subroutines','estimation', ...
                'psyrat_gamma_difftrt_certificate.m'));
            expr = ['    fa = java.io.File(a);' newline '    fb = java.io.File(b);' newline ...
                '    tf = logical(java.nio.file.Files.isSameFile(fa.toPath(),fb.toPath()));'];
            t.assertTrue(contains(src,expr),'The expression under test is the one in local_same_path.');
            holder = tempname;
            link = fullfile(holder,'linked_matlabstan');
            t.addTeardown(@() localRemoveLink(link,holder));
            mkdir(holder);
            target = fullfile(t.projectRoot(),'bundled_dependents','MatlabStan-2.15.1.0');
            [status,msg] = system(sprintf('ln -s "%s" "%s"',target,link));
            t.assertEqual(status,0,['Could not create a symbolic link: ' msg]);
            t.verifyTrue(localSameFile(link,target),'A link and its target are the same folder.');
            t.verifyTrue(localSameFile(fullfile(link,'StanModel.m'),fullfile(target,'StanModel.m')));
            t.verifyFalse(localSameFile(fullfile(link,'StanModel.m'),fullfile(target,'StanFit.m')));
            t.verifyError(@() localSameFile(fullfile(holder,'absent'),target),?MException, ...
                'An absent file throws; local_same_path catches it and answers false.');
        end

        function testAnUntouchedResultReusesItsStoredVerdict(t)
            %The converse: nothing the gate reads has changed, so the stored
            %verdicts are reused with ZERO gate evaluations, also after the
            %result is saved and loaded again.
            good = localHealthy(t,true);
            T = localTestTable(good,'supported','supported');
            stored = good.out.gamma_difftrt_certificate.gate_inputs;
            t.assertEqual(stored.status,'complete',localJoin(stored.reasons));
            file = [tempname '.mat'];
            t.addTeardown(@() localDelete(file));
            psyrat_data = struct('rel',good);
            save(file,'psyrat_data');
            loaded = load(file,'psyrat_data');
            for R = {good,loaded.psyrat_data.rel}
                [fn,counter] = localCountingGate(localGate(t,true));
                L = psyrat_gamma_difftrt_qualification(R{1},[],struct('label_table',T,'gate_fn',fn));
                t.verifyEqual(counter('n'),0,'No gate evaluation.');
                t.verifyEqual(L.gate_calls,0);
                t.verifyEqual(L.certificates.gate_inputs_same,true);
                for name = {'analysis15','analysis16'}
                    A = L.(name{1});
                    t.verifyEqual(A.label,'supported',[name{1} ': ' localJoin(A.reasons)]);
                    t.verifyEqual(A.qualification_source,'stored_fit_verdict',name{1});
                end
            end
            %a record made before the digest existed: not reused, with its reason
            R = good;
            R.out.gamma_difftrt_certificate = rmfield(R.out.gamma_difftrt_certificate,'gate_inputs');
            L = psyrat_gamma_difftrt_qualification(R,[],struct('label_table',T,'allow_gate',false));
            t.verifyEqual(L.analysis16.label,'development_only');
            t.verifyTrue(any(strcmp(L.analysis16.reasons,'stored_verdict_gate_inputs_unrecorded')), ...
                localJoin(L.analysis16.reasons));
        end

        function testDamagedInputsNeverThrow(t)
            T = localTestTable(localHealthy(t,true),'supported','supported');
            good = localHealthy(t,true);
            bad = {[], 'abc', 5, struct(), ...
                struct('analysis','ic_diff_dynrel_trt','family','gamma','gammascale',2), ...
                setfield(good,'out',7), ...
                localSetPath(good,{'out','conv'},7), ...
                localSetPath(good,{'out','gamma_difftrt_certificate'},'x')}; %#ok<SFLD>
            for k = 1:numel(bad)
                try
                    L = psyrat_gamma_difftrt_qualification(bad{k},[],struct('label_table',T));
                catch err
                    t.verifyFail(sprintf('case %d threw %s',k,err.identifier));
                    continue
                end
                for name = {'analysis15','analysis16'}
                    A = L.(name{1});
                    if A.applicable
                        t.verifyEqual(A.label,'development_only',sprintf('case %d %s',k,name{1}));
                    end
                end
            end
            %bad selections and options
            L = psyrat_gamma_difftrt_qualification(good,struct('CJ',0.9),struct('label_table',T));
            t.verifyEqual(L.analysis15.reasons,{'bad_selection:CJ'});
            L = psyrat_gamma_difftrt_qualification(good,[],struct('label_tabel',T));
            t.verifyEqual(L.analysis15.reasons,{'bad_option:label_tabel'});
            L = psyrat_gamma_difftrt_qualification(good,[],struct('label_table',struct('x',1)));
            t.verifyEqual(L.analysis15.reasons,{'label_table_malformed'});
            %the resolver changes nothing in the result
            before = good;
            psyrat_gamma_difftrt_qualification(good,[],struct('label_table',T));
            t.verifyTrue(isequaln(good,before));
        end
    end

    % =====================================================================
    % Carriers, the sensitivity record, the filled table
    % =====================================================================
    methods (Test)

        function testCarriersPrintTodaysWordsWithTheShippedTable(t)
            %Byte for byte, against literals written here (not read from the
            %carriers): what every 15/16 carrier printed before this unit.
            for subject = [false true]
                pd = PsyRATGammaDifftrtFewOccFixture.withCase(subject,'n4');
                stamp = pd.rel.out.gamma_difftrt_target;
                for perpart = [false true]
                    want = localExpectedLines(perpart);
                    t.verifyEqual(psyrat_gamma_difftrt_lines(struct( ...
                        'gamma_difftrt_target',stamp),perpart),want);
                    withLabel = struct('gamma_difftrt_target',stamp, ...
                        'gamma_difftrt_label',psyrat_gamma_difftrt_qualification(pd.rel));
                    t.verifyEqual(psyrat_gamma_difftrt_lines(withLabel,perpart),want);
                end
                s = psyrat_dynrel_summary(pd.rel,'ngrid',3);
                t.verifyEqual(s.design_note,['Gamma dynamic two-facet difference. ' ...
                    'Surfaces project balanced crossed designs with nested ' ...
                    'ordinal trial sets and shared occasions; they are not exact averages of ' ...
                    'irregular observed cells.']);
                t.verifyEqual(psyrat_gamma_difftrt_lines(s,true),localExpectedLines(true));
                prov = psyrat_provenance_lines(pd);
                t.verifyTrue(any(strcmp(prov,localExpectedFirstLine())));
                f = psyrat_dynrelplot(s,'gcoeff',2);
                cap = findall(f,'Tag','psyrat_gamma_difftrt_caption');
                t.assertNumElements(cap,1);
                captext = cellstr(cap.String);
                t.verifyEqual(captext{1},['Surface: population mean components plus ' ...
                    'population-marginal observation variance.']);
                close(f);
                psyrat_startview_dynrel('psyrat_prefs',psyrat_defaults(),'psyrat_data',pd);
                fig = findall(0,'Type','figure','Name','Dynamic Reliability: View Results');
                t.assertNumElements(fig,1);
                note = findobj(fig,'Tag','psyrat_dynrel_restriction_note');
                t.verifyEqual(char(note.String),localExpectedScreen());
                close(fig,'force');
            end
        end

        function testCarriersReadTheResolver(t)
            %With a label the resolver shows, the carriers change; this is what
            %makes the byte-identity above a statement about the table and not
            %about carriers that ignore the label.
            REL = localHealthy(t,true);
            T = localTestTable(REL,'supported','experimental');
            L = psyrat_gamma_difftrt_qualification(REL,[],struct('label_table',T));
            summ = struct('gamma_difftrt_target',REL.out.gamma_difftrt_target,'gamma_difftrt_label',L);
            lines = psyrat_gamma_difftrt_lines(summ,true);
            %unit 10c round 2 (ruling 2a): the general clause follows the label
            t.verifyEqual(lines{1},['Experimental Gamma dynamic two-facet difference: TEST LINE ' ...
                'analysis16 A result can carry this label while one or more of its reported ' ...
                'quantities have a mean marked not certified (tail k).']);
            %second review of 999267d, finding 11: a validated secondary
            %analysis-15 label carries the general tail-k clause
            %pre-freeze review, C3: and the analysis-15 entry's own text line
            t.verifyEqual(lines{end},['Analysis-15 quantities of this result (group surface ' ...
                'and variance components): Supported. TEST LINE analysis15 ' ...
                psyrat_gamma_difftrt_lines('general_clause')]);
            %a label the table names but the result may not show: the reason
            R = REL;
            R.out.gamma_difftrt_certificate.fit.digest = repmat('c',1,64);
            summ.gamma_difftrt_label = psyrat_gamma_difftrt_qualification(R,[],struct('label_table',T));
            lines = psyrat_gamma_difftrt_lines(summ,true);
            t.verifyEqual(lines{1},localExpectedFirstLine());
            t.verifyTrue(any(strcmp(lines,'Not shown as Experimental: fit_certificate_not_validated.')));
            %the viewer, through a filled table shadowing the shipped one: its
            %note claims nothing before a summary is displayed (M3); the note
            %after a summary is in testPendingCarrierHunksFollowTheDisplayedSummary
            localShadowLabelTable(t,T);
            pd = struct('rel',REL,'ver','test','proc',struct('savename',REL.filename));
            psyrat_startview_dynrel('psyrat_prefs',psyrat_defaults(),'psyrat_data',pd);
            fig = findall(0,'Type','figure','Name','Dynamic Reliability: View Results');
            t.assertNumElements(fig,1);
            note = findobj(fig,'Tag','psyrat_dynrel_restriction_note');
            t.verifyEqual(char(note.String),localExpectedScreen());
            close(fig,'force');
        end

        function testPendingCarrierHunksFollowTheDisplayedSummary(t)
            %The carrier hunks of the unit-9 diff (summary, figure caption,
            %provenance, report) and the viewer note: each prints the label
            %of the summary it displays, and one export never holds two
            %labels (M3). NEEDS THE UNIT-9 DIFF APPLIED; fails before.
            REL = localHealthy(t,true);
            T = localTestTable(REL,'supported','supported');
            localShadowLabelTable(t,T);
            s = psyrat_dynrel_summary(REL,'ngrid',3);
            t.assertTrue(isfield(s,'gamma_difftrt_label'),['The summary carries no label: ' ...
                'apply the psyrat_dynrel_summary hunk of unit09_existing_files.diff.']);
            t.verifyEqual(s.gamma_difftrt_label.analysis16.status,'validated_label', ...
                localJoin(s.gamma_difftrt_label.analysis16.reasons));
            t.verifyTrue(startsWith(s.design_note,'SUPPORTED: gamma dynamic two-facet difference.'));
            %the figure caption (second review of 0ca2128, finding 2: a
            %validated caption needs the result and a true 'label_current')
            f = psyrat_dynrelplot(s,'gcoeff',2,'rel',REL);
            cap = findall(f,'Tag','psyrat_gamma_difftrt_caption');
            t.assertNumElements(cap,1);
            captext = cellstr(cap.String);
            t.verifyTrue(startsWith(captext{1},'Supported: population mean components'));
            %Unit 9b (finding 9): the table's text line rides on the figure
            t.verifyTrue(any(strcmp(captext,'TEST LINE analysis16')),strjoin(captext,' | '));
            close(f);
            unchecked = s;
            A = unchecked.gamma_difftrt_label.analysis16;
            A.region_unchecked = true;
            A.outside_region = [];
            A.region_notice.unchecked = true;
            A.region_notice.evaluated = false;
            A.region_notice.outside = [];
            A.region_notice.reason = 'design_unavailable:scores:stratum1';
            unchecked.gamma_difftrt_label.analysis16 = A;
            f = psyrat_dynrelplot(unchecked,'gcoeff',2,'rel',REL);
            cap = findall(f,'Tag','psyrat_gamma_difftrt_caption');
            t.verifyTrue(any(contains(cellstr(cap.String),A.region_notice.reason)));
            close(f);
            %round 2 (minor e): a malformed region notice never leaves a
            %validated label without its notice: Development-only caption
            sbad = s;
            sbad.gamma_difftrt_label.analysis16.outside_region = true;
            sbad.gamma_difftrt_label.analysis16.region_notice.entries = struct('junk',{1});
            f = psyrat_dynrelplot(sbad,'gcoeff',2,'rel',REL);
            cap = findall(f,'Tag','psyrat_gamma_difftrt_caption');
            captext = cellstr(cap.String);
            t.verifyTrue(startsWith(captext{1},'Surface: population mean components'), ...
                strjoin(captext,' | '));
            t.verifyNumElements(captext,2);
            close(f);
            %provenance: the label of the summary it is handed, else nothing more
            pd = struct('rel',REL,'ver','test','proc',struct('savename',REL.filename));
            withLabel = pd;
            withLabel.gamma_difftrt_label = s.gamma_difftrt_label;
            prov = psyrat_provenance_lines(withLabel);
            t.verifyTrue(any(startsWith(prov,'Supported Gamma dynamic two-facet difference')));
            prov = psyrat_provenance_lines(pd);
            t.verifyTrue(any(strcmp(prov,localExpectedFirstLine())));
            t.verifyFalse(any(startsWith(prov,'Supported Gamma')));
            %a malformed label keeps today's line
            bad = pd;
            bad.gamma_difftrt_label = struct('junk',1);
            t.verifyTrue(any(strcmp(psyrat_provenance_lines(bad),localExpectedFirstLine())));
            %the report: provenance and estimand note carry ONE label, at the
            %report's own selection
            report = psyrat_report(pd,'ngrid',3);
            t.verifyTrue(any(startsWith(report.provenance,'Supported Gamma')));
            t.verifyTrue(startsWith(report.estimand_note,'Supported Gamma'));
            report = psyrat_report(pd,'ngrid',3,'CI',0.90);
            t.verifyFalse(any(startsWith(report.provenance,'Supported Gamma')));
            t.verifyFalse(contains(report.estimand_note,'Supported Gamma dynamic'));
            t.verifyTrue(any(strcmp(report.provenance, ...
                'Not shown as Supported: gate_not_evaluated_for_selection.')));
            %the viewer: the note follows the displayed summary
            psyrat_startview_dynrel('psyrat_prefs',psyrat_defaults(),'psyrat_data',pd);
            fig = findall(0,'Type','figure','Name','Dynamic Reliability: View Results');
            t.assertNumElements(fig,1);
            note = findobj(fig,'Tag','psyrat_dynrel_restriction_note');
            t.verifyEqual(char(note.String),localExpectedScreen(),'before any summary');
            localPress(t,fig,'Plot reliability surface');
            t.verifyEqual(char(note.String),['Supported Gamma difference model: TEST LINE ' ...
                'analysis16 A result can carry this label while one or more of its reported ' ...
                'quantities have a mean marked not certified (tail k).']);
            close(fig,'force');
        end

        function testCarrierHunksKeepTodaysTextWhenTheResolverFails(t)
            %m1, m2: if the resolver is absent or errors, the summary and the
            %provenance lines print what they printed before. NEEDS THE
            %UNIT-9 DIFF APPLIED to be meaningful for the summary hunk.
            pd = PsyRATGammaDifftrtFewOccFixture.withCase(true,'n4');
            localShadowFunction(t,'psyrat_gamma_difftrt_qualification', ...
                ['function varargout = psyrat_gamma_difftrt_qualification(varargin)' newline ...
                'error(''TestGammaDifftrtCertificate:planted'',''Planted failure.'');' newline 'end' newline]);
            s = psyrat_dynrel_summary(pd.rel,'ngrid',3);
            t.verifyTrue(startsWith(s.design_note,'Gamma dynamic two-facet difference.'));
            if isfield(s,'gamma_difftrt_label')
                t.verifyEmpty(s.gamma_difftrt_label);
            end
            t.verifyEqual(psyrat_gamma_difftrt_lines(s,true),localExpectedLines(true));
            t.verifyTrue(any(strcmp(psyrat_provenance_lines(pd),localExpectedFirstLine())));
        end

        function testShadowedFunctionMakesTheCertificateUnavailable(t)
            %M1: the file MATLAB runs must be the hashed file. A copy of a
            %calculator put first on the path, byte for byte the same, still
            %makes the certificate unavailable: it is not the installed file.
            src = fullfile(t.projectRoot(),'subroutines','calculation','psyrat_gamma_difftrt_metrics.m');
            localShadowFunction(t,'psyrat_gamma_difftrt_metrics',fileread(src));
            C = psyrat_gamma_difftrt_certificate('summary');
            t.verifyEqual(C.status,'unavailable');
            t.verifyTrue(any(strcmp(C.reasons, ...
                'shadowed:subroutines/calculation/psyrat_gamma_difftrt_metrics.m')));
            F = psyrat_gamma_difftrt_certificate('fit_files');
            t.verifyEqual(F.status,'unavailable','The calculator is on both sides.');
        end

        function testTheMatlabStanThatRunsIsTheOneHashed(t)
            %M1 for the bundled directory: the copy first on the path is
            %hashed and recorded as outside the toolbox; its bytes decide.
            base = psyrat_gamma_difftrt_certificate('fit_files');
            t.assertEqual(base.status,'complete',localJoin(base.reasons));
            ms = 'bundled_dependents/MatlabStan-2.15.1.0';
            copy = fullfile(tempname,'MatlabStan-2.15.1.0');
            t.addTeardown(@() localRemoveFolder(fileparts(copy)));
            mkdir(fileparts(copy));
            copyfile(fullfile(t.projectRoot(),'bundled_dependents','MatlabStan-2.15.1.0'),copy);
            restoreCopy = localAddPath(t,copy);
            same = psyrat_gamma_difftrt_certificate('fit_files');
            t.assertEqual(same.status,'complete',localJoin(same.reasons));
            d = same.files(strcmp({same.files.path},ms));
            t.verifyEqual(d.location,'outside_toolbox');
            t.verifyEqual(same.files_digest,base.files_digest, ...
                'An identical copy that runs certifies the same.');
            localFlipByte(fullfile(copy,'StanFit.m'));
            other = psyrat_gamma_difftrt_certificate('fit_files');
            t.verifyNotEqual(other.files_digest,base.files_digest);
            %a lone class shadowing one anchor: a mixture of copies
            restoreCopy();
            lone = tempname;
            t.addTeardown(@() localRemoveFolder(lone));
            mkdir(lone);
            copyfile(fullfile(t.projectRoot(),'bundled_dependents','MatlabStan-2.15.1.0','StanFit.m'), ...
                fullfile(lone,'StanFit.m'));
            localAddPath(t,lone);
            mixed = psyrat_gamma_difftrt_certificate('fit_files');
            t.verifyTrue(any(strcmp(mixed.reasons,['shadowed:' ms])));
        end

        function testAPartialMstanPackageEarlierOnThePathIsSeen(t)
            %N3: the whole run-time tree in use must be one tree. A package
            %folder +mstan holding one of MatlabStan's functions, earlier on
            %the path, makes the certificate unavailable, although every
            %anchor still resolves into the bundled folder.
            ms = 'bundled_dependents/MatlabStan-2.15.1.0';
            base = psyrat_gamma_difftrt_certificate('fit_files');
            t.assertEqual(base.status,'complete',localJoin(base.reasons));
            part = tempname;
            t.addTeardown(@() localRemoveFolder(part));
            mkdir(fullfile(part,'+mstan'));
            copyfile(fullfile(t.projectRoot(),ms,'+mstan','read_lines.m'), ...
                fullfile(part,'+mstan','read_lines.m'));
            localAddPath(t,part);
            t.assertTrue(contains(which('mstan.read_lines'),part), ...
                'Control: the partial package shadows mstan.read_lines.');
            C = psyrat_gamma_difftrt_certificate('fit_files');
            t.verifyEqual(C.status,'unavailable');
            t.verifyTrue(any(strcmp(C.reasons,['shadowed:' ms])),localJoin(C.reasons));
        end

        function testTheCertificateDoesNotDependOnTheCurrentFolder(t)
            %N3: the same installed code certifies the same from the toolbox
            %root and from a folder that holds no code.
            %(teardowns run last first: clear, return to the folder, remove)
            empty = tempname;
            t.addTeardown(@() localRemoveFolder(empty));
            mkdir(empty);
            here = pwd;
            t.addTeardown(@() cd(here));
            cd(t.projectRoot());
            atRoot = psyrat_gamma_difftrt_certificate('fit_files');
            t.assertEqual(atRoot.status,'complete',localJoin(atRoot.reasons));
            cd(empty);
            elsewhere = psyrat_gamma_difftrt_certificate('fit_files');
            t.verifyEqual(elsewhere.status,'complete',localJoin(elsewhere.reasons));
            t.verifyEqual(elsewhere.files_digest,atRoot.files_digest);
            t.verifyEqual(localCanonical(pwd),localCanonical(empty), ...
                'The certificate restores the current folder.');
            %a copy of a closure file in the current folder runs instead of
            %the installed one, and is seen
            t.addTeardown(@localClearFunction,'psyrat_opt');
            copyfile(fullfile(t.projectRoot(),'subroutines','calculation','psyrat_opt.m'), ...
                fullfile(empty,'psyrat_opt.m'));
            C = psyrat_gamma_difftrt_certificate('fit_files');
            t.verifyTrue(any(strcmp(C.reasons,'shadowed:subroutines/calculation/psyrat_opt.m')), ...
                localJoin(C.reasons));
        end

        function testAFolderReachedThroughALinkIsTheSameFolder(t)
            %N3: paths are compared as files. MATLAB resolves a symbolic link
            %when a folder is added to the PATH (seen in the first run of this
            %class), but the CURRENT FOLDER may keep the link's spelling.
            %With the current folder the bundled MatlabStan reached through a
            %link, the current-folder reading names the link and the path
            %reading names the real folder; compared as text they differ,
            %compared as files they are the installed folder (location
            %'toolbox', same digest). Symbolic links need privileges on
            %Windows, so the test is skipped there.
            t.assumeFalse(ispc,'Symbolic links are not created on Windows here.');
            ms = 'bundled_dependents/MatlabStan-2.15.1.0';
            base = psyrat_gamma_difftrt_certificate('fit_files');
            t.assertEqual(base.status,'complete',localJoin(base.reasons));
            holder = tempname;
            link = fullfile(holder,'linked_matlabstan');
            %The link is removed as a link (never followed), then the empty
            %holder without recursion, so the bundled folder is never touched.
            t.addTeardown(@() localRemoveLink(link,holder));
            mkdir(holder);
            [status,msg] = system(sprintf('ln -s "%s" "%s"',fullfile(t.projectRoot(),ms),link));
            t.assumeEqual(status,0,['Could not create a symbolic link: ' msg]);
            here = pwd;
            t.addTeardown(@() cd(here));
            cd(link);
            t.assumeTrue(startsWith(which('StanModel'),link), ...
                'MATLAB resolved the link in the current folder as well; nothing to compare.');
            C = psyrat_gamma_difftrt_certificate('fit_files');
            t.assertEqual(C.status,'complete',localJoin(C.reasons));
            d = C.files(strcmp({C.files.path},ms));
            t.verifyEqual(d.location,'toolbox');
            t.verifyEqual(C.files_digest,base.files_digest);
        end

        function testGeneratedAndBackupFilesDoNotChangeTheDirectoryHash(t)
            %m7: stan_home.m (rewritten on the user's machine), *.asv and *~
            %are excluded by rule; any other added file counts.
            root = localFreshRoot(t);
            base = psyrat_gamma_difftrt_certificate('fit_files',struct('root',root));
            t.assertEqual(base.status,'complete',localJoin(base.reasons));
            ms = fullfile(root,'bundled_dependents','MatlabStan-2.15.1.0');
            localWrite(fullfile(ms,'+mstan','stan_home.m'), ...
                ['function d = stan_home()' newline 'd = ''/elsewhere'';' newline]);
            localWrite(fullfile(ms,'StanFit.asv'),'x');
            localWrite(fullfile(ms,'StanModel.m~'),'x');
            same = psyrat_gamma_difftrt_certificate('fit_files',struct('root',root));
            t.verifyEqual(same.files_digest,base.files_digest);
            localWrite(fullfile(ms,'notes.txt'),'x');
            other = psyrat_gamma_difftrt_certificate('fit_files',struct('root',root));
            t.verifyNotEqual(other.files_digest,base.files_digest);
        end

        function testCmdStanBuildIdentityEntersTheFitDigest(t)
            %M2: the CmdStan home's make/local and stanc and the echoed stanc
            %version and flags are in the digest; anything unreadable makes
            %the certificate unavailable.
            REL = localHealthy(t,true);
            F0 = psyrat_gamma_difftrt_certificate('fit',REL);
            t.assertEqual(F0.status,'complete',localJoin(F0.reasons));
            R = REL;
            R.out.sampler_diag{1}.cmdstan_build.make_local_sha256 = repmat('f',1,64);
            F = psyrat_gamma_difftrt_certificate('fit',R);
            t.verifyEqual(F.status,'complete');
            t.verifyNotEqual(F.digest,F0.digest,'Another make/local is another build.');
            R = REL;
            R.out.sampler_diag{1}.cmdstan_build.stanc_sha256 = repmat('d',1,64);
            F = psyrat_gamma_difftrt_certificate('fit',R);
            t.verifyNotEqual(F.digest,F0.digest,'Another stanc is another build.');
            R = REL;
            R.out.sampler_diag{1}.args_echo.stancflags{2} = '--O1';
            F = psyrat_gamma_difftrt_certificate('fit',R);
            t.verifyTrue(any(strcmp(F.reasons,'cmdstan_build_unavailable:stratum1:stanc_echo_unavailable')));
            R = REL;
            R.out.sampler_diag{1}.cmdstan_build.stanc_sha256 = '';
            F = psyrat_gamma_difftrt_certificate('fit',R);
            t.verifyTrue(any(strcmp(F.reasons,'cmdstan_build_unavailable:stratum1:stanc_unreadable')));
            R = REL;
            R.out.sampler_diag{1} = rmfield(R.out.sampler_diag{1},'cmdstan_build');
            F = psyrat_gamma_difftrt_certificate('fit',R);
            t.verifyTrue(any(strcmp(F.reasons,'cmdstan_build_unavailable:stratum1:not_captured')));
            %the empty-program hash storeconv writes when it cannot read the
            %source is not a program
            R = REL;
            R.out.conv.data{1}{1,8}.model_source_hash = psyrat_hash_struct({});
            F = psyrat_gamma_difftrt_certificate('fit',R);
            t.verifyTrue(any(strcmp(F.reasons,'emitted_program_unavailable:stratum1')));
        end

        function testAnEditDuringTheRunIsNotAttributedToIt(t)
            %m13: the fit side hashed at the start of the run must equal the
            %fit side at finalize.
            REL = localHealthy(t,true);
            start = psyrat_gamma_difftrt_certificate('fit_files');
            C = psyrat_gamma_difftrt_certificate('record',REL,struct('files_at_start',start));
            t.verifyEqual(C.fit.status,'complete',localJoin(C.fit.reasons));
            moved = start;
            moved.files_digest = repmat('9',1,64);
            C = psyrat_gamma_difftrt_certificate('record',REL,struct('files_at_start',moved));
            t.verifyEqual(C.fit.status,'unavailable');
            t.verifyTrue(any(strcmp(C.fit.reasons,'fit_side_changed_during_run')));
            C = psyrat_gamma_difftrt_certificate('record',REL,struct('files_at_start',{[]}));
            t.verifyTrue(any(strcmp(C.fit.reasons,'fit_side_not_hashed_at_start')));
            %and finalize passes the start record prefit made
            t.verifyEqual(REL.out.gamma_difftrt_certificate.fit.files_digest_at_start, ...
                REL.out.gamma_difftrt_certificate.fit.files_digest);
        end

        function testTheCertificateIsBoundToTheDrawsAndToTheInstalledTree(t)
            %m5: replaced b draws, or a stored certificate made from a copied
            %tree, never carry the label.
            REL = localHealthy(t,true);
            T = localTestTable(REL,'supported','supported');
            R = REL;
            b = cell2mat(R.out.b{1});
            R.out.b{1} = num2cell(b(end:-1:1,:));
            L = psyrat_gamma_difftrt_qualification(R,[],struct('label_table',T));
            t.verifyTrue(any(strcmp(L.analysis16.reasons,'fit_certificate_not_bound_to_these_draws')));
            R = REL;
            R.out.gamma_difftrt_certificate.fit.root_source = 'test_override';
            L = psyrat_gamma_difftrt_qualification(R,[],struct('label_table',T));
            t.verifyEqual(L.analysis16.reasons,{'fit_certificate_test_override'});
        end

        function testCheapProvenanceIsCheckedBeforeAnyHash(t)
            %m8: a result whose stored records already rule the label out
            %causes no hashing of the installed code.
            legacy = PsyRATGammaGateFixture.build('Subject',true);
            L = psyrat_gamma_difftrt_qualification(legacy,[],struct('label_table', ...
                localTestTable(localHealthy(t,true),'supported','supported')));
            t.verifyFalse(L.certificates.checked);
            t.verifyEqual(L.analysis16.label,'development_only');
        end

        function testAStoredPassAtAllKindsCoversASubsetOfKinds(t)
            %Reading 4 (a reading of the orchestrating session, to be
            %confirmed by the maintainer): an analysis-16 stored PASS at the
            %three participant kinds covers one displayed kind; a stored FAIL
            %does not.
            REL = localHealthy(t,true);
            T = localTestTable(REL,'supported','supported');
            [fn,counter] = localCountingGate(localGate(t,true));
            L = psyrat_gamma_difftrt_qualification(REL,struct('reltype',3), ...
                struct('label_table',T,'gate_fn',fn));
            t.verifyEqual(counter('n'),0);
            t.verifyEqual(L.analysis16.label,'supported',localJoin(L.analysis16.reasons));
            t.verifyEqual(L.analysis16.qualification_source,'stored_fit_verdict');
            R = localFinalize(localRaw(t,true),localFailedGate(localGate(t,true),'analysis16'), ...
                'Category','allowed');
            [fn,counter] = localCountingGate(localGate(t,true));
            L = psyrat_gamma_difftrt_qualification(R,struct('reltype',3), ...
                struct('label_table',T,'gate_fn',fn));
            t.verifyEqual(counter('n'),1,'A stored fail at three kinds says nothing about one.');
            t.verifyEqual(L.analysis16.qualification_source,'gate_evaluated');
            L = psyrat_gamma_difftrt_qualification(R,[],struct('label_table',T));
            t.verifyEqual(L.analysis16.status,'unqualified','The same kinds reuse the fail.');
        end

        function testAnalysis15AtOneKindReusesItsVerdictOnlyAfterAnAnalysis16Pass(t)
            %Under the gate's ONE LIMIT a gate run at one kind can fail
            %analysis 15 through that kind's participant table, so the stored
            %analysis-15 verdict of an analysis-16 result stands for a subset
            %of the kinds only when the stored analysis-16 verdict passed.
            REL = localHealthy(t,true);
            T = localTestTable(REL,'supported','supported');
            L = psyrat_gamma_difftrt_qualification(REL,struct('reltype',2), ...
                struct('label_table',T,'allow_gate',false));
            t.verifyEqual(L.analysis15.qualification_source,'stored_fit_verdict');
            t.verifyEqual(L.analysis15.label,'supported',localJoin(L.analysis15.reasons));
            %analysis 16 failed at fit time (analysis 15 passed): at one kind
            %the analysis-15 verdict is not reused
            R = localFinalize(localRaw(t,true),localFailedGate(localGate(t,true),'analysis16'), ...
                'Category','allowed');
            t.assertEqual(R.out.conv.gamma_difftrt_qualification.analysis15.qualified,true, ...
                'Fixture control: analysis 15 passed at fit time.');
            L = psyrat_gamma_difftrt_qualification(R,struct('reltype',2), ...
                struct('label_table',T,'allow_gate',false));
            t.verifyEqual(L.analysis15.label,'development_only');
            t.verifyTrue(any(strcmp(L.analysis15.reasons, ...
                'analysis15_stored_verdict_needs_stored_analysis16_pass')),localJoin(L.analysis15.reasons));
            t.verifyTrue(any(strcmp(L.analysis15.reasons,'gate_not_evaluated_for_selection')));
            %at the three kinds the stored analysis-15 pass stands
            L = psyrat_gamma_difftrt_qualification(R,[],struct('label_table',T,'allow_gate',false));
            t.verifyEqual(L.analysis15.label,'supported',localJoin(L.analysis15.reasons));
        end

        function testReadingSwitchComparesTheInstalledFitSideWithTheTable(t)
            %Reading 2 (its default a reading of the orchestrating session, to
            %be confirmed by the maintainer): off by default; on, the files of
            %the INSTALLED fit side must be one of the table's
            %validated_fit_files_digest, never compared with the result's own
            %stored files, so that listing a re-issued digest restores the
            %label of results fitted before the edit.
            REL = localHealthy(t,true);
            T = localTestTable(REL,'supported','supported');
            installed = psyrat_gamma_difftrt_certificate('fit_files');
            t.assertEqual(installed.status,'complete',localJoin(installed.reasons));
            %off: neither the table's list nor the stored files matter
            T.analysis16.validated_fit_files_digest = repmat('8',1,64);
            L = psyrat_gamma_difftrt_qualification(REL,[],struct('label_table',T));
            t.verifyEqual(L.analysis16.label,'supported','Off: the stored fit provenance stands.');
            %on, the installed fit side not listed (an edit after validation)
            T.require_installed_fit_side = true;
            L = psyrat_gamma_difftrt_qualification(REL,[],struct('label_table',T));
            t.verifyEqual(L.analysis16.label,'development_only');
            t.verifyTrue(any(strcmp(L.analysis16.reasons,'installed_fit_side_not_validated')));
            %on, the re-issued digest added to the list: the label returns,
            %also for a result whose own stored files differ (fitted before)
            T.analysis16.validated_fit_files_digest = {repmat('8',1,64),installed.files_digest};
            R = REL;
            R.out.gamma_difftrt_certificate.fit.files_digest = repmat('7',1,64);
            L = psyrat_gamma_difftrt_qualification(R,[],struct('label_table',T));
            t.verifyEqual(L.analysis16.label,'supported',localJoin(L.analysis16.reasons));
            t.verifyEqual(L.certificates.installed_fit_files_digest,installed.files_digest);
            %on, an empty list accepts nothing
            T.analysis16.validated_fit_files_digest = '';
            L = psyrat_gamma_difftrt_qualification(REL,[],struct('label_table',T));
            t.verifyTrue(any(strcmp(L.analysis16.reasons,'label_table_fit_files_digest_missing')));
            S = psyrat_gamma_difftrt_label_table();
            t.verifyFalse(S.require_installed_fit_side,'The shipped default is off.');
            t.verifyEqual(S.analysis16.validated_fit_files_digest,'');
        end

        function testRegionThatCannotBeCheckedHasItsOwnNotice(t)
            %m3: bounds set, stored design unreadable: no silent keep. The
            %number of scores (NOBS) is made unreadable: the region reads it,
            %the gate does not. The design record is a gate input, so the
            %stored verdict is not reused and the gate is evaluated (a
            %counting stand-in returning the passing record of this result).
            REL = localHealthy(t,true);
            T = localTestTable(REL,'supported','supported');
            T.analysis16.region.scores = [1 1e9];
            R = REL;
            R.out.gamma_difftrt_design{1}.NOBS = NaN;
            [fn,counter] = localCountingGate(localGate(t,true));
            L = psyrat_gamma_difftrt_qualification(R,[],struct('label_table',T,'gate_fn',fn));
            t.verifyEqual(counter('n'),1);
            t.verifyEqual(L.analysis16.label,'supported',localJoin(L.analysis16.reasons));
            t.verifyEqual(L.analysis16.region_unchecked,true);
            t.verifyEmpty(L.analysis16.outside_region);
            summ = struct('gamma_difftrt_target',R.out.gamma_difftrt_target,'gamma_difftrt_label',L);
            lines = psyrat_gamma_difftrt_lines(summ,true);
            t.verifyEqual(nnz(startsWith(lines,'The tested region of the validation could not be checked')),1);
            L = psyrat_gamma_difftrt_qualification(REL,[],struct('label_table',T));
            t.verifyEqual(L.analysis16.region_unchecked,false);
        end

        function testStaleSensitivityRecordIsReportedStale(t)
            %A record made under other summary code is never shown as current
            %(Spec 3.1, "A missing sensitivity result is never presented as a
            %completed sensitivity analysis"; unit 8b table, record_stale).
            %Needs the summary-closure check of the unit-9 report in
            %psyrat_gamma_difftrt_sensitivity_table.
            REL = PsyRATGammaGateFixture.build();
            REL.out.nocc(1) = 2;
            REL.seed = 12345;
            REL.priors = psyrat_default_priors();
            rec = psyrat_gamma_difftrt_sensitivity(REL,1);
            t.assertEqual(rec.status,'computed',localJoin(rec.reasons));
            Cs = psyrat_gamma_difftrt_certificate('summary');
            t.assertEqual(Cs.status,'complete',localJoin(Cs.reasons));
            %current
            R = REL;
            rec.summary_closure_hash = Cs.digest;
            R.out.gamma_difftrt_sensitivity = {rec};
            T = psyrat_gamma_difftrt_sensitivity_table(R,1,[],[]);
            t.verifyNotEqual(T.status,'record_stale',localJoin(T.reasons));
            t.verifyTrue(T.closure_hash_verified);
            %made by other summary code
            R.out.gamma_difftrt_sensitivity{1}.summary_closure_hash = repmat('0',1,64);
            T = psyrat_gamma_difftrt_sensitivity_table(R,1,[],[]);
            t.verifyEqual(T.status,'record_stale');
            t.verifyFalse(T.complete);
            t.verifyTrue(any(strcmp(T.reasons,'record_stale:summary_closure')));
            t.verifyFalse(any([T.rows.available]),'No row of a stale record is shown.');
            %not certified (empty): not stale, never verified
            R.out.gamma_difftrt_sensitivity{1}.summary_closure_hash = '';
            T = psyrat_gamma_difftrt_sensitivity_table(R,1,[],[]);
            t.verifyNotEqual(T.status,'record_stale');
            t.verifyFalse(T.closure_hash_verified);
        end

        function testTheSensitivityCopyCarriesNoCertificate(t)
            %N4: the alternative-prior copy of the sensitivity table
            %(local_replace) holds replaced occasion SDs, which the
            %certificate does not bind; it reaches the label resolver (through
            %the summary the seam calls) only WITHOUT its certificate. A
            %recording resolver logs, for every call, whether the result
            %carries a certificate and the row count and sum of its stratum-1
            %occasion SDs. One-row results are the seam's own order probes.
            REL = localHealthy(t,true);
            REL.out.nocc(1) = 2;
            rec = psyrat_gamma_difftrt_sensitivity(REL,1);
            t.assertEqual(rec.status,'computed',localJoin(rec.reasons));
            sdocc = cell2mat(REL.out.sd_occ{1});
            file = localShadowFunction(t,'psyrat_gamma_difftrt_qualification', ...
                ['function L = psyrat_gamma_difftrt_qualification(REL,varargin)' newline ...
                '%TEST SHADOW written by TestGammaDifftrtCertificate: records each call.' newline ...
                'L = [];' newline ...
                'x = cell2mat(REL.out.sd_occ{1});' newline ...
                'fid = fopen(fullfile(fileparts(mfilename(''fullpath'')),''calls.txt''),''a'');' newline ...
                'fprintf(fid,''%d %d %.17g\n'',isfield(REL.out,''gamma_difftrt_certificate''), ' ...
                'size(x,1),sum(x(:)));' newline ...
                'fclose(fid);' newline 'end' newline]);
            T = psyrat_gamma_difftrt_sensitivity_table(REL,1,[],rec);
            t.assertTrue(any([T.rows(2:end).available]), ...
                ['Control: an alternative-prior row was computed: ' localJoin(T.reasons)]);
            calls = fullfile(fileparts(file),'calls.txt');
            t.assertTrue(isfile(calls),'Control: the summary called the resolver.');
            v = sscanf(fileread(calls),'%f',[3 Inf])';
            whole = v(:,2) == size(sdocc,1);
            replaced = whole & v(:,3) ~= sum(sdocc(:));
            t.assertTrue(any(replaced),'Control: the resolver was shown the alternative-prior copy.');
            t.verifyTrue(all(v(replaced,1) == 0), ...
                'The alternative-prior copy reached the resolver with its certificate.');
            t.verifyTrue(any(whole & ~replaced & v(:,1) == 1), ...
                'Control: the fitted result reached the resolver with its certificate.');
        end

        function testFillingTheTableChangesNoProgramAndNoCalculatorOutput(t)
            %Spec 3.4: "It is verified by test that filling the table changes
            %no emitted program and no calculator output."
            REL = localHealthy(t,true);
            before = localOutputs(REL);
            T = localTestTable(REL,'supported','supported');
            T.analysis15.region.participants = [1 5];
            T.analysis16.region.participants = [1 5];
            file = localShadowLabelTable(t,T);
            [~,shadowFolder] = fileparts(fileparts(file));
            t.assertTrue(contains(which('psyrat_gamma_difftrt_label_table'),shadowFolder), ...
                'Control: the filled table shadows the shipped one.');
            L = psyrat_gamma_difftrt_qualification(REL);
            t.assertEqual(L.analysis16.status,'validated_label', ...
                ['Control: the filled table is in force: ' localJoin(L.analysis16.reasons)]);
            after = localOutputs(REL);
            for f = fieldnames(before)'
                t.verifyTrue(isequaln(after.(f{1}),before.(f{1})), ...
                    [f{1} ' changed when the label table was filled.']);
            end
        end
    end
end

% =========================================================================
% Fixtures
% =========================================================================

function REL = localRaw(t,subject)
%A synthetic result as a shipped fit leaves it BEFORE finalize.
key = sprintf('raw%d',subject);
if ~isKey(t.Store,key)
    REL = PsyRATGammaGateFixture.build('Subject',subject);
    t.Store(key) = localAsShippedFit(t,REL);
end
REL = t.Store(key);
end

function G = localGate(t,subject)
%The real gate of the raw result at the default selection (grid 3: the gate's
%corners do not depend on the grid).
key = sprintf('gate%d',subject);
if ~isKey(t.Store,key)
    t.Store(key) = psyrat_gamma_difftrt_gate(localRaw(t,subject),struct('ngrid',3));
end
G = t.Store(key);
end

function REL = localHealthy(t,subject)
%The raw result after the REAL finalize with a passing gate.
key = sprintf('healthy%d',subject);
if ~isKey(t.Store,key)
    G = localGate(t,subject);
    t.assertTrue(G.analysis15.passed,['Fixture control: ' localJoin(G.analysis15.reasons)]);
    t.Store(key) = localFinalize(localRaw(t,subject),G);
end
REL = t.Store(key);
end

function REL = localAsShippedFit(t,REL)
%What a shipped CmdStan fit stores that the gate fixture does not: seed,
%priors, engine, early check, target stamp, the shipped sampler arguments, the
%CmdStan version, stanc version and flags echoed by every chain and the build
%hashes of the CmdStan home (stored by the capture once the unit-9 addition is
%made; planted here, 'absent' make/local and a stand-in stanc hash), and the
%program and data hashes of the convergence record.
REL.seed = 12345;
REL.priors = psyrat_default_priors();
REL.engine = 'cmdstan';
REL.nchains = 4;
REL.psyratver = 'test';
REL.filename = 'certificate_fixture.psyrat';
REL.out.conv.converged = 1;
[~,REL.out.gamma_difftrt_target] = psyrat_gamma_difftrt_target(REL);
for s = 1:numel(REL.out.labels)
    a = REL.out.sampler_diag{s}.args;
    a.adapt_delta = 0.95;
    a.max_treedepth = 12;
    a.init = 0.1;
    a.nchains = 4;
    a.num_warmup = 1000;
    a.num_samples = 2000;
    a.seed = 12345;
    a.threads_per_chain_requested = 1;
    a.num_threads = [];
    REL.out.sampler_diag{s}.args = a;
    REL.out.sampler_diag{s}.args_echo.stan_version = repmat({'2.38.0'},1,4);
    REL.out.sampler_diag{s}.args_echo.stanc_version = repmat({'stanc3 v2.38.0'},1,4);
    REL.out.sampler_diag{s}.args_echo.stancflags = repmat({'<empty>'},1,4);
    REL.out.sampler_diag{s}.cmdstan_build = struct('make_local_sha256','absent', ...
        'stanc_sha256',repmat('e',1,64),'make_settings_sha256',repmat('c',1,64), ...
        'reasons',{cell(1,0)});
    m = REL.out.conv.data{s}{1,8};
    m.model_source_hash = localGoldenProgramHash(t);
    m.model_data_hash = psyrat_hash_struct(struct('stratum',s));
    REL.out.conv.data{s}{1,8} = m;
end
end

function REL = localFinalize(REL,G,varargin)
%The run record postfit leaves for one shipped fit, then the REAL finalize.
p = inputParser;
p.addParameter('FixedCenters',false);
p.addParameter('Category','passed');
p.parse(varargin{:});
o = p.Results;
P = psyrat_gamma_difftrt_policy();
n = 15 + strcmp(REL.analysis,'ic_diff_dynrel_sserrvar_trt');
args = {};
if isfield(REL.out,'sampler_diag')
    args = cellfun(@(d) d.args,REL.out.sampler_diag,'UniformOutput',false);
end
att = struct('attempt',1,'num_warmup',1000,'num_samples',2000,'seed',12345, ...
    'sampler_args',{args},'nstrata',numel(REL.out.labels),'gate',G, ...
    'gate_category',o.Category,'decision','accept','decision_reason','gate_passed', ...
    'wall_cap_value','');
gstate = struct('schema',1,'analysis',n,'analysis_name',REL.analysis, ...
    'policy_version',P.version,'final_gate',G,'attempts',att,'gate_calls',1, ...
    'interactive',false,'setting_source','shipped', ...
    'dev_inputs',struct('fixed_centers',o.FixedCenters,'wall_cap_set',false));
%What prefit records at the start of a run: the fit side as installed
%([] when the certificate cannot be called, as prefit does).
%(gstate is read inside the evalc string below.)
try
    gstate.fit_files_at_start = psyrat_gamma_difftrt_certificate('fit_files'); %#ok<STRNU>
catch
    gstate.fit_files_at_start = []; %#ok<STRNU>
end
evalc('REL = psyrat_gamma_difftrt_finalize(REL,gstate);');
end

function T = localTestTable(REL,label15,label16)
%A TEST label table (opts.label_table) whose validated digests are those of
%the installed code, as finalize recorded them for REL. Pre-freeze review,
%C2: an entry above Development-only is honored only when it is complete,
%so the table also names a record and sets every required region bound,
%wide enough that every fixture of this file lies inside (no notice).
T = psyrat_gamma_difftrt_label_table();
C = REL.out.gamma_difftrt_certificate;
T.record = 'TEST RECORD (TestGammaDifftrtCertificate)';
names = {'analysis15','analysis16'};
labels = {label15,label16};
for a = 1:2
    T.(names{a}).label = labels{a};
    T.(names{a}).text = ['TEST LINE ' names{a}];
    T.(names{a}).region = localWideRegion();
    T.(names{a}).validated_fit_digest = C.fit.digest;
    T.(names{a}).validated_summary_digest = C.summary_at_fit.digest;
end
end

function r = localWideRegion()
%Every required region bound set (label table header, REQUIRED BOUNDS), wide
%enough to hold the fixture's complete grid. The optional strata bound is empty.
r = struct('participants',[0 1e9],'occasions',[0 1e9],'moderators',[0 1e9], ...
    'trials_per_cell',[0 1e9],'missing_cell_share',[0 0],'scores',[0 1e12], ...
    'strata',[]);
end

function G = localFailedGate(G,which)
%A real gate record with one or both analyses failed through an allowed code.
targets = {'analysis15','analysis16'};
if strcmp(which,'analysis16')
    targets = {'analysis16'};
end
for k = 1:numel(targets)
    g = G.(targets{k});
    g.passed = false;
    g.status = 'failed';
    %A standard-error failure. (Until policy version 4 this was 'khat_high';
    %a tail-k crossing is no longer a failure code of the gate, owner ruling
    %1 of 2026-11-20.)
    g.codes = {'mcse_rel_mean_high'};
    g.reasons = {'mcse_rel_mean_high:planted'};
    G.(targets{k}) = g;
end
end

function [fn,counter] = localCountingGate(G)
%A gate stand-in that counts its calls (a handle object holds the count) and
%returns the record G.
counter = containers.Map({'n'},{0});
fn = @(REL,sel) localCountAndReturn(counter,G);
end

function G = localCountAndReturn(counter,G)
%COUNTER is a containers.Map, a handle: the assignment changes the caller's
%object.
counter('n') = counter('n') + 1; %#ok<NASGU>
end

function hex = localGoldenProgramHash(t)
%psyrat_storeconv's model_source_hash of the committed one-moderator program
%(psyrat_hash_struct of the program lines, as MatlabStan reads them back).
golden = fullfile(t.projectRoot(),'tests','golden','stan','dynrel_gamma_ls_diff_trt_onefacet.stan');
lines = regexp(fileread(golden),'(\r\n|\n|\r)','split')';
if ~isempty(lines) && isempty(lines{end})
    lines(end) = [];
end
hex = psyrat_hash_struct(lines);
end

function out = localOutputs(REL)
%Emitted programs and Stan data of both analyses, and the calculator and seam
%outputs on REL, with the presentation fields of the summary removed.
for analysis = [15 16]
    tbl = PsyRATRenewalBattery.inputTable(analysis,1,1);
    [code,~,data,errid] = PsyRATRenewalBattery.emit(tbl,analysis);
    out.(sprintf('program%d',analysis)) = code;
    out.(sprintf('stan_data%d',analysis)) = data;
    out.(sprintf('emit_error%d',analysis)) = errid;
end
s = psyrat_dynrel_summary(REL,'ngrid',3);
for f = PsyRATRenewalBattery.PresentationFields
    if isfield(s,f{1})
        s = rmfield(s,f{1});
    end
end
out.summary = s;
out.seam = psyrat_gamma_difftrt_reported_draws(REL,1,struct('ngrid',3));
out.gate = psyrat_gamma_difftrt_gate(REL,struct('ngrid',2));
end

% =========================================================================
% Expected texts (literals; not read from the carriers)
% =========================================================================

function lines = localExpectedLines(perpart)
lines = { ...
    ['Gamma dynamic two-facet difference: component recovery and ' ...
    'Monte Carlo precision must be assessed for the fitted design; few occasion levels ' ...
    'can leave observed-scale components poorly estimated.']; ...
    ['Surface: population mean components and highest-order remainder plus ' ...
    'population-marginal observation variance.']; ...
    ['Covariance: independent observation errors; all model-implied shared-factor mean ' ...
    'covariances, including the highest-order remainder, are retained.']; ...
    ['Counts: nested shared ordinal trial levels and equal shared occasion sets; balanced ' ...
    'crossed D-study projection, not the exact variance of irregular observed averages.']};
if perpart
    lines = [lines; { ...
        ['Participant coefficients: population mean components and remainder at own z, ' ...
        'plus own observation variance; this is not a fully person-conditioned decomposition.']; ...
        ['Participant counts: per-event median trials per occupied occasion; nocc_projection ' ...
        'is the selected common D-study occasion count used for coefficients. Observed ' ...
        'occs1/occs2 are descriptive only.']}];
end
end

function s = localExpectedFirstLine()
lines = localExpectedLines(false);
s = lines{1};
end

function s = localExpectedScreen()
s = ['Gamma dynamic two-facet difference. Review the recovery evidence ' ...
    'for each coefficient and the diagnostics for this fit.'];
end

function p = localPresentationFiles()
%The carriers and the label table: outside both sides (Spec 3.4, 3.5).
p = {'subroutines/estimation/psyrat_gamma_difftrt_label_table.m', ...
    'subroutines/tables/psyrat_gamma_difftrt_lines.m', ...
    'subroutines/tables/psyrat_gamma_difftrt_sensitivity_rows.m', ...
    'subroutines/tables/psyrat_gamma_difftrt_mark_table.m', ...
    'subroutines/tables/psyrat_gamma_difftrt_gate_lines.m', ...
    'subroutines/guis/psyrat_startview_dynrel.m', ...
    'subroutines/plotting/psyrat_dynrelplot.m', ...
    'subroutines/tables/psyrat_provenance_lines.m', ...
    'subroutines/tables/psyrat_write_table.m', ...
    'subroutines/filefunctions/psyrat_replace_workbook.m', ...
    'subroutines/calculation/psyrat_report.m', ...
    'subroutines/tables/psyrat_gamma_difftrt_fewocc.m', ...
    'subroutines/estimation/psyrat_gamma_difftrt_fewocc_console.m'};
end

% =========================================================================
% Files, roots and shadows
% =========================================================================

function root = localFreshRoot(t)
%A copy of every closure entry that exists, at its relative path, in a new
%temporary folder removed after the test. No repository file is touched.
src = t.projectRoot();
root = tempname;
mkdir(root);
t.addTeardown(@() localRemoveFolder(root));
E = psyrat_gamma_difftrt_certificate('lists');
for k = 1:numel(E)
    from = fullfile(src,E(k).path);
    to = fullfile(root,E(k).path);
    if strcmp(E(k).kind,'directory')
        if exist(from,'dir') == 7
            localEnsureFolder(fileparts(to));
            copyfile(from,to);
        end
    elseif exist(from,'file') == 2
        localEnsureFolder(fileparts(to));
        copyfile(from,to);
    end
end
end

function localFlipByte(file)
%Change one byte in the middle of FILE (the lowest bit), in place. The file
%is a copy that is hashed, never run.
fid = fopen(file,'r');
b = fread(fid,Inf,'*uint8');
fclose(fid);
k = ceil(numel(b) / 2);
b(k) = bitxor(b(k),uint8(1));
fid = fopen(file,'w');
fwrite(fid,b,'uint8');
fclose(fid);
end

function localWrite(file,text)
fid = fopen(file,'w');
fprintf(fid,'%s',text);
fclose(fid);
end

function localEnsureFolder(folder)
if exist(folder,'dir') ~= 7
    mkdir(folder);
end
end

function localRemoveFolder(folder)
if exist(folder,'dir') == 7
    rmdir(folder,'s');
end
end

function localDelete(file)
if isfile(file)
    delete(file);
end
end

function [file,unshadow] = localShadowFunction(t,name,body,extra)
%Write function NAME with BODY into a new folder put FIRST on the path, so
%that it is called instead of the repository's function; undone after the
%test (the teardown is registered before the path changes). UNSHADOW undoes
%it at once (restores the path as it was, clears the name, removes the
%folder); it may run again in the teardown, harmlessly. EXTRA is an
%optional struct whose fields are saved as variables in extra.mat beside it.
folder = tempname;
p0 = path;
unshadow = @() localUnshadow(folder,name,p0);
t.addTeardown(unshadow);
mkdir(folder);
if nargin >= 4 && ~isempty(extra)
    save(fullfile(folder,'extra.mat'),'-struct','extra');
end
file = fullfile(folder,[name '.m']);
localWrite(file,body);
addpath(folder);
clear(name);
end

function localUnshadow(folder,name,p0)
path(p0);
clear(name);
localRemoveFolder(folder);
end

function localClearFunction(name)
clear(name);
end

function c = localCanonical(p)
%The canonical path of an existing folder (links resolved), for comparing
%two spellings of one folder.
f = java.io.File(p);
c = char(f.getCanonicalPath());
end

function tf = localSameFile(a,b)
%The expression of local_same_path (psyrat_gamma_difftrt_certificate.m),
%verbatim, without its try.
fa = java.io.File(a);
fb = java.io.File(b);
tf = logical(java.nio.file.Files.isSameFile(fa.toPath(),fb.toPath()));
end

function localRemoveLink(link,holder)
%Remove a symbolic link itself (java.nio.file.Files.deleteIfExists does not
%follow it), then the holder folder WITHOUT recursion.
try
    f = java.io.File(link);
    java.nio.file.Files.deleteIfExists(f.toPath());
catch
    %nothing to remove
end
if exist(holder,'dir') == 7
    rmdir(holder);
end
end

function restore = localAddPath(t,varargin)
%Put the folders first on the path for this test. The whole path as it was
%is restored after the test; RESTORE does it at once (it may run twice).
%ONLY FOR USE INSIDE A TEST METHOD: a teardown registered there runs before
%the TestMethodTeardown methods; registered from a TestMethodSetup method it
%would run after PsyRATTestBase restores the path and undo that restore.
p0 = path;
restore = @() path(p0);
t.addTeardown(restore);
addpath(varargin{:});
end

function file = localShadowLabelTable(t,T)
%A FILLED label table in place of the shipped one (Spec 3.4 says the table is
%outside the hashed code; this is how a test fills it without editing it).
body = ['function T = psyrat_gamma_difftrt_label_table()' newline ...
    '%TEST SHADOW written by TestGammaDifftrtCertificate: a filled label table.' newline ...
    'S = load(fullfile(fileparts(mfilename(''fullpath'')),''extra.mat''),''T'');' newline ...
    'T = S.T;' newline 'end' newline];
file = localShadowFunction(t,'psyrat_gamma_difftrt_label_table',body,struct('T',T));
end

function localPress(t,fig,label)
%Run the callback of the viewer's push button LABEL, as a click would.
btn = findobj(fig,'Style','pushbutton','String',label);
t.assertNumElements(btn,1,['No button ' label]);
cb = btn.Callback;
if iscell(cb)
    feval(cb{1},btn,[],cb{2:end});
else
    feval(cb,btn,[]);
end
end

function s = localSetPath(s,where,value)
s = setfield(s,where{:},value);
end

function s = localJoin(c)
%Reasons joined for a failure message; an empty list of any shape gives ''.
if isempty(c)
    s = '';
else
    s = strjoin(reshape(c,1,[]),' | ');
end
end

function hex = localSha256Text(txt)
md = java.security.MessageDigest.getInstance('SHA-256');
md.update(unicode2native(txt,'UTF-8'));
hex = lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
