classdef TestGammaDifftrtRenewalMachinery < PsyRATTestBase
    %TESTGAMMADIFFTRTRENEWALMACHINERY The machinery of the renewal battery, on synthetic inputs.
    %
    % Part of the ordinary unit suite. It tests the parts of
    % tests/helpers/PsyRATRenewalBattery.m that need no pin and no stored
    % draws: the canonical serialization (digest), the re-issue rule
    % (reissueCheck), the covered list against the certificate's closure, the
    % self-manifest (write, read, compare), the definition of the battery's
    % entries, and pinFolder. It reads NO file of the pin folder, so it does
    % not depend on the freeze, the machine or the MATLAB version.
    %
    % The battery itself (every output recomputed and compared with its pin)
    % is tests/integration/TestGammaDifftrtRenewalBattery.m, which runs only
    % when asked (its header gives the command).
    %
    % No CmdStan, no emission, no random numbers.

    properties
        %The path, current folder, DefaultFigureVisible and open figures at class setup
        %(PsyRATSessionGuard); the class teardown requires all of them again.
        SessionAtSetup
        %The same at each test's setup; the test's teardown requires it again.
        SessionAtTest
    end

    methods (TestMethodSetup)
        function recordTestSession(t)
            %Recorded after PsyRATTestBase's setup.
            t.SessionAtTest = PsyRATSessionGuard.snapshot();
        end
    end

    methods (TestMethodTeardown)
        function testLeftTheSessionAsItFoundIt(t)
            %PER-TEST LEAK CHECK (see TestGammaDifftrtCertificate).
            S = t.SessionAtTest;
            [leaked,msg] = PsyRATSessionGuard.compare(S);
            if leaked
                PsyRATSessionGuard.restore(S);
            end
            t.verifyFalse(leaked,['This test left the session changed: ' msg]);
        end
    end

    methods (TestClassSetup)
        function recordSessionState(t)
            t.SessionAtSetup = PsyRATSessionGuard.snapshot();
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
            t.verifyFalse(leaked,['TestGammaDifftrtRenewalMachinery left the session changed: ' msg]);
        end
    end

    methods (Test)

        function testCanonicalSerializationIsExactAndOnlyAsLooseAsIsequaln(t)
            %The digest separates what equality separates, and joins only
            %what isequaln joins (NaN payloads, the sign of zero, field order).
            d = @PsyRATRenewalBattery.digest;
            x = [1 2 3];
            y = x; y(2) = y(2) + eps(y(2));            %one unit in the last place
            t.verifyNotEqual(d(x),d(y),'A last-bit change must change the digest.');
            t.verifyNotEqual(d(x),d(x'),'The shape is part of the value.');
            t.verifyNotEqual(d(x),d(single(x)),'The class is part of the value.');
            t.verifyNotEqual(d(1),d(true),'double 1 and logical true differ here.');
            t.verifyNotEqual(d({1}),d(1),'A cell is not its content.');
            t.verifyNotEqual(d('ab'),d({'a','b'}));
            t.verifyNotEqual(d(struct('a',1,'b',2)),d(struct('a',2,'b',1)));
            t.verifyNotEqual(d(struct('a',{1,2})),d(struct('a',{2,1})), ...
                'The order of struct-array elements is part of the value.');
            t.verifyEqual(d(struct('a',1,'b',2)),d(struct('b',2,'a',1)), ...
                'Field order carries no value.');
            n1 = NaN;
            n2 = typecast(uint8([1 0 0 0 0 0 248 127]),'double');  %another NaN payload
            t.assertTrue(isnan(n2));
            t.verifyEqual(d([1 n1]),d([1 n2]),'Every NaN is one value, as isequaln reads it.');
            t.verifyEqual(d(0),d(-0),'-0 equals 0, as isequal reads it.');
            t.verifyNotEqual(d(NaN),d(0));
            T1 = table([1;2],{'a';'b'},'VariableNames',{'x','y'});
            T2 = T1; T2.x(2) = 3;
            t.verifyNotEqual(d(T1),d(T2));
            t.verifyEqual(d(T1),d(table([1;2],{'a';'b'},'VariableNames',{'x','y'})));
            t.verifyError(@() d(containers.Map()),'psyrat_canonical_digest:unsupportedClass');
            %categorical (participant identifiers keep the input's class)
            c1 = categorical({'p1';'p2'});
            t.verifyEqual(d(c1),d(categorical({'p1';'p2'})));
            t.verifyNotEqual(d(c1),d(categorical({'p2';'p1'})));
            t.verifyNotEqual(d(c1),d({'p1';'p2'}),'A categorical is not its text.');
            t.verifyNotEqual(d(c1),d(categorical({'p1';'p2'},{'p1','p2'},'Ordinal',true)));
            %m1 (third review): nothing is hashed lossily. A function handle
            %(an anonymous function's captured values are not in func2str) is
            %refused; table properties beyond the names are part of the
            %value; a sparse logical is tagged as sparse.
            t.verifyError(@() d(@sin),'psyrat_canonical_digest:unsupportedClass');
            t.verifyError(@() d(struct('f',@(x) x)),'psyrat_canonical_digest:unsupportedClass');
            U1 = table([1;2],'VariableNames',{'x'});
            U2 = U1;
            U2.Properties.VariableUnits = {'ms'};
            t.verifyNotEqual(d(U1),d(U2),'Units are part of a table.');
            U3 = U1;
            U3.Properties.Description = 'other';
            t.verifyNotEqual(d(U1),d(U3),'The description is part of a table.');
            U4 = U1;
            U4.Properties.UserData = 1;
            t.verifyNotEqual(d(U1),d(U4),'UserData is part of a table.');
            U5 = U1;
            U5 = addprop(U5,'Extra','table');
            t.verifyError(@() d(U5),'psyrat_canonical_digest:unsupportedClass', ...
                'Custom table properties are refused.');
            t.verifyNotEqual(d(sparse([true false])),d([true false]),'Sparse is tagged.');
            t.verifyEqual(d(sparse([true false])),d(sparse([true false])));
            %one implementation: the battery's digest is the toolbox's
            t.verifyEqual(d(struct('a',{1,'x'})),psyrat_canonical_digest(struct('a',{1,'x'})));
            t.verifyTrue(ismember('subroutines/importworkflow/psyrat_canonical_digest.m', ...
                PsyRATRenewalBattery.ManifestCode),'The measuring code is in the self-manifest (C3).');
            %pack and unpack are exact inverses on a stored-draw layout
            R.out.b = {num2cell(reshape(1:12,6,2))};
            R.out.cor_id = {num2cell(reshape(1:24,2,3,4))};
            t.verifyTrue(isequal(PsyRATRenewalBattery.unpack(PsyRATRenewalBattery.pack(R)),R));
        end

        function testReissueCheckSeparatesCoveredFromUncoveredChanges(t)
            %The rule itself, on synthetic closure tables (able to fail).
            base = {'fit','a.m','11'; 'summary','b.m','22'; ...
                'fit','bundled_dependents/MatlabStan-2.15.1.0/StanFit.m','33'};
            covered = {'b.m'};
            [c,u] = PsyRATRenewalBattery.reissueCheck(base,base,covered);
            t.verifyEmpty(c);
            t.verifyEmpty(u);
            moved = base;
            moved{2,3} = '99';                         %a covered file changed
            [c,u] = PsyRATRenewalBattery.reissueCheck(base,moved,covered);
            t.verifyEqual(c,{'b.m'});
            t.verifyEmpty(u);
            moved{1,3} = '98';                         %an uncovered file changed
            [~,u] = PsyRATRenewalBattery.reissueCheck(base,moved,covered);
            t.verifyEqual(u,{'a.m'});
            gone = base(2:3,:);                        %a file left the closure
            [~,u] = PsyRATRenewalBattery.reissueCheck(base,gone,covered);
            t.verifyEqual(u,{'a.m'});
            added = [base; {'fit','c.m','44'}];        %a file joined the closure
            [~,u] = PsyRATRenewalBattery.reissueCheck(base,added,covered);
            t.verifyEqual(u,{'c.m'});
            member = base;
            member{3,3} = '97';                        %a bundled member changed
            [~,u] = PsyRATRenewalBattery.reissueCheck(base,member,covered);
            t.verifyEqual(u,{'bundled_dependents/MatlabStan-2.15.1.0/StanFit.m'});
            unread = base;
            unread{2,3} = '';                          %an unhashable file is a change
            [c,u] = PsyRATRenewalBattery.reissueCheck(base,unread,covered);
            t.verifyEqual(c,{'b.m'});
            %Unit 9b (external review u09, finding 5): an installed file that
            %could not be hashed (shadowed, unreadable) is NEVER covered: the
            %battery ran another file under its name.
            t.verifyEqual(u,{'b.m'},'An unhashable covered file must block a re-issue.');
        end

        function testTheCoveredListNamesOnlyObservedClosureFiles(t)
            %The covered list names closure files only. It leaves out the two
            %large shared files (their post-sampling code is not exercised)
            %and the four files whose relevant behavior the battery does not
            %observe (PsyRATRenewalBattery, CoveredFiles; review N5).
            covered = PsyRATRenewalBattery.CoveredFiles;
            E = psyrat_gamma_difftrt_certificate('lists');
            t.verifyTrue(all(ismember(covered,{E.path})), ...
                'The covered list names a file outside the closure.');
            t.verifyEqual(numel(unique(covered)),numel(covered),'A covered file is listed twice.');
            notCovered = {'subroutines/estimation/psyrat_computevarcomp.m', ...
                'subroutines/estimation/psyrat_computevarcompwarp.m', ...
                'subroutines/estimation/psyrat_gamma_difftrt_prefit.m', ...
                'subroutines/filefunctions/psyrat_default_priors.m', ...
                'subroutines/calculation/psyrat_gamma_difftrt_target.m', ...
                'subroutines/filefunctions/psyrat_preflight_validate.m', ...
                'subroutines/estimation/psyrat_gamma_difftrt_certificate.m', ...
                'subroutines/estimation/psyrat_gamma_difftrt_qualification.m', ...
                'subroutines/estimation/psyrat_gamma_difftrt_policy.m'};
            for k = 1:numel(notCovered)
                t.verifyFalse(ismember(notCovered{k},covered),[notCovered{k} ' must not be covered.']);
            end
            t.verifyFalse(any(startsWith(covered,'bundled_dependents/')), ...
                'A bundled directory is never covered (CmdStan is never run).');
        end

        function testTheSelfManifestDetectsEveryChange(t)
            %The manifest machinery on a synthetic pin folder: written, read
            %back equal, and every changed, missing or extra entry reported.
            folder = tempname;
            t.addTeardown(@() localRemoveFolder(folder));
            mkdir(folder);
            names = PsyRATRenewalBattery.pinFileNames();
            for k = 1:numel(names)
                localWrite(fullfile(folder,names{k}),sprintf('synthetic %d',k));
            end
            M = PsyRATRenewalBattery.manifestRows(folder);
            t.verifyEqual(M(:,1)',[repmat({'code'},1,numel(PsyRATRenewalBattery.ManifestCode)), ...
                repmat({'pin'},1,numel(names))]);
            t.verifyEqual(M(:,2)',[PsyRATRenewalBattery.ManifestCode names]);
            %every code file of the battery exists, so its hash is readable
            t.verifyFalse(any(cellfun(@isempty,M(:,3))),'A manifest file could not be read.');
            file = fullfile(folder,'battery_manifest.txt');
            hex = PsyRATRenewalBattery.writeManifest(M,file);
            t.verifyEqual(hex,PsyRATRenewalBattery.sha256File(file));
            back = PsyRATRenewalBattery.readManifest(file);
            t.verifyEqual(back,M);
            [differ,missing,extra] = PsyRATRenewalBattery.compareManifest(back,M);
            t.verifyEmpty(differ);
            t.verifyEmpty(missing);
            t.verifyEmpty(extra);
            %a changed pin
            localWrite(fullfile(folder,names{1}),'changed');
            now = PsyRATRenewalBattery.manifestRows(folder);
            differ = PsyRATRenewalBattery.compareManifest(back,now);
            t.verifyEqual(differ,{['pin:' names{1}]});
            %a removed pin is unreadable now, hence different
            delete(fullfile(folder,names{2}));
            now = PsyRATRenewalBattery.manifestRows(folder);
            differ = PsyRATRenewalBattery.compareManifest(back,now);
            t.verifyTrue(ismember(['pin:' names{2}],differ));
            %an entry the recorded manifest lacks, and one no longer expected
            [~,missing,extra] = PsyRATRenewalBattery.compareManifest(back(2:end,:), ...
                [now; {'pin','unexpected.txt','00'}]);
            t.verifyEqual(missing,{[back{1,1} ':' back{1,2}]; 'pin:unexpected.txt'});
            t.verifyEmpty(extra);
            %a manifest with an unreadable file is refused
            bad = M;
            bad{1,3} = '';
            t.verifyError(@() PsyRATRenewalBattery.writeManifest(bad,fullfile(folder,'x.txt')), ...
                'PsyRATRenewalBattery:manifest');
        end

        function testSessionGuardIgnoresFiguresClosedSinceTheSnapshot(t)
            %m2 (third review): PsyRATTestBase closes every figure after each
            %test, so a figure open before a class started is always closed
            %by the class's end. That is not a leak and is not reported; a
            %figure left open is.
            f0 = figure('Visible','off');
            t.addTeardown(@() localCloseIfValid(f0));
            S = PsyRATSessionGuard.snapshot();
            close(f0,'force');
            [leaked,msg] = PsyRATSessionGuard.compare(S);
            t.verifyFalse(leaked,msg);
            f1 = figure('Visible','off','Name','left open');
            t.addTeardown(@() localCloseIfValid(f1));
            [leaked,msg] = PsyRATSessionGuard.compare(S);
            t.verifyTrue(leaked);
            t.verifyTrue(contains(msg,'left open'),msg);
            PsyRATSessionGuard.restore(S);
            t.verifyFalse(isvalid(f1),'restore closes the figure left open.');
        end

        function testTheEmissionPinsTheSamplersDataFileBytes(t)
            %Unit 9b (finding 10): every emission scenario also pins the bytes
            %of the data file MatlabStan's own serializer writes.
            names = PsyRATRenewalBattery.definitionEntryNames();
            S = PsyRATRenewalBattery.EmitScenarios;
            for k = 1:size(S,1)
                t.verifyTrue(any(strcmp(names,[S{k,1} ':stan_data_file_sha256'])),S{k,1});
            end
            R = PsyRATRenewalBattery.RunScenarios;
            for k = 1:size(R,1)
                t.verifyTrue(any(strcmp(names,[R{k,1} ':stan_data_file_sha256'])),R{k,1});
            end
            %the bytes follow the field ORDER, which the canonical digest ignores
            %(MatlabStan's root on the path for this test only; registered in
            %the test body, so it is undone before PsyRATTestBase's teardown)
            p0 = path;
            t.addTeardown(@path,p0);
            addpath(fullfile(t.projectRoot(),'bundled_dependents','MatlabStan-2.15.1.0'));
            folder = tempname;
            t.addTeardown(@() localRemoveFolder(folder));
            mkdir(folder);
            a = struct('N',2,'y',[1.5 2]);
            b = struct('y',[1.5 2],'N',2);
            t.verifyEqual(PsyRATRenewalBattery.digest(a),PsyRATRenewalBattery.digest(b));
            t.verifyNotEqual(PsyRATRenewalBattery.rdumpSha256(a,folder), ...
                PsyRATRenewalBattery.rdumpSha256(b,folder));
            t.verifyEmpty(dir(fullfile(folder,'*.R')),'The scratch data file is removed.');
            %Second review of 999267d, finding 12: a file already in the
            %scratch folder (the generator reuses an existing one) is neither
            %overwritten nor deleted; the one planted here has the fixed name
            %the helper used before the fix. Before the fix, mstan.rdump
            %truncated this file and the cleanup deleted it, so the checks
            %below failed.
            old = fullfile(folder,'.psyrat_renewal_rdump_scratch.data.R');
            fid = fopen(old,'w');
            t.assertGreaterThanOrEqual(fid,3,'premise: the planted file was created');
            fwrite(fid,uint8('keep me'));
            fclose(fid);
            h = PsyRATRenewalBattery.rdumpSha256(a,folder);
            t.verifyEqual(h,PsyRATRenewalBattery.rdumpSha256(a,folder), ...
                'The digest does not depend on the scratch file''s name.');
            t.verifyTrue(isfile(old),'A file already in the scratch folder is kept.');
            t.verifyEqual(fileread(old),'keep me', ...
                'A file already in the scratch folder is not overwritten.');
            d = dir(folder);
            t.verifyEqual(setdiff({d.name},{'.','..'}),{'.psyrat_renewal_rdump_scratch.data.R'}, ...
                'Each call removes its own scratch file and nothing else.');
        end

        function testARenewalPassNeedsTheFrozenManifestHash(t)
            %Unit 9b (finding 7, condition C3): a renewal pass requires the
            %freeze record's manifest hash and no pin-folder override; a
            %pre-freeze trial is an explicit mode that is never a renewal pass.
            m = @(trial,hash,override) PsyRATRenewalBattery.renewalMode(trial,hash,override);
            [mode,why] = m('','','');
            t.verifyEqual(mode,'refused');
            t.verifyTrue(contains(why,PsyRATRenewalBattery.ManifestHashEnv),why);
            [mode,why] = m('',repmat('a',1,64),'/some/folder');
            t.verifyEqual(mode,'refused');
            t.verifyTrue(contains(why,PsyRATRenewalBattery.PinDirEnv),why);
            t.verifyEqual(m('',repmat('a',1,64),''),'renewal');
            t.verifyEqual(m('1','',''),'trial');
            t.verifyEqual(m('1','','/some/folder'),'trial','A trial may use another pin folder.');
            t.verifyEqual(m('1',repmat('a',1,64),''),'trial','The trial switch wins; never a renewal pass.');
        end

        function testPinsAndClosuresNeedCompleteCertificates(t)
            %Unit 9b, round 2 (external review u09, finding 5): both
            %certificate sides must be complete before pins are generated or
            %closures compared; and the serializer never writes into the pin
            %folder.
            ok = struct('status','complete','reasons',{cell(1,0)});
            bad = struct('status','unavailable','reasons',{{'shadowed:x.m'}});
            t.verifyTrue(PsyRATRenewalBattery.certificatesComplete(ok,ok));
            [tf,why] = PsyRATRenewalBattery.certificatesComplete(bad,ok);
            t.verifyFalse(tf);
            t.verifyTrue(contains(why,'fit') && contains(why,'shadowed:x.m'),why);
            [tf,why] = PsyRATRenewalBattery.certificatesComplete(ok,bad);
            t.verifyFalse(tf);
            t.verifyTrue(contains(why,'summary'),why);
            t.verifyFalse(PsyRATRenewalBattery.certificatesComplete([],ok));
            folder = tempname;
            t.addTeardown(@() localRemoveFolder(folder));
            mkdir(folder);
            t.verifyError(@() PsyRATRenewalBattery.compute('saved',folder,folder), ...
                'PsyRATRenewalBattery:scratch');
            t.verifyError(@() PsyRATRenewalBattery.compute('saved',folder), ...
                'PsyRATRenewalBattery:scratch');
        end

        function testThePinFolderIsReadFromOnePlace(t)
            %pinFolder: the environment variable when set, else the committed
            %default; every pin file lies in it.
            name = PsyRATRenewalBattery.PinDirEnv;
            old = getenv(name);
            t.addTeardown(@() setenv(name,old));
            setenv(name,'');
            default = fullfile(t.projectRoot(),'tests','fixtures','gamma_difftrt_renewal','pins');
            t.verifyEqual(PsyRATRenewalBattery.pinFolder(),default);
            elsewhere = fullfile(t.projectRoot(),'not_a_real_folder');
            setenv(name,elsewhere);
            t.verifyEqual(PsyRATRenewalBattery.pinFolder(),elsewhere);
            t.verifyEqual(PsyRATRenewalBattery.pinnedFile(),fullfile(elsewhere,'pinned_digests.txt'));
            t.verifyEqual(PsyRATRenewalBattery.closureFile(),fullfile(elsewhere,'pinned_closure.txt'));
            t.verifyEqual(PsyRATRenewalBattery.runCsvFile(),fullfile(elsewhere,'input_run.csv'));
            t.verifyEqual(PsyRATRenewalBattery.manifestFile(),fullfile(elsewhere,'battery_manifest.txt'));
            t.verifyEqual(PsyRATRenewalBattery.drawsFile('d'),fullfile(elsewhere,'d.mat'));
            %an explicit folder wins over both
            t.verifyEqual(PsyRATRenewalBattery.pinnedFile('/x'),fullfile('/x','pinned_digests.txt'));
        end

        function testTheBatteryDefinitionHoldsEveryKindTheRulingNames(t)
            %Ruling 3 names emitted programs, Stan data, seam, gate and
            %calculator outputs. The definition must hold each for both
            %analyses (emission) and for every stored-draw result.
            names = PsyRATRenewalBattery.definitionEntryNames();
            t.verifyEqual(numel(unique(names)),numel(names),'An entry name is defined twice.');
            S = PsyRATRenewalBattery.EmitScenarios;
            for analysis = [15 16]
                rows = S([S{:,2}] == analysis,1);
                t.assertNotEmpty(rows,sprintf('No emission scenario for analysis %d.',analysis));
                for k = 1:numel(rows)
                    for kind = {'program_text','program_file_sha256','stan_data','input'}
                        t.verifyTrue(any(strcmp(names,[rows{k} ':' kind{1}])), ...
                            sprintf('Missing %s:%s.',rows{k},kind{1}));
                    end
                end
            end
            R = PsyRATRenewalBattery.RunScenarios;
            t.assertEqual(sort([R{:,2}]),[15 16],'The entry-point emission covers both analyses.');
            D = PsyRATRenewalBattery.StoredDraws(:,1);
            t.verifyTrue(any(strcmp({'draws_a16_1d'},D)),'No analysis-16 stored draws.');
            for k = 1:numel(D)
                for kind = {':stored',':default:seam',':default:gate',':default:summary', ...
                        ':ci90_nocc3:seam',':ci90_nocc3:gate',':ci90_nocc3:summary', ...
                        ':fit_call:gate', ...
                        ':sensitivity_record'}
                    t.verifyTrue(any(strcmp(names,[D{k} kind{1}])), ...
                        sprintf('Missing %s%s.',D{k},kind{1}));
                end
            end
        end
    end
end

function localWrite(file,text)
fid = fopen(file,'w');
fprintf(fid,'%s',text);
fclose(fid);
end

function localCloseIfValid(f)
if isvalid(f)
    close(f,'force');
end
end

function localRemoveFolder(folder)
if exist(folder,'dir') == 7
    rmdir(folder,'s');
end
end
