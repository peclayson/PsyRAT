classdef TestSaveResult < PsyRATTestBase
    % psyrat_save_result: the save of a finished result, and the check that
    % the file holds it (subroutines/filefunctions/psyrat_save_result.m).
    %
    % WHY THIS EXISTS. psyrat_computevarcompwarp saved the result with
    % save(file,'psyrat_data') and no format flag. Under MATLAB's factory
    % default (MAT-file version 7) a variable of 2 GB or more in memory is
    % NOT saved: MATLAB warns (MATLAB:save:sizeTooBigForMATFile), raises no
    % error, and leaves a 128-byte file that lists no variable (measured in
    % R2025b on 2026-11-20 at 2.16, 2.69 and 4.61 GB; 1.72 GB saved
    % correctly). A large Gamma 15/16 result could therefore end hours of
    % sampling with an empty file. The helper makes the same save, checks
    % the file with who('-file',...), and only if psyrat_data is missing
    % saves again as version 7.3. It writes to a temporary file in the same
    % folder and replaces the target only with a file that holds the result,
    % so an earlier result of the same name survives every failure.
    %
    % HOW THE REFUSAL IS PRODUCED HERE. Building a 2 GB variable is too slow
    % and too large for a unit test, so the helper's test seam
    % 'SimulateRefusals',K makes each of its first K saves write a MAT-file
    % without psyrat_data, which is what a refused save leaves, and
    % 'SimulateSaveErrorAt',S makes the save of step S fail after writing a
    % few bytes, as a full disk would. The real
    % refusal was measured separately (logs measure-save-a.log and
    % measure-save-b.log of the release folder, lines ZZSAVE and ZZSAVE7).
    %
    % Files are written in a TemporaryFolderFixture folder, removed after
    % each test. No CmdStan.

    properties
        Folder   %the test's own temporary folder
    end

    methods (TestMethodSetup)
        function makeFolder(t)
            f = t.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            t.Folder = f.Folder;
            %lastwarn is session state; put it back after every test
            [m0,id0] = lastwarn;
            t.addTeardown(@() lastwarn(m0,id0));
        end
    end

    methods (Test)

        function testUsualSaveIsThePlainSaveAndPrintsNothing(t)
            %K = 0, the usual case: the file holds the input unchanged, it is
            %in the format a plain save makes in this session (the first
            %header bytes agree), nothing is printed, and no temporary file
            %is left. For a version 5 to 7 file everything after the 116-byte
            %header text (which carries the creation time) must equal a
            %plain save's bytes: a MAT-file does not hold its own name, so
            %writing it under a temporary name and renaming it changes
            %nothing. The name ends in .psyrat, as the wrapper's does.
            x = localData();
            f = fullfile(t.Folder,'run.psyrat');
            out = localCall(f,x);
            t.verifyEqual(out,'','The usual save must print nothing.');
            t.assertTrue(isfile(f));
            t.verifyEqual(who('-file',f),{'psyrat_data'});
            L = load(f,'-mat');
            t.verifyEqual(fieldnames(L),{'psyrat_data'});
            t.verifyTrue(isequaln(L.psyrat_data,x),'The saved result differs from the input.');
            g = fullfile(t.Folder,'plain.psyrat');
            localPlainSave(g,x);
            t.verifyEqual(localHeader(f),localHeader(g), ...
                'The usual save must use the session''s default format, as a plain save does.');
            if strcmp(localHeader(g),'MATLAB 5.0 MAT-file')
                a = localBytes(f); b = localBytes(g);
                t.verifyEqual(a(117:end),b(117:end), ...
                    'Apart from its header text the file differs from a plain save.');
            end
            localVerifyNoTemporaryFile(t);
        end

        function testUsualSaveLeavesLastwarnUnchanged(t)
            %The check reads the file, not the warning state: lastwarn is
            %neither read nor reset on the usual path.
            lastwarn('sentinel message','psyrat:test:sentinel');
            localCall(fullfile(t.Folder,'run.psyrat'),localData());
            [m,id] = lastwarn;
            t.verifyEqual(m,'sentinel message');
            t.verifyEqual(id,'psyrat:test:sentinel');
        end

        function testOneRefusalSavesAgainAsVersion73(t)
            %K = 1: the first save leaves a file without psyrat_data. The
            %helper prints exactly one line, saves again as version 7.3, and
            %the file then holds the input and nothing else.
            x = localData();
            f = fullfile(t.Folder,'run.psyrat');
            out = localCall(f,x,'SimulateRefusals',1);
            lines = regexp(out,'\r?\n','split');
            lines = lines(~cellfun(@isempty,strtrim(lines)));
            t.verifyNumElements(lines,1,['Expected exactly one console line, got: ' out]);
            t.verifyTrue(contains(out,'7.3'),out);
            t.verifyTrue(contains(out,f),'The line must name the file.');
            t.verifyEqual(localHeader(f),'MATLAB 7.3 MAT-file');
            L = load(f,'-mat');
            t.verifyEqual(fieldnames(L),{'psyrat_data'});
            t.verifyTrue(isequaln(L.psyrat_data,x),'The version 7.3 file differs from the input.');
            localVerifyNoTemporaryFile(t);
        end

        function testTwoRefusalsRaiseAndLeaveNoFile(t)
            %K = 2: neither save stored the result. psyrat:resultNotSaved is
            %raised, so the run cannot report success, and no file is left:
            %neither the target nor the temporary file.
            f = fullfile(t.Folder,'run.psyrat');
            t.verifyError(@() localCall(f,localData(),'SimulateRefusals',2),'psyrat:resultNotSaved');
            t.verifyFalse(isfile(f),'A file without the result was left behind.');
            localVerifyNoTemporaryFile(t);
        end

        function testAnEarlierResultSurvivesEveryFailure(t)
            %A plain call may save over an earlier result of the same name
            %(psyrat_run.m, the comment above its replay-overwrite guard).
            %The new result is written to a temporary file and replaces the
            %target only once it is checked, so on every failure the earlier
            %file must keep its bytes and its modification time, and no
            %temporary file may be left: (a) both saves refused; (b) the
            %first save raises (a full disk, simulated); (c) one refusal,
            %then the version 7.3 save raises.
            f = fullfile(t.Folder,'run.psyrat');
            [old,new] = localOldAndNew(t);
            cases = { ...
                {'SimulateRefusals',2},                           'psyrat:resultNotSaved'; ...
                {'SimulateSaveErrorAt',1},                        'psyrat:test:simulatedSaveError'; ...
                {'SimulateRefusals',1,'SimulateSaveErrorAt',2},   'psyrat:test:simulatedSaveError'};
            for k = 1:size(cases,1)
                localPlainSave(f,old);
                bytes0 = localBytes(f);
                info0 = dir(f);
                t.verifyError(@() localCall(f,new,cases{k,1}{:}),cases{k,2},sprintf('case %d',k));
                t.assertTrue(isfile(f),sprintf('case %d: the earlier result is gone.',k));
                t.verifyEqual(localBytes(f),bytes0,sprintf('case %d: the earlier file changed.',k));
                info1 = dir(f);
                t.verifyEqual(info1.datenum,info0.datenum, ...
                    sprintf('case %d: the earlier file was rewritten.',k));
                localVerifyNoTemporaryFile(t);
            end
        end

        function testAnEarlierResultIsReplacedOnSuccess(t)
            %On success the earlier file of the same name is replaced by the
            %new result, in the usual case (nothing printed, the default
            %format) and after one refusal (version 7.3), with no temporary
            %file left.
            f = fullfile(t.Folder,'run.psyrat');
            [old,new] = localOldAndNew(t);
            localPlainSave(f,old);
            out = localCall(f,new);
            t.verifyEqual(out,'');
            L = load(f,'-mat');
            t.verifyTrue(isequaln(L.psyrat_data,new),'The earlier result was not replaced.');
            g = fullfile(t.Folder,'plain.psyrat');
            localPlainSave(g,new);
            t.verifyEqual(localHeader(f),localHeader(g));
            localVerifyNoTemporaryFile(t);
            localPlainSave(f,old);
            localCall(f,new,'SimulateRefusals',1);
            L = load(f,'-mat');
            t.verifyTrue(isequaln(L.psyrat_data,new),'The earlier result was not replaced after a refusal.');
            t.verifyEqual(localHeader(f),'MATLAB 7.3 MAT-file');
            localVerifyNoTemporaryFile(t);
        end

        function testAnErrorOfTheFirstSavePassesThroughUnchanged(t)
            %A save that cannot write (here into a folder that does not
            %exist) raises; the helper must pass that error on as a plain save
            %to the target raises it: the same identifier and EXACTLY the same
            %message, although save was writing the temporary file
            %(psyrat_saving_<8 hex digits>.mat), whose name the user must not
            %be shown. The save's own error is attached as the cause. The
            %helper must not try the version 7.3 save or create anything.
            x = localData();
            missing = fullfile(t.Folder,'no_such_folder');
            f = fullfile(missing,'run.psyrat');
            plain = [];
            try
                localPlainSave(f,x);
            catch plain
            end
            t.assertNotEmpty(plain,'Control: a plain save into a missing folder must raise.');
            got = [];
            out = '';
            try
                out = localCall(f,x);
            catch got
            end
            t.assertNotEmpty(got,'The helper did not raise.');
            t.verifyEqual(out,'');
            t.verifyEqual(got.identifier,plain.identifier);
            t.verifyEqual(got.message,plain.message);
            t.verifyFalse(contains(got.message,'psyrat_saving_'), ...
                'The message names the temporary file.');
            t.assertNumElements(got.cause,1,'The save''s own error must be the cause.');
            t.verifyEqual(got.cause{1}.identifier,plain.identifier);
            t.verifyTrue(contains(got.cause{1}.message,'psyrat_saving_'));
            t.verifyFalse(isfolder(missing),'Nothing may be created.');
        end

        function testATargetThatIsAFolderIsRefusedAsAPlainSaveRefusesIt(t)
            %Final review, section (c): when the target name is an existing
            %folder, movefile would move the checked file INTO it and report
            %success, leaving no result at the target. The helper must raise
            %the error a plain save to that name raises (same identifier and
            %message, which names the target), write nothing into the
            %folder, and leave no temporary file.
            x = localData();
            f = fullfile(t.Folder,'run.psyrat');
            mkdir(f);
            plain = [];
            try
                localPlainSave(f,x);
            catch plain
            end
            t.assertNotEmpty(plain,'Control: a plain save to a folder''s name must raise.');
            got = [];
            try
                localCall(f,x);
            catch got
            end
            t.assertNotEmpty(got,'The helper returned although the target is a folder.');
            t.verifyEqual(got.identifier,plain.identifier);
            t.verifyEqual(got.message,plain.message);
            t.verifyTrue(isfolder(f),'The folder must stay a folder.');
            t.verifyEmpty(dir(fullfile(f,'*.mat')),'Nothing may be written into the folder.');
            localVerifyNoTemporaryFile(t);
        end

        function testANameWithoutExtensionLandsWhereAPlainSaveWouldPutIt(t)
            %save appends .mat to a name without an extension. The helper
            %renames its temporary file, so it must apply the same rule, or a
            %run given such a name would write a file of another name than
            %before.
            x = localData();
            stem = fullfile(t.Folder,'run');
            localCall(stem,x);
            t.verifyTrue(isfile([stem '.mat']),'The result must be at <name>.mat.');
            t.verifyFalse(isfile(stem),'No file without the extension may be written.');
            L = load([stem '.mat'],'-mat');
            t.verifyTrue(isequaln(L.psyrat_data,x));
            localVerifyNoTemporaryFile(t);
        end

        function testSeamsRefuseOtherValues(t)
            %Each seam takes 0, 1 or 2 only, and a bad value is refused before
            %anything is written.
            f = fullfile(t.Folder,'run.psyrat');
            t.verifyError(@() psyrat_save_result(f,localData(),'SimulateRefusals',3), ...
                'MATLAB:InputParser:ArgumentFailedValidation');
            t.verifyError(@() psyrat_save_result(f,localData(),'SimulateSaveErrorAt',3), ...
                'MATLAB:InputParser:ArgumentFailedValidation');
            t.verifyError(@() psyrat_save_result(f,localData(),'SimulateFolderAt',3), ...
                'MATLAB:InputParser:ArgumentFailedValidation');
            t.verifyError(@() psyrat_save_result(f,localData(),'SimulateReadBackError',4), ...
                'MATLAB:InputParser:ArgumentFailedValidation');
            t.verifyFalse(isfile(f));
            t.verifyFalse(isfolder(f));
            localVerifyNoTemporaryFile(t);
        end

        function testAFolderMadeDuringTheSaveIsCaughtBeforeTheRename(t)
            %Second review of 999267d, finding 10. The folder check at the top
            %of the helper runs before the saves, which can take long. A
            %folder made at the target's name after them (seam
            %'SimulateFolderAt',1, as another program could) must be caught by
            %the check just before the rename: psyrat:resultNotReplaced, no
            %success, nothing written into the folder, and the checked
            %temporary file kept in the save folder, holding the new result
            %and named in the message.
            %FAILS WITHOUT THE FIX: without the seam the call is refused as an
            %unmatched parameter (another identifier); with the seam but
            %without the check, movefile moves the file into the folder and
            %the helper returns as if it had succeeded.
            x = localData();
            f = fullfile(t.Folder,'run.psyrat');
            got = [];
            try
                localCall(f,x,'SimulateFolderAt',1);
            catch got
            end
            t.assertNotEmpty(got,'The helper reported success although the target is a folder.');
            t.verifyEqual(got.identifier,'psyrat:resultNotReplaced');
            t.verifyTrue(isfolder(f),'The folder must stay a folder.');
            d = dir(f);
            t.verifyEmpty(setdiff({d.name},{'.','..'}),'Nothing may be written into the folder.');
            localVerifyKeptTemporaryFile(t,got,x);
        end

        function testAFolderMadeAtTheRenameIsNotReportedAsSuccess(t)
            %Second review of 999267d, finding 10. A folder made at the
            %target's name after the last check, just before the rename (seam
            %'SimulateFolderAt',2), cannot be refused by any MATLAB rename, so
            %the helper checks after the rename that the target is a file
            %holding psyrat_data. It must raise psyrat:resultNotReplaced, move
            %the checked file back out of the folder to the save folder (where
            %a file that could not replace the target is kept), and name it.
            %If this platform's movefile refuses a folder as destination
            %instead, the existing failure branch keeps the file in the same
            %place, so the assertions hold either way.
            %FAILS WITHOUT THE FIX: without the seam the call is refused as an
            %unmatched parameter; with the seam but without the check after
            %the rename, the helper returns as if it had succeeded and the
            %result sits inside the folder under its temporary name.
            x = localData();
            f = fullfile(t.Folder,'run.psyrat');
            got = [];
            try
                localCall(f,x,'SimulateFolderAt',2);
            catch got
            end
            t.assertNotEmpty(got,'The helper reported success although the target is a folder.');
            t.verifyEqual(got.identifier,'psyrat:resultNotReplaced');
            t.verifyTrue(isfolder(f),'The folder must stay a folder.');
            d = dir(f);
            t.verifyEmpty(setdiff({d.name},{'.','..'}), ...
                'The checked file must be moved back out of the folder.');
            localVerifyKeptTemporaryFile(t,got,x);
        end

        function testAFailedReadBackAfterTheRenameWarnsAndReturns(t)
            %Code review of the solfix2 diff, m5, and second review of
            %0ca2128, finding 6. The rename succeeded, so the new result is
            %at the target and the earlier file was replaced; only the check
            %that reads it back failed (seam 'SimulateReadBackError',1, as a
            %transient sharing lock could make it). The replacement is
            %committed (the file at the target is the temporary file checked
            %before the rename), so the helper WARNS
            %(psyrat:resultReadBackFailed) and RETURNS, so that the wrapper
            %writes the run configuration of the new result. The warning
            %says that the new result is at the target and could not be read
            %back, never that the moved file could not be found; the target
            %holds the new result, and no temporary file is left.
            %FAILS WITHOUT THE FIX: the helper raised psyrat:resultNotReplaced,
            %so the wrapper skipped the sidecar of the new result.
            f = fullfile(t.Folder,'run.psyrat');
            [old,new] = localOldAndNew(t);
            localPlainSave(f,old);
            lastwarn('','');
            got = [];
            try
                localCall(f,new,'SimulateReadBackError',1);
            catch got
            end
            t.verifyEmpty(got,'A committed replacement must not raise an error.');
            [msg,id] = lastwarn;
            t.verifyEqual(id,'psyrat:resultReadBackFailed');
            t.verifySubstring(msg,'could not be read back');
            t.verifySubstring(msg,['The new result is at ''' f '''']);
            t.verifyFalse(contains(msg,'could not be found'),msg);
            L = load(f,'-mat');
            t.verifyTrue(isequaln(L.psyrat_data,new),'The target does not hold the new result.');
            localVerifyNoTemporaryFile(t);
        end

        function testAReadBackThatLacksTheResultIsAnError(t)
            %Review of f807153, minor 7. After a rename that succeeded, a
            %target that IS read and does not list psyrat_data (seam
            %'SimulateReadBackError',2, as a file another program put there
            %would) is not the new result: psyrat:resultNotReplaced, as before
            %the warning existed, and no warning. Only an unreadable file
            %(seam value 1) warns and returns.
            %FAILS WITHOUT THE FIX: the seam value 2 is refused (validation);
            %with a two-state check the helper warned and returned, so the
            %wrapper would write the new run's sidecar beside a file that
            %does not hold the new result.
            f = fullfile(t.Folder,'run.psyrat');
            lastwarn('','');
            got = [];
            try
                localCall(f,localData(),'SimulateReadBackError',2);
            catch got
            end
            t.assertNotEmpty(got,'A target that lacks the result must be an error.');
            t.verifyEqual(got.identifier,'psyrat:resultNotReplaced');
            t.verifySubstring(got.message,'does not list psyrat_data');
            [~,id] = lastwarn;
            t.verifyNotEqual(id,'psyrat:resultReadBackFailed','a warning instead of the error');
        end

        function testAnUnreadableTargetOfAnotherSizeIsAnError(t)
            %Third review of a4cf4c9, finding 6. After a rename that
            %succeeded, an unreadable target is taken for the moved file only
            %when it has the byte size the checked file had just before the
            %move. Seam 'SimulateReadBackError',3: unreadable and one byte
            %shorter, as a truncated file put there by another program would
            %be. psyrat:resultNotReplaced, no warning.
            %FAILS WITHOUT THE FIX: the seam value is refused; with value 1's
            %rule the helper warned and returned, and the wrapper would write
            %the new run's sidecar beside a file that is not the new result.
            f = fullfile(t.Folder,'run.psyrat');
            lastwarn('','');
            got = [];
            try
                localCall(f,localData(),'SimulateReadBackError',3);
            catch got
            end
            t.assertNotEmpty(got,'An unreadable target of another size must be an error.');
            t.verifyEqual(got.identifier,'psyrat:resultNotReplaced');
            t.verifySubstring(got.message,'is not the size of the checked result');
            [~,id] = lastwarn;
            t.verifyNotEqual(id,'psyrat:resultReadBackFailed','a warning instead of the error');
        end

        function testTheRenameAdviceUsesTheTargetsExtension(t)
            %Code review of the solfix2 diff, m5. A target given without an
            %extension is saved as <name>.mat, as a plain save would. When
            %that name becomes a folder during the save, the message that
            %tells the user to rename the kept file must name .mat, not
            %.psyrat.
            %FAILS WITHOUT THE FIX: the message said "a name ending in
            %.psyrat".
            stem = fullfile(t.Folder,'run');
            got = [];
            try
                localCall(stem,localData(),'SimulateFolderAt',1);
            catch got
            end
            t.assertNotEmpty(got,'The helper reported success although the target is a folder.');
            t.verifyEqual(got.identifier,'psyrat:resultNotReplaced');
            t.verifySubstring(got.message,'a name ending in .mat that is not a folder');
            t.verifyFalse(contains(got.message,'.psyrat'),got.message);
            t.verifyTrue(isfolder([stem '.mat']),'premise: the folder is at <name>.mat');
        end
    end
end

% ---------------------------------------------------------------------------
% Local helpers
% ---------------------------------------------------------------------------

function out = localCall(f,x,varargin)
%The helper's console output as text. An error inside evalc reaches the
%caller with its identifier and message.
out = evalc('psyrat_save_result(f,x,varargin{:})');
end

function localVerifyNoTemporaryFile(t)
%No psyrat_saving_*.mat file may remain in the test's folder.
left = dir(fullfile(t.Folder,'psyrat_saving_*'));
t.verifyEmpty(left,['A temporary file was left: ' strjoin({left.name},', ')]);
end

function localVerifyKeptTemporaryFile(t,err,x)
%(finding 10) Exactly one psyrat_saving_*.mat is left in the test's folder,
%it holds X and nothing else, and the error message names its full path, so
%that the result can be recovered by renaming it.
left = dir(fullfile(t.Folder,'psyrat_saving_*.mat'));
t.assertNumElements(left,1,'Exactly one temporary file must be kept.');
kept = fullfile(t.Folder,left(1).name);
t.verifyTrue(contains(err.message,kept),['The message must name the kept file: ' err.message]);
L = load(kept,'-mat');
t.verifyEqual(fieldnames(L),{'psyrat_data'});
t.verifyTrue(isequaln(L.psyrat_data,x),'The kept file does not hold the new result.');
end

function [old,new] = localOldAndNew(t)
%An earlier result and a new one that differ.
old = localData();
old.proc.niter = 1;
new = localData();
t.assertFalse(isequaln(old,new),'Control: the two results differ.');
end

function b = localBytes(f)
%Every byte of a file.
fid = fopen(f,'r');
assert(fid >= 3,'Cannot open %s.',f);
closer = onCleanup(@() fclose(fid)); %#ok<NASGU>
b = fread(fid,Inf,'*uint8');
end

function localPlainSave(f,x)
%The save the wrapper made before the helper existed.
psyrat_data = x; %#ok<NASGU>
save(f,'psyrat_data');
end

function x = localData()
%A small result in the product's storage layout: cell arrays of scalar
%doubles (num2cell of the draws), with a NaN and a negative zero, plus text,
%a logical, a nested struct and an empty field. Deterministic.
draws = reshape((1:240)/7 - 11,60,4);
draws(5,2) = NaN;
draws(9,3) = -0;
x = struct();
x.proc = struct('savename','run.psyrat','niter',1000);
x.rel = struct('analysis','ic_diff_dynrel_trt','family','gamma');
x.rel.out = struct();
x.rel.out.b = {num2cell(draws(:,1:2))};
x.rel.out.sd_occ = {num2cell(abs(draws(:,3:4)))};
x.rel.out.labels = {'stratum 1'};
x.rel.out.flag = true;
x.rel.out.empty = [];
end

function h = localHeader(f)
%The first 19 bytes of a MAT-file: 'MATLAB 5.0 MAT-file' (versions 5 to 7)
%or 'MATLAB 7.3 MAT-file'.
fid = fopen(f,'r');
assert(fid >= 3,'Cannot open %s.',f);
closer = onCleanup(@() fclose(fid)); %#ok<NASGU>
h = fread(fid,[1 19],'*char');
end
