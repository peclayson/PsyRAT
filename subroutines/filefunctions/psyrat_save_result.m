function psyrat_save_result(savefile,psyrat_data,varargin)
%PSYRAT_SAVE_RESULT Save a finished result and confirm that the file holds it.
%
%   PSYRAT_SAVE_RESULT(SAVEFILE,PSYRAT_DATA) saves the struct PSYRAT_DATA as
%   the variable 'psyrat_data' in the MAT-file SAVEFILE. It is called once,
%   by psyrat_computevarcompwarp, at the end of a run. SAVEFILE usually ends
%   in .psyrat; the readers of a result use load(file,'-mat').
%
%   WRITE, CHECK, THEN REPLACE. The result is first written to a TEMPORARY
%   file in the same folder as SAVEFILE and checked there; only a file that
%   holds the result replaces SAVEFILE, by a rename (movefile). So an earlier
%   result of the same name (a plain call may save over one on purpose;
%   psyrat_run.m, the comment above its replay-overwrite guard) is never
%   lost on a failure and never mistaken for the new one: on every failure
%   before the replacement the temporary file is removed (STEP 4 says when
%   it is kept instead) and SAVEFILE, if it existed, is left exactly as it
%   was.
%
%   STEP 1 is the save the wrapper always made, save(file,'psyrat_data'),
%   WITH NO FORMAT FLAG, so the format is the one set in the user's MATLAB
%   preferences (version 7 unless the user changed it). This is deliberate:
%   for the product's storage layout (cell arrays of scalar doubles) a
%   version 7.3 file is about 40 times larger and slower to write than a
%   version 7 file (378 against 9.4 bytes per value, measured 2026-11-20),
%   so version 7.3 is used only when it is needed. A MAT-file does not hold
%   its own name, so the file that replaces SAVEFILE has the content a plain
%   save to SAVEFILE would have written (its header carries a timestamp).
%
%   WHY A CHECK FOLLOWS. A version 7 MAT-file cannot hold a variable of 2 GB
%   or more in memory. MATLAB then raises NO error: it prints the warning
%   MATLAB:save:sizeTooBigForMATFile, skips the variable, and still writes a
%   file that lists no variable (measured in R2025b: 2.16 GB and more gave a
%   128-byte file; 1.72 GB saved correctly). A long Gamma 15/16 fit, whose
%   result grows with every refit, could therefore end with a file that
%   holds nothing and a run that reports success. The check uses
%   who('-file',...), which reads only the names of the variables in the
%   file. It does not depend on the warning's wording or identifier, on
%   whether warnings are turned off, or on lastwarn, which this function
%   never reads or resets.
%
%   STEP 2, only when the check fails: one console line, then the same save
%   to the temporary file with '-v7.3' (HDF5 based, no 2 GB limit), then the
%   same check. The line comes first because a version 7.3 save of a large
%   result can take a long time.
%
%   STEP 3, only when that file lacks psyrat_data too: the temporary file is
%   removed and the error psyrat:resultNotSaved is raised, so that the run
%   cannot report success. SAVEFILE is untouched.
%
%   STEP 4, the replacement: movefile(temporary,SAVEFILE,'f'). If it fails
%   (for example a SAVEFILE that another program holds open on Windows), the
%   error psyrat:resultNotReplaced is raised and the temporary file, which
%   HOLDS THE NEW RESULT, is kept; the error names it, so that the result can
%   be recovered by renaming it. The same error, with the temporary file
%   kept in the save folder and named, is raised when SAVEFILE has become a
%   FOLDER while the result was written (checked again just before the
%   rename), and when SAVEFILE is not, after the rename, a file that holds
%   psyrat_data (a folder made between that check and the rename, into
%   which movefile moves the file; it is moved back). Success is reported
%   only after that last check (second review of 999267d, finding 10).
%   ONE EXCEPTION: when the rename succeeded (SAVEFILE is a file and the
%   temporary file is gone) but SAVEFILE cannot be read back (a transient
%   sharing lock, a network drive), the replacement is COMMITTED: the file
%   that replaced SAVEFILE is the temporary file, which was checked before
%   the rename (steps 1 and 2). The warning psyrat:resultReadBackFailed is
%   raised and the function returns normally, so that the caller goes on to
%   write the run configuration of the NEW result; an error here left the
%   earlier run's sidecar beside the new result (second review of 0ca2128,
%   finding 6). Only when the file cannot be READ (who raises an error): a
%   file that is read and does not list psyrat_data is not the new result
%   and raises psyrat:resultNotReplaced (review of f807153, minor 7). And
%   only when the unreadable file has the byte size the checked temporary
%   file had just before the move; another size raises
%   psyrat:resultNotReplaced (third review of a4cf4c9, finding 6).
%
%   ERRORS OF save ITSELF (a folder that does not exist or cannot be
%   written, a full disk) are passed on after the temporary file is removed,
%   and nothing else is tried. They keep their identifier, and in their
%   message the temporary file's path and name are replaced by SAVEFILE's,
%   so that the message is what a plain save to SAVEFILE would have said;
%   the original error is attached as the cause (local_rethrow). A message
%   that does not name the temporary file is passed on unchanged.
%
%   DISK SPACE is not checked. While the new result is written the earlier
%   file of the same name still exists, so the folder needs room for both.
%
%   A TARGET THAT IS A FOLDER is refused before anything is written, with
%   the error a plain save to that name raises (see the code).
%
%   TWO KNOWN LIMITS (not handled in code).
%   (1) If MATLAB itself crashes or is killed during a save, the temporary
%   file psyrat_saving_<8 hex>.mat is left in the save folder. It holds at
%   most a partial or unchecked result and may be deleted; the earlier file
%   of the target's name, if any, is untouched.
%   (2) A target that is a SYMBOLIC LINK is replaced by a regular file: the
%   rename replaces the link itself, whereas a plain save wrote through the
%   link into the file it points to. The link's former destination keeps
%   its old content. Resolving the link first was not adopted, because its
%   behavior could not be stated as correct on macOS, Linux and Windows
%   alike without a measurement.
%
%   THE TEMPORARY NAME is psyrat_saving_<8 hexadecimal digits>.mat in the
%   folder of SAVEFILE. The same folder keeps the final step a rename within
%   one volume. The name is short and does not grow with SAVEFILE's name, so
%   a long output name that fits also fits here. The .mat extension leaves no
%   doubt that save and who treat the file as a MAT-file. The digits come
%   from java.util.UUID, so MATLAB's random streams are not touched, and a
%   name that already exists is never used.
%
%   TEST SEAMS (tests only; tests/TestSaveResult.m):
%   PSYRAT_SAVE_RESULT(...,'SimulateRefusals',K), K = 0 (default), 1 or 2:
%   each of the first K saves writes a MAT-file that holds only a placeholder
%   variable, which is what a refused save leaves as far as the check can
%   tell. A 2 GB variable is too large and too slow for a unit test.
%   PSYRAT_SAVE_RESULT(...,'SimulateSaveErrorAt',S), S = 0 (default), 1 or
%   2: the save of step S writes a few bytes to the temporary file and then
%   raises psyrat:test:simulatedSaveError, as a save interrupted by a full
%   disk would.
%   PSYRAT_SAVE_RESULT(...,'SimulateFolderAt',F), F = 0 (default), 1 or 2:
%   a folder is made at SAVEFILE after the saves, before the check that
%   precedes the rename (1) or after that check, just before the rename
%   (2), as another program could.
%   PSYRAT_SAVE_RESULT(...,'SimulateReadBackError',R), R = 0 (default), 1
%   or 2: after a rename that succeeded, the check that the target holds
%   psyrat_data cannot READ the file (1), as a transient sharing lock or a
%   network drive could make it, or reads it and finds no psyrat_data (2),
%   as a file put there by another program would (code review of the
%   solfix2 diff, m5; review of f807153, minor 7), or cannot read it and
%   finds it one byte shorter than the checked temporary file was before
%   the rename (3), as a truncated file put there by another program would
%   (third review of a4cf4c9, finding 6).
%
%   Outside the Gamma 15/16 certificate's closure: this function changes no
%   number, setting, draw or record; it only writes the finished result to
%   disk, like the run-configuration sidecar (psyrat_write_runconfig).
%
%   See also PSYRAT_COMPUTEVARCOMPWARP, SAVE, WHO, MOVEFILE.

% Copyright (C) 2026 Peter E. Clayson
% SPDX-License-Identifier: GPL-3.0-or-later

%Read the test seams. A value outside the lists is refused before anything
%is written, so a typo in a test can never pass as a simulated failure.
p = inputParser;
p.addParameter('SimulateRefusals',0, ...
    @(k) isnumeric(k) && isscalar(k) && isreal(k) && ismember(k,[0 1 2]));
p.addParameter('SimulateSaveErrorAt',0, ...
    @(k) isnumeric(k) && isscalar(k) && isreal(k) && ismember(k,[0 1 2]));
p.addParameter('SimulateFolderAt',0, ...
    @(k) isnumeric(k) && isscalar(k) && isreal(k) && ismember(k,[0 1 2]));
p.addParameter('SimulateReadBackError',0, ...
    @(k) isnumeric(k) && isscalar(k) && isreal(k) && ismember(k,[0 1 2 3]));
p.parse(varargin{:});
nrefused = p.Results.SimulateRefusals;
error_at = p.Results.SimulateSaveErrorAt;
folder_at = p.Results.SimulateFolderAt;
readback_error = p.Results.SimulateReadBackError;

%The name the file must end up with. save(name,...) appends .mat to a name
%without an extension, and a GUI run can pass such a name, so the final name
%follows the same rule: the result lands where a plain save would have put
%it. (psyrat_run adds .psyrat to a name without one; psyrat_run.m:470-473.)
[~,~,ext] = fileparts(savefile);
if isempty(ext)
    savefile = [savefile '.mat'];
end

%A target that names an existing FOLDER is refused before anything is
%written. movefile would otherwise move the temporary file INTO that folder,
%report success, and leave no result at the target. A plain save to such a
%name raised an error, so the same plain save is made here, to the folder's
%name itself, and its own error (identifier and message, naming the target)
%is what the caller gets, as before this helper existed. It cannot write
%anything: the name is a folder. Should it ever return without an error, a
%helper error that names the target is raised instead.
if isfolder(savefile)
    save(savefile,'psyrat_data');
    error('psyrat:resultTargetIsFolder', ...
        ['The result cannot be saved as ''%s'': that name is a folder. ' ...
        'How to fix: choose another output name.'],savefile);
end

%The temporary file, in the folder of the target (header, THE TEMPORARY NAME).
tmp = local_temporary_name(savefile);

%---- Step 1: the save the wrapper has always made (no format flag). ---------
%The variable is saved under the name of this function's second input,
%psyrat_data, which is the name every reader expects. An error is passed on
%unchanged once the temporary file is gone.
try
    if error_at == 1
        local_simulated_error(tmp);          %test seam
    elseif nrefused >= 1
        local_write_placeholder(tmp);        %test seam
    else
        save(tmp,'psyrat_data');
    end
catch saveErr
    local_delete(tmp);
    local_rethrow(saveErr,tmp,savefile);
end

%---- Step 2: only when the file lacks psyrat_data. One line, then 7.3. ------
if ~local_holds_result(tmp)
    %The default (version 7) format is the usual cause, so the line names it;
    %the check does not depend on that being the cause.
    fprintf(['The saved file does not hold the result (a version 7 MAT-file, ' ...
        'MATLAB''s default, cannot hold a variable of 2 GB or more); saving it ' ...
        'again in the version 7.3 format, which can take much longer: %s\n'],savefile);
    try
        if error_at == 2
            local_simulated_error(tmp);      %test seam
        elseif nrefused >= 2
            local_write_placeholder(tmp);    %test seam
        else
            save(tmp,'psyrat_data','-v7.3');
        end
    catch saveErr
        local_delete(tmp);
        local_rethrow(saveErr,tmp,savefile);
    end

    %---- Step 3: neither format stored the result. --------------------------
    if ~local_holds_result(tmp)
        local_delete(tmp);
        error('psyrat:resultNotSaved', ...
            ['The result could not be saved to ''%s'': a save in the default ' ...
            'MAT-file format and a second save in the version 7.3 format both ' ...
            'produced a file without the variable psyrat_data. Any earlier file ' ...
            'of that name was left as it was. How to fix: check the free disk ' ...
            'space and the write permission of the save folder, then run the ' ...
            'analysis again.'],savefile);
    end
end

%---- Step 4: the checked file replaces the target. --------------------------
%Second review of 999267d, finding 10. The folder check at the top ran before
%the saves, and a version 7.3 save of a large result can take a long time. A
%folder made at the target's name meanwhile would let movefile move the
%checked file INTO it and report success (the reason for that check). So the
%name is checked again immediately before the rename. A folder found now is
%a failed replacement like any other: the temporary file, which holds the
%new result, is kept in the save folder and named (header, STEP 4).
if folder_at == 1
    mkdir(savefile);                         %test seam
end
if isfolder(savefile)
    %(review m5) the name the user is told to use ends in the target's own
    %extension (.psyrat for a run, .mat for a name given without one)
    [~,~,sext] = fileparts(savefile);
    error('psyrat:resultNotReplaced', ...
        ['The result was saved to ''%s'' but could not replace ''%s'': that ' ...
        'name became a folder while the result was being written. How to fix: ' ...
        'rename ''%s'' to a name ending in %s that is not a folder; it ' ...
        'holds the new result.'],tmp,savefile,tmp,sext);
end
if folder_at == 2
    mkdir(savefile);                         %test seam
end
%With output arguments movefile reports a failure instead of raising, so the
%temporary file, which holds the new result, can be kept and named.
%Third review of a4cf4c9, finding 6: the byte size of the checked file just
%before the move, so that an unreadable target is taken for the moved file
%only when it has that size (below).
tmpbytes = local_bytes(tmp);
[moved,msg] = movefile(tmp,savefile,'f');
if ~moved
    error('psyrat:resultNotReplaced', ...
        ['The result was saved to ''%s'' but could not replace ''%s'' (%s). ' ...
        'The earlier file, if any, was left as it was. How to fix: close any ' ...
        'program that has ''%s'' open, then rename ''%s'' to that name; it ' ...
        'holds the new result.'],tmp,savefile,msg,savefile,tmp);
end
%(finding 10) A folder can still appear between the check above and the
%rename, and MATLAB has no rename that refuses a folder as its destination.
%So success is reported only when the target is now a FILE that holds
%psyrat_data (the check of steps 1 and 2). Otherwise the checked file is
%looked for where movefile puts it, inside that folder under its temporary
%name, and moved back to the save folder, where the header says a file that
%could not replace the target is kept; the error names where it is.
%Review of f807153, minor 7: the read-back has THREE outcomes: the file
%holds psyrat_data, it was read and does not list it, or it could not be
%read at all (local_read_state).
state = 'unreadable';
if isfile(savefile)
    state = local_read_state(savefile);
end
if readback_error == 1
    state = 'unreadable';                    %test seam
elseif readback_error == 2
    state = 'lacks';                         %test seam
elseif readback_error == 3
    state = 'unreadable';                    %test seam
end
holds = isfile(savefile) && strcmp(state,'holds');
%Third review of a4cf4c9, finding 6: an unreadable target counts as the moved
%file only when its byte size is the size the checked file had before the
%move; a target of another size was put there by someone else (for example
%a truncated file) and is an error below.
gotbytes = local_bytes(savefile);
if readback_error == 3
    gotbytes = tmpbytes - 1;                 %test seam
end
samesize = isfinite(tmpbytes) && isequal(gotbytes,tmpbytes);
if ~holds && isfile(savefile) && ~isfile(tmp) && strcmp(state,'unreadable') && ~samesize
    error('psyrat:resultNotReplaced', ...
        ['The result was saved, but after the rename ''%s'' cannot be read and ' ...
        'its size (%d bytes) is not the size of the checked result (%d bytes), ' ...
        'so it may not be the new result. How to fix: run the analysis again.'], ...
        savefile,gotbytes,tmpbytes);
end
if ~holds && isfile(savefile) && ~isfile(tmp) && strcmp(state,'unreadable')
    %Code review of the solfix2 diff, m5: the rename succeeded (the target is
    %a file and the temporary file is gone), so the new result IS at the
    %target, and the earlier file of that name was replaced. Only the check
    %that reads it back failed (for example a transient sharing lock or a
    %network drive). The message says exactly that, and never that the file
    %could not be found.
    %Second review of 0ca2128, finding 6: the replacement is committed, and
    %the file at the target is the temporary file checked before the
    %rename, so this is a WARNING and the function returns normally: the
    %caller then writes the run configuration of the new result instead of
    %leaving the earlier run's sidecar beside it. Only when the file could
    %not be READ (review of f807153, minor 7): a file that was read and does
    %not list psyrat_data is not the new result, and is an error below.
    warning('psyrat:resultReadBackFailed', ...
        ['The result was saved to ''%s'', but the file could not be read back ' ...
        'to confirm that it holds the result. The new result is at ''%s''. How ' ...
        'to fix: open it with load(''%s'',''-mat'') to check it, or run the ' ...
        'analysis again.'],savefile,savefile,savefile);
    return
end
if ~holds
    kept = local_recover(tmp,savefile);
    if isempty(kept) && isfile(savefile) && strcmp(state,'lacks')
        %(review of f807153, minor 7) read, and not the new result
        where = 'the file there does not list psyrat_data';
    elseif isempty(kept)
        where = 'the moved file could not be found';
    else
        where = sprintf('the new result is in ''%s''',kept);
    end
    error('psyrat:resultNotReplaced', ...
        ['The result was saved, but after the rename ''%s'' is not a file that ' ...
        'holds it (%s). How to fix: make sure ''%s'' is not a folder, then ' ...
        'rename the file that holds the new result to that name.'], ...
        savefile,where,savefile);
end
end

function kept = local_recover(tmp,savefile)
%Second review of 999267d, finding 10. After a rename that did not leave
%the result at SAVEFILE: the checked file, moved back to its temporary name
%TMP in the save folder when movefile put it inside a folder SAVEFILE. KEPT
%is where the file is now ('' when it cannot be found). Never raises, as it
%runs on a failure path whose own error must reach the caller.
kept = '';
try
    if isfile(tmp)
        kept = tmp;
        return
    end
    [~,tname,tx] = fileparts(tmp);
    landed = fullfile(savefile,[tname tx]);
    if isfolder(savefile) && isfile(landed)
        kept = landed;
        if movefile(landed,tmp) && isfile(tmp)
            kept = tmp;
        end
    end
catch
    %KEPT says what is known
end
end

%=============================================================================
function tmp = local_temporary_name(savefile)
%A short name in the folder of SAVEFILE that does not exist yet:
%psyrat_saving_<8 hexadecimal digits>.mat. The digits are the first eight of
%a random UUID from Java, so MATLAB's random streams are not touched.
folder = fileparts(savefile);
while true
    u = char(java.util.UUID.randomUUID().toString());
    tmp = fullfile(folder,['psyrat_saving_' u(1:8) '.mat']);
    if ~isfile(tmp) && ~isfolder(tmp)
        return
    end
end
end

function n = local_bytes(file)
%Third review of a4cf4c9, finding 6: the byte size of FILE, NaN when it
%cannot be read.
n = NaN;
try
    d = dir(file);
    if isscalar(d) && ~d.isdir
        n = d.bytes;
    end
catch
    %NaN: not the same size as anything
end
end

function state = local_read_state(file)
%Review of f807153, minor 7. 'holds' when the MAT-file lists a variable
%named psyrat_data, 'lacks' when it was read and does not, 'unreadable' when
%it could not be read (who raised an error).
try
    if any(strcmp(who('-file',file),'psyrat_data'))
        state = 'holds';
    else
        state = 'lacks';
    end
catch
    state = 'unreadable';
end
end

function tf = local_holds_result(file)
%True when the MAT-file lists a variable named psyrat_data. A file that
%cannot be listed counts as not holding it, because load could not read it
%either.
try
    tf = any(strcmp(who('-file',file),'psyrat_data'));
catch
    tf = false;
end
end

function local_write_placeholder(file)
%TEST SEAM ONLY: what a refused save leaves, a MAT-file without psyrat_data.
psyrat_save_placeholder = []; %#ok<NASGU>
save(file,'psyrat_save_placeholder');
end

function local_simulated_error(file)
%TEST SEAM ONLY: a save that writes part of a file and then fails.
fid = fopen(file,'w');
if fid >= 3
    fwrite(fid,uint8('MATLAB 5.0 MAT-file, partial'));
    fclose(fid);
end
error('psyrat:test:simulatedSaveError','Simulated save error (test seam).');
end

function local_rethrow(err,tmp,target)
%Pass on an error raised by a save to the temporary file as the error a
%plain save to TARGET would have raised: the same identifier, and the
%message with the temporary file's full path, then its bare name, replaced
%by TARGET's (MATLAB's save messages name either). The original error is
%attached as the cause, for diagnosis. A message that names neither is
%passed on unchanged, as is an error whose identifier MException refuses.
msg = strrep(err.message,tmp,target);
[~,tname,txt] = fileparts(tmp);
[~,sname,sext] = fileparts(target);
msg = strrep(msg,[tname txt],[sname sext]);
if strcmp(msg,err.message)
    rethrow(err);
end
try
    out = MException(err.identifier,'%s',msg);
catch
    rethrow(err);
end
out = addCause(out,err);
throw(out);
end

function local_delete(file)
%Delete FILE if it exists. Never raises, because it runs on a failure path
%whose own error must reach the caller.
try
    if isfile(file)
        delete(file);
    end
catch
    %nothing more can be done here
end
end
