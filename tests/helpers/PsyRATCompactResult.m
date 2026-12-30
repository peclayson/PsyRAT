classdef PsyRATCompactResult
    %PSYRATCOMPACTRESULT A compact, lossless copy of a saved result, and its inverse.
    %
    % WHY. A PsyRAT result stores its posterior draws as cell arrays whose
    % every element is one number (the num2cell form of a draws-by-columns
    % array). In a MAT-file each such element is a variable of its own with
    % its own header. Measured on 2026-11-20 on a saved result of the Gamma
    % analyses 15/16 (the wrapper's file, MAT version 7.3): about 378 bytes
    % per stored number, against about 7.6 bytes when the same numbers are
    % one numeric array. The validation campaign keeps thousands of such
    % files; this helper writes, beside an original, a copy in which every
    % cell of scalars is ONE numeric array, with a list of what was
    % converted, so that the original layout can be rebuilt exactly.
    %
    % WHAT IS CONVERTED, AND WHAT IS NOT. A cell array is converted when it
    % is not empty and every element is a real, full, numeric or logical
    % SCALAR, all of one class. It becomes an array of that class with the
    % size of the cell. Everything else is kept as it is and searched
    % further where it is a container: a struct (any size) field by field,
    % any other cell element by element. So a cell of text, a cell with one
    % empty or one non-scalar element, a cell that mixes classes (double and
    % single, or numbers and logicals), a cell with a complex or a sparse
    % element, and an empty cell are NOT converted. Mixed classes are left
    % alone because joining them would change a class; complex and sparse
    % because the rebuilt elements could differ in storage from the originals.
    %
    % THE MANIFEST lists every converted cell: path (text, for a reader),
    % subs (the same path as a subscript list for subsref and subsasgn),
    % size (of the original cell) and class (of its elements). unpack needs
    % nothing else: each listed array is turned back with num2cell.
    %
    % VERIFIED, NOT ASSUMED, AND REFUSED WHERE IT CANNOT BE SHOWN. copyFile
    % answers "verified" only when ALL of the following held. Each closes a
    % way in which a copy could look equal without being the original:
    %   1. LOADING THE ORIGINAL RAISED NO WARNING. Both sides of the
    %      comparison come from load. Where load cannot rebuild a value (an
    %      object whose class is not on the path, a function handle whose
    %      function is gone) it WARNS and returns something else, and that
    %      something else would then be copied and compared with itself.
    %      Any warning while the original is loaded means: not verified, no
    %      copy. The warning's identifier is in the answer.
    %   2. THE RESULT HOLDS ONLY VALUES WHOSE EQUALITY AFTER SAVING AND
    %      LOADING THIS HELPER CAN ESTABLISH: structs, cells, numeric and
    %      logical arrays, text (char and string), and tables of such
    %      values. A function handle, or an object of any other class,
    %      anywhere inside, means: not verified, no copy. Refusing is the
    %      safe direction: a function handle that compares equal says
    %      nothing about the code it will run, and an object's equality is
    %      whatever its class defines. (A real saved result of analyses
    %      15/16 was scanned on 2026-11-25: it holds structs, cells, double,
    %      logical, char, integer arrays and tables, and nothing else.)
    %   3. THE COPY WAS READ BACK FROM DISK, and loading it raised no
    %      warning. The comparison uses what the file holds, not what was
    %      in memory when it was written; the SHA-256 in the answer is that
    %      file's.
    %   4. EVERY CONVERTED CELL IS REBUILT EXACTLY: the stored array has the
    %      class and size the manifest lists; EVERY ELEMENT OF THE ORIGINAL
    %      CELL HAS THAT CLASS (isequaln does not look at class: it calls
    %      int8(1) and 1 equal); the rebuilt cell has the original's size
    %      and orientation; and the two are equal by isequaln.
    %   5. EVERYTHING ELSE IS THE SAME VALUE OF THE SAME CLASS AND SIZE at
    %      every place (a walk over structs, cells and tables that compares
    %      class and size, then isequaln on the whole).
    %   6. THE VARIABLES OF THE ORIGINAL FILE, as the file itself lists them
    %      (whos('-file'): name, class, size), are the variables the copy
    %      restores, with those classes and sizes.
    %   7. THE ORIGINAL WAS NOT REPLACED WHILE IT WAS READ (review
    %      20261126-144350-370318522, finding 8). Its SHA-256 is taken before
    %      it is loaded and AGAIN after the last read of it (the listing of
    %      item 6), and the two must be equal. So the bytes that were hashed
    %      are the bytes that were loaded and compared, and original_sha256
    %      is their hash; a writer that replaced the file in between is
    %      found (unless it put back the same bytes).
    % WHERE THE COPY IS WRITTEN (finding 9). A destination that is the
    % original itself (the same path after links and relative parts are
    % resolved, or the same file under another name) is refused before
    % anything is written, and so is a destination that is a FOLDER, again
    % just before publishing; after the rename the file at the requested path
    % must have the verified copy's SHA-256 (review 20261126-204417-8432331169,
    % finding 5). The copy is written to a uniquely named
    % temporary file beside the destination, read back and verified THERE,
    % and only then renamed to the destination. A copy that is not verified
    % is removed again and never takes the destination's name; a file that
    % already has that name is left as it was. The original is only read,
    % never changed or deleted.
    %
    % COST (estimates from the layout, NOT measured). Reading the original
    % dominates: a 7.3 file with one variable per number took about 25 s for
    % 3.4 million numbers on the validation machine (the driver's reading of
    % a 1.3 GB saved result), that is 7 to 8 microseconds per number.
    % Hashing the original, packing, writing, reading back and comparing add
    % a few seconds per ten million numbers. MEMORY: the original in memory
    % (about 112 bytes per number in the cell form) stays for the whole
    % call; beside it the compact arrays (8 bytes per number) and, during
    % the comparison, ONE rebuilt cell at a time. That one cell is as large
    % as the original field it rebuilds, so THE PEAK IS CLOSE TO TWICE THE
    % RESULT WHEN ONE FIELD HOLDS MOST OF THE DRAWS (the participant-level
    % draws of analysis 16 are such a field), and little above once the
    % result when the draws are spread over many fields. For the
    % reference-size design (151 participants, about 970 stored columns): a
    % first fit of 8,000 draws is about 7.7 million numbers, about 1 minute,
    % and about 1 to 2 GB beyond MATLAB's base; after two refits (32,000
    % draws) about 31 million numbers, about 4 minutes and about 4 to 7 GB.
    % The compact files would be about 60 MB and 240 MB where the originals
    % are about 2.9 GB and 11.7 GB.

    methods (Static)

        function [C, M] = pack(V)
            % The compact form C of a value V (a struct, a cell, or anything
            % else), and the manifest M of what was converted (class header).
            M = struct('path', {}, 'subs', {}, 'size', {}, 'class', {});
            [C, M] = localPack(V, struct('type', {}, 'subs', {}), M);
        end

        function V = unpack(C, M)
            % The original layout, from a compact form and its manifest. An
            % entry whose array is not of the listed class and size is an
            % error: the compact form is then not the one the manifest
            % describes.
            V = C;
            for k = 1:numel(M)
                a = localGet(V, M(k).subs);
                if ~(strcmp(class(a), M(k).class) && isequal(size(a), M(k).size))
                    error('PsyRATCompactResult:manifest', ...
                        'The compact value at %s is not the %s array of the listed size.', M(k).path, M(k).class);
                end
                V = localSet(V, M(k).subs, num2cell(a));
            end
        end

        function [ok, why] = sameAsOriginal(O, C, M)
            % Whether rebuilding the original layout from the compact form C
            % and its manifest M gives the original O: the same values, OF
            % THE SAME CLASSES AND SIZES (class header, items 4 and 5).
            % The comparison is made one converted cell at a time, so that
            % only one rebuilt cell is in memory at once. For each entry of
            % the manifest:
            %   - the compact array has the listed class and size;
            %   - the original at that place is a cell of that size (size
            %     and orientation) whose EVERY element is a scalar of the
            %     listed class;
            %   - the cell rebuilt with num2cell has the original's size and
            %     equals it by isequaln.
            % Then both are emptied at that place, and what is left of the
            % two (everything that was not converted) must have the same
            % class and size at every place and be equal by isequaln.
            ok = false;
            why = '';
            try
                for k = 1:numel(M)
                    a = localGet(C, M(k).subs);
                    o = localGet(O, M(k).subs);
                    if ~(strcmp(class(a), M(k).class) && isequal(size(a), M(k).size))
                        why = ['the compact value is not the listed array at ' M(k).path];
                        return
                    end
                    if ~(iscell(o) && isequal(size(o), M(k).size))
                        why = ['the original is not a cell of the listed size at ' M(k).path];
                        return
                    end
                    if ~(all(reshape(cellfun('isclass', o, M(k).class), 1, [])) && ...
                            all(reshape(cellfun('prodofsize', o), 1, []) == 1))
                        why = ['an element of the original cell is not a scalar of the listed class (' M(k).class ') at ' M(k).path];
                        return
                    end
                    rebuilt = num2cell(a);
                    if ~(isequal(size(rebuilt), size(o)) && isequaln(rebuilt, o))
                        why = ['the rebuilt cell differs from the original at ' M(k).path];
                        return
                    end
                    clear rebuilt
                    C = localSet(C, M(k).subs, []);
                    O = localSet(O, M(k).subs, []);
                end
                where = localLayoutDifference(O, C, '');
                if ~isempty(where)
                    why = ['a part that was not converted has another class or size than the original at ' where];
                    return
                end
                if ~isequaln(O, C)
                    why = 'a part that was not converted differs from the original';
                    return
                end
                ok = true;
            catch err
                why = ['the comparison could not be made: ' err.message];
            end
        end

        function where = unsupported(V)
            % '' when V holds only values whose equality after saving and
            % loading this helper can establish (class header, item 2);
            % otherwise the first place that holds another kind of value,
            % as '<path>: <class>'.
            where = localUnsupported(V, '');
        end

        function info = copyFile(originalFile, compactFile, afterLoad)
            % Write the compact copy of a MAT-file (any extension; the
            % product's .psyrat files are MAT-files) and verify it (class
            % header, items 1 to 6). The compact file (MAT version 7.3) holds
            %   compact_data      a struct with one field per variable of the
            %                     original, each in its compact form
            %   compact_manifest  a struct with the same fields, each the
            %                     manifest of that variable
            %   compact_info      schema, the original's name, size and
            %                     SHA-256, the variable names, the number of
            %                     converted cells and of numbers in them
            % info:
            %   file             COMPACTFILE
            %   sha256, bytes    of the compact file as it lies on disk and
            %                    was read back ([] when no verified copy
            %                    exists)
            %   verified         true only when every item of the class
            %                    header held
            %   original_sha256  SHA-256 of the file the copy was made from,
            %                    taken before it was loaded and found again
            %                    after the last read of it (item 7)
            %   original_bytes   its size
            %   warning          '' or the identifier (the message, where
            %                    there is no identifier) of a warning raised
            %                    while the original or the copy was loaded
            %   reason           '' or why the copy is not verified
            %   n_converted, n_values, seconds
            % Never throws. The original is only read. No temporary file and
            % no unverified copy is left behind. The last warning of the
            % session is put back as it was.
            % AFTERLOAD (optional) IS A TEST SEAM AND NOTHING ELSE: a
            % function handle called without arguments right after the
            % original was loaded and before the last warning is read. It
            % exists so that a test can raise a warning with a known
            % identifier at the place where load would raise one; which
            % files make load warn differs between MATLAB releases (a handle
            % to a lost function raises none in R2025b), so no file is a
            % dependable trigger. Nothing but the unit test passes it. (A test
            % also uses it to replace the original after it was loaded, item
            % 7.)
            started = tic;
            info = struct('file', compactFile, 'sha256', [], 'verified', false, 'original_sha256', [], ...
                'original_bytes', [], 'bytes', [], 'warning', '', 'reason', '', 'n_converted', 0, 'n_values', 0, 'seconds', NaN);
            [lastMessage, lastId] = lastwarn;
            tmp = '';
            written = false;
            restoreWarnings = [];
            try
                d = dir(originalFile);
                if numel(d) ~= 1
                    error('PsyRATCompactResult:refused', 'the original file does not exist');
                end
                % ---- the destination is not the original (finding 9) ----------
                % Before anything is written: the same path once links and
                % relative parts are resolved, or the same file under
                % another name (a hard link), is refused.
                if localSameFile(originalFile, compactFile)
                    error('PsyRATCompactResult:refused', ['the destination %s is the original file itself; ' ...
                        'nothing is written'], compactFile);
                end
                % A destination that is a folder is refused too (review
                % 20261126-204417-8432331169, finding 5): movefile would put
                % the copy INSIDE it and succeed. Checked again just before
                % publishing.
                if isfolder(compactFile)
                    error('PsyRATCompactResult:refused', 'the destination %s is a folder; nothing is written', compactFile);
                end
                info.original_bytes = d.bytes;
                info.original_sha256 = localSha256(originalFile);

                % ---- the original, loaded without a warning (item 1) ----------
                % A warning that is switched off does not reach lastwarn, so
                % every warning is switched on for the two loads of this
                % function, and the state is put back when it ends.
                warningState = warning;
                restoreWarnings = onCleanup(@() warning(warningState));
                warning('on', 'all');
                lastwarn('');
                O = load(originalFile, '-mat');
                if nargin > 2 && isa(afterLoad, 'function_handle')
                    afterLoad();                           % test seam (see above)
                end
                info.warning = localWarningText();
                if ~isempty(info.warning)
                    error('PsyRATCompactResult:refused', ['loading the original raised a warning (%s): what was loaded may not ' ...
                        'be what the file holds, so no copy is made from it'], info.warning);
                end
                names = fieldnames(O);

                % ---- only values this helper can vouch for (item 2) -----------
                for k = 1:numel(names)
                    where = localUnsupported(O.(names{k}), names{k});
                    if ~isempty(where)
                        error('PsyRATCompactResult:refused', ['the original holds a value whose equality after saving and ' ...
                            'loading cannot be established here (%s)'], where);
                    end
                end

                % ---- pack and write -------------------------------------------
                compact_data = struct();
                compact_manifest = struct();
                top = struct('name', names, 'class', '', 'size', []);
                for k = 1:numel(names)
                    top(k).class = class(O.(names{k}));
                    top(k).size = size(O.(names{k}));
                    [compact_data.(names{k}), compact_manifest.(names{k})] = PsyRATCompactResult.pack(O.(names{k}));
                    m = compact_manifest.(names{k});
                    info.n_converted = info.n_converted + numel(m);
                    for j = 1:numel(m)
                        info.n_values = info.n_values + prod(m(j).size);
                    end
                end
                [~, stem, ext] = fileparts(originalFile);
                compact_info = struct('schema', 'psyrat-compact-result/2', 'original_file', [stem ext], ...
                    'original_bytes', d.bytes, 'original_sha256', info.original_sha256, ...
                    'variables', {reshape(names, 1, [])}, 'n_converted', info.n_converted, 'n_values', info.n_values); %#ok<NASGU>
                folder = fileparts(compactFile);
                if ~isempty(folder) && ~isfolder(folder)
                    mkdir(folder);
                end
                % A temporary name no other call uses (finding 9): the copy
                % is verified under it and renamed only when verified.
                [~, cstem] = fileparts(compactFile);
                tmp = fullfile(folder, [cstem '.' char(java.util.UUID.randomUUID()) '.tmp.mat']);
                save(tmp, 'compact_data', 'compact_manifest', 'compact_info', '-v7.3');
                written = true;
                clear compact_data compact_manifest

                % ---- the copy, read back from disk (item 3) --------------------
                c = dir(tmp);
                sha = localSha256(tmp);
                lastwarn('');
                back = load(tmp, '-mat');
                info.warning = localWarningText();
                if ~isempty(info.warning)
                    error('PsyRATCompactResult:refused', 'loading the compact copy raised a warning (%s)', info.warning);
                end
                if ~(isfield(back, 'compact_data') && isfield(back, 'compact_manifest') && ...
                        isequal(sort(fieldnames(back.compact_data)), sort(names)))
                    error('PsyRATCompactResult:refused', 'the compact file does not hold the variables of the original');
                end

                % ---- the variables the original FILE lists (item 6) ------------
                listed = localFileVariables(originalFile, fileparts(compactFile));
                if ~isequal(sort({listed.name}), sort(reshape(names, 1, [])))
                    error('PsyRATCompactResult:refused', 'the original file lists other variables than load returned');
                end
                for k = 1:numel(names)
                    w = listed(strcmp({listed.name}, names{k}));
                    [cls, sz] = localRestoredClassAndSize(back.compact_data.(names{k}), back.compact_manifest.(names{k}));
                    if ~(strcmp(w.class, cls) && isequal(w.size, sz) && strcmp(w.class, top(k).class) && isequal(w.size, top(k).size))
                        error('PsyRATCompactResult:refused', ['the original file lists %s as %s of size %s; loaded it is %s of size ' ...
                            '%s and restored it would be %s of size %s'], names{k}, w.class, mat2str(w.size), ...
                            top(k).class, mat2str(top(k).size), cls, mat2str(sz));
                    end
                end

                % ---- every variable, rebuilt and compared (items 4 and 5) ------
                for k = 1:numel(names)
                    [same, why] = PsyRATCompactResult.sameAsOriginal(O.(names{k}), ...
                        back.compact_data.(names{k}), back.compact_manifest.(names{k}));
                    if ~same
                        error('PsyRATCompactResult:refused', '%s: %s', names{k}, why);
                    end
                    O.(names{k}) = [];
                    back.compact_data.(names{k}) = [];
                end

                % ---- the original is still the bytes that were hashed (item 7)
                % After the LAST read of the original (the load, and the
                % listing of item 6): a writer that replaced it after the
                % first hash is found here, and nothing is published.
                again = localSha256(originalFile);
                if ~strcmp(again, info.original_sha256)
                    error('PsyRATCompactResult:refused', ['the original changed while it was read (SHA-256 %s before ' ...
                        'it was loaded, %s after): the copy may not be of the bytes that were hashed'], ...
                        info.original_sha256, again);
                end

                % ---- publish: the verified copy takes the destination's name ---
                % (a rename in one folder; the bytes and the hash above are
                % those of the file that now has that name)
                if localSameFile(originalFile, compactFile)
                    error('PsyRATCompactResult:refused', 'the destination %s has become the original file; nothing is published', compactFile);
                end
                if isfolder(compactFile)
                    error('PsyRATCompactResult:refused', 'the destination %s has become a folder; nothing is published', compactFile);
                end
                [~, tstem, tsuffix] = fileparts(tmp);
                movefile(tmp, compactFile, 'f');
                % The verified copy must now be AT the requested path: a file
                % there with the verified bytes (finding 5). If a folder took
                % the name in between, movefile put the copy inside it; that
                % copy is removed and nothing is reported verified.
                if ~isfile(compactFile)
                    tmp = fullfile(compactFile, [tstem tsuffix]);
                    error('PsyRATCompactResult:refused', ['after the rename no file is at %s (it is a folder or is ' ...
                        'gone); nothing is published'], compactFile);
                end
                tmp = '';
                if ~strcmp(localSha256(compactFile), sha)
                    error('PsyRATCompactResult:refused', ['the file at %s after the rename is not the verified copy ' ...
                        '(another SHA-256)'], compactFile);
                end
                info.verified = true;
                info.bytes = c.bytes;
                info.sha256 = sha;
            catch err
                info.verified = false;
                info.sha256 = [];
                info.bytes = [];
                if strcmp(err.identifier, 'PsyRATCompactResult:refused')
                    info.reason = err.message;
                else
                    info.reason = ['the compact copy could not be made: ' err.message];
                end
                % Nothing that is not a verified copy stays on disk, and an
                % unverified copy never had the destination's name.
                localDeleteQuietly(tmp);
                if written
                    info.reason = [info.reason ' (the unverified copy was removed)'];
                end
            end
            clear restoreWarnings
            lastwarn(lastMessage, lastId);
            info.seconds = toc(started);
        end

        function S = restoreFile(compactFile)
            % The variables of the original, rebuilt from a compact file, as
            % a struct with one field per variable (what load would return
            % for the original).
            back = load(compactFile, '-mat');
            names = fieldnames(back.compact_data);
            S = struct();
            for k = 1:numel(names)
                S.(names{k}) = PsyRATCompactResult.unpack(back.compact_data.(names{k}), back.compact_manifest.(names{k}));
            end
        end
    end
end

% =========================================================================
% local functions
% =========================================================================
function [v, M] = localPack(v, subs, M)
% Convert V where it is a cell of scalars, and search it further where it
% is a container. SUBS is the subscript list that leads to V.
if iscell(v)
    [convert, cls] = localCellOfScalars(v);
    if convert
        a = reshape([v{:}], size(v));
        if isa(a, cls) && ~issparse(a)
            M(end+1) = struct('path', localPathText(subs), 'subs', subs, 'size', size(v), 'class', cls);
            v = a;
            return
        end
    end
    for i = 1:numel(v)
        [v{i}, M] = localPack(v{i}, [subs, struct('type', '{}', 'subs', {{i}})], M);
    end
elseif isstruct(v)
    f = fieldnames(v);
    for i = 1:numel(v)
        for k = 1:numel(f)
            step = struct('type', '.', 'subs', f{k});
            if ~isscalar(v)
                step = [struct('type', '()', 'subs', {{i}}), step]; %#ok<AGROW>
            end
            [v(i).(f{k}), M] = localPack(v(i).(f{k}), [subs, step], M);
        end
    end
end
end

function [tf, cls] = localCellOfScalars(c)
% Whether every element of a non-empty cell is a real numeric or logical
% scalar of one class. The string forms of cellfun are used: they run in
% compiled code, which matters for cells of millions of elements.
tf = false;
cls = '';
if isempty(c)
    return
end
first = c{1};
if ~(isnumeric(first) || islogical(first))
    return
end
cls = class(first);
tf = all(reshape(cellfun('isclass', c, cls), 1, [])) && all(reshape(cellfun('prodofsize', c), 1, []) == 1) && ...
    all(reshape(cellfun('isreal', c), 1, []));
end

function where = localUnsupported(v, path)
% '' or the first place under V whose value is of a kind this helper does
% not vouch for (class header, item 2), as '<path>: <class>'.
where = '';
if iscell(v)
    if localCellOfScalars(v)
        return                              % numbers or logicals only
    end
    for i = 1:numel(v)
        where = localUnsupported(v{i}, sprintf('%s{%d}', path, i));
        if ~isempty(where), return, end
    end
elseif isstruct(v)
    f = fieldnames(v);
    for i = 1:numel(v)
        for k = 1:numel(f)
            if isscalar(v)
                p = [path '.' f{k}];
            else
                p = sprintf('%s(%d).%s', path, i, f{k});
            end
            where = localUnsupported(v(i).(f{k}), p);
            if ~isempty(where), return, end
        end
    end
elseif istable(v)
    names = v.Properties.VariableNames;
    for k = 1:numel(names)
        where = localUnsupported(v.(names{k}), [path '.' names{k}]);
        if ~isempty(where), return, end
    end
elseif isnumeric(v) || islogical(v) || ischar(v) || isstring(v)
    return
else
    where = [path ': ' class(v)];
end
end

function where = localLayoutDifference(a, b, path)
% '' when A and B have the same class and size at every place (structs with
% the same fields, cells and tables searched); otherwise the first place
% where they do not. Values are compared elsewhere (isequaln); this walk is
% what isequaln does not do, because it calls values of different classes
% equal.
where = '';
if ~(strcmp(class(a), class(b)) && isequal(size(a), size(b)))
    where = sprintf('%s (%s of size %s against %s of size %s)', localOrTop(path), class(a), mat2str(size(a)), ...
        class(b), mat2str(size(b)));
    return
end
if iscell(a)
    for i = 1:numel(a)
        where = localLayoutDifference(a{i}, b{i}, sprintf('%s{%d}', path, i));
        if ~isempty(where), return, end
    end
elseif isstruct(a)
    f = fieldnames(a);
    if ~isequal(sort(f), sort(fieldnames(b)))
        where = [localOrTop(path) ' (other field names)'];
        return
    end
    for i = 1:numel(a)
        for k = 1:numel(f)
            where = localLayoutDifference(a(i).(f{k}), b(i).(f{k}), sprintf('%s(%d).%s', path, i, f{k}));
            if ~isempty(where), return, end
        end
    end
elseif istable(a)
    names = a.Properties.VariableNames;
    if ~isequal(names, b.Properties.VariableNames)
        where = [localOrTop(path) ' (other table variables)'];
        return
    end
    for k = 1:numel(names)
        where = localLayoutDifference(a.(names{k}), b.(names{k}), [path '.' names{k}]);
        if ~isempty(where), return, end
    end
elseif isnumeric(a) || islogical(a)
    if issparse(a) ~= issparse(b) || isreal(a) ~= isreal(b)
        where = [localOrTop(path) ' (storage: sparse or complex on one side only)'];
    end
end
end

function p = localOrTop(path)
p = path;
if isempty(p)
    p = '(the value itself)';
end
end

function [cls, sz] = localRestoredClassAndSize(c, M)
% Class and size the variable will have once it is restored from its
% compact form: a cell of the listed size when the variable itself was
% converted, and the compact form's own class and size otherwise (a
% conversion below the top changes neither).
cls = class(c);
sz = size(c);
for k = 1:numel(M)
    if isempty(M(k).subs)
        cls = 'cell';
        sz = M(k).size;
    end
end
end

function listed = localFileVariables(file, linkFolder)
% Name, class and size of every variable of a MAT-file, as the file itself
% lists them. whos('-file') is asked directly. For a file whose extension is
% not .mat and which whos does not take under its own name, a symbolic link
% with that extension is made in LINKFOLDER (the folder of the compact
% copy), read through, and removed again; the file is never copied. Where
% no link can be made (no such command on the platform) this is an error,
% and the copy is then not verified.
try
    w = whos('-file', file);
catch
    [~, stem] = fileparts(file);
    link = fullfile(linkFolder, ['whos_link_' stem '.mat']);
    if ~isunix
        error('PsyRATCompactResult:file', 'The variables of %s cannot be listed.', file);
    end
    target = char(java.io.File(file).getCanonicalPath());
    remover = onCleanup(@() localDeleteQuietly(link));
    [status, out] = system(sprintf('ln -s "%s" "%s"', target, link));
    if status ~= 0
        error('PsyRATCompactResult:file', 'The variables of %s cannot be listed (%s).', file, strtrim(out));
    end
    w = whos('-file', link);
    clear remover
end
listed = struct('name', {w.name}, 'class', {w.class}, 'size', {w.size});
end

function tf = localSameFile(a, b)
% Whether the paths A and B name the same file: the same canonical path
% (links and relative parts resolved; B need not exist), or, when both
% exist, the same file by Files.isSameFile (which also finds a hard link
% under another name). Any doubt counts as the same, so that the original
% is never written over.
tf = true;
try
    % A relative name is made absolute against MATLAB's current folder: the
    % Java runtime would resolve it against its own start folder.
    if ~java.io.File(a).isAbsolute(), a = fullfile(pwd, a); end
    if ~java.io.File(b).isAbsolute(), b = fullfile(pwd, b); end
    fa = java.io.File(a).getCanonicalFile();
    fb = java.io.File(b).getCanonicalFile();
    if fa.equals(fb)
        return
    end
    if isfile(a) && isfile(b)
        tf = java.nio.file.Files.isSameFile(fa.toPath(), fb.toPath());
        return
    end
    tf = false;
catch
    tf = true;
end
end

function txt = localWarningText()
% The identifier of the last warning (its message where it has none), or ''.
[message, id] = lastwarn;
txt = id;
if isempty(txt)
    txt = message;
end
txt = reshape(char(txt), 1, []);
end

function localDeleteQuietly(file)
% Delete a file if it is there; never throws, raises no warning.
try
    if ~isempty(file) && isfile(file)
        delete(file);
    end
catch
end
end

function v = localGet(V, subs)
% The value at a subscript list (the whole value for an empty list).
if isempty(subs)
    v = V;
else
    v = subsref(V, subs);
end
end

function V = localSet(V, subs, value)
% Put a value at a subscript list (replace the whole value for an empty list).
if isempty(subs)
    V = value;
else
    V = subsasgn(V, subs, value);
end
end

function txt = localPathText(subs)
% A subscript list as text, for a reader of the manifest.
txt = '';
for k = 1:numel(subs)
    switch subs(k).type
        case '.'
            txt = [txt '.' subs(k).subs]; %#ok<AGROW>
        case '{}'
            txt = [txt sprintf('{%d}', subs(k).subs{1})]; %#ok<AGROW>
        case '()'
            txt = [txt sprintf('(%d)', subs(k).subs{1})]; %#ok<AGROW>
    end
end
if isempty(txt)
    txt = '(the value itself)';
end
end

function h = localSha256(file)
% SHA-256 of a file as lower-case hexadecimal text, read in blocks.
digest = java.security.MessageDigest.getInstance('SHA-256');
fid = fopen(file, 'r');
if fid < 0
    error('PsyRATCompactResult:file', 'The file %s cannot be opened.', file);
end
closer = onCleanup(@() fclose(fid));
while true
    block = fread(fid, 2^22, 'uint8=>uint8');
    if isempty(block)
        break
    end
    digest.update(typecast(block(:), 'int8'));
end
clear closer
h = lower(reshape(dec2hex(typecast(digest.digest(), 'uint8'), 2).', 1, []));
end
