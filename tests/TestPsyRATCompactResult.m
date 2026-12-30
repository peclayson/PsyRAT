classdef TestPsyRATCompactResult < matlab.unittest.TestCase
    %TESTPSYRATCOMPACTRESULT The compact copy of a saved result and its inverse.
    %
    % tests/helpers/PsyRATCompactResult.m turns every cell of scalars of a
    % value into one numeric array, lists what it converted, and rebuilds the
    % original layout from that list. These tests need no fit, no CmdStan and
    % no other part of the toolbox. Files are written to a folder of the
    % test's own that is removed afterward.

    properties
        Folder
    end

    methods (TestClassSetup)
        function addHelpers(t)
            here = fileparts(mfilename('fullpath'));
            p0 = path;
            t.addTeardown(@path, p0);
            addpath(fullfile(here, 'helpers'));
        end
    end

    methods (TestMethodSetup)
        function makeFolder(t)
            t.Folder = tempname;
            mkdir(t.Folder);
            folder = t.Folder;
            t.addTeardown(@() rmdir(folder, 's'));
        end
    end

    methods (Test)

        function testNestedStructsRoundTrip(t)
            V = localResultLike();
            [C, M] = PsyRATCompactResult.pack(V);
            % The draws became arrays of the same size and class.
            t.verifyClass(C.out.b{1}, 'double');
            t.verifyEqual(size(C.out.b{1}), [40 2]);
            t.verifyEqual(C.out.b{1}, cell2mat(V.out.b{1}));
            t.verifyClass(C.out.cor_id{1}, 'double');
            t.verifyEqual(size(C.out.cor_id{1}), [40 4 4]);
            % The manifest lists each converted cell with its place.
            t.verifyTrue(any(strcmp({M.path}, '.out.b{1}')));
            t.verifyTrue(any(strcmp({M.path}, '.out.cor_id{1}')));
            k = find(strcmp({M.path}, '.out.b{1}'));
            t.verifyEqual(M(k).size, [40 2]);
            t.verifyEqual(M(k).class, 'double');
            % And the original comes back exactly.
            t.verifyTrue(isequaln(PsyRATCompactResult.unpack(C, M), V));
            [ok, why] = PsyRATCompactResult.sameAsOriginal(V, C, M);
            t.verifyTrue(ok, why);
        end

        function testCellsThatMustNotBeConverted(t)
            V = struct();
            V.text = {'a', 'bc'};                     % text
            V.mixedContent = {1, 'a', []};           % numbers and other things
            V.withEmpty = {1, [], 3};                 % one element is empty
            V.withVector = {1, [2 3]};                % one element is not a scalar
            V.mixedClasses = {1, single(2)};          % joining would change a class
            V.numbersAndLogicals = {1, true};
            V.complexOne = {1, 2 + 3i};
            V.sparseOne = {sparse(1), sparse(2)};
            V.emptyCell = {};
            V.emptyCellRow = cell(1, 0);
            V.table = table([1; 2], 'VariableNames', {'x'});
            V.handle = @sin;
            [C, M] = PsyRATCompactResult.pack(V);
            t.verifyEmpty(M);
            t.verifyTrue(isequaln(C, V), 'a value that must stay as it is was changed');
            t.verifyTrue(isequaln(PsyRATCompactResult.unpack(C, M), V));
        end

        function testCellsOfCellsAreSearched(t)
            % A cell that is not itself a cell of scalars is searched: the
            % inner cells of scalars are converted, the rest is kept.
            V = {num2cell(magic(3)), 'text', {num2cell([1 2 3]), {}}};
            [C, M] = PsyRATCompactResult.pack(V);
            t.verifyEqual(C{1}, magic(3));
            t.verifyEqual(C{2}, 'text');
            t.verifyEqual(C{3}{1}, [1 2 3]);
            t.verifyEqual(C{3}{2}, {});
            t.verifyEqual(sort({M.path}), sort({'{1}', '{3}{1}'}));
            t.verifyTrue(isequaln(PsyRATCompactResult.unpack(C, M), V));
        end

        function testTheValueItselfMayBeACellOfScalars(t)
            V = num2cell(reshape(1:24, 2, 3, 4));
            [C, M] = PsyRATCompactResult.pack(V);
            t.verifyEqual(C, reshape(1:24, 2, 3, 4));
            t.verifyEqual(numel(M), 1);
            t.verifyEmpty(M.subs);
            t.verifyTrue(isequaln(PsyRATCompactResult.unpack(C, M), V));
            [ok, why] = PsyRATCompactResult.sameAsOriginal(V, C, M);
            t.verifyTrue(ok, why);
        end

        function testClassesOtherThanDoubleKeepTheirClass(t)
            V = struct('i32', {num2cell(int32([1 -2; 3 4]))}, 'u8', {num2cell(uint8(1:5))}, ...
                'sgl', {num2cell(single([1.5; 2.5]))}, 'flags', {num2cell([true false; false true])});
            [C, M] = PsyRATCompactResult.pack(V);
            t.verifyClass(C.i32, 'int32');
            t.verifyClass(C.u8, 'uint8');
            t.verifyClass(C.sgl, 'single');
            t.verifyClass(C.flags, 'logical');
            t.verifyEqual(numel(M), 4);
            back = PsyRATCompactResult.unpack(C, M);
            t.verifyTrue(isequaln(back, V));
            t.verifyClass(back.i32{2, 1}, 'int32');
            t.verifyClass(back.flags{1, 2}, 'logical');
        end

        function testNaNAndInfAreKept(t)
            V = struct('x', {num2cell([1 NaN; Inf -Inf])});
            [C, M] = PsyRATCompactResult.pack(V);
            t.verifyEqual(C.x, [1 NaN; Inf -Inf]);
            back = PsyRATCompactResult.unpack(C, M);
            t.verifyTrue(isequaln(back, V));
            t.verifyTrue(isnan(back.x{1, 2}) && back.x{2, 1} == Inf && back.x{2, 2} == -Inf);
        end

        function testAStructArrayIsSearchedElementByElement(t)
            V = struct('draws', {num2cell([1 2 3]), num2cell([4; 5]), {'not', 'numbers'}}, 'label', {'a', 'b', 'c'});
            t.assertEqual(size(V), [1 3]);
            [C, M] = PsyRATCompactResult.pack(V);
            t.verifyEqual(C(1).draws, [1 2 3]);
            t.verifyEqual(C(2).draws, [4; 5]);
            t.verifyEqual(C(3).draws, {'not', 'numbers'});
            t.verifyEqual({C.label}, {'a', 'b', 'c'});
            t.verifyEqual(sort({M.path}), sort({'(1).draws', '(2).draws'}));
            t.verifyTrue(isequaln(PsyRATCompactResult.unpack(C, M), V));
            [ok, why] = PsyRATCompactResult.sameAsOriginal(V, C, M);
            t.verifyTrue(ok, why);
        end

        function testADifferenceIsFound(t)
            % sameAsOriginal is the verification: it must fail when the
            % compact form is not the original's.
            V = localResultLike();
            [C, M] = PsyRATCompactResult.pack(V);
            wrong = C;
            wrong.out.b{1}(7, 2) = wrong.out.b{1}(7, 2) + 1e-12;          % one draw
            [ok, why] = PsyRATCompactResult.sameAsOriginal(V, wrong, M);
            t.verifyFalse(ok);
            t.verifySubstring(why, '.out.b{1}');
            wrong = C;
            wrong.analysis = 'another';                                    % a part that was not converted
            [ok, why] = PsyRATCompactResult.sameAsOriginal(V, wrong, M);
            t.verifyFalse(ok);
            t.verifySubstring(why, 'not converted');
            wrong = C;
            wrong.out.b{1} = single(wrong.out.b{1});                       % another class than the manifest says
            ok = PsyRATCompactResult.sameAsOriginal(V, wrong, M);
            t.verifyFalse(ok);
            t.verifyError(@() PsyRATCompactResult.unpack(wrong, M), 'PsyRATCompactResult:manifest');
        end

        function testAFileIsCopiedVerifiedAndRestored(t)
            % A file with the variables of a recording (REL, attempt,
            % fit_info) and one with the single variable of the product's
            % saved result (psyrat_data), under the product's extension.
            REL = localResultLike();
            attempt = struct('attempt', 1, 'decision', 'refit', 'gate', struct('passed', false));
            fit_info = struct('schema', 1, 'attempt', 1);
            recording = fullfile(t.Folder, 'gamma_difftrt_fit_attempt01_0001.mat');
            save(recording, 'REL', 'attempt', 'fit_info', '-v7');
            psyrat_data = struct('rel', REL, 'proc', struct('savename', 'x.psyrat'));
            saved = fullfile(t.Folder, 'result.psyrat');
            save(saved, 'psyrat_data', '-v7.3');
            for file = {recording, saved}
                before = dir(file{1});
                compact = fullfile(t.Folder, 'compact', [before.name '.compact.mat']);
                info = PsyRATCompactResult.copyFile(file{1}, compact);
                t.verifyTrue(info.verified, info.reason);
                t.verifyEmpty(info.reason);
                t.verifyEqual(info.file, compact);
                t.verifyEqual(info.original_bytes, before.bytes);
                c = dir(compact);
                t.assertNumElements(c, 1);
                t.verifyEqual(info.bytes, c.bytes);
                t.verifyNotEmpty(regexp(info.sha256, '^[0-9a-f]{64}$', 'once'));
                t.verifyGreaterThan(info.n_converted, 0);
                t.verifyEqual(info.n_values, 40 * 2 + 40 * 16 + 40 * 3);
                % The original is untouched, and no temporary file is left.
                after = dir(file{1});
                t.verifyEqual([after.bytes after.datenum], [before.bytes before.datenum]);
                t.verifyEmpty(dir(fullfile(t.Folder, 'compact', '*.tmp.mat')));
                % What load gives for the original is what restoreFile gives.
                t.verifyTrue(isequaln(PsyRATCompactResult.restoreFile(compact), load(file{1}, '-mat')));
                % The compact file holds arrays, not cells of scalars.
                back = load(compact, '-mat');
                t.verifyEqual(back.compact_info.schema, 'psyrat-compact-result/2');
                % The hashes are those of the two files as they lie on disk.
                t.verifyEqual(info.original_sha256, localSha256(file{1}));
                t.verifyEqual(back.compact_info.original_sha256, info.original_sha256);
                t.verifyEqual(info.sha256, localSha256(compact));
                t.verifyEmpty(info.warning);
                t.verifyEqual(back.compact_info.original_bytes, before.bytes);
            end
            % A file that does not exist: not verified, with the reason, no error.
            info = PsyRATCompactResult.copyFile(fullfile(t.Folder, 'none.mat'), fullfile(t.Folder, 'none.compact.mat'));
            t.verifyFalse(info.verified);
            t.verifySubstring(info.reason, 'does not exist');
        end

        function testAClassOrShapeThatIsequalnDoesNotSeeIsFound(t)
            % isequaln calls values of different classes equal. The
            % verification therefore looks at classes and sizes itself.
            t.assertTrue(isequaln(num2cell([1 2 3]), num2cell(int8([1 2 3]))), 'the premise of this test');
            [~, M] = PsyRATCompactResult.pack(struct('x', {num2cell([1 2 3])}));
            t.assertEqual({M.path, M.class}, {'.x', 'double'});
            % A class mismatch planted through the manifest: the original
            % holds int8 scalars, the compact copy a double array, and the
            % manifest says double. num2cell of the array equals the
            % original by isequaln; the elements are not of the listed class.
            O = struct('x', {num2cell(int8([1 2 3]))});
            C = struct('x', [1 2 3]);
            [ok, why] = PsyRATCompactResult.sameAsOriginal(O, C, M);
            t.verifyFalse(ok);
            t.verifySubstring(why, 'not a scalar of the listed class (double) at .x');
            % Orientation: a 1-by-3 cell against a manifest and an array of
            % size 3-by-1.
            Mt = M;
            Mt.size = [3 1];
            [ok, why] = PsyRATCompactResult.sameAsOriginal(struct('x', {num2cell([1 2 3])}), struct('x', [1; 2; 3]), Mt);
            t.verifyFalse(ok);
            t.verifySubstring(why, 'not a cell of the listed size');
            % A part that is not converted: a logical on one side, a double
            % of the same value on the other.
            none = struct('path', {}, 'subs', {}, 'size', {}, 'class', {});
            t.assertTrue(isequaln(struct('flag', true), struct('flag', 1)), 'the premise of this test');
            [ok, why] = PsyRATCompactResult.sameAsOriginal(struct('flag', true), struct('flag', 1), none);
            t.verifyFalse(ok);
            t.verifySubstring(why, 'another class or size');
            t.verifySubstring(why, 'flag');
            % ... and inside a table.
            Ta = table(int32([1; 2]), {'a'; 'b'}, 'VariableNames', {'n', 's'});
            Tb = table([1; 2], {'a'; 'b'}, 'VariableNames', {'n', 's'});
            [ok, why] = PsyRATCompactResult.sameAsOriginal(struct('T', Ta), struct('T', Tb), none);
            t.verifyFalse(ok);
            t.verifySubstring(why, '.n');
        end

        function testWhatIsVerifiedAndWhatIsRefused(t)
            % One file per kind of value. VERIFIED: a table, a string, and an
            % integer and a logical scalar that stand outside a cell (their
            % classes are compared, and they are). REFUSED, with the place
            % and the class in the reason: a function handle and an object
            % of any other class. Refusing is the safe direction: a handle
            % that compares equal says nothing about the code it will run,
            % and an object's equality is whatever its class defines; an
            % original that is refused is simply kept.
            kinds = { ...
                'a_table', struct('T', table([1; 2], {'a'; 'b'}, [true; false], 'VariableNames', {'n', 's', 'f'}), ...
                    'draws', {num2cell([1 2; 3 4])}), true, ''; ...
                'a_string', struct('s', ["one", "two"; "three", "four"], 'draws', {num2cell([1 2; 3 4])}), true, ''; ...
                'scalars_outside_a_cell', struct('n', int32(7), 'flag', true, 'u', uint8(3), 'draws', {num2cell([1 2; 3 4])}), true, ''; ...
                'a_function_handle', struct('f', @sin, 'draws', {num2cell([1 2; 3 4])}), false, 'function_handle'; ...
                'a_handle_inside_a_cell', struct('c', {{1, 'a', @cos}}), false, 'function_handle'; ...
                'a_datetime', struct('when', datetime(2026, 11, 20)), false, 'datetime'; ...
                'a_map_object', struct('m', containers.Map({'a'}, {1})), false, 'containers.Map'};
            for k = 1:size(kinds, 1)
                value = kinds{k, 2}; %#ok<NASGU>
                file = fullfile(t.Folder, [kinds{k, 1} '.mat']);
                save(file, 'value', '-v7');
                compact = fullfile(t.Folder, 'compact', [kinds{k, 1} '.compact.mat']);
                info = PsyRATCompactResult.copyFile(file, compact);
                t.verifyEqual(info.verified, kinds{k, 3}, [kinds{k, 1} ': ' info.reason]);
                t.verifyNotEmpty(regexp(info.original_sha256, '^[0-9a-f]{64}$', 'once'), kinds{k, 1});
                t.verifyTrue(isfile(file), 'the original was removed');
                t.verifyEmpty(dir(fullfile(t.Folder, 'compact', '*.tmp.mat')), kinds{k, 1});
                if kinds{k, 3}
                    t.verifyTrue(isfile(compact), kinds{k, 1});
                    restored = PsyRATCompactResult.restoreFile(compact);
                    original = load(file, '-mat');
                    t.verifyTrue(isequaln(restored, original), kinds{k, 1});
                    f = fieldnames(original.value);
                    for j = 1:numel(f)
                        t.verifyClass(restored.value.(f{j}), class(original.value.(f{j})), [kinds{k, 1} ', ' f{j}]);
                    end
                    t.verifyEmpty(PsyRATCompactResult.unsupported(original.value));
                else
                    % No copy is left, and the reason names the place and the class.
                    t.verifyFalse(isfile(compact), [kinds{k, 1} ': an unverified copy was left on disk']);
                    t.verifyEmpty(info.sha256, kinds{k, 1});
                    t.verifySubstring(info.reason, kinds{k, 4}, kinds{k, 1});
                    t.verifySubstring(info.reason, 'cannot be established', kinds{k, 1});
                    t.verifySubstring(PsyRATCompactResult.unsupported(kinds{k, 2}), kinds{k, 4});
                end
            end
        end

        function testAWarningWhileTheOriginalIsLoadedRefusesTheCopy(t)
            % load returns SOMETHING ELSE, with a warning, for a value it
            % cannot rebuild; a copy made from that would compare equal to
            % it. So a warning while the original is loaded means no copy.
            % Which files make load warn depends on the MATLAB release (a
            % handle to a lost function raises none in R2025b, and such a
            % file is refused by the function-handle rule anyway, which is
            % tested in testWhatIsVerifiedAndWhatIsRefused). The warning is
            % therefore raised through the helper's test seam, at the place
            % where load would raise it, on a file that is otherwise copied
            % and verified.
            REL = localResultLike(); %#ok<NASGU>
            file = fullfile(t.Folder, 'plain.mat');
            save(file, 'REL', '-v7');
            compact = fullfile(t.Folder, 'compact', 'plain.compact.mat');
            % The premise: without a warning this file is copied and verified.
            control = PsyRATCompactResult.copyFile(file, fullfile(t.Folder, 'compact', 'control.compact.mat'));
            t.assertTrue(control.verified, control.reason);
            t.verifyEmpty(control.warning);

            % A session with every warning switched off, and a last warning
            % of its own: the helper must still see the warning, and must put
            % both back.
            state = warning;
            t.addTeardown(@() warning(state));
            warning('off', 'all');
            offState = warning;
            lastwarn('the warning before', 'test:before');
            planted = @() warning('PsyRATCompactTest:plantedLoadWarning', 'A warning raised where load would raise one.');
            info = PsyRATCompactResult.copyFile(file, compact, planted);
            [message, id] = lastwarn;
            after = warning;
            warning(state);
            t.verifyFalse(info.verified);
            t.verifyEqual(info.warning, 'PsyRATCompactTest:plantedLoadWarning');
            t.verifySubstring(info.reason, 'loading the original raised a warning (PsyRATCompactTest:plantedLoadWarning)');
            t.verifyEmpty(info.sha256);
            t.verifyNotEmpty(info.original_sha256);
            t.verifyFalse(isfile(compact), 'a compact file was left although the load warned');
            t.verifyEmpty(dir(fullfile(t.Folder, 'compact', '*.tmp.mat')));
            t.verifyTrue(isfile(file), 'the original was removed');
            t.verifyEqual({message, id}, {'the warning before', 'test:before'}, 'the last warning of the session was not put back');
            t.verifyTrue(isequal(after, offState), 'the warning state of the session was not put back');
        end

        function testNothingIsLeftWhenTheCopyCannotBeWritten(t)
            % The place of the compact file is not a folder (a FILE has the
            % folder's name): the copy cannot be written. Not verified, with
            % the reason, no error, and nothing left behind.
            REL = localResultLike(); %#ok<NASGU>
            file = fullfile(t.Folder, 'original.mat');
            save(file, 'REL', '-v7');
            blocker = fullfile(t.Folder, 'not_a_folder');
            fid = fopen(blocker, 'w'); fwrite(fid, 'x'); fclose(fid);
            info = PsyRATCompactResult.copyFile(file, fullfile(blocker, 'original.compact.mat'));
            t.verifyFalse(info.verified);
            t.verifyNotEmpty(info.reason);
            t.verifyEmpty(info.sha256);
            t.verifyNotEmpty(info.original_sha256);
            L = dir(t.Folder);
            t.verifyEqual(sort({L(~[L.isdir]).name}), {'not_a_folder', 'original.mat'});
        end

        function testADestinationThatIsTheOriginalIsRefused(t)
            % Review 20261126-144350-370318522, finding 9. A destination that
            % IS the original, spelled the same, spelled another way, or
            % reached through a link, is refused before anything is written,
            % and the original keeps its bytes. FAILS WITHOUT THE FIX: the
            % copy was moved onto the original, failed the check of the
            % variables the original lists (they were the copy's), and the
            % cleanup deleted it, so the original was gone.
            REL = localResultLike(); %#ok<NASGU>
            origin = fullfile(t.Folder, 'real');
            mkdir(origin);
            file = fullfile(origin, 'original.mat');
            save(file, 'REL', '-v7');
            before = localSha256(file);
            spellings = {file, fullfile(origin, '.', 'original.mat'), fullfile(t.Folder, 'real', '..', 'real', 'original.mat')};
            if isunix
                % A link to the folder of the original, beside it (not inside
                % it, so that removing the test folder cannot loop); removed
                % before the test folder is.
                linkFolder = fullfile(t.Folder, 'linked');
                [status, out] = system(sprintf('ln -s "%s" "%s"', origin, linkFolder));
                t.assertEqual(status, 0, out);
                t.addTeardown(@() system(sprintf('rm -f "%s"', linkFolder)));
                spellings{end+1} = fullfile(linkFolder, 'original.mat');
            end
            for k = 1:numel(spellings)
                info = PsyRATCompactResult.copyFile(file, spellings{k});
                t.verifyFalse(info.verified, spellings{k});
                t.verifySubstring(info.reason, 'is the original file itself', spellings{k});
                t.assertTrue(isfile(file), ['the original was removed: ' spellings{k}]);
                t.verifyEqual(localSha256(file), before, ['the original was changed: ' spellings{k}]);
                t.verifyEmpty(dir(fullfile(origin, '*.tmp.mat')), spellings{k});
            end
        end

        function testAnOriginalReplacedWhileItIsReadIsRefused(t)
            % Review 20261126-144350-370318522, finding 8. The original is
            % replaced, after it was hashed and loaded, by a file of the same
            % layout with other draws (through the helper's test seam, at the
            % place a concurrent writer could act). Its hash is taken again
            % after the last read, differs, and nothing is published: not
            % verified, no temporary file, and a file that already has the
            % destination's name keeps its bytes. FAILS WITHOUT THE FIX: the
            % copy was verified against the replaced file's layout, reported
            % under the earlier hash, and moved onto the destination.
            REL = localResultLike(); %#ok<NASGU>
            file = fullfile(t.Folder, 'original.mat');
            save(file, 'REL', '-v7');
            first = localSha256(file);
            folder = fullfile(t.Folder, 'compact');
            mkdir(folder);
            compact = fullfile(folder, 'original.compact.mat');
            fid = fopen(compact, 'w'); fwrite(fid, 'an earlier file under the destination''s name'); fclose(fid);
            kept = localSha256(compact);
            info = PsyRATCompactResult.copyFile(file, compact, @() localReplaceDraws(file));
            t.verifyNotEqual(localSha256(file), first, 'the premise: the original was replaced');
            t.verifyFalse(info.verified);
            t.verifySubstring(info.reason, 'the original changed while it was read');
            t.verifyEqual(info.original_sha256, first);
            t.verifyEmpty(info.sha256);
            t.verifyEqual(localSha256(compact), kept, 'an unverified copy took the destination''s name');
            t.verifyEmpty(dir(fullfile(folder, '*.tmp.mat')));
        end

        function testADestinationThatIsAFolderIsRefused(t)
            % Review 20261126-204417-8432331169, finding 5. movefile puts a
            % file INTO a folder that has the destination's name, and
            % succeeds. So:
            %   1. a destination that is a folder from the start is refused
            %      before anything is written;
            %   2. a destination that becomes a folder while the copy is made
            %      (through the helper's test seam, after the original was
            %      loaded) is refused just before publishing.
            % In both cases nothing is reported verified, the folder holds
            % nothing of the helper's, and no temporary file is left. FAILS
            % WITHOUT THE FIX: the verified copy was moved into the folder and
            % reported verified under a path that is no MAT-file.
            REL = localResultLike(); %#ok<NASGU>
            file = fullfile(t.Folder, 'original.mat');
            save(file, 'REL', '-v7');
            folder = fullfile(t.Folder, 'compact');
            mkdir(folder);
            asFolder = fullfile(folder, 'from_the_start.compact.mat');
            mkdir(asFolder);
            info = PsyRATCompactResult.copyFile(file, asFolder);
            t.verifyFalse(info.verified);
            t.verifySubstring(info.reason, 'is a folder');
            t.verifyEmpty(info.sha256);
            t.verifyEmpty(dir(fullfile(asFolder, '*.mat')), 'the copy was put into the folder');
            later = fullfile(folder, 'becomes_a_folder.compact.mat');
            info = PsyRATCompactResult.copyFile(file, later, @() mkdir(later));
            t.assertTrue(isfolder(later), 'the premise: the destination became a folder');
            t.verifyFalse(info.verified);
            t.verifySubstring(info.reason, 'has become a folder');
            t.verifyEmpty(dir(fullfile(later, '*.mat')), 'the copy was put into the folder');
            t.verifyEmpty(dir(fullfile(folder, '*.tmp.mat')));
        end

        function testATemporaryNameIsNeverAnotherFile(t)
            % Review 20261126-144350-370318522, finding 9. The copy is written
            % under a name no other call uses. A file that has the name the
            % helper used before the fix (<destination>.tmp.mat), as a second
            % call for the same destination would leave it, is not touched,
            % and the copy is still made and verified. FAILS WITHOUT THE FIX:
            % that file was overwritten and then renamed to the destination.
            REL = localResultLike(); %#ok<NASGU>
            file = fullfile(t.Folder, 'original.mat');
            save(file, 'REL', '-v7');
            folder = fullfile(t.Folder, 'compact');
            mkdir(folder);
            compact = fullfile(folder, 'original.compact.mat');
            other = [compact '.tmp.mat'];
            fid = fopen(other, 'w'); fwrite(fid, 'another call''s temporary file'); fclose(fid);
            kept = localSha256(other);
            info = PsyRATCompactResult.copyFile(file, compact);
            t.verifyTrue(info.verified, info.reason);
            t.assertTrue(isfile(other), 'the other file was removed or renamed');
            t.verifyEqual(localSha256(other), kept, 'the other file was overwritten');
            t.verifyEqual(localSha256(compact), info.sha256);
            S = PsyRATCompactResult.restoreFile(compact);
            t.verifyTrue(isequaln(S.REL, localResultLike()));
            L = dir(fullfile(folder, '*.tmp.mat'));
            t.verifyEqual({L.name}, {'original.compact.mat.tmp.mat'}, 'a temporary file of the helper was left');
        end
    end
end

function localReplaceDraws(file)
% Replace a saved result by one of the same layout with other draws (the
% values of b changed), as a writer that replaced the file would.
REL = localResultLike();
b = cell2mat(REL.out.b{1});
REL.out.b = {num2cell(b + 1)}; %#ok<STRNU>
save(file, 'REL', '-v7');
end

function V = localResultLike()
% A small value in the layout of a result: draws as cells of scalars inside
% cells per stratum, beside text, numbers, a struct array and a table-like
% cell that must stay as they are. Explicit values, no random numbers.
b = reshape((1:80) / 7, 40, 2);
cor = reshape(sin(1:640), 40, 4, 4);
sd = reshape(cos(1:120) .^ 2, 40, 3);
V = struct();
V.analysis = 'ic_diff_dynrel_sserrvar_trt';
V.nchains = 4;
V.out = struct();
V.out.b = {num2cell(b)};
V.out.cor_id = {num2cell(cor)};
V.out.sd_occ = {num2cell(sd)};
V.out.labels = {'G1'};
V.out.conv = struct('data', {{[{'name', 'n_eff', 'r_hat'}; {'lp__', 4000, 1.0}]}}, 'converged', 1);
V.out.sampler_diag = {struct('lp', b, 'chain_files', {{'output-1.csv', 'output-2.csv'}}, ...
    'args', struct('seed', 12345, 'metric', 'diag_e'))};
V.out.draw_index = {struct('permutation', (40:-1:1)', 'verified', true)};
V.priors = struct('gamma', struct('nu_center', 0.5, 'family', 'halfnormal'));
end

function h = localSha256(file)
% SHA-256 of a file, computed here and not by the helper under test.
digest = java.security.MessageDigest.getInstance('SHA-256');
fid = fopen(file, 'r');
bytes = fread(fid, Inf, 'uint8=>uint8');
fclose(fid);
digest.update(typecast(bytes(:), 'int8'));
h = lower(reshape(dec2hex(typecast(digest.digest(), 'uint8'), 2).', 1, []));
end
