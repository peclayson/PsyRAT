classdef TempnameDouble
    %Lets a test choose the random part of a table save's temporary file name.
    %
    %psyrat_export_stage and psyrat_replace_workbook take that part from
    %tempname (G168), so a file planted by a test would never be in the way of
    %one. arm(WORDS) puts a tempname first on the path that hands these two
    %files the WORDS in order, one for each name they ask for, and real names
    %after that. Every other caller gets a real name. left() returns the words
    %not used yet, so a test can show that the planted names really came up.
    %Pair every arm with disarm, which can be called more than once.

    properties (Constant)
        Key = 'PSYRAT_TEST_TEMPNAMES';
    end

    methods (Static)
        function arm(words)
            TempnameDouble.disarm();
            folder = tempname;
            mkdir(folder);
            OutputNameFixture.writeLines(fullfile(folder, 'tempname.m'), {
                'function name = tempname(varargin)'
                '%TEST DOUBLE (TempnameDouble).'
                's = getappdata(0, TempnameDouble.Key);'
                'st = dbstack;'
                'if ~isempty(s) && ~isempty(s.words) && numel(st) > 1 && ...'
                '        any(strcmp(st(2).file, {''psyrat_export_stage.m'', ''psyrat_replace_workbook.m''}))'
                '    name = fullfile(tempdir, s.words{1});'
                '    s.words(1) = [];'
                '    setappdata(0, TempnameDouble.Key, s);'
                '    return;'
                'end'
                'here = fileparts(mfilename(''fullpath''));'
                'rmpath(here);'
                'readd = onCleanup(@() addpath(here, ''-begin''));'
                'name = tempname(varargin{:});'
                'end'});
            setappdata(0, TempnameDouble.Key, struct('words', {words}, 'folder', folder));
            addpath(folder, '-begin');
            rehash;
            assert(startsWith(which('tempname'), folder), 'TempnameDouble:path', ...
                'the double is not the tempname MATLAB finds (%s)', which('tempname'));
        end

        function words = left()
            words = {};
            if isappdata(0, TempnameDouble.Key)
                words = getfield(getappdata(0, TempnameDouble.Key), 'words'); %#ok<GFLD>
            end
        end

        function disarm()
            if ~isappdata(0, TempnameDouble.Key), return; end
            folder = getfield(getappdata(0, TempnameDouble.Key), 'folder'); %#ok<GFLD>
            rmappdata(0, TempnameDouble.Key);
            %the test's own teardown may have restored the path already
            if any(strcmp(strsplit(path, pathsep), folder)), rmpath(folder); end
            rehash;
            if isfolder(folder), rmdir(folder, 's'); end
        end
    end
end
