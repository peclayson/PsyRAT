classdef TestVersionLine < PsyRATTestBase
    % Tests for psyrat_versionline, the one helper that writes the toolbox
    % version line into every export header (G141).
    %
    % Why the line changed. A result is stamped with the toolbox version when
    % the model is fit (psyrat_data.ver). The same result can later be opened,
    % re-summarized and exported under a newer version, and the numbers in
    % the export are then computed by the running code. A header that names
    % only the fit version cannot tell a reader which code produced the file,
    % so the line now names both, each with a plain label, on the SAME header
    % row (no row is added, so no export's row offsets move).
    %
    % What is pinned here:
    %   * the exact wording for a recorded stamp, an absent or empty stamp,
    %     and the viewer's '(not recorded)' placeholder;
    %   * the line holds no comma, because several CSV writers print it with
    %     a bare fprintf, and a comma would split it across two cells;
    %   * a census of the call sites: every export header that printed
    %     psyrat_data.ver now calls the helper, and none prints the bare stamp.
    %
    % The expected strings are spelled out in this file rather than produced
    % by the helper, so a change in wording fails here.

    methods (Test)

        function testRecordedStampNamesBothVersions(testCase)
            pd = struct('ver', '0.0.1-fitstamp');
            runver = psyrat_defineversion();
            testCase.verifyEqual(psyrat_versionline(pd), sprintf( ...
                ['PsyRAT v0.0.1-fitstamp (fit version) / PsyRAT v%s ' ...
                '(version that computed this summary)'], runver));
        end

        function testStringStampIsAccepted(testCase)
            % A stamp stored as a MATLAB string (not char) prints the same.
            pd = struct('ver', "0.0.1-fitstamp");
            testCase.verifyEqual(psyrat_versionline(pd), ...
                psyrat_versionline(struct('ver', '0.0.1-fitstamp')));
        end

        function testAbsentEmptyAndPlaceholderStampsSayNotRecorded(testCase)
            % A result without a fit stamp (legacy or produced elsewhere) must
            % not borrow the running version as if it were the fit version.
            expected = sprintf(['PsyRAT fit version not recorded / PsyRAT v%s ' ...
                '(version that computed this summary)'], psyrat_defineversion());
            cases = {struct(), struct('ver', ''), struct('ver', []), ...
                struct('ver', '(not recorded)')};
            for k = 1:numel(cases)
                testCase.verifyEqual(psyrat_versionline(cases{k}), expected, ...
                    sprintf('stamp case %d', k));
            end
        end

        function testLineHoldsNoComma(testCase)
            % Bare-fprintf CSV writers would otherwise split the line.
            testCase.verifyFalse(contains(psyrat_versionline( ...
                struct('ver', '0.0.1-fitstamp')), ','));
            testCase.verifyFalse(contains(psyrat_versionline(struct()), ','));
        end

        function testEveryHeaderSiteCallsTheHelper(testCase)
            % Census of the export-header sites that printed the fit stamp
            % before G141 (counted by search on the tree the change was made
            % on). Each must now call the helper the stated number of times,
            % and no file under subroutines may still print the bare stamp.
            % A dropped call fails the first half. The second half catches a
            % new export under subroutines that prints the stamp in the old
            % form ('PsyRAT v%s' with psyrat_data.ver); a stamp printed some
            % other way, or from a file outside subroutines, is not caught.
            specs = { ...
                {'tables', 'psyrat_dod_varcompt.m'}, 1; ...
                {'tables', 'psyrat_dod_observedt.m'}, 1; ...
                {'tables', 'psyrat_trt_relcutofft.m'}, 2; ...
                {'tables', 'psyrat_depcutofft.m'}, 2; ...
                {'tables', 'psyrat_depoverallt.m'}, 4; ...
                {'tables', 'psyrat_trt_reloverallt.m'}, 4; ...
                {'tables', 'psyrat_variancet.m'}, 6; ...
                {'guis', 'psyrat_startview_splits.m'}, 1; ...
                {'guis', 'psyrat_startview_dynrel.m'}, 1; ...
                {'plotting', 'psyrat_criterionfigures.m'}, 1; ...
                {'calculation', 'psyrat_report.m'}, 1};
            root = testCase.projectRoot();
            total = 0;
            for s = 1:size(specs, 1)
                f = fullfile(root, 'subroutines', specs{s,1}{1}, specs{s,1}{2});
                src = fileread(f);
                n = numel(regexp(src, 'psyrat_versionline\(psyrat_data\)'));
                testCase.verifyEqual(n, specs{s,2}, ...
                    sprintf('%s: unexpected number of version-line calls', specs{s,1}{2}));
                total = total + n;
            end
            testCase.verifyEqual(total, 24, 'the census counts 24 header sites');

            % No source file prints the bare stamp in a header any more.
            files = dir(fullfile(root, 'subroutines', '**', '*.m'));
            for k = 1:numel(files)
                src = fileread(fullfile(files(k).folder, files(k).name));
                testCase.verifyEmpty(regexp(src, ...
                    '''PsyRAT v%s(\\n)?''\s*,\s*psyrat_data\.ver', 'once'), ...
                    sprintf('%s still prints the bare fit stamp', files(k).name));
            end
        end

    end
end
