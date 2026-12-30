classdef TestGammaDifftrtFewOccasionArtifacts < PsyRATTestBase
    %TESTGAMMADIFFTRTFEWOCCASIONARTIFACTS The few-occasion notice of the Gamma
    %dynamic two-facet difference analyses 15/16 in the files that are
    %actually written, read back from disk (G160, 15/16 portion; adopted
    %instruction of 2026-11-18, decision 6).
    %
    %ROUTES. Every export and report route these two analyses reach:
    % - the viewer's "Save variance table" button (exportDynrelTable), as XLSX
    %   (written through psyrat_replace_workbook) and as CSV;
    % - for analysis 16, the viewer's "Save per-participant table" button, as
    %   XLSX and CSV;
    % - psyrat_report with 'outdir', as XLSX and CSV (every table file it
    %   writes through psyrat_write_table).
    %The viewer buttons are fired through their own Callback with the save
    %dialog replaced by G110WorkbookHarness's uiputfile double, so no dialog
    %opens; the report needs no dialog.
    %
    %CASES. Analyses 15 and 16; fitted counts 2, 4 and 5; two strata with
    %counts 5 and 2; a legacy result with no stored count; a malformed count
    %([2 NaN]). The expected notices are literals in
    %PsyRATGammaDifftrtFewOccFixture, not output of the code under test.
    %
    %WHAT IS ASSERTED, on the saved cells and lines:
    % - the full notice appears exactly once where a fitted stratum has fewer
    %   than five levels, and nowhere else; no other cell or line mentions
    %   "Few occasions";
    % - an unavailable count gives the unavailable disclosure exactly once and
    %   no full notice; a count of five gives neither;
    % - the fitted count and the D-study projection count are both in the
    %   header and are told apart when they differ (fitted 2 against a
    %   projection of 1, and against a projection of 6 in the report);
    % - replacing an existing file (psyrat_replace_workbook for the viewer
    %   XLSX, fopen 'w' for the viewer CSV, delete-and-write in
    %   psyrat_write_table for the report) neither keeps a notice the new
    %   result should not have nor loses one it should have.
    %What this does NOT show: how the viewer looks on screen (a click-through
    %does), or that five is the right threshold.

    properties (Constant)
        Cases = {'n2','n4','n5','two','legacy','malformed'}
    end

    methods (Test)

        function testViewerExportsCarryTheRightNotice(t)
            env = localInstall(t);
            for subject = [false true]
                for c = 1:numel(TestGammaDifftrtFewOccasionArtifacts.Cases)
                    name = TestGammaDifftrtFewOccasionArtifacts.Cases{c};
                    pd = PsyRATGammaDifftrtFewOccFixture.withCase(subject,name);
                    fig = localOpenViewer(t,pd);
                    for route = localViewerRoutes(subject)
                        for ext = {'.xlsx','.csv'}
                            file = fullfile(env.g160,sprintf('%s_%s_%s%s', ...
                                pd.rel.analysis,name,route{1}.key,ext{1}));
                            what = sprintf('%s, %s, %s',pd.rel.analysis,name,file);
                            localSave(t,fig,route{1}.label,file,what);
                            localVerifyNotice(t,file,name,what);
                        end
                    end
                    close(fig,'force');
                end
            end
        end

        function testReportFilesCarryTheRightNotice(t)
            env = localInstall(t);
            for subject = [false true]
                for c = 1:numel(TestGammaDifftrtFewOccasionArtifacts.Cases)
                    name = TestGammaDifftrtFewOccasionArtifacts.Cases{c};
                    pd = PsyRATGammaDifftrtFewOccFixture.withCase(subject,name);
                    for ext = {'.xlsx','.csv'}
                        folder = fullfile(env.g160,sprintf('report_%s_%s_%s', ...
                            pd.rel.analysis,name,ext{1}(2:end)));
                        report = psyrat_report(pd,'ngrid',3,'outdir',folder,'format',ext{1});
                        t.assertNotEmpty(report.files,folder);
                        for k = 1:numel(report.files)
                            what = sprintf('%s, %s, %s',pd.rel.analysis,name,report.files{k});
                            t.assertTrue(isfile(report.files{k}),what);
                            localVerifyNotice(t,report.files{k},name,what);
                        end
                    end
                end
            end
        end

        function testFittedAndProjectedOccasionCountsAreToldApart(t)
            %Fitted 2 occasion levels. The viewer's default projection is one
            %occasion; the report projects to 1 by default and to 6 on request.
            env = localInstall(t);
            notice = PsyRATGammaDifftrtFewOccFixture.notice('2 occasion level(s)');
            for subject = [false true]
                pd = PsyRATGammaDifftrtFewOccFixture.withCase(subject,'n2');
                fig = localOpenViewer(t,pd);
                for ext = {'.xlsx','.csv'}
                    file = fullfile(env.g160,sprintf('%s_projection%s',pd.rel.analysis,ext{1}));
                    what = sprintf('%s viewer %s',pd.rel.analysis,ext{1});
                    localSave(t,fig,'Save variance table',file,what);
                    lines = PsyRATGammaDifftrtFewOccFixture.savedLines(file);
                    proj = lines(startsWith(lines,'Reliability surface n'' (trials)'));
                    t.assertNumElements(proj,1,what);
                    t.verifySubstring(proj{1},'n'' (occasions): 1',what);
                    localVerifyNoFittedCount(t,proj{1},what);
                    t.verifyEqual(nnz(strcmp(lines,notice)),1,what);
                    %the fitted count is stated once, in the notice, and nowhere else
                    t.verifyEqual(nnz(contains(lines,'2 occasion level(s)')),1,what);
                    t.verifyFalse(contains(notice,'n'''),'premise: the notice names no n''');
                end
                close(fig,'force');
                for nocc = {[],6}
                    for ext = {'.xlsx','.csv'}
                        folder = fullfile(env.g160,sprintf('projection_%s_%d_%s', ...
                            pd.rel.analysis,numel(nocc{1}),ext{1}(2:end)));
                        report = psyrat_report(pd,'ngrid',3,'nocc',nocc{1},'outdir',folder,'format',ext{1});
                        if isempty(nocc{1}); want = 1; else; want = nocc{1}; end
                        for k = 1:numel(report.files)
                            what = sprintf('%s report n''=%d %s',pd.rel.analysis,want,report.files{k});
                            lines = PsyRATGammaDifftrtFewOccFixture.savedLines(report.files{k});
                            t.verifyEqual(nnz(strcmp(lines,notice)),1,what);
                            t.verifyEqual(nnz(contains(lines,'2 occasion level(s)')),1, ...
                                [what ': the fitted count is stated once, in the notice']);
                            proj = lines(contains(lines,sprintf('occasion n''=%d',want)));
                            t.verifyNumElements(proj,1,what);
                            if isscalar(proj)
                                %The report's projection count closes its
                                %estimand note, which opens with the 15/16
                                %caption line "...; few occasion levels can
                                %leave observed-scale components poorly
                                %estimated." That generic caution states no
                                %count, so the check is for a stated count of
                                %occasion levels, not for the bare words.
                                t.verifyTrue(endsWith(proj{1},sprintf('; occasion n''=%d',want)), ...
                                    sprintf('%s: the projection is labeled n'' at the end of: %s',what,proj{1}));
                                localVerifyNoFittedCount(t,proj{1},what);
                                t.verifyFalse(contains(proj{1},'Few occasions'),what);
                            end
                            %the other count never appears as the projection
                            t.verifyFalse(any(contains(lines,'occasion n''=2')),what);
                        end
                    end
                end
            end
        end

        function testReplacingAFileNeitherKeepsNorLosesTheNotice(t)
            %One target per route, saved again and again with results whose
            %notice differs: 2 (notice), 5 (none), legacy (disclosure), 4
            %(notice). Each save replaces the previous file. All three writers
            %replace the whole file (psyrat_replace_workbook moves a fresh
            %workbook onto the target, the viewer CSV opens it with fopen 'w',
            %psyrat_write_table deletes an existing XLSX first and writecell
            %recreates a CSV), so this checks that each replacement carries the
            %right notice. It is not a test of stale cells left by an in-place
            %writer; TestWorkbookReplacement covers that for the viewer XLSX.
            env = localInstall(t);
            sequence = {'n2','n5','legacy','n4'};
            for subject = [false true]
                for route = localViewerRoutes(subject)
                    for ext = {'.xlsx','.csv'}
                        file = fullfile(env.g160,sprintf('replace_%d_%s%s',subject,route{1}.key,ext{1}));
                        for s = 1:numel(sequence)
                            pd = PsyRATGammaDifftrtFewOccFixture.withCase(subject,sequence{s});
                            what = sprintf('%s, %s, save %d (%s)',pd.rel.analysis,file,s,sequence{s});
                            t.assertEqual(isfile(file),s > 1,[what ': premise on the existing file']);
                            fig = localOpenViewer(t,pd);
                            localSave(t,fig,route{1}.label,file,what);
                            close(fig,'force');
                            localVerifyNotice(t,file,sequence{s},what);
                        end
                    end
                end
                %the report into the same folder (its files are named by
                %proc.savename, so a rerun overwrites them)
                for ext = {'.xlsx','.csv'}
                    folder = fullfile(env.g160,sprintf('replace_report_%d_%s',subject,ext{1}(2:end)));
                    for s = 1:numel(sequence)
                        pd = PsyRATGammaDifftrtFewOccFixture.withCase(subject,sequence{s});
                        report = psyrat_report(pd,'ngrid',3,'outdir',folder,'format',ext{1});
                        for k = 1:numel(report.files)
                            localVerifyNotice(t,report.files{k},sequence{s}, ...
                                sprintf('report save %d (%s) %s',s,sequence{s},report.files{k}));
                        end
                    end
                end
            end
        end
    end
end

% -- local helpers -------------------------------------------------------------

function env = localInstall(t)
%The G110 dialog doubles (uiputfile answers from a global; questdlg and uiwait
%never block), removed again at teardown, and a folder for this test's files.
env = G110WorkbookHarness.install();
t.addTeardown(@() G110WorkbookHarness.uninstall(env));
t.addTeardown(@() close(findall(groot,'Type','figure'),'force'));
env.g160 = fullfile(env.root,'g160');
mkdir(env.g160);
end

function localVerifyNoFittedCount(t,line,what)
%The line that carries the D-study projection count must not also state a
%fitted count: no "<number> occasion level" and no "this result has". The bare
%words "occasion levels" are allowed, because the 15/16 caption that opens
%the report's estimand note says "few occasion levels can leave observed-scale
%components poorly estimated" without any count.
t.verifyEmpty(regexp(line,'\d+\s*occasion level','once'), ...
    sprintf('%s: the projection line states a fitted count: %s',what,line));
t.verifyFalse(contains(line,'this result has'), ...
    sprintf('%s: the projection line carries the notice wording: %s',what,line));
end

function routes = localViewerRoutes(subject)
routes = {struct('key','varcomp','label','Save variance table')};
if subject
    routes{end+1} = struct('key','perpart','label','Save per-participant table');
end
end

function fig = localOpenViewer(t,pd)
name = 'Dynamic Reliability: View Results';
close(findall(groot,'Type','figure','Name',name),'force');
psyrat_startview_dynrel('psyrat_prefs',psyrat_defaults(),'psyrat_data',pd);
fig = findall(groot,'Type','figure','Name',name);
t.assertNumElements(fig,1,'the viewer did not open');
end

function localSave(t,fig,label,file,what)
res = G110WorkbookHarness.fireSave(fig,label,file);
t.assertEmpty(res.err,sprintf('%s: the save raised %s',what,res.errText));
t.assertEqual(res.saveCalls,1,[what ': one save dialog']);
t.assertTrue(isfile(file),[what ': no file was written']);
end

function localVerifyNotice(t,file,name,what)
%The notice text the saved file must and must not carry for case NAME.
lines = PsyRATGammaDifftrtFewOccFixture.savedLines(file);
t.assertNotEmpty(lines,[what ': nothing read back']);
U = PsyRATGammaDifftrtFewOccFixture.unavailableHeader();
switch name
    case {'n2','n4'}
        expected = PsyRATGammaDifftrtFewOccFixture.notice(sprintf('%s occasion level(s)',name(2)));
    case 'two'
        expected = PsyRATGammaDifftrtFewOccFixture.notice('2 occasion level(s) in stratum G2');
    otherwise
        expected = '';
end
nfew = nnz(contains(lines,'Few occasions'));
nunav = nnz(contains(lines,'Few-occasion check'));
if ~isempty(expected)
    t.verifyEqual(nnz(strcmp(lines,expected)),1,[what ': the full notice exactly once']);
    t.verifyEqual(nfew,1,[what ': no other line mentions Few occasions']);
    t.verifyEqual(nunav,0,[what ': no unavailable disclosure']);
    if strcmp(name,'two')
        t.verifyFalse(any(contains(lines,'stratum G1') & contains(lines,'Few occasions')), ...
            [what ': stratum G1 has five levels and is not named']);
    end
elseif any(strcmp(name,{'legacy','malformed'}))
    t.verifyEqual(nfew,0,[what ': no full notice for an unreadable count']);
    t.verifyEqual(nnz(strcmp(lines,U)),1,[what ': the unavailable disclosure exactly once']);
    t.verifyEqual(nunav,1,[what ': no other disclosure line']);
else
    t.verifyEqual(nfew,0,[what ': no notice at five levels']);
    t.verifyEqual(nunav,0,[what ': no disclosure at five levels']);
end
%Positive control that the 15/16 provenance gate was entered, so an absent
%notice comes from the count and not from a skipped gate. The development
%caption cannot serve: the viewer export also writes it outside provenance.
%"Occasion SD prior (both events):" has one source, psyrat_provenance_lines,
%which prints it inside the same if ~isempty(newlines) gate as the few-occasion
%lines (the fixture carries today's default priors for this reason).
t.verifyEqual(nnz(startsWith(lines,'Occasion SD prior (both events):')),1, ...
    [what ': the 15/16 provenance block is missing']);
end
