classdef TestPreflightDataGuards < PsyRATTestBase
    %Audit 2026-09-05: data-integrity guards in psyrat_preflight_validate.
    %Each pins one condition the loader and engine accepted silently and that
    %changed the estimand or the exported numbers: +/-Inf scores (ismissing
    %flags NaN only), labels carrying a CSV delimiter or quote (the CSV data
    %rows are written unquoted), a participant under two groups (persons are
    %numbered within group, so one person became two), and an occasion column
    %with one level (its presence routes the run to the two-facet design).
    %Two warnings: labels differing only in case or surrounding spaces, and
    %exact duplicate rows. Every failing fixture has a clean twin that
    %asserts the guard stays silent, so no assertion can pass vacuously.
    %
    %RED against the pre-fix code: every "raises" test (the ids do not exist).
    %The clean twins pass on both builds.
    %
    %The Statistics-Toolbox preflight for the gamma concurrent designs cannot
    %be driven RED on a machine that has the toolbox; its positive control
    %(no such error with the toolbox present) is pinned here and the negative
    %arm is documented as unpinnable in this environment.

    methods (Test)

        function testInfScoreIsRejected(testCase)
            tbl = localCleanTable();
            tbl.meas(3) = Inf;
            report = psyrat_preflight_validate('datatable', tbl);
            testCase.verifyTrue(localHasId(report.errors, 'meas:notfinite'), ...
                'an Inf score must be rejected');
            testCase.verifyTrue(contains(localMessage(report.errors, 'meas:notfinite'), 'row 3'), ...
                'the message must name the first offending row');
            tbl.meas(3) = -Inf;
            report = psyrat_preflight_validate('datatable', tbl);
            testCase.verifyTrue(localHasId(report.errors, 'meas:notfinite'), '-Inf too');
        end

        function testMissingScoreIsLocated(testCase)
            %Beta-tester feedback 2026-09-16 (G96): readtable imports NA, a
            %lone '.', an empty field or a stray token in a score column as
            %NaN, and the table-wide guard reported only "Input data include
            %missing cells" -- true, unlocated, and read by the tester as the
            %wrong diagnosis. The documented first sentence stays verbatim
            %(the manual quotes it); the location is appended.
            tbl = localCleanTable();
            tbl.meas([3 7]) = NaN;
            report = psyrat_preflight_validate('datatable', tbl);
            testCase.verifyTrue(localHasId(report.errors, 'varargin:missingcells'));
            msg = localMessage(report.errors, 'varargin:missingcells');
            testCase.verifyTrue(startsWith(msg, ...
                'Input data include missing cells, which CmdStan cannot process.'), ...
                'the documented first sentence must stay verbatim');
            testCase.verifyTrue(contains(msg, '''meas'''), 'the message must name the column');
            testCase.verifyTrue(contains(msg, '2 missing'), 'the message must count the cells');
            testCase.verifyTrue(contains(msg, 'row 3 of the prepared table'), ...
                'the message must name the first row and say which table it counts');
            testCase.verifyTrue(contains(msg, '(id ''s1'')'), ...
                'the message must name the row''s id, which survives the loader''s row filters');
        end

        function testMissingCellstrLabelIsLocated(testCase)
            %The loader's own located message exempts cellstr label columns,
            %so an empty text label lands on this guard; it must be located
            %the same way (the tester's "" token).
            tbl = localCleanTable();
            tbl.event{5} = '';
            report = psyrat_preflight_validate('datatable', tbl);
            testCase.verifyTrue(localHasId(report.errors, 'varargin:missingcells'));
            msg = localMessage(report.errors, 'varargin:missingcells');
            testCase.verifyTrue(contains(msg, '''event'''), 'the message must name the column');
            testCase.verifyTrue(contains(msg, 'row 5 of the prepared table'), 'the message must name the first row');
            testCase.verifyTrue(contains(msg, '(id ''s1'')'), 'the message must name the row''s id');
        end

        function testReservedCharactersInLabelsAreRejected(testCase)
            tbl = localCleanTable();
            tbl.event{1} = 'Go, correct';
            report = psyrat_preflight_validate('datatable', tbl);
            testCase.verifyTrue(localHasId(report.errors, 'labels:reservedcharacters'));
            testCase.verifyTrue(contains(localMessage(report.errors, 'labels:reservedcharacters'), '''event'''));

            tbl = localCleanTable();
            tbl.id{2} = 's1"';
            report = psyrat_preflight_validate('datatable', tbl);
            testCase.verifyTrue(localHasId(report.errors, 'labels:reservedcharacters'), 'a quote too');

            tbl = localCleanTable();
            tbl.group{4} = sprintf('B%sx', newline);
            report = psyrat_preflight_validate('datatable', tbl);
            testCase.verifyTrue(localHasId(report.errors, 'labels:reservedcharacters'), 'a line break too');
        end

        function testParticipantUnderTwoGroupsWarns(testCase)
            tbl = localCleanTable();
            %s1 has rows in both groups: a WARNING, not a refusal (owner ruling
            %2026-09-07: ids numbered within group are a legitimate convention,
            %the core keys persons by (group, id), and the toolbox's own dev
            %fixture labels a within-person task as group), so the run proceeds
            %and the message names the count and an example id
            tbl.group{1} = 'B';
            report = psyrat_preflight_validate('datatable', tbl);
            testCase.verifyTrue(report.ok);
            testCase.verifyFalse(localHasId(report.errors, 'preflight:groupWithinParticipant'));
            testCase.verifyTrue(localHasId(report.warnings, 'preflight:groupWithinParticipant'));
            testCase.verifyTrue(contains(localMessage(report.warnings, 'preflight:groupWithinParticipant'), '''s1'''));
        end

        function testSingleOccasionLevelIsRejected(testCase)
            tbl = localCleanTable();
            tbl.time = repmat({'t1'}, height(tbl), 1);
            report = psyrat_preflight_validate('datatable', tbl);
            testCase.verifyTrue(localHasId(report.errors, 'preflight:singleOccasionLevel'));
            %two levels pass this guard
            tbl.time(1:2:end) = {'t2'};
            report = psyrat_preflight_validate('datatable', tbl);
            testCase.verifyFalse(localHasId(report.errors, 'preflight:singleOccasionLevel'));
        end

        function testEveryGroupAndEventNeedsTwoOccasions(testCase)
            %Owner ruling 2026-12-24 (G212): the rule for the file holds for every
            %group and every event. With one occasion the data cannot separate
            %change between occasions from stable differences between persons.
            tbl = localCrossedTable();
            report = psyrat_preflight_validate('datatable', tbl);
            testCase.verifyTrue(report.ok, 'two groups, events and occasions pass');
            testCase.verifyFalse(any(contains({report.warnings.id}, 'incomplete')), 'control');
            cases = {
                strcmp(tbl.event,'y') & strcmp(tbl.time,'t2'),                          {'''y''','''t1'''}
                strcmp(tbl.group,'B') & strcmp(tbl.time,'t1'),                          {'''B''','''t2'''}
                strcmp(tbl.group,'B') & strcmp(tbl.event,'x') & strcmp(tbl.time,'t1'),  {'''B''','''x''','''t2'''}};
            for k = 1:size(cases,1)
                report = psyrat_preflight_validate('datatable', tbl(~cases{k,1},:));
                testCase.verifyFalse(report.ok);
                msg = localMessage(report.errors, 'preflight:singleOccasionLevel');
                for part = cases{k,2}
                    testCase.verifySubstring(msg, part{1});
                end
            end
            %an ungrouped table with one event column, and one without either
            report = psyrat_preflight_validate('datatable', removevars(tbl(~cases{1,1},:), 'group'));
            testCase.verifyTrue(localHasId(report.errors, 'preflight:singleOccasionLevel'));
            report = psyrat_preflight_validate('datatable', removevars(tbl, {'group','event'}));
            testCase.verifyFalse(localHasId(report.errors, 'preflight:singleOccasionLevel'));
            %different occasions in the two groups are no reason to refuse
            tbl.time(strcmp(tbl.group,'B') & strcmp(tbl.time,'t1')) = {'t3'};
            report = psyrat_preflight_validate('datatable', tbl);
            testCase.verifyEmpty(report.errors);
            testCase.verifyFalse(any(contains({report.warnings.id}, 'incomplete')), ...
                'and no cell of either group is empty');
        end

        function testEveryGroupAndEventNeedsAParticipantWithTwoOccasions(testCase)
            %Owner ruling 2026-12-25 (G212): refuse data in which nobody was
            %measured twice. One participant with two occasions is enough.
            tbl = localCrossedTable();
            ids = unique(tbl.id(strcmp(tbl.group,'B')));
            testCase.assertGreaterThan(numel(ids),1,'premise');
            here = strcmp(tbl.group,'B') & strcmp(tbl.event,'x');
            first = ismember(tbl.id,ids(1:2:end));
            gone = here & (first == strcmp(tbl.time,'t2')); %each one keeps one visit
            report = psyrat_preflight_validate('datatable', tbl(~gone,:));
            testCase.verifyFalse(report.ok);
            testCase.verifyFalse(localHasId(report.errors,'preflight:singleOccasionLevel'));
            msg = localMessage(report.errors,'preflight:noRepeatedParticipant');
            testCase.verifySubstring(msg,'''B'''); testCase.verifySubstring(msg,'''x''');
            testCase.verifyFalse(contains(msg,'''A''') || contains(msg,'''y'''));
            %unbalanced: one participant keeps both visits, and the data run
            gone(strcmp(tbl.id,ids{1})) = false;
            report = psyrat_preflight_validate('datatable', tbl(~gone,:));
            testCase.verifyEmpty(report.errors);
            %without a group or an event column
            gone = ismember(tbl.id,unique(tbl.id(first))) == strcmp(tbl.time,'t2');
            one = tbl(strcmp(tbl.group,'B') & ~gone,:);
            report = psyrat_preflight_validate('datatable', removevars(one,{'group','event'}));
            msg = localMessage(report.errors,'preflight:noRepeatedParticipant');
            testCase.verifySubstring(msg,'the whole table');
        end

        function testGroupWithoutAnEventIsRejected(testCase)
            %G228: such a group sent an empty data set to the fit.
            tbl = removevars(localCrossedTable(), 'time');
            report = psyrat_preflight_validate('datatable', tbl);
            testCase.verifyEmpty(report.errors);
            report = psyrat_preflight_validate('datatable', ...
                tbl(~(strcmp(tbl.group,'B') & strcmp(tbl.event,'x')),:));
            testCase.verifyFalse(report.ok);
            msg = localMessage(report.errors, 'preflight:groupWithoutEvent');
            testCase.verifySubstring(msg, '''B'''); testCase.verifySubstring(msg, '''x''');
        end

        function testCaseAndWhitespaceVariantsWarn(testCase)
            tbl = localCleanTable();
            tbl.event([1 7]) = {'a'}; % 'A' elsewhere; one row in each group
            report = psyrat_preflight_validate('datatable', tbl);
            testCase.verifyTrue(localHasId(report.warnings, 'preflight:labelCaseVariants'));
            testCase.verifyTrue(report.ok, 'a variant is a warning, not an error');

            tbl = localCleanTable();
            tbl.event{1} = 'A ';
            report = psyrat_preflight_validate('datatable', tbl);
            testCase.verifyTrue(localHasId(report.warnings, 'preflight:labelCaseVariants'), 'trailing space too');
        end

        function testDuplicateRowsWarn(testCase)
            tbl = localCleanTable();
            tbl = [tbl; tbl(1, :)];
            report = psyrat_preflight_validate('datatable', tbl);
            testCase.verifyTrue(localHasId(report.warnings, 'preflight:duplicateRows'));
            testCase.verifyTrue(contains(localMessage(report.warnings, 'preflight:duplicateRows'), '1 row(s)'));
            testCase.verifyTrue(report.ok, 'duplicates are a warning, not an error');
        end

        function testCleanTableRaisesNoneOfTheNewGuards(testCase)
            %positive control for every guard above
            tbl = localCleanTable();
            report = psyrat_preflight_validate('datatable', tbl);
            testCase.verifyTrue(report.ok);
            ids = {'meas:notfinite', 'labels:reservedcharacters', ...
                'preflight:singleOccasionLevel', 'preflight:statisticsToolboxRequired'};
            for k = 1:numel(ids)
                testCase.verifyFalse(localHasId(report.errors, ids{k}), ids{k});
            end
            wids = {'preflight:groupWithinParticipant', 'preflight:labelCaseVariants', ...
                'preflight:duplicateRows'};
            for k = 1:numel(wids)
                testCase.verifyFalse(localHasId(report.warnings, wids{k}), wids{k});
            end
        end

        function testToolboxPreflightStaysSilentWithTheToolbox(testCase)
            %Positive control only: with the Statistics and Machine Learning
            %Toolbox present the gamma concurrent request must not be refused
            %on toolbox grounds. The negative arm needs a toolbox-less MATLAB.
            testCase.assumeTrue(license('test', 'Statistics_Toolbox') == 1 && ...
                exist('gaminv', 'file') > 0, ...
                'positive control needs the Statistics and Machine Learning Toolbox');
            tbl = localCleanTable();
            tbl.meas = abs(tbl.meas) + 1;     % strictly positive for the gamma family
            report = psyrat_preflight_validate('datatable', tbl, 'family', 'gamma', ...
                'diffest', 2, 'diffrescor', 2);
            testCase.verifyFalse(localHasId(report.errors, 'preflight:statisticsToolboxRequired'));
        end

    end
end

function tbl = localCrossedTable()
%Two groups of two persons, two events, two occasions, two trials in each cell.
[trial,time,event,person] = ndgrid(1:2,1:2,1:2,1:4);
pick = @(names,k) reshape(names(k(:)),[],1);
tbl = table(pick({'p1','p2','p3','p4'},person), pick({'A','A','B','B'},person), ...
    pick({'x','y'},event), pick({'t1','t2'},time), ...
    trial(:) + 2*person(:) + event(:)/3 + time(:)/7, ...
    'VariableNames', {'id','group','event','time','meas'});
end

function tbl = localCleanTable()
%two participants x two groups... no: two groups, each with one participant,
%two events, three trials per cell, all labels distinct in every spelling
ids = {}; groups = {}; events = {}; meas = [];
for g = 1:2
    gname = char('A' + g - 1);
    id = sprintf('s%d', g);
    for e = 1:2
        ename = char('A' + e - 1);
        for t = 1:3
            ids{end+1, 1} = id; %#ok<AGROW>
            groups{end+1, 1} = gname; %#ok<AGROW>
            events{end+1, 1} = ename; %#ok<AGROW>
            meas(end+1, 1) = 0.1 * numel(meas) + 0.01 * t; %#ok<AGROW>
        end
    end
end
tbl = table(ids, meas, groups, events, 'VariableNames', {'id', 'meas', 'group', 'event'});
end

function tf = localHasId(items, id)
tf = ~isempty(items) && any(strcmp({items.id}, id));
end

function msg = localMessage(items, id)
%'' when the id is absent, so a contains() check on it fails the test cleanly
%instead of erroring out of the test method
msg = '';
if isempty(items)
    return;
end
k = find(strcmp({items.id}, id), 1, 'first');
if ~isempty(k)
    msg = items(k).message;
end
end
