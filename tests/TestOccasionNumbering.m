classdef TestOccasionNumbering < PsyRATTestBase
    % The visits of a test-retest design are numbered within the rows that one
    % model is fitted to (G212).
    %
    % Every group, and in some designs every event, is fitted by itself. The
    % visits used to be numbered by the list of the whole table, so a group that
    % was seen at visits 2 and 3 sent the numbers 2 and 3 to Stan together with
    % a count of two visits. That is a data error, and the run gave no result.
    %
    % The data are taken from the hook that stops the engine before sampling, so
    % each test sees the first group only. No CmdStan is needed.

    properties (TestParameter)
        design = struct( ...
            'a05', {{}}, ...
            'a10', {{'diffest', 2}}, ...
            'a14', {{'dynrel', 2}}, ...
            'a15', {{'dynrel', 2, 'diffest', 2}}, ...
            'a16', {{'dynrel', 2, 'diffest', 2, 'sserrvar', 2}}, ...
            'a24', {{'splits', 3}}, ...
            'a25', {{'sserrvar', 2}}, ...
            'a27', {{'dynrel', 2, 'sserrvar', 2}}, ...
            'a29', {{'dynrel', 2, 'sserrvar', 2, 'diffest', 3, 'dodmap', {'A', 'B', 'C', 'D'}}});
    end

    methods (Test)
        function testAGroupWithVisitsOfItsOwn(testCase, design)
            % Group a was seen at visits 2 and 3, group b at visits 1 and 2.
            d = localStanData(testCase, design, @(id, ~) 1 + (id <= 6));
            testCase.verifyEqual(d.NOCC, 2);
            testCase.verifyEqual(unique(d.occ)', [1 2]);
        end

        function testTheOrderOfTheVisitsStays(testCase, design)
            % Only participant 1 was seen at visits 2 and 3. The numbers follow
            % the sorted labels and not the first row, as they always did.
            d = localStanData(testCase, design, @(id, ~) 1 + (id == 1));
            testCase.verifyEqual(d.NOCC, 3);
            testCase.verifyEqual(unique(d.occ(d.id == 1))', [2 3]);
            testCase.verifyEqual(unique(d.occ(d.id == 2))', [1 2]);
        end

        function testAnEventWithVisitsOfItsOwn(testCase)
            % These designs fit each event by itself. Event A, which comes first,
            % was measured at visits 2 and 3, event B at visits 1 and 2.
            for name = {'a05', 'a14', 'a24', 'a25', 'a27'}
                d = localStanData(testCase, testCase.design.(name{1}), @(id, event) 1 + (event == 1), 2);
                testCase.verifyEqual(d.NOCC, 2, name{1});
                testCase.verifyEqual(unique(d.occ)', [1 2], name{1});
            end
        end
    end
end

function d = localStanData(testCase, design, firstvisit, events)
%The visit index, the count of visits and the participant index sent to Stan.
settings = struct();
for k = 1:2:numel(design); settings.(design{k}) = design{k+1}; end
if isfield(settings, 'diffest')
    events = 2*(settings.diffest - 1);
elseif nargin < 4
    events = 1;
end

%twelve participants in two groups, two visits each, four trials of each event
[trial, event, visit, id] = ndgrid(1:4, 1:events, 0:1, 1:12);
trial = trial(:); event = event(:); id = id(:);
visit = visit(:) + firstvisit(id, event);
labels = 'ABCD'; groups = {'b'; 'a'};
T = table(cellstr(compose('p%02d', id)), trial/3 + event + visit/5 + id/7, ...
    groups(1 + (id <= 6)), cellstr(compose('v%d', visit)), ...
    'VariableNames', {'id', 'meas', 'group', 'time'});
if events > 1; T.event = cellstr(labels(event)'); end
if isfield(settings, 'dynrel'); T.dim1 = id/3; end
if isfield(settings, 'splits'); T.weight = 5 + mod((1:height(T))', 4); end

folder = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
file = fullfile(folder, 'data.mat');
testCase.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture( ...
    'PSYRAT_EMIT_MODEL_FILE', fullfile(folder, 'model.stan')));
testCase.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture( ...
    'PSYRAT_EMIT_DATA_FILE', file));
args = [{'data', T, 'chains', 1, 'warmup', 1, 'sampling', 1, 'seed', 12345, ...
    'showgui', 0, 'verbose', 1, 'cmdstanoutdir', folder}, design]; %#ok<NASGU>
caught = '';
try
    evalc('psyrat_computevarcomp(args{:});');
catch err
    caught = [err.identifier ' ' err.message];
end
testCase.assertTrue(startsWith(caught, 'PsyRAT:emitModelOnly'), caught);
found = load(file).stan_data;
d.NOCC = found.NOCC;
if isfield(found, 'OCC')
    d.occ = found.OCC; d.id = found.ID;
else
    d.occ = found.occ; d.id = found.id;
end
end
