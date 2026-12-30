classdef TestScriptOptionChecks < PsyRATTestBase
    % Settings of psyrat_run that used to be ignored or replaced without a
    % message (council entries G206, G209, G210, G227, G232 and G240).
    %
    % A stub stands in for the estimation engine and keeps what it was given.
    % The wrapper, its checks and the files that it writes are the real ones,
    % so each test sees what would have been fitted and what was recorded. No
    % CmdStan is needed.

    properties
        Folder   % the output folder of the test
    end

    methods (TestMethodSetup)
        function putTheStubInPlace(testCase)
            fixture = @matlab.unittest.fixtures.TemporaryFolderFixture;
            testCase.Folder = testCase.applyFixture(fixture()).Folder;
            stub = testCase.applyFixture(fixture()).Folder;
            writelines([ ...
                "function REL = psyrat_computevarcomp(varargin)"
                "for k = 1:2:nargin; given.(varargin{k}) = varargin{k+1}; end"
                "setappdata(0,'PsyRATScriptOptions',given);"
                "REL = struct('analysis','ic_diff','out',struct('conv',struct('converged',true)));"
                "end"], fullfile(stub, 'psyrat_computevarcomp.m'));
            writelines(["function REL = psyrat_checkconv(REL)"; "end"], ...
                fullfile(stub, 'psyrat_checkconv.m'));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(stub));
            clear psyrat_computevarcomp psyrat_checkconv
            testCase.addTeardown(@() evalin('base', ...
                'clear psyrat_computevarcomp psyrat_checkconv'));
        end
    end

    methods (Test)

        function testAListWithoutItsColumnIsRefused(testCase)
            % The list was ignored, and every row was analyzed.
            for list = {'whichevents', 'whichgroups', 'whichtimes'}
                testCase.verifyRefused({list{1}, {'A'}}, 'psyrat_run:whichWithoutColumn', list{1});
            end
            r = testCase.call({'eventcol', 'event', 'whichevents', {'A'}});
            testCase.verifyEqual(r.err, '');
            testCase.verifyEqual(unique(r.engine.data.event), {'A'}, 'list and column together select');
        end

        function testAReplayThatEmptiesTheColumnDropsItsList(testCase)
            file = testCase.sidecar({'eventcol', 'event', 'whichevents', {'A'}});
            r = testCase.call({'config', file, 'eventcol', ''});
            testCase.verifyEqual(r.err, '', r.msg);
            testCase.verifyEqual(count(r.shown, 'Warning: ''eventcol'' was passed as empty'), 1, r.shown);
            testCase.verifyEqual(height(r.engine.data), 16);
            testCase.verifyEmpty(r.config.columns.whichevents);
        end

        function testAnOldFileWithAListAndNoColumnIsRefused(testCase)
            % Such a file comes from a run that ignored the list.
            file = testCase.sidecar({}, @(c) setfield(c, 'columns', ...
                setfield(c.columns, 'whichevents', {'A'}))); %#ok<SFLD>
            testCase.verifyRefused({'config', file}, 'psyrat_run:whichWithoutColumn', 'whichevents');
            r = testCase.call({'config', file, 'whichevents', {}});
            testCase.assertEqual(r.err, '', r.msg);
            testCase.verifyEqual(height(r.engine.data), 16, 'the way out for the old numbers');
            r = testCase.call({'config', file, 'eventcol', 'event'});
            testCase.assertEqual(r.err, '', r.msg);
            testCase.verifyEqual(height(r.engine.data), 8, 'the way out for the subset');
        end

        function testAnUnknownPriorIsRefused(testCase)
            wrong = {struct('single', struct('sigu', 7)), 'single.sigu'
                struct('singel', struct('sig_u', 7)), 'singel'};
            for k = 1:size(wrong, 1)
                testCase.verifyRefused({'priors', wrong{k,1}}, 'psyrat_run:unknownPrior', wrong{k,2});
            end
            testCase.verifyRefused({'priors', 7}, 'psyrat_run:priors', 'structure');
            testCase.verifyRefused({'priors', struct('single', 7)}, 'psyrat_run:priors', 'priors.single');
            known = struct('single', struct('sig_u', 7), ...
                'gamma', struct('dynamic_trt_fixed_centers', [])); % read by a development driver
            r = testCase.call({'priors', known});
            testCase.verifyEqual(r.err, '', r.msg);
            testCase.verifyEqual(r.engine.priors.single.sig_u, 7);
        end

        function testAnUnknownPriorOfAnOldFileIsDropped(testCase)
            % Its run ignored the setting too, so the file stays usable.
            file = testCase.sidecar({}, @(c) setfield(c, 'priors', ...
                setfield(c.priors, 'single', setfield(c.priors.single, 'sigu', 7)))); %#ok<SFLD>
            r = testCase.call({'config', file});
            testCase.verifyEqual(r.err, '', r.msg);
            testCase.verifyEqual(count(r.shown, 'does not know: single.sigu'), 1, r.shown);
            testCase.verifyFalse(isfield(r.engine, 'priors'), 'the defaults are left');
            testCase.verifyFalse(isfield(r.config.priors.single, 'sigu'));
            % A family that is not a structure is known, so the text has to differ.
            file = testCase.sidecar({}, @(c) setfield(c, 'priors', ...
                setfield(c.priors, 'single', 7))); %#ok<SFLD>
            r = testCase.call({'config', file});
            testCase.verifyEqual(r.err, '', r.msg);
            testCase.verifyEqual(count(r.shown, 'does not know: single'), 0, r.shown);
            testCase.verifyEqual(count(r.shown, 'cannot read: single'), 1, r.shown);
        end

        function testParticipantCorrelationsNeedTheirCompanions(testCase)
            % The wrapper replaced the 2 by 1, and another model was fitted.
            full = {'eventcol', 'event', 'dim1col', 'dimA', 'diffest', 2, ...
                'ssubjrel', 2, 'diffrescor', 2, 'ssrescor', 2};
            r = testCase.call(full);
            testCase.verifyEqual(r.err, '', r.msg);
            testCase.verifyEqual(r.engine.ssrescor, 2);
            for k = [3 5 7 9]
                part = full; part(k:k+1) = [];
                testCase.verifyRefused(part, 'psyrat_run:ssrescorIncomplete', full{k});
            end
        end

        function testALeftoverOfTheSetupScreenOnlyWarns(testCase)
            % The setup screen records the 2 of a control that is switched off.
            file = testCase.sidecar({}, @(c) setfield(c, 'design', ...
                setfield(c.design, 'ssrescor', 2))); %#ok<SFLD>
            r = testCase.call({'config', file});
            testCase.verifyEqual(r.err, '', r.msg);
            testCase.verifyEqual(count(r.shown, 'Warning: The run-config asks for'), 1, r.shown);
            testCase.verifyEqual(r.engine.ssrescor, 1);
        end

        function testTheEventsOfADifferenceOfDifferencesNeedIt(testCase)
            four = {'eventcol', 'four', 'dodmap', {'A', 'B', 'C', 'D'}};
            for diffest = 1:2
                testCase.verifyRefused([four, {'diffest', diffest}], 'psyrat_run:dodmapWithoutDod', 'dodmap');
            end
            file = testCase.sidecar([four, {'diffest', 3}]);
            r = testCase.call({'config', file, 'diffest', 1});
            testCase.verifyEqual(r.err, '', 'a restored mapping is only unused');
        end

        function testTheKindOfDifferenceIsOneOfThree(testCase)
            for value = {4, 0, 1.5, NaN}
                testCase.verifyRefused({'eventcol', 'event', 'diffest', value{1}}, ...
                    'psyrat_run:diffest', 'diffest');
            end
        end

        function testADotInsideTheNameIsNotAnExtension(testCase)
            % run_0.5 and run_0.7 shared the file run_0_runconfig.json.
            wanted = {'run_0.5', 'run_0.5.psyrat', 'run_0.5_runconfig.json'
                'run_0.7', 'run_0.7.psyrat', 'run_0.7_runconfig.json'
                'plain', 'plain.psyrat', 'plain_runconfig.json'
                'old.MAT', 'old.MAT', 'old_runconfig.json'
                'new.PsyRAT', 'new.PsyRAT', 'new_runconfig.json'};
            for k = 1:size(wanted, 1)
                r = testCase.call({'savename', wanted{k,1}});
                testCase.verifyEqual(r.err, '', r.msg);
            end
            found = {dir(testCase.Folder).name};
            testCase.verifyEmpty(setxor(found(~ismember(found, {'.', '..'})), ...
                reshape(wanted(:,2:3), 1, [])), strjoin(found, ' '));
        end

        function testATableWithoutRowsIsNamedAsSuch(testCase)
            T = localTable(); T = T([],:);
            testCase.verifyRefused({'data', T}, 'psyrat_run:norows', 'no rows');
            file = fullfile(testCase.Folder, 'empty.csv');
            writelines("id,meas", file);
            testCase.verifyRefused({'file', file}, 'psyrat_run:norows', 'no rows');
        end

        function testTheCmdStanNoteIsForRunsOfCmdStan(testCase)
            % The file records the installed version also when another engine ran.
            for engine = {'cmdstan', 'fitlme', 'hmc'}
                file = testCase.sidecar({}, @(c) setfield(setfield(c, 'cmdstan_version', '0.0.1'), ...
                    'estimation', setfield(c.estimation, 'engine_used', engine{1}))); %#ok<SFLD>
                r = testCase.call({'config', file});
                testCase.verifyEqual(contains(r.shown, 'The recorded run used CmdStan 0.0.1'), ...
                    strcmp(engine{1}, 'cmdstan'), [engine{1} ': ' r.shown]);
            end
        end
    end

    methods
        function r = call(testCase, options)
            %One call of psyrat_run: its error, what it printed, what reached
            %the engine, and the run configuration that it wrote.
            if isappdata(0, 'PsyRATScriptOptions'); rmappdata(0, 'PsyRATScriptOptions'); end
            args = struct('data', {localTable()}, 'savepath', testCase.Folder, 'savename', 'demo.psyrat');
            for k = 1:2:numel(options); args.(options{k}) = options{k+1}; end
            if isfield(args, 'file'); args = rmfield(args, 'data'); end
            args = [fieldnames(args), struct2cell(args)]';
            r = struct('err', '', 'msg', '', 'shown', '', 'engine', [], 'config', []);
            try
                r.shown = regexprep(evalc('psyrat_run(args{:});'), '\s+', ' '); % messages are wrapped
            catch e
                r.err = e.identifier; r.msg = e.message;
            end
            if isappdata(0, 'PsyRATScriptOptions')
                r.engine = getappdata(0, 'PsyRATScriptOptions');
            end
            file = fullfile(testCase.Folder, 'demo_runconfig.json');
            if isfile(file); r.config = jsondecode(fileread(file)); end
        end

        function verifyRefused(testCase, options, id, part)
            before = {dir(testCase.Folder).name};
            r = testCase.call(options);
            testCase.verifyEqual(r.err, id, r.msg);
            testCase.verifySubstring(r.msg, part);
            testCase.verifyEmpty(r.engine, 'nothing may be fitted');
            testCase.verifyEqual({dir(testCase.Folder).name}, before, 'nothing may be written');
        end

        function file = sidecar(testCase, options, change)
            %The run configuration of such a call, changed by hand if asked.
            r = testCase.call([{'savename', 'first.psyrat'}, options]);
            testCase.assertEqual(r.err, '', r.msg);
            file = fullfile(testCase.Folder, 'first_runconfig.json');
            if nargin > 2
                writelines(jsonencode(change(jsondecode(fileread(file)))), file);
            end
        end
    end
end

function T = localTable()
%Four participants, two events with four trials each, and a covariate.
[trial, event, id] = ndgrid(1:2, 1:2, 1:4);
names = {'A'; 'B'}; four = {'A'; 'B'; 'C'; 'D'};
T = table(id(:), trial(:) + event(:)/10 + id(:)/7, names(event(:)), id(:)/10, ...
    four(2*(event(:)-1) + trial(:)), 'VariableNames', {'id', 'meas', 'event', 'dimA', 'four'});
end
