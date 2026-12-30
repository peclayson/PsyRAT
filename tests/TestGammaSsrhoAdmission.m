classdef TestGammaSsrhoAdmission < PsyRATTestBase
    % Which requests reach Gamma design 21, and which are refused. No CmdStan.
    %
    % WHAT IS PINNED
    % Gamma design 21 (participant-specific residual correlation under
    % Gamma margins) is admitted for one configuration: two events on the
    % same trials at one visit, one participant-level moderator, no group
    % column, the location-scale parameterization requested explicitly,
    % the sampler options of its frozen method, and no within-chain
    % threading. Its evidence covers nothing else, so
    %   1. the admitted request reaches the sampler with the marginal
    %      program of the frozen method, byte for byte, and with no native
    %      engine to fall back to;
    %   2. every request outside that configuration is refused before any
    %      fit, with an error that names the reason;
    %   3. its two-facet twin (Gamma analysis 22, a time column) is refused
    %      exactly as before Gamma analysis 21 was admitted;
    %   4. the neighboring designs are not caught by the new checks.
    %
    % The runs stop at the engine's snapshot hook (PSYRAT_EMIT_MODEL_FILE),
    % which writes the generated program and raises 'PsyRAT:emitModelOnly'
    % before any CmdStan interaction, or at the refusal under test.
    %
    % SPDX-License-Identifier: GPL-3.0-or-later

    methods (Test)

        function testTheTwoFacetTwinIsRefusedAsBefore(t)
            % Gamma analysis 22 retains both refusal identifiers and names
            % the supported alternatives under all three scale settings.
            tbl = localTwoFacetTable();
            % If a refusal regresses to admission, stop before any fit.
            fx = t.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            old = getenv('PSYRAT_EMIT_MODEL_FILE');
            restore = onCleanup(@() setenv('PSYRAT_EMIT_MODEL_FILE', old));
            setenv('PSYRAT_EMIT_MODEL_FILE', fullfile(fx.Folder, 'unexpected.stan'));
            cases = {{'gammascale', 2}, 'varargin:gammascale'; ...
                {}, 'varargin:familyunsupported'; ...
                {'gammascale', []}, 'varargin:familyunsupported'; ...
                {'gammascale', 1}, 'varargin:familyunsupported'};
            for k = 1:size(cases, 1)
                ME = localCaught(tbl, cases{k, 1});
                t.assertNotEmpty(ME);
                t.verifyEqual(ME.identifier, cases{k, 2}, ME.message);
                t.verifySubstring(ME.message, 'participant-specific residual correlation (analysis 22)');
                t.verifySubstring(ME.message, ['analyze one occasion at a time with the one-facet ' ...
                    'design (analysis 21): use data that hold only that occasion''s rows, with ' ...
                    '"Occasion ID:" set to "(none)" in the GUI (''timecol'','''' passed to psyrat_run, ' ...
                    'which also clears a column that ''config'' restores) or with the ''time'' column ' ...
                    'removed from a table passed to psyrat_computevarcomp.']);
                t.verifySubstring(ME.message, ['set Residual correlation on Specify Inputs to ' ...
                    '"Population (shared)" (''ssrescor'',1 in a script) for the two-facet design']);
                t.verifySubstring(ME.message, ['use the Gaussian family with the gamma scale set ' ...
                    'back to Automatic ("Automatic (recommended)" in the GUI, ''gammascale'',[] in a script)']);
                if strcmp(cases{k, 2}, 'varargin:familyunsupported')
                    t.verifySubstring(ME.message, ['psyrat_computevarcomp. In Preferences, set Gamma scale ' ...
                        'parameterization to "Location-scale (absolute residual SD)" (''gammascale'',2 in a script).']);
                end
            end
            % The Log-nu case also needs a scale change for analysis 20.
            t.verifySubstring(ME.message, ['(analysis 20) and set Gamma scale parameterization in Preferences to ' ...
                '"Automatic (recommended)" or "Location-scale (absolute residual SD)" ' ...
                '(''gammascale'',[] or ''gammascale'',2 in a script)']);
            clear restore
            % One occasion's rows: with the 'time' column kept, preflight
            % refuses the single occasion level; without it, the request is
            % analysis 21 and fits the marginal program of Gamma analysis 19.
            one = tbl(strcmp(tbl.time, 't1'), :);
            t.verifyError(@() localEngine(one, 'gammascale', 2), 'preflight:singleOccasionLevel');
            one.time = [];
            [text, key] = localEmit(t, one, {'gammascale', 2});
            t.verifyEqual(text, localGolden(t, 'dynrel_gamma_ls_diff_sserr_rescor_onefacet.stan'), ...
                'one occasion without its column: Gamma analysis 21');
            t.verifyEqual(key, '');
            % Both script alternatives get past the refusal, each to the
            % program and native key of its design: the Gaussian family with
            % the gamma scale reset reaches the Gaussian design 22, and the
            % shared correlation reaches Gamma analysis 20 (the scenarios of
            % TestStanModelSnapshots).
            [text, key] = localEmit(t, tbl, {'family', 'gaussian', 'gammascale', []});
            t.verifyEqual(text, localGolden(t, 'dynrel_diff_sserr_ssrescor_trt_onefacet.stan'), ...
                'Gaussian alternative: design 22');
            t.verifyEqual(key, 'diff_dynrel_sserr_trt_rho', 'Gaussian alternative: design 22');
            [text, key] = localEmit(t, tbl, {'gammascale', 2, 'ssrescor', 1});
            t.verifyEqual(text, localGolden(t, 'dynrel_gamma_ls_diff_sserr_rescor_trt_onefacet.stan'), ...
                'shared-correlation alternative: Gamma analysis 20');
            t.verifyEqual(key, '', 'shared-correlation alternative: Gamma analysis 20');
            [automaticText, automaticKey] = localEmit(t, tbl, {'gammascale', [], 'ssrescor', 1});
            t.verifyEqual(automaticText, text, 'Automatic also reaches Gamma analysis 20');
            t.verifyEqual(automaticKey, key);
        end

        function testTheAdmittedRequestReachesTheSamplerWithTheFrozenProgram(t)
            [text, key] = localEmit(t, localTable(), {'gammascale', 2});
            golden = fullfile(t.projectRoot(), 'tests', 'golden', 'stan', ...
                'dynrel_gamma_ls_diff_sserr_rescor_onefacet.stan');
            t.verifyEqual(text, fileread(golden), ...
                'Gamma analysis 21 fits the marginal program of Gamma analysis 19.');
            % The frozen method lists its marginal program by SHA-256
            % (audit record of the feasibility study, M.stan).
            fid = fopen(golden, 'r');
            bytes = fread(fid, Inf, '*uint8');
            fclose(fid);
            t.verifyEqual(psyrat_gamma_ssrho_sha256(bytes), ...
                '5511c4a5b01eaebc17ff99abe5176456d60deb8d58776d452f6cc4f022235f63');
            % CmdStan only: an empty native key refuses a native fallback.
            t.verifyEqual(key, '');
        end

        function testRequestsOutsideTheScopeAreRefusedWithTheirReason(t)
            tbl = localTable();
            grouped = tbl;
            grouped.group = repmat({'patients'}, height(tbl), 1);
            twodim = tbl;
            twodim.dim2 = tbl.dim1 .^ 2;
            cases = {
                tbl,     {},                                      'varargin:gammascale',  'gammascale'
                tbl,     {'gammascale', 1},                       'varargin:gammascale',  'gammascale'
                grouped, {'gammascale', 2},                       'varargin:gamma21scope', 'group'
                twodim,  {'gammascale', 2},                       'varargin:gamma21scope', 'dim2'
                tbl,     {'gammascale', 2, 'adapt_delta', .95},   'varargin:gamma21scope', 'adapt_delta'
                tbl,     {'gammascale', 2, 'max_treedepth', 12},  'varargin:gamma21scope', 'max_treedepth'
                tbl,     {'gammascale', 2, 'withinchain', 2},     'varargin:gamma21scope', 'withinchain'
                tbl,     {'gammascale', 2, 'engine', 3},          'varargin:familyengine', 'CmdStan'
                tbl,     {'gammascale', 2, 'chains', 1},          'psyrat_gamma_ssrho:fitSpec', 'two chains'
                tbl,     {'gammascale', 2, 'sampling', 63},       'psyrat_gamma_ssrho:fitSpec', '64'
                tbl,     {'gammascale', 2, 'warmup', 0},          'psyrat_gamma_ssrho:fitSpec', 'warmup'};
            % A GUI user is pointed at the control that sets each refused
            % option: the words each refusal must contain, by the reason
            % named in the fourth column. A group column is refused even
            % when it holds one group (the table above has one), and a group
            % chosen with the GUI's Select Groups or psyrat_run's
            % 'whichgroups' keeps the column, so the advice says so.
            % psyrat_run fills an option a call leaves out from a 'config'
            % sidecar, so the script advice is an explicit value (empty, or 1
            % for 'withinchain'), which a replay keeps (TestGammaSsrhoRun
            % replays each one). The group
            % and dimension refusals are reached only with Location-scale
            % chosen, which stops a Gaussian run, so their Gaussian
            % alternative resets the gamma scale as well.
            gaussian = ['Or use the Gaussian family with the gamma scale set back to ' ...
                'Automatic ("Automatic (recommended)" in the GUI, ''gammascale'',[] in a script)'];
            gui = struct( ...
                'gammascale', {{'open Preferences', '"Gamma scale parameterization"', ...
                    '"Location-scale (absolute residual SD)"'}}, ...
                'group', {{'"Group ID:"', '"(none)"', 'even when it holds one group', ...
                    '"Select Groups"', 'pass ''groupcol'','''' to psyrat_run', ...
                    'which also clears a column that ''config'' restores', '''whichgroups''', ...
                    'data that hold only its rows', gaussian}}, ...
                'dim2', {{'"Dimension 2 (dynamic):"', '"(none)"', 'pass ''dim2col'','''' to psyrat_run', ...
                    'which also clears a column that ''config'' restores', gaussian}}, ...
                'adapt_delta', {{'open Preferences', '"Adapt delta (blank = model default):"', ...
                    'pass ''adapt_delta'',[], which also clears a value that ''config'' restores', ...
                    'target acceptance of its method (0.90, and 0.95 on its single retry)'}}, ...
                'max_treedepth', {{'open Preferences', '"Max tree depth (optional):"', ...
                    'pass ''max_treedepth'',[], which also clears a value that ''config'' restores', ...
                    'maximum tree depth of its method (10)'}}, ...
                'withinchain', {{'open Preferences', '"Use within-chain parallelization"', 'to "No"', ...
                    'pass ''withinchain'',1, which also clears a value that ''config'' restores'}});
            % The two sampler-length refusals a GUI run can reach (its
            % Preferences accept 0 warmup iterations and any positive number
            % of sampling iterations) name the design, the GUI field and the
            % script option, with the least value in both halves, by the
            % reason named in the fourth column.
            fitspec = struct('reason', {'64', 'warmup'}, 'words', { ...
                {'Gamma design 21 needs at least 64 saved iterations per chain', ...
                    '"Sampling iterations:"', 'to at least 64', ...
                    'pass ''sampling'' with a value of at least 64'}, ...
                {'Gamma design 21 needs at least 1 warmup iteration per chain', ...
                    '"Warmup iterations:"', 'to at least 1', ...
                    'pass ''warmup'' with a value of at least 1'}});
            % The scope refusals of this design contain the settings its
            % method fixes.
            preamble = ['Its method fixes the target acceptance, maximum tree depth and ' ...
                'initialization radius of the marginal fit and runs without within-chain threading.'];
            for k = 1:size(cases, 1)
                label = sprintf('case %d (%s)', k, cases{k, 4});
                ME = localCaught(cases{k, 1}, cases{k, 2});
                t.assertNotEmpty(ME, [label ': no error was raised']);
                t.verifyEqual(ME.identifier, cases{k, 3}, [label ': ' ME.message]);
                t.verifySubstring(ME.message, cases{k, 4}, label);
                if strcmp(cases{k, 3}, 'varargin:gamma21scope') || strcmp(cases{k, 3}, 'varargin:gammascale')
                    t.verifySubstring(ME.message, 'analysis 21', label);
                    t.verifySubstring(ME.message, 'How to fix', label);
                    t.verifySubstring(ME.message, 'in the GUI', label);
                    for words = gui.(cases{k, 4})
                        t.verifySubstring(ME.message, words{1}, label);
                    end
                end
                if strcmp(cases{k, 3}, 'varargin:gamma21scope')
                    t.verifySubstring(ME.message, preamble, label);
                end
                f = find(strcmp({fitspec.reason}, cases{k, 4}));
                if ~isempty(f)
                    t.verifySubstring(ME.message, 'How to fix: in the GUI, open Preferences', label);
                    t.verifySubstring(ME.message, 'in a script, pass', label);
                    for words = fitspec(f).words
                        t.verifySubstring(ME.message, words{1}, label);
                    end
                end
            end
            % Those are the GUI's own labels and entries.
            src = fileread(which('psyrat_startproc'));
            t.verifySubstring(src, '''String'',''Gamma scale parameterization''');
            t.verifySubstring(src, '''Location-scale (absolute residual SD)''');
            % "(none)" is the last entry of the column list, and the popup
            % that follows each of the two labels shows that list.
            t.verifySubstring(src, 'vcollist{end+1} = ''(none)'';');
            t.verifySubstring(src, 'psyrat_data.proc.collist = vcollist;');
            for lab = {'Group ID:', 'Dimension 2 \(dynamic\):'}
                t.verifyNotEmpty(regexp(src, ['''String'',''' lab{1} ''',[^;]*;\s*' ...
                    'inplists\(\d+\) = uicontrol\([^;]*''String'',psyrat_data\.proc\.collist,'], ...
                    'once'), ['the popup after "' strrep(lab{1}, '\', '') ...
                    '" lists the columns and "(none)"']);
            end
            t.verifySubstring(src, '''String'',''Adapt delta (blank = model default):''');
            t.verifySubstring(src, '''String'',''Max tree depth (optional):''');
            t.verifySubstring(src, '''String'',''Warmup iterations:''');
            t.verifySubstring(src, '''String'',''Sampling iterations:''');
            t.verifySubstring(src, '''String'',''Select Groups''');
            t.verifySubstring(src, '''String'',''Occasion ID:''');
            % The control after the within-chain label is a No/Yes popup
            % that stores the within-chain setting.
            t.verifyNotEmpty(regexp(src, ['''String'',''Use within-chain parallelization'',[^;]*;\s*' ...
                'newprefs\.withinchain = uicontrol\([^;]*''String'',\{''No'';''Yes''\}'], 'once'), ...
                'the within-chain label is followed by its No/Yes popup');
            % The DoD dialog is shown with four events selected, and with
            % more than two the two-event difference stops at its own check,
            % so it says to choose two. It sends only the run that routes to
            % this design to "Location-scale"; every other run is sent to
            % "Automatic". The same run with an occasion column routes to
            % analysis 22, which is refused under every gamma scale, so that
            % run is sent to the population (shared) correlation, analysis
            % 20, which Automatic resolves. Select Events, Occasion ID and
            % Residual correlation are on Specify Inputs, not in Preferences,
            % so the dialog names that screen. Its lines are joined with a
            % space so a reflow keeps the pin.
            joined = regexprep(src, ''';\.\.\.\s*''', ' ');
            dod = ['scores" to "Yes: 2-event difference" and set the gamma scale to ' ...
                '"Automatic (recommended)", then click "Select Events" on Specify Inputs and ' ...
                'choose exactly two events. A Gamma run with Dimension 1 selected, ' ...
                'subject-specific error variances, and Residual correlation set to "Per-subject" ' ...
                'needs one more change. With "Occasion ID:" set to "(none)", choose ' ...
                '"Location-scale (absolute residual SD)" for the gamma scale (Section 15.5 of the ' ...
                'manual lists the rest of its scope). With an occasion column, set Residual ' ...
                'correlation on Specify Inputs to "Population (shared)".'];
            t.verifySubstring(joined, dod);
            t.verifySubstring(src, '''String'',{''Population (shared)'',''Per-subject''}');
            t.verifySubstring(src, '''String'',''Residual correlation:''');
            t.verifySubstring(src, '''name'',''Specify Inputs''');
            % Chapter 18 gives the same steps for the same dialog in the fix
            % column of the table row that names it (one line of the file).
            % The spans are contiguous, so the branch for each occasion
            % setting is pinned and not only its words.
            ch18 = fileread(fullfile(t.projectRoot(), 'documentation', 'manual', ...
                '18_troubleshooting.md'));
            fix = localFixCell(t, ch18, 'Residual covariance is not available for difference-of-differences.');
            for words = {['set Estimate internal consistency of difference scores to Yes: 2-event ' ...
                    'difference and Gamma scale parameterization to Automatic (recommended), then ' ...
                    'click Select Events on Specify Inputs and choose exactly two events.'], ...
                    ['A Gamma run with Dimension 1 selected, subject-specific error variances, and ' ...
                    'Residual correlation set to Per-subject needs one more change. With Occasion ID ' ...
                    'set to (none), choose Location-scale (absolute residual SD) for the gamma scale ' ...
                    '(Section 15.5 lists the rest of its scope). With an occasion column, set ' ...
                    'Residual correlation on Specify Inputs to Population (shared).']}
                t.verifySubstring(fix, words{1}, 'chapter 18 DoD row');
            end
            % The rows for the two sampler fields say that this design
            % refuses an entry in either of them.
            t.verifySubstring(localFixCell(t, ch18, 'Adapt delta is invalid.'), ...
                'Gamma analysis 21 fixes its target acceptance and refuses an entry, so leave the field blank for it.');
            t.verifySubstring(localFixCell(t, ch18, 'Max tree depth is invalid.'), ...
                'Gamma analysis 21 fixes 10 and refuses an entry, so leave the field blank for it.');
            % Chapter 14 and the function reference give the replay rule for
            % every setting the design refuses, in one paragraph (line wraps
            % joined, paragraph breaks kept).
            for f = {fullfile('manual', '14_scripting.md'), fullfile('reference', '01_running-an-analysis.md')}
                doc = localJoinWraps(fileread(fullfile(t.projectRoot(), 'documentation', f{1})));
                t.verifySubstring(doc, ['pass `[]` to clear a recorded `adapt_delta` or `max_treedepth`, ' ...
                    '`''''` to clear a recorded `groupcol` or `dim2col`, and `1` to clear a recorded ' ...
                    '`withinchain` 2.'], f{1});
            end
            % The family tooltip names the scope and the settings the design
            % needs: a group chosen with Select Groups is refused too, and the
            % two sampler-length minimums are given. Each tooltip is read
            % from its own string only (localTooltip).
            tip = localTooltip(t, src, 'expl_str = [''Observation likelihood for the single-trial');
            t.verifySubstring(tip, ['one dimension and no group column (a single group chosen with ' ...
                'Select Groups is refused too), and only when Gamma scale parameterization is set to ' ...
                'Location-scale, Adapt delta and Max tree depth are blank, within-chain ' ...
                'parallelization is off, and Preferences hold at least 1 warmup and 64 sampling ' ...
                'iterations.']);
            % The tree-depth tooltip gives both groups of designs that run at
            % 12, and that this design refuses an entry.
            tip = localTooltip(t, src, '''String'',''Max tree depth (optional):''');
            t.verifySubstring(tip, ['10 on most designs, and 12 on the gamma concurrent difference ' ...
                'designs without Dimension 1 (analyses 7, 8 and 10) and on gamma analyses 15, 16 and 18. ' ...
                'Gamma analysis 21 fixes 10 and refuses an entry.']);
            % The Adapt delta tooltip says the same for its own setting.
            tip = localTooltip(t, src, '''String'',''Adapt delta (blank = model default):''');
            t.verifySubstring(tip, ['To reduce divergent transitions at the cost of speed, enter a ' ...
                'value above that default, typically 0.99. Gamma analysis 21 fixes its target ' ...
                'acceptance and refuses an entry.']);
            % The numbers the refusals quote are the policy's.
            P = psyrat_gamma_ssrho_policy();
            t.verifyEqual([P.sampler.adapt_delta, P.sampler.retry_adapt_delta, P.sampler.max_depth], ...
                [0.90, 0.95, 10]);

            % The refusals come before any fit: with the snapshot hook
            % armed, a refused request must not reach it.
            emitFile = [tempname '.stan'];
            setenv('PSYRAT_EMIT_MODEL_FILE', emitFile);
            restore = onCleanup(@() setenv('PSYRAT_EMIT_MODEL_FILE', '')); %#ok<NASGU>
            for k = 1:size(cases, 1)
                ME = localCaught(cases{k, 1}, cases{k, 2});
                t.verifyEqual(ME.identifier, cases{k, 3}, sprintf('case %d with the hook armed', k));
            end
            t.verifyFalse(isfile(emitFile), 'no refused request reached the sampler call');
        end

        function testTheNeighborsAreNotCaughtByTheNewChecks(t)
            % Each of these reached the sampler call before Gamma analysis
            % 21 was admitted and must still do so: the common-correlation
            % Gamma design (19) with sampler overrides and with threading,
            % and the Gaussian design 21 with a group column.
            tbl = localTable();
            localEmit(t, tbl, {'gammascale', 2, 'ssrescor', 1, 'adapt_delta', .95, 'max_treedepth', 12});
            localEmit(t, tbl, {'ssrescor', 1, 'withinchain', 2});
            grouped = tbl;
            grouped.group = repmat({'patients'}, height(tbl), 1);
            grouped.group(strcmp(grouped.id, 's01') | strcmp(grouped.id, 's02')) = {'controls'};
            localEmit(t, grouped, {'family', 'gaussian', 'adapt_delta', .95});
        end

        function testPreflightLeavesTooFewPairsToTheMethodsOwnCheck(t)
            % Preflight refuses participants who have trials of both events, but
            % not the same number of each (G208); a low median count per cell draws only a
            % warning. So a participant with one trial of each event passes
            % preflight and is refused by the method's own two-pair check,
            % before any fit: the snapshot hook is armed and must not be
            % reached.
            tbl = localTable();
            rows = find(strcmp(tbl.id, 's01'));
            t.assertEqual(tbl.event(rows([1 9])), {'gain'; 'loss'});
            thin = tbl(setdiff(1:height(tbl), rows([2:8 10:16])), :);
            emitFile = [tempname '.stan'];
            setenv('PSYRAT_EMIT_MODEL_FILE', emitFile);
            restore = onCleanup(@() setenv('PSYRAT_EMIT_MODEL_FILE', '')); %#ok<NASGU>
            ME = localCaught(thin, {'gammascale', 2});
            t.assertNotEmpty(ME);
            t.verifyEqual(ME.identifier, 'psyrat_gamma_ssrho:fitData', ME.message);
            t.verifySubstring(ME.message, '1 participant(s) contribute fewer than two');
            t.verifyFalse(isfile(emitFile), 'no fit was started');
            % When no participant has a trial of each event, preflight
            % refuses the data before routing.
            half = ismember(tbl.id, arrayfun(@(k) sprintf('s%02d', k), 1:10, 'UniformOutput', false));
            split = tbl((half & strcmp(tbl.event, 'gain')) | (~half & strcmp(tbl.event, 'loss')), :);
            t.verifyError(@() localEngine(split, 'gammascale', 2), 'preflight:diffCovNoPairs');
            % Chapter 18 says the same in the row of the method's check.
            ch18 = fileread(fullfile(t.projectRoot(), 'documentation', 'manual', '18_troubleshooting.md'));
            row = regexp(ch18, '^\| Every participant needs at least two trial pairs[^\n]*', ...
                'match', 'lineanchors');
            t.assertNumElements(row, 1);
            t.verifySubstring(row{1}, ['Preflight refuses participants who have trials of both ' ...
                'events, but not the same number of each. A low median count per cell draws only ' ...
                'a warning, so a participant with one trial of each event reaches this check.']);
            % Chapter 16 gives every minimum of the method, the chains too.
            ch16 = localJoinWraps(fileread(fullfile(t.projectRoot(), 'documentation', 'manual', ...
                '16_analysis-reference.md')));
            t.verifySubstring(ch16, ['within the method''s minimums (2 chains, and 1 warmup and ' ...
                '64 saved iterations per chain; Section 15.5)']);
        end

        function testTheDepthTwelveDesignsAreNamedAlike(t)
            % The engine sets a maximum tree depth of 12 on the gamma
            % concurrent difference designs without a dimension column
            % (analyses 7, 8 and 10) and on gamma analyses 15, 16 and 18, and
            % 10 is CmdStan's default elsewhere. Every surface that gives
            % the default names all six and the depth of 12, read from
            % its anchor to the end of its paragraph or table row (line
            % wraps joined), and at most 450 characters. The tooltip is
            % pinned above.
            root = t.projectRoot();
            man = @(f) fileread(fullfile(root, 'documentation', 'manual', f));
            flat = @(s) localJoinWraps(s);
            surfaces = {
                'psyrat_computevarcomp help', flat(help('psyrat_computevarcomp')), 'max_treedepth - ', '12 on the gamma concurrent'
                'psyrat_run help',            flat(help('psyrat_run')),            'max_treedepth - ', '12 for the gamma concurrent'
                'chapter 7',                  flat(man('07_processing.md')),       'Max tree depth (optional):', 'run at 12 by design'
                'chapter 14 table',           flat(man('14_scripting.md')),        '| `max_treedepth` |', '12 on the gamma concurrent'
                'chapter 18 table',           flat(man('18_troubleshooting.md')),  '| Max tree depth is invalid.', '12 on the gamma concurrent'
                'chapter 18 Section 18.3',    flat(man('18_troubleshooting.md')),  'The default is 10 for most designs', 'already use 12'};
            for k = 1:size(surfaces, 1)
                text = surfaces{k, 2};
                at = strfind(text, surfaces{k, 3});
                t.assertNumElements(at, 1, [surfaces{k, 1} ': one anchor']);
                span = text(at:min(end, at + 450));
                stop = find(span == newline, 1);
                if ~isempty(stop)
                    span = span(1:stop - 1);
                end
                t.verifyNotEmpty(regexp(span, 'analyses 7, 8(,| and) 10\>', 'once'), ...
                    [surfaces{k, 1} ': names analyses 7, 8 and 10']);
                t.verifyTrue(contains(span, '15/16') || contains(span, '15, 16 and 18'), ...
                    [surfaces{k, 1} ': names analyses 15 and 16']);
                t.verifyNotEmpty(regexp(span, '(, 16 and 18|, 10 and 18|Gamma 18)\>', 'once'), ...
                    [surfaces{k, 1} ': names analysis 18']);
                t.verifySubstring(span, surfaces{k, 4}, [surfaces{k, 1} ': gives the depth of 12']);
            end
        end

    end
end

%==========================================================================
function args = localArgs(tbl, extra)
% The options that route to analysis 21 (or 22 with a time column) under
% the Gamma family. Later name-value pairs override earlier ones in the
% engine's option reader only when the name appears once, so the defaults
% below are dropped when "extra" names them.
base = {'chains', 2, 'warmup', 100, 'sampling', 64, 'seed', 12345, 'showgui', 0, ...
    'verbose', 1, 'sserrvar', 2, 'diffest', 2, 'diffwpcov', 2, 'diffrescor', 2, ...
    'dynrel', 2, 'ssrescor', 2, 'family', 'gamma'};
keep = true(size(base));
for k = 1:2:numel(base)
    if any(strcmp(base{k}, extra(1:2:end)))
        keep([k k + 1]) = false;
    end
end
args = [{'data', tbl}, base(keep), extra];
end

function out = localEngine(tbl, varargin)
args = localArgs(tbl, varargin);
[~, out] = evalc('psyrat_computevarcomp(args{:})');
end

function ME = localCaught(tbl, extra)
ME = [];
try
    localEngine(tbl, extra{:});
catch ME
end
end

function [text, key] = localEmit(t, tbl, extra)
% Runs the engine up to its snapshot hook and returns the program it would
% have compiled and the native design key of the call.
modelFile = [tempname '.stan'];
keyFile = [tempname '.nativekey'];
setenv('PSYRAT_EMIT_MODEL_FILE', modelFile);
setenv('PSYRAT_EMIT_NATIVE_FILE', keyFile);
restore = onCleanup(@() cellfun(@(n) setenv(n, ''), ...
    {'PSYRAT_EMIT_MODEL_FILE', 'PSYRAT_EMIT_NATIVE_FILE'})); %#ok<NASGU>
ME = localCaught(tbl, extra);
t.assertNotEmpty(ME, 'the run did not stop at the snapshot hook');
t.assertEqual(ME.identifier, 'PsyRAT:emitModelOnly', ME.message);
t.assertTrue(isfile(modelFile) && isfile(keyFile));
text = fileread(modelFile);
key = fileread(keyFile);
if isempty(key)
    key = '';
end
delete(modelFile);
delete(keyFile);
end

function tbl = localTable()
% Two events on the same 8 trials for 20 participants, strictly positive
% scores, one moderator value per participant.
events = {'gain', 'loss'};
n = 20 * 2 * 8;
id = cell(n, 1); meas = zeros(n, 1); event = cell(n, 1); dim1 = zeros(n, 1);
at = 0;
for s = 1:20
    sval = -1 + (s - 1) * (2 / 19);
    for e = 1:2
        for k = 1:8
            at = at + 1;
            id{at} = sprintf('s%02d', s);
            event{at} = events{e};
            meas(at) = 3 + 0.1 * k + 0.5 * sval + 0.3 * (e == 1);
            dim1(at) = sval;
        end
    end
end
tbl = table(id, meas, event, dim1);
end

function tbl = localTwoFacetTable()
% The same design with two occasions: 12 participants, 2 events,
% 2 occasions, 4 trials.
events = {'gain', 'loss'};
n = 12 * 2 * 2 * 4;
id = cell(n, 1); meas = zeros(n, 1); event = cell(n, 1); time = cell(n, 1); dim1 = zeros(n, 1);
at = 0;
for s = 1:12
    sval = -1 + (s - 1) * (2 / 11);
    for e = 1:2
        for o = 1:2
            for k = 1:4
                at = at + 1;
                id{at} = sprintf('s%02d', s);
                event{at} = events{e};
                time{at} = sprintf('t%d', o);
                meas(at) = 3 + 0.1 * k + 0.3 * o + 0.5 * sval + (e == 1);
                dim1(at) = sval;
            end
        end
    end
end
tbl = table(id, meas, event, time, dim1);
end

function fix = localFixCell(t, text, title)
% The fix column (the last cell) of the table row whose first cell starts
% with title. A row is one line of the file.
row = regexp(text, ['^\| ' regexptranslate('escape', title) '[^\n]*'], 'match', 'lineanchors');
t.assertNumElements(row, 1, ['one table row starts with "' title '"']);
cells = strsplit(strtrim(row{1}), ' | ');
fix = regexprep(cells{end}, '\s*\|$', '');
end

function out = localTooltip(t, src, anchor)
% The tooltip string that follows the one occurrence of anchor: the
% bracketed concatenation from the first "[" at or after the anchor to the
% first "]" after it (no tooltip contains a bracket), with each literal
% continued by "'..." or "',..." joined to the next. A pin then matches
% text of that tooltip only.
at = strfind(src, anchor);
t.assertNumElements(at, 1, ['one occurrence of ' anchor]);
rest = src(at:end);
first = find(rest == '[', 1);
t.assertNotEmpty(first, ['no tooltip string after ' anchor]);
last = first + find(rest(first + 1:end) == ']', 1);
t.assertNotEmpty(last, ['no end of the tooltip string after ' anchor]);
out = regexprep(rest(first:last), ''',?\.\.\.\s*''', '');
end

function s = localJoinWraps(s)
% Joins the line wraps inside a paragraph and keeps paragraph breaks and
% table rows, so that a pinned sentence must sit in one paragraph or one row.
% A line that holds only spaces counts as blank.
s = regexprep(s, '\r', '');
s = regexprep(s, '[ \t]+\n', '\n');
s = regexprep(s, '(?<=[^\n|])\n(?=[^\n|])', ' ');
s = regexprep(s, '[ \t]+', ' ');
end

function text = localGolden(t, name)
% The committed golden program of a TestStanModelSnapshots scenario.
text = fileread(fullfile(t.projectRoot(), 'tests', 'golden', 'stan', name));
end
