classdef TestHelpTextAndSharingPins < PsyRATTestBase
    % Pins for four pieces of prose that no numeric test can see.
    %
    %   1. Manual section 17.3 must say that the saved .psyrat file contains
    %      the input data, and that it is withheld with the dataset when
    %      participant-level data cannot be shared. The statement is tied to
    %      the code: the test also checks that psyrat_run still stores the
    %      input table in the saved structure.
    %   2. The priors note must name the four builders whose population
    %      constants are fixed, and must not repeat the old sentence that
    %      named the one-facet subject-level family as the only exception.
    %   3. Every option psyrat_computevarcomp parses with the
    %      find(strcmp('<name>',varargin),1) idiom in its MAIN function must
    %      have an entry in that function's help block.
    %   4. The psyrat_ssrel_diff help block must name each of its ten inputs.
    %
    % WHAT THIS DOES NOT CHECK. It reads text only. It does not check that a
    % description, a default, or an accepted value is correct; that still
    % takes a reader. Check 3 covers the main function only: local functions
    % parse internal names that are not user options.
    %
    % Each rule is a local function that takes text, so each test also runs
    % its rule on a seeded bad text and requires a failure there. A rule that
    % passed only because its subject was absent would fail that control.
    % No test fits a model, writes a file or skips.

    methods (Test)

        function testSection17_3SaysTheResultFileContainsTheInputData(testCase)
            root = testCase.projectRoot();
            txt = localFlat(fileread(fullfile(root, 'documentation', ...
                'manual', '17_reporting.md')));
            [ok, why] = localSharingRule(txt);
            testCase.verifyTrue(ok, why);

            % CONTROL: the sentence this ticket replaced must fail the rule.
            old = ['The third is the saved `.psyrat` result file, which ' ...
                'allows the posterior summaries to be regenerated without ' ...
                'refitting. The fourth is the analysis dataset itself, in ' ...
                'the long format the toolbox reads, where participant-level ' ...
                'data can be shared. Where it cannot, the sidecar''s data ' ...
                'hashes and row count still document what entered estimation.'];
            testCase.verifyFalse(localSharingRule(old), ...
                'the rule must reject the wording that omitted the embedded data');

            % The manual's statement is true only while the scripted route
            % stores the raw input table in the structure that is saved.
            src = fileread(fullfile(root, 'psyrat_run.m'));
            testCase.verifyNotEmpty(regexp(src, ...
                'psyrat_data\.raw\.data\s*=', 'once'), ...
                ['psyrat_run no longer stores the input table as ' ...
                'psyrat_data.raw.data; re-read manual section 17.3']);
        end

        function testMethodsParagraphsReportTheSamplingCheck(testCase)
            % G194: the templates left out the check and what it does not cover.
            root = testCase.projectRoot();
            txt = fileread(fullfile(root,'documentation','manual','17_reporting.md'));
            blocks = regexp(txt,'```\n(.*?)\n```','tokens');
            blocks = cellfun(@(b) localFlat(b{1}),blocks,'UniformOutput',false);
            blocks = blocks(contains(blocks,'warmup'));
            testCase.assertNumElements(blocks,5);
            % the limits in the text are those of the code
            src = fileread(which('psyrat_checkconv'));
            limits = regexp(src,'ess>=(\d+)\*REL\.nchains && rhat>0 && rhat<([\d.]+)','tokens','once');
            testCase.assertNumElements(limits,2);
            phrases = {['R-hat below ' limits{2} ' and an effective sample size of at least ' ...
                limits{1} ' times the number of chains'], 'The largest R-hat was [X.XX]', ...
                '[N] divergent transitions occurred', 'was not assessed'};
            for k = 1:numel(blocks)
                for p = phrases
                    testCase.verifySubstring(blocks{k},p{1});
                end
            end
        end

        function testPriorsNoteNamesTheBuildersWithFixedConstants(testCase)
            root = testCase.projectRoot();
            txt = localFlat(fileread(fullfile(root, 'documentation', ...
                'priors_and_sensitivity.md')));
            [ok, why] = localPriorsRule(txt);
            testCase.verifyTrue(ok, why);

            % CONTROL: the replaced sentence must fail the rule.
            old = ['The population-level priors are user-configurable for ' ...
                'every builder except the subject-level (sserr) family, ' ...
                'whose intercept, between-person and residual log-SD ' ...
                'constants stay fixed and which exposes only ' ...
                '`priors.sserr.sig_trl`.'];
            testCase.verifyFalse(localPriorsRule(old), ...
                'the rule must reject the one-exception sentence');
        end

        function testEveryParsedOptionOfComputevarcompIsInItsHelp(testCase)
            root = testCase.projectRoot();
            src = fileread(fullfile(root, 'subroutines', 'estimation', ...
                'psyrat_computevarcomp.m'));
            [helptxt, body] = localHelpAndMainBody(src);
            parsed = localParsedOptions(body);

            % Guard against a vacuous pass: the idiom must still be in use.
            testCase.verifyGreaterThanOrEqual(numel(parsed), 20, ...
                'expected the main function to parse at least 20 options');

            missing = localMissingFromHelp(parsed, helptxt);
            % ONE NAMED EXCEPTION. 'iter' has no entry line of its own: the
            % help documents it inside the 'sampling' entry as the legacy
            % alternative to warmup and sampling. It is accepted only while
            % that sentence is present.
            if ~isempty(regexp(helptxt, 'legacy alternative: iter,', 'once'))
                missing = setdiff(missing, {'iter'}, 'stable');
            end
            testCase.verifyEmpty(missing, sprintf( ...
                'parsed but absent from help psyrat_computevarcomp: %s', ...
                strjoin(missing, ', ')));

            % CONTROL: remove one entry from the help text and the check
            % must name it.
            cut = regexprep(helptxt, '(?m)^% gammascale - ', '% removed - ');
            testCase.verifyEqual(setdiff(localMissingFromHelp(parsed, cut), ...
                {'iter'}, 'stable'), {'gammascale'}, ...
                'the check must report an option whose help entry is removed');
        end

        function testSsrelDiffHelpNamesEveryInput(testCase)
            root = testCase.projectRoot();
            src = fileread(fullfile(root, 'subroutines', 'calculation', ...
                'psyrat_ssrel_diff.m'));
            [helptxt, body] = localHelpAndMainBody(src);
            inputs = {'bp', 'bt', 'er_var', 'idtable', 'CI', 'wp_cov', ...
                'er_var_ss1', 'er_var_ss2', 'wp_cov_ss', 'est'};

            % Each name in the list must be one the function really reads,
            % so the list cannot drift from the code unnoticed.
            for k = 1:numel(inputs)
                testCase.verifyNotEmpty(strfind(body, ['''' inputs{k} '''']), ...
                    sprintf('psyrat_ssrel_diff no longer reads ''%s''', inputs{k})); %#ok<STREMP>
            end

            missing = localMissingFromHelp(inputs, helptxt);
            testCase.verifyEmpty(missing, sprintf( ...
                'inputs absent from help psyrat_ssrel_diff: %s', ...
                strjoin(missing, ', ')));

            % The help must say that the "er_var" inputs are log SDs.
            testCase.verifyNotEmpty(regexp(helptxt, 'LOG residual SD', 'once'), ...
                'the help must state that er_var is a log residual SD');

            % CONTROL: a one-line header (the state before this ticket) must
            % fail the same check.
            oneLine = '%Calculate subject-level difference-score reliability summaries.';
            testCase.verifyEqual(numel(localMissingFromHelp(inputs, oneLine)), ...
                numel(inputs), 'a one-line header must be reported as missing every input');
        end

    end
end

% ------------------------------------------------------------------ helpers

function s = localFlat(s)
% Collapse every run of whitespace to one space, so that a rule does not
% depend on where the Markdown source happens to wrap its lines.
s = strtrim(regexprep(s, '\s+', ' '));
end

function [ok, why] = localSharingRule(txt)
% Section 17.3 must carry both statements.
need = { ...
    '`.psyrat` file contains the input data', ...
    'withhold the `.psyrat` file along with the dataset'};
ok = true; why = '';
for k = 1:numel(need)
    if ~contains(txt, need{k})
        ok = false;
        why = sprintf('17_reporting.md must state: "%s"', need{k});
        return;
    end
end
end

function [ok, why] = localPriorsRule(txt)
% The exception paragraph must name the dynamic builders and the
% test-retest subject-level builder, and must not carry the old universal.
ok = true; why = '';
need = {'`priors.dynrel.sig_trl`', 'test-retest dynamic model', ...
    'test-retest subject-level model', '`priors.sserr.sig_trl`', ...
    '`priors.trt.mu`', 'LKJ shape'};
for k = 1:numel(need)
    if ~contains(txt, need{k})
        ok = false;
        why = sprintf('priors_and_sensitivity.md must name %s', need{k});
        return;
    end
end
old = {'every builder except the subject-level', ...
    'user-configurable, with one exception', 'implicit flat prior'};
for k = 1:numel(old)
    if contains(txt, old{k})
        ok = false;
        why = sprintf('priors_and_sensitivity.md still says "%s"', old{k});
        return;
    end
end
end

function [helptxt, body] = localHelpAndMainBody(src)
% Split a function file into its help block and the body of its MAIN
% function. The help block is the run of comment lines that directly
% follows the first line. The main body ends where the first local function
% begins (a line that starts with "function " after the first line).
lines = regexp(src, '\r?\n', 'split');
k = 2;
while k <= numel(lines) && ~isempty(regexp(lines{k}, '^%', 'once'))
    k = k + 1;
end
helptxt = strjoin(lines(2:k-1), newline);
stop = numel(lines) + 1;
for j = k:numel(lines)
    if ~isempty(regexp(lines{j}, '^function\s', 'once'))
        stop = j;
        break;
    end
end
body = strjoin(lines(k:stop-1), newline);
end

function names = localParsedOptions(body)
% Option names parsed with the idiom find(strcmp('<name>',varargin),1).
% Comment lines are dropped first so that a name quoted in prose does not
% count as parsed.
lines = regexp(body, '\r?\n', 'split');
lines = lines(cellfun(@(l) isempty(regexp(l, '^\s*%', 'once')), lines));
tok = regexp(strjoin(lines, newline), ...
    'find\(strcmpi?\(''(\w+)'',\s*varargin\),\s*1\)', 'tokens');
names = unique(cellfun(@(t) t{1}, tok, 'UniformOutput', false), 'stable');
end

function missing = localMissingFromHelp(names, helptxt)
% A name has a help entry when a comment line starts with "% <name> - " or
% names it first in a comma-separated list ("% a, b - "). Matching a whole
% entry line, not any mention, keeps a passing reference in another
% option's description from counting.
missing = {};
for k = 1:numel(names)
    pat = ['(?m)^%\s*(\w+,\s*)*' regexptranslate('escape', names{k}) ...
        '(,\s*\w+)*\s+-\s'];
    if isempty(regexp(helptxt, pat, 'once'))
        missing{end+1} = names{k}; %#ok<AGROW>
    end
end
end
