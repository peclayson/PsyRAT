classdef TestAnalysisKeyMap < PsyRATTestBase
    % G135 (function-and-pin part) and the map G135 relies on.
    %
    % psyrat_analysis_key returns the psyrat_relsummary dispatch key for a
    % stored rel.analysis label. Before it existed, the label-to-key map was
    % written out by hand at five code sites, with no function returning it.
    % Those five copies are deliberately NOT consolidated yet (owner ruling:
    % leave them until a change touches them). This class does two things:
    %
    %   1. Pins the function itself: the seven labels that have a
    %      psyrat_relsummary route, the default for a missing label, and the
    %      empty key for every other label the engine writes, cross-checked
    %      against psyrat_analysis_family.
    %
    %   2. Pins each hand-written copy against the function, as a TEXT WELD in
    %      the form of TestStartprocPreflightAgreement. For each site a
    %      regular expression pulls the (label, key) pairs out of the source,
    %      the test checks that the expected NUMBER of pairs was found (so a
    %      pattern that silently matches nothing cannot pass), and then checks
    %      every pair against psyrat_analysis_key. If a copy is edited so that
    %      it disagrees with the function, or its text moves so the pattern no
    %      longer finds it, this class fails and the copy has to be
    %      re-derived.
    %
    % What the weld does NOT see: a fallback arm with no label in it (an
    % "otherwise" or "else"). Those arms send every remaining label to one
    % key, and are listed per site in the comments below.

    methods (Test)

        %---- 1. the function ------------------------------------------------

        function testTheSevenRoutedLabels(testCase)
            expected = { ...
                'ic',               'sing'; ...
                'ic_sserrvar',      'sing_sserr'; ...
                'ic_diff',          'sing_diff'; ...
                'ic_diff_sserrvar', 'sing_diff_sserr'; ...
                'trt',              'trt'; ...
                'trt_sserrvar',     'trt_sserr'; ...
                'trt_diff',         'trt_diff'};
            for k = 1:size(expected, 1)
                testCase.verifyEqual(psyrat_analysis_key(expected{k, 1}), expected{k, 2}, ...
                    sprintf('label %s', expected{k, 1}));
                % a string scalar is accepted the same way as a char vector
                testCase.verifyEqual(psyrat_analysis_key(string(expected{k, 1})), ...
                    expected{k, 2}, sprintf('string label %s', expected{k, 1}));
            end
        end

        function testMissingOrEmptyLabelIsTheOneFacetDefault(testCase)
            % the same default psyrat_analysis_family and the viewers use
            testCase.verifyEqual(psyrat_analysis_key(), 'sing');
            testCase.verifyEqual(psyrat_analysis_key(''), 'sing');
            testCase.verifyEqual(psyrat_analysis_key([]), 'sing');
        end

        function testUnrecognizedLabelHasNoKey(testCase)
            testCase.verifyEqual(psyrat_analysis_key('ic_notarealvariant'), '');
            % the match is exact: the engine writes lower case only
            testCase.verifyEqual(psyrat_analysis_key('IC'), '');
        end

        function testKeyAgreesWithFamilyOnEveryEngineLabel(testCase)
            % Every label an engine source file writes (found by scanning the
            % source, so a label added later is picked up here) must have a
            % key exactly when its family is 'sing' or 'trt', the two families
            % psyrat_relsummary summarizes. A new label therefore fails this
            % test until someone decides its key.
            labels = localEngineLabels(testCase.projectRoot());
            testCase.assertGreaterThanOrEqual(numel(labels), 26, ...
                'the label scan found fewer labels than the engine writes today');
            for k = 1:numel(labels)
                fam = psyrat_analysis_family(labels{k});
                testCase.verifyNotEmpty(fam, sprintf( ...
                    'engine label %s has no family in psyrat_analysis_family', labels{k}));
                key = psyrat_analysis_key(labels{k});
                if any(strcmp(fam, {'sing', 'trt'}))
                    testCase.verifyNotEmpty(key, sprintf( ...
                        'label %s (family %s) has no relsummary key', labels{k}, fam));
                    % the key's own prefix is its family name
                    testCase.verifyTrue(startsWith(key, fam), sprintf( ...
                        'label %s maps to key %s outside its family %s', labels{k}, key, fam));
                else
                    testCase.verifyEmpty(key, sprintf( ...
                        'label %s (family %s) must have no relsummary key', labels{k}, fam));
                end
            end
        end

        %---- 2. the five hand-written copies -----------------------------

        function testStartviewSingCopyAgrees(testCase)
            % psyrat_startview_sing (in psyrat_svh): an if/elseif chain that
            % assigns analysis_type. Four labeled arms. The first arm also
            % sends a result with no label to 'sing', which agrees with the
            % function's default. A label outside the four leaves
            % analysis_type unassigned (no fallback arm).
            localVerifySite(testCase, ...
                fullfile('subroutines', 'guis', 'psyrat_startview_sing.m'), ...
                'rel\.analysis,''(\w+)''\)+\s*analysis_type\s*=\s*''(\w+)'';', ...
                {'ic', 'ic_sserrvar', 'ic_diff_sserrvar', 'ic_diff'});
        end

        function testStartviewTrtCopyAgrees(testCase)
            % psyrat_startview_trt: one labeled arm (trt_diff). Fallback
            % (else) arm: every other label goes to relfig_analysis 'trt',
            % including trt_sserrvar, which psyrat_relfigures then sends to
            % the 'trt_sserr' key itself (the copy pinned in the next test).
            % relfig_analysis is a figure-layer argument, not the relsummary
            % key, for that one label.
            localVerifySite(testCase, ...
                fullfile('subroutines', 'guis', 'psyrat_startview_trt.m'), ...
                'rel\.analysis,''(\w+)''\)\s*relfig_analysis\s*=\s*''(\w+)'';', ...
                {'trt_diff'});
        end

        function testRelfiguresCopyAgrees(testCase)
            % psyrat_relfigures: one labeled arm, trt_sserrvar sent to the
            % 'trt_sserr' key. Fallback (else) arm: the 'trt' key.
            localVerifySite(testCase, ...
                fullfile('subroutines', 'plotting', 'psyrat_relfigures.m'), ...
                ['rel\.analysis,''(\w+)''\)\s*\[psyrat_data, relerr\] = ' ...
                'psyrat_relsummary\(''psyrat_data'',psyrat_data,\.\.\.\s*' ...
                '''analysis'',''(\w+)'''], ...
                {'trt_sserrvar'});
        end

        function testCriterionfiguresCopyAgrees(testCase)
            % psyrat_criterionfigures (local_build_relsummary): a switch with
            % three labeled cases on the 'sing' route, and one labeled arm
            % (trt_diff) on the 'trt' route. Fallback arms: 'otherwise' on the
            % sing route sends every other label to 'sing' (that includes
            % ic_diff_sserrvar, which the function maps to 'sing_diff_sserr'.
            % That disagreement is not pinned here: psyrat_criterionfigures
            % refuses the subject-level and difference designs before it
            % reaches local_build_relsummary, so the arm is not reached),
            % and 'else' on the trt route sends every other label to 'trt'.
            file = fullfile('subroutines', 'plotting', 'psyrat_criterionfigures.m');
            localVerifySite(testCase, file, ...
                'case ''(\w+)''\s*rel_analysis\s*=\s*''(\w+)'';', ...
                {'ic', 'ic_diff', 'ic_sserrvar'});
            localVerifySite(testCase, file, ...
                ['rel\.analysis,''(\w+)''\)\s*if ~isfield\(psyrat_prefs\.view,' ...
                '''diffgcoeff''\)[^\[]*\[psyrat_data, relerr\] = ' ...
                'psyrat_relsummary\(''psyrat_data'',psyrat_data,\.\.\.\s*' ...
                '''analysis'',''(\w+)'''], ...
                {'trt_diff'});
        end

        function testWorkflowRunsCopyAgrees(testCase)
            % psyrat_workflow_runs (sweep harness): a switch with all seven
            % labels, one of which carries a comment block between the case
            % and its run. Fallback: 'otherwise' gives the key 'unknown',
            % which the workflow sweep records as an unsupported analysis.
            localVerifySite(testCase, ...
                fullfile('subroutines', 'filefunctions', 'psyrat_workflow_runs.m'), ...
                ['case ''(\w+)''\s*(?:%[^\n]*\n\s*)*runs\{end\+1\} = ' ...
                'struct\(''analysis'', ''(\w+)'''], ...
                {'ic', 'ic_sserrvar', 'ic_diff', 'ic_diff_sserrvar', ...
                'trt', 'trt_sserrvar', 'trt_diff'});
        end

    end
end

function localVerifySite(testCase, relfile, pattern, expectedLabels)
%Pull (label, key) pairs out of one source file with a regular expression and
%check them against psyrat_analysis_key.
%
%  relfile        - the site, relative to the project root
%  pattern        - a regexp with two tokens: (1) the stored label and (2) the
%                   key that site assigns for it
%  expectedLabels - the labels the site is known to map. The test requires
%                   that exactly these are found, so the weld cannot pass by
%                   matching nothing, and an added or removed arm is noticed.
src = fileread(fullfile(testCase.projectRoot(), relfile));
tok = regexp(src, pattern, 'tokens');
found = cellfun(@(t) t{1}, tok, 'UniformOutput', false);
testCase.verifyEqual(sort(found(:)), sort(expectedLabels(:)), sprintf( ...
    ['%s: the mapping text no longer matches the pinned pattern (found ' ...
    'labels: %s). Re-derive this copy against psyrat_analysis_key.'], ...
    relfile, strjoin(found, ', ')));
for k = 1:numel(tok)
    label = tok{k}{1};
    key = tok{k}{2};
    testCase.verifyEqual(key, psyrat_analysis_key(label), sprintf( ...
        '%s maps stored label %s to key %s; psyrat_analysis_key gives %s', ...
        relfile, label, key, psyrat_analysis_key(label)));
end
end

function labels = localEngineLabels(root)
%Every literal assigned to REL.analysis anywhere under subroutines/. This is
%how the engine stamps a result's design, so it is the set of labels a real
%stored result can carry.
files = dir(fullfile(root, 'subroutines', '**', '*.m'));
labels = {};
for k = 1:numel(files)
    src = fileread(fullfile(files(k).folder, files(k).name));
    tok = regexp(src, 'REL\.analysis\s*=\s*''(\w+)''', 'tokens');
    for j = 1:numel(tok)
        labels{end+1} = tok{j}{1}; %#ok<AGROW>
    end
end
labels = unique(labels);
end
