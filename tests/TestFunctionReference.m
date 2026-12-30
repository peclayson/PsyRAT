classdef TestFunctionReference < PsyRATTestBase
    % Drift checks that tie the function reference manual
    % (documentation/reference/*.md) to the code it documents.
    %
    % The reference is hand-written prose, so nothing else in the suite can
    % see it go stale when a signature or an option changes. These checks
    % pin the parts of an entry that can be compared with the source
    % mechanically. They do NOT check that a description, a default, or an
    % accepted value is right; that still takes a reader.
    %
    %   * the set of documented functions is exactly the expected roster,
    %     and each one resolves on the MATLAB path;
    %   * every entry has its Description, Usage, Arguments and Value
    %     sections;
    %   * the first line of each Usage block agrees with the function's own
    %     signature line: same function name, same outputs, and the same
    %     leading positional inputs;
    %   * every argument an entry documents is a positional input in the
    %     signature or an option the function reads. Where the function's
    %     option parsing can be read mechanically (addParameter, psyrat_opt,
    %     psyrat_req, a local_opt helper, or strcmp/strcmpi of a quoted
    %     name against varargin) the documented name must be one of the
    %     parsed names; otherwise it must at least be quoted in the
    %     function's code, comments excluded. A documented option that was
    %     renamed or removed fails here;
    %   * for the functions with mechanically readable parsing, every
    %     option the main function parses is documented, so a new option
    %     that was not added to the reference fails here. The functions
    %     this covers are pinned by name (CoveredByOptionCheck).
    %     KNOWN LIMIT (mutation run 2026-11-11): only the main function is
    %     read for this direction, because local functions also parse
    %     internal names. An option the function reads in a LOCAL function
    %     is therefore not covered: removing the noccmode row from the
    %     psyrat_relsummary entry is not caught (noccmode and nocc are read
    %     in a local function there).
    %
    % Entry format this test reads (see documentation/reference/index.md):
    %   ## function_name
    %   ### Description / ### Usage / ### Arguments / ### Value
    %   Usage holds one fenced matlab block whose first line is the call.
    %   Arguments holds a pipe table whose first column is `name` in
    %   backticks, or the single word None.

    properties (Constant)
        % The functions the reference documents (owner ruling 2026-11-11:
        % the functions the README or manual directs users to, plus the
        % summaries/loaders/checks group and the viewers/figures group).
        Roster = { ...
            'psyrat_start', 'psyrat_run', 'psyrat_computevarcomp', ...
            'psyrat_relsummary', 'psyrat_report', ...
            'psyrat_reprocess_gamma_result', ...
            'psyrat_rel_sing', 'psyrat_rel_trt', 'psyrat_cutscore_sing', ...
            'psyrat_cutscore_trt', 'psyrat_diffrel', 'psyrat_diffrel_trt', ...
            'psyrat_rel_dynrel', 'psyrat_draw_column', ...
            'psyrat_dynrel_summary', 'psyrat_splits_summary', ...
            'psyrat_loadfile', 'psyrat_preflight_validate', ...
            'psyrat_checkconv', 'psyrat_default_priors', 'psyrat_defaults', ...
            'psyrat_startview', 'psyrat_relfigures', 'psyrat_dynrelplot', ...
            'psyrat_criterionfigures', 'psyrat_formula_guide', ...
            'psyrat_installdependents', 'psyrat_startgate_cache', ...
            'psyrat_defineversion', 'psyrat_printversions', ...
            'psyrat_estimation_engines_available'}
        RequiredSections = {'Description', 'Usage', 'Arguments', 'Value'}
        % The functions whose main-function option parsing localParsedOptions
        % can read. Pinned as a set, not a count, so one cannot drop out
        % unnoticed when another is added. The roster functions absent from
        % this list take no options, take positional inputs only, or parse
        % their options through another function.
        CoveredByOptionCheck = { ...
            'psyrat_computevarcomp', 'psyrat_criterionfigures', ...
            'psyrat_cutscore_sing', 'psyrat_cutscore_trt', ...
            'psyrat_diffrel', 'psyrat_diffrel_trt', 'psyrat_dynrel_summary', ...
            'psyrat_dynrelplot', 'psyrat_formula_guide', ...
            'psyrat_installdependents', ...
            'psyrat_loadfile', 'psyrat_rel_dynrel', 'psyrat_rel_sing', ...
            'psyrat_rel_trt', 'psyrat_relfigures', 'psyrat_relsummary', ...
            'psyrat_report', 'psyrat_run', 'psyrat_splits_summary', ...
            'psyrat_startview'}
    end

    properties (Access = private)
        Entries   % struct array: name, file, sections (containers.Map)
    end

    methods (TestMethodSetup)
        function readReference(testCase)
            refdir = fullfile(testCase.projectRoot(), 'documentation', 'reference');
            testCase.assertTrue(isfolder(refdir), ...
                'documentation/reference/ is missing');
            d = dir(fullfile(refdir, '*.md'));
            testCase.assertNotEmpty(d, 'documentation/reference/ holds no .md files');
            entries = struct('name', {}, 'file', {}, 'sections', {});
            for k = 1:numel(d)
                if strcmp(d(k).name, 'index.md')
                    continue   % front matter: headings there are not entries
                end
                % release/build_manual_pdf.sh --reference builds index.md and
                % the files named NN_*.md and nothing else. A file under any
                % other name would be tested here and left out of the PDF.
                testCase.assertNotEmpty(regexp(d(k).name, '^\d\d_.*\.md$', 'once'), ...
                    sprintf(['documentation/reference/%s would not be built into ' ...
                    'the PDF; name it NN_<slug>.md'], d(k).name));
                f = fullfile(d(k).folder, d(k).name);
                entries = [entries, localParseEntries(f)]; %#ok<AGROW>
            end
            testCase.Entries = entries;
        end
    end

    methods (Test)

        function testRosterMatchesExactly(testCase)
            names = {testCase.Entries.name};
            testCase.verifyEqual(numel(unique(names)), numel(names), ...
                'a function is documented more than once');
            testCase.verifyEmpty(setdiff(testCase.Roster, names), ...
                'functions on the roster with no reference entry');
            testCase.verifyEmpty(setdiff(names, testCase.Roster), ...
                'reference entries for functions not on the roster');
        end

        function testEveryDocumentedFunctionResolves(testCase)
            for k = 1:numel(testCase.Entries)
                name = testCase.Entries(k).name;
                testCase.verifyNotEmpty(which(name), ...
                    sprintf('%s is documented but not on the path', name));
            end
        end

        function testEveryEntryHasItsSections(testCase)
            for k = 1:numel(testCase.Entries)
                e = testCase.Entries(k);
                for s = 1:numel(testCase.RequiredSections)
                    sec = testCase.RequiredSections{s};
                    testCase.verifyTrue(isKey(e.sections, sec) && ...
                        ~isempty(strtrim(e.sections(sec))), ...
                        sprintf('%s has no %s section', e.name, sec));
                end
            end
        end

        function testUsageAgreesWithTheSignature(testCase)
            for k = 1:numel(testCase.Entries)
                e = testCase.Entries(k);
                if ~isKey(e.sections, 'Usage') || isempty(which(e.name))
                    continue   % reported by the tests above
                end
                sig = localSignature(which(e.name));
                use = localFirstUsageCall(e.sections('Usage'));
                testCase.verifyNotEmpty(use.name, ...
                    sprintf('%s: no call found on the first Usage line', e.name));
                testCase.verifyEqual(use.name, sig.name, ...
                    sprintf('%s: Usage calls a different function', e.name));
                % varargout has no fixed output list to compare.
                if ~any(strcmp(sig.outputs, 'varargout'))
                    testCase.verifyEqual(use.outputs, sig.outputs, ...
                        sprintf('%s: Usage outputs differ from the signature', e.name));
                end
                % Leading positional inputs (everything before varargin)
                % must open the Usage call, in order.
                pos = sig.inputs(~strcmp(sig.inputs, 'varargin'));
                n = numel(pos);
                testCase.verifyGreaterThanOrEqual(numel(use.inputs), n, ...
                    sprintf('%s: Usage omits a positional input', e.name));
                if n > 0 && numel(use.inputs) >= n
                    testCase.verifyEqual(reshape(use.inputs(1:n), 1, []), ...
                        reshape(pos, 1, []), ...
                        sprintf('%s: Usage positional inputs differ from the signature', e.name));
                end
            end
        end

        function testEveryDocumentedArgumentExistsInTheSource(testCase)
            for k = 1:numel(testCase.Entries)
                e = testCase.Entries(k);
                if ~isKey(e.sections, 'Arguments') || isempty(which(e.name))
                    continue
                end
                % Comment lines are dropped first: a help block that still
                % shows a renamed option must not count as the option
                % existing.
                src = regexprep(fileread(which(e.name)), '^\s*%[^\n]*', '', 'lineanchors');
                sig = localSignature(which(e.name));
                % Whole file here: a function may read some options in a
                % local function (psyrat_relsummary reads noccmode there).
                parsed = localParsedOptions(which(e.name), false);
                args = localArgumentNames(e.sections('Arguments'));
                for a = 1:numel(args)
                    arg = args{a};
                    % psyrat_findprefsdata reads 'psyrat_prefs' and
                    % 'psyrat_data' for the functions that call it, so
                    % those two names are quoted there, not in the caller.
                    viaprefs = contains(src, 'psyrat_findprefsdata(') && ...
                        any(strcmp(arg, {'psyrat_prefs', 'psyrat_data'}));
                    if isempty(parsed)
                        % No readable idiom (for example a switch on the
                        % lowercased key): fall back to a quoted mention
                        % in the code, without regard to case.
                        inoptions = contains(lower(src), ['''' lower(arg) '''']);
                    else
                        inoptions = any(strcmp(parsed, arg));
                    end
                    known = any(strcmp(sig.inputs, arg)) || viaprefs || inoptions;
                    testCase.verifyTrue(known, sprintf( ...
                        '%s documents argument %s, which its source never names', ...
                        e.name, arg));
                end
            end
        end

        function testEveryRelativeLinkResolves(testCase)
            % Same rule TestDocumentationIntegrity applies to the manual:
            % a link to a file that does not ship is a dead link.
            refdir = fullfile(testCase.projectRoot(), 'documentation', 'reference');
            d = dir(fullfile(refdir, '*.md'));
            for k = 1:numel(d)
                f = fullfile(d(k).folder, d(k).name);
                raw = regexp(fileread(f), '!?\[[^\]]*\]\(([^)\s]+)\)', 'tokens');
                for t = 1:numel(raw)
                    target = raw{t}{1};
                    if startsWith(target, 'http://') || startsWith(target, 'https://') ...
                            || startsWith(target, 'mailto:') || startsWith(target, '#')
                        continue
                    end
                    target = regexprep(target, '#.*$', '');
                    resolved = fullfile(refdir, target);
                    testCase.verifyTrue(isfile(resolved) || isfolder(resolved), ...
                        sprintf('%s links to missing target: %s', f, target));
                end
            end
        end

        function testNoVersionLiteralInTheSource(testCase)
            % The build prints the version on the title page from
            % psyrat_defineversion. A literal typed into an entry would go
            % stale at the next version bump with nothing to catch it.
            ver = psyrat_defineversion;
            refdir = fullfile(testCase.projectRoot(), 'documentation', 'reference');
            d = dir(fullfile(refdir, '*.md'));
            for k = 1:numel(d)
                f = fullfile(d(k).folder, d(k).name);
                testCase.verifyFalse(contains(fileread(f), ver), sprintf( ...
                    '%s repeats the version literal %s', f, ver));
            end
        end

        function testOnlyTheGeneratedReferencePdfMayExist(testCase)
            % release/verify_export.sh check 2 exempts exactly
            % documentation/reference/psyrat_reference.pdf; any other PDF in
            % this folder would fail the export.
            refdir = fullfile(testCase.projectRoot(), 'documentation', 'reference');
            d = dir(fullfile(refdir, '**', '*.pdf'));
            for i = 1:numel(d)
                % Name AND folder: check 2 exempts the one exact path, so a
                % copy in a subfolder fails the export too.
                testCase.verifyTrue(strcmp(d(i).name, 'psyrat_reference.pdf') && ...
                    strcmp(d(i).folder, refdir), sprintf( ...
                    'unexpected PDF under documentation/reference/: %s', ...
                    fullfile(d(i).folder, d(i).name)));
            end
        end

        function testEveryParsedOptionIsDocumented(testCase)
            covered = {};
            for k = 1:numel(testCase.Entries)
                e = testCase.Entries(k);
                if ~isKey(e.sections, 'Arguments') || isempty(which(e.name))
                    continue
                end
                parsed = localParsedOptions(which(e.name), true);
                if isempty(parsed)
                    continue   % parsing idiom not machine-readable
                end
                covered{end+1} = e.name; %#ok<AGROW>
                args = localArgumentNames(e.sections('Arguments'));
                missing = setdiff(parsed, args);
                testCase.verifyEmpty(missing, sprintf( ...
                    '%s parses option(s) the reference does not document: %s', ...
                    e.name, strjoin(missing, ', ')));
            end
            % Positive control: a pattern that stopped matching would make
            % this test pass on nothing, so the covered set is pinned.
            testCase.verifyEqual(sort(covered), sort(testCase.CoveredByOptionCheck), ...
                'the set of functions with machine-readable option parsing changed');
        end

    end
end

function entries = localParseEntries(f)
%Split one reference file into entries (## name) and sections (### title).
lines = regexp(fileread(f), '\r?\n', 'split');
entries = struct('name', {}, 'file', {}, 'sections', {});
cur = 0; sec = ''; infence = false;
for i = 1:numel(lines)
    ln = lines{i};
    if startsWith(strtrim(ln), '```')
        infence = ~infence;
    end
    if ~infence
        h2 = regexp(ln, '^##\s+(\S+)\s*$', 'tokens', 'once');
        h3 = regexp(ln, '^###\s+(.+?)\s*$', 'tokens', 'once');
        if ~isempty(h2)
            cur = numel(entries) + 1;
            entries(cur).name = h2{1};
            entries(cur).file = f;
            entries(cur).sections = containers.Map('KeyType', 'char', 'ValueType', 'char');
            sec = '';
            continue
        elseif ~isempty(h3) && cur > 0
            sec = h3{1};
            entries(cur).sections(sec) = '';
            continue
        elseif ~isempty(regexp(ln, '^#\s', 'once'))
            cur = 0; sec = '';   % a new H1 closes the current entry
            continue
        end
    end
    if cur > 0 && ~isempty(sec)
        entries(cur).sections(sec) = [entries(cur).sections(sec), ln, newline];
    end
end
end

function sig = localSignature(file)
%Outputs, name and inputs from the file's first function line.
txt = fileread(file);
line = regexp(txt, '^[ \t]*function\s+([^\n\r%]*)', 'tokens', 'once', 'lineanchors');
sig = localParseCall(line{1});
end

function use = localFirstUsageCall(usage)
%The call on the first code line of the Usage section's fenced block.
use = struct('outputs', {{}}, 'name', '', 'inputs', {{}});
lines = regexp(usage, '\r?\n', 'split');
infence = false; call = '';
for i = 1:numel(lines)
    ln = strtrim(lines{i});
    if startsWith(ln, '```')
        if infence; break; end
        infence = true; continue
    end
    if infence && ~isempty(ln)
        call = ln; break
    end
end
if ~isempty(call)
    use = localParseCall(call);
end
end

function c = localParseCall(txt)
%Split 'outs = name(ins)' into its three parts. Each part is optional except
% the name, and the pieces are taken one at a time because MATLAB omits an
% optional regexp token that takes no part in the match.
c = struct('outputs', {{}}, 'name', '', 'inputs', {{}});
txt = strtrim(regexprep(txt, ';\s*$', ''));
% An '=' before the first '(' separates the outputs from the call; one after
% it would belong to an argument.
paren = find(txt == '(', 1);
eq = find(txt == '=', 1);
if ~isempty(eq) && (isempty(paren) || eq < paren)
    c.outputs = localSplitList(txt(1:eq-1));
    txt = strtrim(txt(eq+1:end));
end
name = regexp(txt, '^(\w+)', 'tokens', 'once');
if isempty(name); return; end
c.name = name{1};
ins = regexp(txt, '^\w+\s*\((.*?)\)?\s*(?:\.\.\.)?$', 'tokens', 'once');
if ~isempty(ins)
    c.inputs = localSplitList(ins{1});
end
end

function parts = localSplitList(s)
%Split '[a, b]' or 'a,b' into {'a','b'}; drops ~ and trailing '...'.
if isempty(s); parts = {}; return; end
s = regexprep(s, '[\[\]]', '');
s = regexprep(s, '\.\.\.', '');
parts = strtrim(regexp(s, '[,\s]+', 'split'));
parts = parts(~cellfun(@isempty, parts));
end

function names = localArgumentNames(argsection)
%Backticked names in the first column of the Arguments pipe table.
% A cell may list aliases: `diffrescor` / `diffwpcov`, or `dim1col`, `dim2col`.
names = {};
lines = regexp(argsection, '\r?\n', 'split');
for i = 1:numel(lines)
    ln = strtrim(lines{i});
    if ~startsWith(ln, '|'); continue; end
    cells = regexp(ln, '\|', 'split');
    if numel(cells) < 3; continue; end
    first = cells{2};
    tok = regexp(first, '`([^`]+)`', 'tokens');
    for t = 1:numel(tok)
        names{end+1} = strtrim(tok{t}{1}); %#ok<AGROW>
    end
end
names = unique(names);
end

function names = localParsedOptions(file, mainonly)
%Option names the function parses, where the idiom is mechanical. With
% mainonly true only the main function is read; otherwise the whole file.
% Comment lines are dropped so commented-out parsing is not counted.
txt = regexprep(fileread(file), '^\s*%[^\n]*', '', 'lineanchors');
% Keep only the main function: text before the second function line.
% (?=\s), not \b: MATLAB's regexp reads \b as a backspace character.
starts = regexp(txt, '^\s*function(?=\s)', 'lineanchors');
if mainonly && numel(starts) >= 2
    txt = txt(1:starts(2)-1);
end
pats = { ...
    'addParameter\(p,\s*''(\w+)''', ...
    'psyrat_(?:opt|req)\(varargin,\s*''(\w+)''', ...
    'local_\w*opt\w*\(varargin,\s*''(\w+)''', ...
    'strcmpi?\(\s*''(\w+)''\s*,\s*varargin', ...
    'strcmpi?\(\s*varargin\{\s*[1-9]\d*\s*\}\s*,\s*''(\w+)''\s*\)', ...
    'strcmpi?\(char\(varargin\{i\}\),\s*''(\w+)''', ...
    'psyrat_getreq\(varargin,\s*''(\w+)'''};
names = {};
for p = 1:numel(pats)
    tok = regexp(txt, pats{p}, 'tokens');
    names = [names, cellfun(@(c) c{1}, tok, 'UniformOutput', false)]; %#ok<AGROW>
end
names = unique(names);
end
