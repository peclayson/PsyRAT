classdef TestRelsummaryHelpHeader < PsyRATTestBase
    % G135: the psyrat_relsummary help header must document the argument set
    % of every one of its seven dispatch keys.
    %
    % The function's own errors send a scripted caller to "help
    % psyrat_relsummary". Before G135 the header had argument-set headings for
    % four keys ('sing', 'sing_sserr', 'sing_diff' and 'trt') and none for
    % 'sing_diff_sserr', 'trt_sserr' or 'trt_diff', and it did not say that
    % gcoeff is accepted on the one-facet keys.
    %
    % How the check works. The header is the leading comment block of the
    % file. Inside it, an argument-set heading is a line of the form
    %
    %     % For analysis key 'trt':
    %
    % (several keys may share one heading). The argument lines under a heading
    % run until the next heading or the next top-level header line (one that
    % starts "%" followed directly by a letter, such as "%Optional Input").
    %
    % The arguments each key accepts are NOT typed into this test. They are
    % read from the source: the first "switch relanalysis" block is the
    % argument parse, each "case" of it lists its keys, and each option it
    % reads appears as strcmpi('<name>',varargin). A call to local_parse_nocc
    % adds noccmode and nocc. CI is parsed by every key and is documented
    % once, under "Optional Input", so it is checked there instead. A new
    % option added to a branch's parse therefore fails this test until the
    % header documents it under that key.

    methods (Test)

        function testEveryKeyHasAnArgumentSetHeading(testCase)
            [~, headings] = localHeader(testCase);
            keys = {'sing', 'sing_sserr', 'sing_diff', 'sing_diff_sserr', ...
                'trt', 'trt_sserr', 'trt_diff'};
            for k = 1:numel(keys)
                n = sum(cellfun(@(h) any(strcmp(h.keys, keys{k})), headings));
                testCase.verifyEqual(n, 1, sprintf( ...
                    'key ''%s'' must be named in exactly one argument-set heading', keys{k}));
            end
        end

        function testEachKeysParsedOptionsAreDocumentedUnderIt(testCase)
            % the headings come from the header; the parse from the whole file
            [~, headings, src] = localHeader(testCase);
            parsed = localParsedOptionsByKey(src);
            testCase.assertNotEmpty(parsed, ...
                'could not read the argument parse; the switch moved');
            for p = 1:numel(parsed)
                for k = 1:numel(parsed(p).keys)
                    key = parsed(p).keys{k};
                    hit = cellfun(@(h) any(strcmp(h.keys, key)), headings);
                    if ~any(hit)
                        continue   % reported by the heading test above
                    end
                    body = headings{find(hit, 1)}.body;
                    for o = 1:numel(parsed(p).options)
                        opt = parsed(p).options{o};
                        testCase.verifyNotEmpty(regexp(body, ...
                            ['(^|\n)%\s+' opt '\s+-'], 'once'), sprintf( ...
                            'option %s, parsed for key ''%s'', is not documented under its heading', ...
                            opt, key));
                    end
                end
            end
        end

        function testCommonOptionsAreDocumented(testCase)
            % CI and interactive apply to every key and sit under
            % "Optional Input".
            [hdr, ~] = localHeader(testCase);
            opt = regexp(hdr, '%Optional Input(.*?)(\n%[A-Za-z]|$)', 'tokens', 'once');
            testCase.assertNotEmpty(opt, 'the header has no Optional Input section');
            for name = {'CI', 'interactive'}
                testCase.verifyNotEmpty(regexp(opt{1}, ['(^|\n)%\s+' name{1} '\s+-'], 'once'), ...
                    sprintf('%s is not documented under Optional Input', name{1}));
            end
        end

    end
end

function [hdr, headings, src] = localHeader(testCase)
%Return the leading comment block (hdr) and its argument-set headings, each
%as a struct with .keys (cellstr of the quoted keys) and .body (the text of
%the lines under it), plus the whole source file (src).
src = fileread(fullfile(testCase.projectRoot(), 'subroutines', 'calculation', ...
    'psyrat_relsummary.m'));
lines = regexp(src, '\r?\n', 'split');
% skip the function line, then keep lines while they are comments
last = 1;
for k = 2:numel(lines)
    if startsWith(strtrim(lines{k}), '%')
        last = k;
    else
        break
    end
end
hdrlines = lines(2:last);
hdr = strjoin(hdrlines, newline);

headings = {};
k = 1;
while k <= numel(hdrlines)
    if ~isempty(regexp(hdrlines{k}, '^%\s*For analysis key', 'once'))
        h = struct();
        q = regexp(hdrlines{k}, '''(\w+)''', 'tokens');
        h.keys = cellfun(@(t) t{1}, q, 'UniformOutput', false);
        j = k + 1;
        while j <= numel(hdrlines) && ...
                isempty(regexp(hdrlines{j}, '^%\s*For analysis key', 'once')) && ...
                isempty(regexp(hdrlines{j}, '^%[A-Za-z]', 'once'))
            j = j + 1;
        end
        h.body = strjoin(hdrlines(k + 1:j - 1), newline);
        headings{end + 1} = h; %#ok<AGROW>
        k = j;
    else
        k = k + 1;
    end
end
end

function parsed = localParsedOptionsByKey(src)
%Read the argument parse (the FIRST "switch relanalysis" block, which ends
%where the second one, the compute dispatch, begins). One entry per case:
%.keys (the keys that case lists) and .options (the options it reads, plus
%noccmode and nocc when it calls local_parse_nocc, minus CI).
starts = regexp(src, '\nswitch relanalysis', 'start');
parsed = struct('keys', {}, 'options', {});
if numel(starts) < 2
    return
end
block = src(starts(1):starts(2));
[caseStarts, caseLines] = regexp(block, '\n    case ([^\n]*)', 'start', 'tokens');
caseStarts(end + 1) = numel(block) + 1;
for c = 1:numel(caseLines)
    body = block(caseStarts(c):caseStarts(c + 1) - 1);
    q = regexp(caseLines{c}{1}, '''(\w+)''', 'tokens');
    keys = cellfun(@(t) t{1}, q, 'UniformOutput', false);
    o = regexp(body, 'strcmpi\(''(\w+)'',varargin\)', 'tokens');
    opts = unique(cellfun(@(t) t{1}, o, 'UniformOutput', false));
    if contains(body, 'local_parse_nocc(')
        opts = [opts, {'noccmode', 'nocc'}]; %#ok<AGROW>
    end
    opts = setdiff(opts, {'CI'});
    parsed(end + 1) = struct('keys', {keys}, 'options', {opts}); %#ok<AGROW>
end
end
