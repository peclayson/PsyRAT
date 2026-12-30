classdef TestDocumentationIntegrity < PsyRATTestBase
    % Structural checks on the shipped documentation, chiefly the user
    % manual (documentation/manual/).
    %
    % The manual is prose, so the numeric suites cannot see it rot. These
    % checks pin the failure modes that killed the legacy manual and the
    % ones the release gate cares about, and they are written to pass both
    % on a development checkout and on a staged release export (they touch
    % only files that ship):
    %
    %   * every relative link in every chapter resolves;
    %   * every referenced image exists and every image in images/ is
    %     referenced somewhere (no orphans silently bloating releases);
    %   * the PsyRAT version literal appears exactly once, in index.md, and
    %     matches psyrat_defineversion (the legacy manual carried five
    %     contradictory version claims; this makes that impossible);
    %   * every "The current version is `X`" sentence in README.md (or the
    %     older "current release" wording) carries psyrat_defineversion's
    %     value (mirrors release/verify_export.sh check 7);
    %   * no chapter references a withheld internal document, the private
    %     dev repository, or a local-only donotsync path (mirrors
    %     release/verify_export.sh checks 5 and 8, which cannot run until
    %     export time; this catches the same defects at unit-test time);
    %   * no shipped user-facing document (README, CHANGELOG,
    %     documentation/**) sends the reader to a path .gitattributes
    %     export-ignores, so the release cannot ship an instruction naming a
    %     file it omits (G61);
    %   * no PDF lives under documentation/manual/ except the one generated
    %     manual PDF the release gate exempts;
    %   * every value the tutorial chapters print is still the value
    %     ev_chapter_map.md says was substituted into that chapter;
    %   * a recovery test that runs only on request is not listed as coverage;
    %   * the newest change log section states the one CmdStan version that
    %     PsyRAT accepts;
    %   * the sections on the Gaussian difference of differences say what
    %     PsyRAT withholds there;
    %   * the stricter fit check of gamma analyses 15 and 16 is described with
    %     the program's own numbers, and the general rules name the exception;
    %   * no passage says that an older CmdStan stops an automatic run.

    properties (Access = private)
        ManualDir
        ChapterFiles   % cellstr of manual/*.md full paths
    end

    methods (TestMethodSetup)
        function locateManual(testCase)
            testCase.ManualDir = fullfile(testCase.projectRoot(), ...
                'documentation', 'manual');
            testCase.assertTrue(isfolder(testCase.ManualDir), ...
                'documentation/manual/ is missing');
            d = dir(fullfile(testCase.ManualDir, '*.md'));
            testCase.ChapterFiles = fullfile({d.folder}, {d.name});
            testCase.assertTrue(any(strcmp({d.name}, 'index.md')), ...
                'documentation/manual/index.md is missing');
        end
    end

    methods (Test)

        function testEveryRelativeLinkResolves(testCase)
            for k = 1:numel(testCase.ChapterFiles)
                f = testCase.ChapterFiles{k};
                targets = localLinkTargets(fileread(f));
                for t = 1:numel(targets)
                    target = targets{t};
                    resolved = fullfile(fileparts(f), target);
                    testCase.verifyTrue(isfile(resolved) || isfolder(resolved), ...
                        sprintf('%s links to missing target: %s', f, target));
                end
            end
        end

        function testEveryImageIsReferencedAndEveryReferenceResolves(testCase)
            imgdir = fullfile(testCase.ManualDir, 'images');
            refs = {};
            for k = 1:numel(testCase.ChapterFiles)
                targets = localLinkTargets(fileread(testCase.ChapterFiles{k}));
                isimg = startsWith(targets, ['images' '/']);
                refs = [refs, targets(isimg)]; %#ok<AGROW>
            end
            refs = unique(refs);

            % every reference resolves (already covered by the link test, but
            % re-checked here so an image failure names the image check)
            for r = 1:numel(refs)
                testCase.verifyTrue(isfile(fullfile(testCase.ManualDir, refs{r})), ...
                    sprintf('referenced image missing: %s', refs{r}));
            end

            % every committed image is referenced by some chapter
            if isfolder(imgdir)
                d = dir(imgdir);
                d = d(~[d.isdir]);
                for i = 1:numel(d)
                    rel = ['images' '/' d(i).name];
                    testCase.verifyTrue(any(strcmp(refs, rel)), ...
                        sprintf('orphan image (committed but never referenced): %s', rel));
                end
            end
        end

        function testVersionLiteralIsSingleSourcedAndCurrent(testCase)
            % psyrat_defineversion.m is the version's single source of truth;
            % read it the same way release/verify_export.sh check 7 does.
            vsrc = fileread(fullfile(testCase.projectRoot(), 'subroutines', ...
                'filefunctions', 'psyrat_defineversion.m'));
            tok = regexp(vsrc, 'psyratver = ''([^'']+)''', 'tokens', 'once');
            testCase.assertNotEmpty(tok, ...
                'could not read psyratver from psyrat_defineversion.m');
            ver = tok{1};

            idx = fileread(fullfile(testCase.ManualDir, 'index.md'));
            testCase.verifyTrue(contains(idx, ...
                sprintf('documents PsyRAT %s', ver)), sprintf( ...
                'index.md does not state "documents PsyRAT %s"', ver));

            % The literal appears nowhere else in the manual: every other
            % mention must say "the current version" or point at the banner.
            for k = 1:numel(testCase.ChapterFiles)
                [~, base, ext] = fileparts(testCase.ChapterFiles{k});
                if strcmp([base ext], 'index.md')
                    continue
                end
                testCase.verifyFalse( ...
                    contains(fileread(testCase.ChapterFiles{k}), ver), sprintf( ...
                    '%s repeats the version literal %s; only index.md may', ...
                    testCase.ChapterFiles{k}, ver));
            end
        end

        function testReadmeVersionLiteralMatchesDefineversion(testCase)
            % README.md states the version in prose, as the sentence
            % "The current version is `X`.", and those sentences are bumped
            % by hand. The 0.1.0-beta literals outlived the version bump
            % because no gate checked the README's version (queue item 6);
            % this pins every such sentence to psyrat_defineversion, as
            % release/verify_export.sh check 7 does at export time. The
            % older wording "The current release is `X`" (README.md:7 before
            % item 6) is matched too, so a partial reversion cannot hide a
            % stale literal.
            vsrc = fileread(fullfile(testCase.projectRoot(), 'subroutines', ...
                'filefunctions', 'psyrat_defineversion.m'));
            tok = regexp(vsrc, 'psyratver = ''([^'']+)''', 'tokens', 'once');
            testCase.assertNotEmpty(tok, ...
                'could not read psyratver from psyrat_defineversion.m');
            ver = tok{1};

            % Whitespace is flattened so a hard-wrapped sentence is found.
            readme = regexprep(fileread(fullfile(testCase.projectRoot(), ...
                'README.md')), '\s+', ' ');
            % (?:...) does not capture, so each token is the literal alone.
            found = regexp(readme, ...
                '[Tt]he current (?:version|release) is `([^`]+)`', 'tokens');

            % Positive control: with the sentence reworded away this test
            % would otherwise pass vacuously. Update this pin and check 7
            % together if the README's wording changes.
            testCase.verifyNotEmpty(found, ...
                'README.md no longer contains "The current version is `X`"');
            for k = 1:numel(found)
                testCase.verifyEqual(found{k}{1}, ver, sprintf( ...
                    'README.md states the current version as `%s` but psyrat_defineversion returns %s', ...
                    found{k}{1}, ver));
            end
        end

        function testNoChapterReferencesWithheldOrPrivateMaterial(testCase)
            % Mirrors verify_export.sh: check 8's withheld-document pattern,
            % check 5's private-repo slug, plus the local-only donotsync
            % paths (papers_donotsync/, example_set_donotsync/) that exist
            % only on the development machine.
            forbidden = { ...
                'gamma_locationscale_rollout.md', ...
                'gamma_scale_submodel_decision.md', ...
                'gamma_chisquare_remaining_models.md', ...
                'sigma_i_call_site_census.md', ...
                'modular_cut_copula_workflow.md', ...
                'splits_observed_design_formulas.md', ...
                'UserManual.pdf', ...
                'PSYRAT_AUDIT_FINDINGS', 'PSYRAT_CODEX_TODOS', ...
                'SCIENTIFIC_FORMULA_AUDIT', 'SCIENTIFIC_FORMULA_TRACEABILITY', ...
                'HANDOFF.md', 'GUI_QUEUE', 'MANUAL_PRODUCTION', ...
                ... % Assembled from parts on purpose (G67): verify_export.sh
                ... % check 5 greps the whole staged tree for this slug and hard
                ... % fails on any hit, so the guard that keeps it out of the
                ... % manual must not itself put the literal into a shipped file.
                ['peclayson/' 'PsyRAT_' 'test'], ...
                ... % The two local-only evidence trees check 8 also covers
                ... % (queue item 22), assembled from parts for the same
                ... % reason: check 8 counts every shipped file that names them.
                ['audit' '/'], ['audit 2' '/'], ...
                'donotsync'};
            for k = 1:numel(testCase.ChapterFiles)
                txt = fileread(testCase.ChapterFiles{k});
                for w = 1:numel(forbidden)
                    testCase.verifyFalse(contains(txt, forbidden{w}), sprintf( ...
                        '%s references withheld/private material: %s', ...
                        testCase.ChapterFiles{k}, forbidden{w}));
                end
            end
        end

        function testNoShippedDocReferencesAnExportIgnoredPath(testCase)
            % A shipped, user-facing document must not send the reader to a
            % file the release does not contain. G61 was exactly that: every
            % worked example in documentation/scripted_use.md ran on
            % test_data/testdata.csv, which .gitattributes export-ignores, so
            % the tarball carried a scripting guide pointing at a file it
            % omitted. Nothing caught it, because the checks above scope
            % themselves to documentation/manual/ and this file is not in it.
            %
            % SCOPE, and why it is not wider. verify_export.sh checks 6 and 8
            % already WARN on tracker and withheld-document names in source
            % and test files, and that
            % backlog (mostly .m source comments citing dev documents) is
            % owner-ruled not a block. This check covers only prose a reader
            % is told to follow -- README, CHANGELOG, and documentation/**.
            % A stale source comment misleads a developer reading the source;
            % a stale instruction in the manual misleads every user.
            %
            % The forbidden set is DERIVED from .gitattributes at run time
            % rather than hand-listed, so it cannot go stale when an entry is
            % added there, and so this file introduces no forbidden literal of
            % its own (the G67 trap: a guard that names what it forbids
            % becomes what it catches).
            root = testCase.projectRoot();
            attrfile = fullfile(root, '.gitattributes');
            % The manifest export-ignores ITSELF (its first entry), so the
            % release package holds a copy of its entries, without the
            % comments. A development checkout reads the manifest itself and
            % requires the copy to be equal, so the copy cannot go stale.
            entrycopy = fullfile(root, 'tests', 'fixtures', ...
                'development_checkout', 'export_ignored_paths.txt');
            testCase.assertTrue(isfile(entrycopy), ['missing ' entrycopy]);
            if isfile(attrfile)
                testCase.verifyEqual(localManifestEntries(entrycopy), ...
                    localManifestEntries(attrfile), ...
                    'export_ignored_paths.txt differs from .gitattributes');
            else
                attrfile = entrycopy;
            end

            % Keep only entries that name a concrete FILE. Directory entries
            % ('release', 'artifacts') and dotfiles ('.claude') would reduce
            % to common words, and globs ('documentation/*.pdf') have no one
            % basename. Classified syntactically, not with isfolder, because
            % this must also pass on a staged export where those directories
            % have already been stripped.
            lines = regexp(fileread(attrfile), '\r?\n', 'split');
            forbidden = {};   % basenames to search FOR
            ignored   = {};   % every ignored entry, to exclude docs that are
                              % themselves dev-only (a withheld document may
                              % freely cite other withheld documents)
            for k = 1:numel(lines)
                % No \b here: MATLAB's regexp reads \b as a backspace, not a
                % word boundary, so a \b-anchored pattern silently matches
                % nothing. The positive control below is what caught that.
                if startsWith(strtrim(lines{k}), '#'); continue; end
                tok = regexp(lines{k}, '^(\S+)\s+.*export-ignore', ...
                    'tokens', 'once');
                if isempty(tok); continue; end
                entry = tok{1};
                ignored{end+1} = entry; %#ok<AGROW>
                if startsWith(entry, '.') || contains(entry, '*'); continue; end
                [~, nm, ext] = fileparts(entry);
                if isempty(ext); continue; end   % directory entry
                forbidden{end+1} = [nm ext]; %#ok<AGROW>
            end
            forbidden = unique(forbidden);
            ignored   = unique(ignored);

            % Positive control: a prohibition-shaped check passes vacuously
            % when its subject is missing, so prove both sides are populated
            % before trusting a green result.
            testCase.verifyGreaterThan(numel(forbidden), 5, ...
                'parsed too few export-ignore file entries; check .gitattributes');

            docs = {fullfile(root, 'README.md'), fullfile(root, 'CHANGELOG.md')};
            d = dir(fullfile(root, 'documentation', '**', '*.md'));
            docs = [docs, fullfile({d.folder}, {d.name})];
            docs = docs(cellfun(@isfile, docs));
            % Drop the dev-only documents. They are present on a development
            % checkout and absent from a staged export, and they are entitled
            % to cite each other, so scanning them would fail here and pass
            % there for the same tree.
            docs = docs(~cellfun(@(f) localIsExportIgnored(f, root, ignored), docs));
            testCase.verifyGreaterThan(numel(docs), 10, ...
                'found too few shipped documents to scan; check the doc layout');

            for i = 1:numel(docs)
                txt = fileread(docs{i});
                for w = 1:numel(forbidden)
                    testCase.verifyFalse(contains(txt, forbidden{w}), sprintf( ...
                        ['%s points the reader at %s, which .gitattributes ' ...
                        'export-ignores, so the release does not contain it'], ...
                        docs{i}, forbidden{w}));
                end
            end
        end

        function testOnlyTheGeneratedManualPdfMayExist(testCase)
            % The release gate fails on any PDF except
            % documentation/manual/psyrat_manual.pdf; enforce the same rule
            % at unit-test time so a stray PDF is caught before export.
            d = dir(fullfile(testCase.ManualDir, '**', '*.pdf'));
            for i = 1:numel(d)
                testCase.verifyEqual(d(i).name, 'psyrat_manual.pdf', sprintf( ...
                    'unexpected PDF under documentation/manual/: %s', d(i).name));
            end
        end

        function testChapter12NamesTheOverallSummarySurface(testCase)
            % Beta-tester feedback 2026-09-16 (G97): section 12.4 presented
            % a hand-made reading table without naming the window, the
            % table heading or the count columns a reader sees, so the
            % tester looked for a table that does not exist on screen. Pin
            % only the three strings that carry the mapping, so tutorial
            % prose is not ossified.
            % The needles are what the builder composes; assert the composing
            % expressions are still in the source first, so a GUI rename
            % fails here instead of silently invalidating the pin.
            builder = fileread(fullfile(testCase.projectRoot(), ...
                'subroutines', 'tables', 'psyrat_depoverallt.m'));
            composers = {'[rel_name '' Analyses'']', '[''Overall '' rel_name]', '''n Excluded'''};
            for k = 1:numel(composers)
                testCase.assertTrue(contains(builder, composers{k}), sprintf( ...
                    'psyrat_depoverallt.m no longer composes %s; update this pin and chapter 12', ...
                    composers{k}));
            end
            f = fullfile(testCase.ManualDir, '12_tutorial-difference-scores.md');
            txt = regexprep(fileread(f), '\s+', ' ');
            needles = {'Dependability Analyses', 'Overall Dependability', 'n Excluded'};
            for k = 1:numel(needles)
                testCase.verifyTrue(contains(txt, needles{k}), sprintf( ...
                    'chapter 12 must name the on-screen string "%s"', needles{k}));
            end
        end

        function testPrintedExpectedValuesMatchTheSlugMap(testCase)
            % The tutorial chapters are drafted with {{EV:slug}} placeholders
            % and rendered to literal values before release
            % (release/render_manual_values.py). Rendering destroys the link
            % between a printed number and its row in
            % tutorial_expected_values.md, so the renderer writes
            % ev_chapter_map.md, and this checks the link still holds.
            %
            % WHAT THIS PROVES, AND WHAT IT DOES NOT. It proves each printed
            % string is still SOMEWHERE IN the chapter that printed it, so a
            % number edited by hand in a chapter no longer agrees silently
            % with the transcription file. It does not check position, and it
            % is close to vacuous for a one-character value such as "0" that
            % occurs all over a chapter anyway. The code-to-table leg is
            % runManualTutorialCheck's job; this is the table-to-chapter leg.
            %
            % Both sides are whitespace-normalized before comparing: chapter
            % prose is hard-wrapped, so any multi-word value spans a line break
            % as soon as it lands near the wrap column. The comparison is on
            % rendered text, not on source line breaks.
            flat = @(s) strtrim(regexprep(s, '\s+', ' '));
            mapfile = fullfile(testCase.ManualDir, 'ev_chapter_map.md');
            testCase.assertTrue(isfile(mapfile), ...
                'documentation/manual/ev_chapter_map.md is missing');
            lines = regexp(fileread(mapfile), '\r?\n', 'split');
            nrows = 0;
            cache = containers.Map('KeyType', 'char', 'ValueType', 'char');
            for k = 1:numel(lines)
                tok = regexp(lines{k}, ...
                    '^\| ([A-Za-z0-9_\-]+) \| ([^|]+?) \| (.*) \|$', ...
                    'tokens', 'once');
                if isempty(tok) || strcmp(tok{1}, 'Slug'); continue; end
                [slug, chapter, printed] = deal(tok{1}, tok{2}, tok{3});
                if ~isKey(cache, chapter)
                    f = fullfile(testCase.ManualDir, chapter);
                    testCase.assertTrue(isfile(f), sprintf( ...
                        'ev_chapter_map.md names a missing chapter: %s', chapter));
                    cache(chapter) = flat(fileread(f));
                end
                testCase.verifyTrue(contains(cache(chapter), flat(printed)), sprintf( ...
                    ['%s no longer prints the value recorded for slug %s ' ...
                    '(expected to find: %s)'], chapter, slug, printed));
                nrows = nrows + 1;
            end
            % Guard against a silently empty map making this pass vacuously.
            testCase.verifyGreaterThan(nrows, 100, ...
                'ev_chapter_map.md parsed to too few rows; check its format');
        end

        function testGammaCoverageListOmitsHeldRecovery(testCase)
            % The only recovery test of gamma analysis 29 runs on request, so
            % a green feature suite says nothing about that analysis. As long
            % as that is so, the list of gamma analyses with a recovery test
            % must leave 29 out, and the three lists of gaps must name it.
            root = testCase.projectRoot();
            heldtest = fullfile(root, 'tests', 'integration', ...
                'TestGammaDodDynrelTrtLsRecovery.m');
            testCase.assertTrue(isfile(heldtest), ...
                'the recovery test of gamma analysis 29 is missing');
            testCase.assumeNotEmpty(regexp(fileread(heldtest), ...
                'assume\w*\(\s*getenv\(\s*''PSYRAT_G29_MATCHED_RECOVERY_RUN''', 'once'), ...
                'The recovery test of gamma analysis 29 no longer waits for a request.');
            flat = @(varargin) regexprep(fileread(fullfile(root, varargin{:})), '\s+', ' ');
            matrix = flat('documentation', 'model_availability_matrix.md');

            % One sentence of the matrix lists the covered analyses. It must
            % keep the words "each have at least one", contain no period and
            % name 29 nowhere. 28 is one of the covered analyses, which shows
            % that the numbers are read at all.
            covered = regexp(matrix, '[^.]*each have at least one[^.]*', 'match');
            testCase.assertNumElements(covered, 1, ...
                'expected one sentence that lists the gamma analyses with a recovery test');
            listed = localAnalysisNumbers(covered{1});
            testCase.assertTrue(ismember(28, listed), ...
                'the list of gamma analyses with a recovery test was misread');
            testCase.verifyFalse(ismember(29, listed), ...
                'the matrix counts the recovery test of gamma analysis 29, which runs only on request');

            % name, text, first words of the list of gaps, first words after it
            gaps = {'the matrix', matrix, ...
                    'The exceptions, recorded rather than closed', 'each have at least one'; ...
                'manual chapter 5', flat('documentation', 'manual', '05_choosing-an-analysis.md'), ...
                    'Supported does not mean that every cell', 'Restricted means one specific thing'; ...
                'the change log', flat('CHANGELOG.md'), ...
                    'Validation coverage behind the Supported label', 'The dispersion parameterization'};
            for k = 1:size(gaps, 1)
                list = extractBetween(gaps{k,2}, gaps{k,3}, gaps{k,4});
                testCase.assertNumElements(list, 1, sprintf( ...
                    'the list of gaps in %s was not found; update this test', gaps{k,1}));
                testCase.verifyTrue(contains(list{1}, 'gamma analysis 29', 'IgnoreCase', true), sprintf( ...
                    'the list of gaps in %s does not name gamma analysis 29', gaps{k,1}));
                testCase.verifyTrue(contains(list{1}, 'only when asked'), sprintf( ...
                    ['the list of gaps in %s does not say that the recovery test ' ...
                    'of gamma analysis 29 runs only when asked'], gaps{k,1}));
            end
        end

        function testChangelogStatesTheCmdStanRequirement(testCase)
            % PsyRAT accepts one CmdStan version, and without it the home
            % screen does not open. The release notes are a copy of the newest
            % change log section, so that section must say so. The version is
            % read from the program: a new pin turns this test red until the
            % text follows.
            version = psyrat_dependentsversions();
            txt = fileread(fullfile(testCase.projectRoot(), 'CHANGELOG.md'));
            sections = regexp(txt, '(?m)^## (?=\d)', 'split');
            testCase.assertGreaterThan(numel(sections), 2, ...
                'the change log has no version sections; update this test');
            newest = regexprep(sections{2}, '\s+', ' ');
            testCase.verifyTrue(contains(newest, ...
                sprintf('accepts CmdStan %s only', version.cmdstan)), ...
                'the newest change log section does not state the CmdStan requirement');
            testCase.verifyFalse(contains(newest, 'preferring the newest CmdStan version'), ...
                'the newest change log section still says that the newest CmdStan is preferred');
        end

        function testGammaScaleTextMatchesTheTwoForms(testCase)
            % The two gamma scale options assume different noise. Under log-nu
            % the conditional variance follows the square of the mean; under
            % location-scale, the default, each participant has one conditional
            % SD per event. Section 15.4 used to give the first rule for the
            % whole family, and several texts said that the choice changes
            % nothing in analysis 5.
            root = testCase.projectRoot();
            flat = @(varargin) regexprep(fileread(fullfile(root, varargin{:})), '[\s>]+', ' ');
            ch15 = flat('documentation', 'manual', '15_advanced-designs.md');
            testCase.verifyTrue(contains(ch15, ...
                'With log-nu, the conditional variance scales with the square of the mean.'));
            testCase.verifyTrue(contains(ch15, ...
                'each participant has one conditional SD per event'));
            testCase.verifyFalse(contains(ch15, ...
                'with a log link, so that the conditional variance scales'));
            testCase.verifyTrue(contains(ch15, ...
                'fit log-nu as well and report both results'));
            testCase.verifyTrue(contains(ch15, ...
                'limited to the noisier event: D of the difference score was not too high'));
            testCase.verifyTrue(contains(flat('documentation', 'manual', ...
                '07_processing.md'), 'fit Log-nu as well and report both results'));
            testCase.verifyFalse(contains(ch15, ...
                'coefficients the parameterization does not change'));
            matrix = flat('documentation', 'model_availability_matrix.md');
            testCase.verifyFalse(contains(matrix, 'coefficients are parameterization-invariant'));
            testCase.verifyFalse(contains(matrix, 'coefficients are unchanged by the parameterization'));
        end

        function testGaussianDodLimitsAreStated(testCase)
            % For Gaussian data PsyRAT withholds dependability of the static
            % difference of differences (analysis 9) at unequal trial counts,
            % and the heatmaps and the residual variances at any counts. Each
            % section that describes these outputs must say so in one
            % paragraph. The first check ties the test to the program.
            notes = fileread(fullfile(testCase.projectRoot(), 'subroutines', ...
                'calculation', 'psyrat_gaussian9_notes.m'));
            limits = {'withheld when effective trial counts differ', ...
                'component heatmaps are withheld'};
            for k = 1:numel(limits)
                testCase.assertTrue(contains(notes, limits{k}), sprintf( ...
                    'psyrat_gaussian9_notes no longer says "%s"; update this test', limits{k}));
            end
            % chapter, first heading, heading after it, words of the paragraph
            cases = { ...
                '05_choosing-an-analysis.md', '## 5.4', '## 5.5', {'withheld','unequal'}; ...
                '09_viewing-results.md', '## 9.4', '## 9.5', {'withheld','unequal','heatmaps'}; ...
                '15_advanced-designs.md', '## 15.3', '## 15.4', {'withheld','unequal','heatmaps'}; ...
                '16_analysis-reference.md', '### Analysis 9:', '## 16.5', {'withheld','unequal'}};
            for k = 1:size(cases, 1)
                paragraphs = localParagraphs(testCase.ManualDir, cases{k,1:3});
                hit = contains(paragraphs, 'Gaussian');
                for w = cases{k,4}
                    hit = hit & contains(paragraphs, w{1}, 'IgnoreCase', true);
                end
                testCase.verifyTrue(any(hit), sprintf( ...
                    ['%s, %s: no paragraph gives the limits of the Gaussian ' ...
                    'difference of differences'], cases{k,1}, cases{k,2}));
            end
        end

        function testGamma1516FitCheckIsDescribed(testCase)
            % Fits of gamma analyses 15 and 16 start at other iteration counts
            % than all other designs and have to pass a stricter check. Section
            % 15.6 gives the rules, with the numbers of the policy that the
            % program applies.
            P = psyrat_gamma_difftrt_policy();
            gate = P.gate;
            thousands = @(n) regexprep(sprintf('%d', n), '(\d)(\d{3})$', '$1,$2');
            percent = @(x) sprintf('%g%%', 100*x);
            check = strjoin(localParagraphs(testCase.ManualDir, '15_advanced-designs.md', ...
                '#### Run length and fit check of analyses 15 and 16', '#'), ' ');
            needles = { ...
                [thousands(P.sampler.num_warmup) ' warmup'], ...
                [thousands(P.sampler.num_samples) ' sampling'], ...
                sprintf('acceptance rate is %.2f', P.sampler.adapt_delta), ...
                sprintf('maximum tree depth %d', P.sampler.max_treedepth), ...
                sprintf('E-BFMI below %.1f', gate.ebfmi_min), ...
                sprintf('R-hat below %.2f', gate.rhat_max), ...
                sprintf('at least %d', gate.ess_bulk_min), ...
                regexprep(sprintf('at most %.3f', gate.bounded.mcse_abs_max), ' 0\.', ' .'), ...
                [percent(gate.positive.mcse_rel_mean_max) ' of the average'], ...
                [percent(gate.positive.mcse_rel_sd_max) ' of the posterior SD'], ...
                [thousands(gate.positive.ess_endpoint_min) ' effective draws']};
            for k = 1:numel(needles)
                testCase.verifyTrue(contains(check, needles{k}), sprintf( ...
                    'Section 15.6 does not give this rule for analyses 15 and 16: %s', needles{k}));
            end
            testCase.assertEqual([P.refit.max_doublings gate.ess_tail_min], ...
                [2 gate.ess_bulk_min], 'the policy has changed; update Section 15.6 and this test');
            testCase.verifyTrue(contains(check, 'at most twice'), ...
                'Section 15.6 does not say how often analyses 15 and 16 are fitted again');

            % A general rule must not be read as the rule for these two.
            general = { ...
                '04_gtheory.md', '### Convergence', '#'; ...
                '07_processing.md', '## 7.4', '## 7.5'; ...
                '07_processing.md', '### Convergence, and the rerun offer', '#'; ...
                '09_viewing-results.md', '### Two notices', '#'; ...
                '14_scripting.md', '## 14.3', '## 14.4'; ...
                '18_troubleshooting.md', '## 18.3', '## 18.4'};
            for k = 1:size(general, 1)
                paragraphs = localParagraphs(testCase.ManualDir, general{k,:});
                named = ~cellfun('isempty', regexp(paragraphs, ...
                    'analyses 15(,? and|,) 16', 'once'));
                testCase.verifyTrue(any(named & contains(paragraphs, 'stricter')), sprintf( ...
                    '%s, %s: the exception for gamma analyses 15 and 16 is missing', general{k,1:2}));
            end

            % The tables of defaults give both counts.
            root = testCase.projectRoot();
            counts = {num2str(P.sampler.num_warmup), num2str(P.sampler.num_samples)};
            tables = { ...
                fullfile('manual', '04_gtheory.md'), ...
                    '^\| Warmup iterations \|.*5000', '^\| Sampling iterations \|.*5000'; ...
                fullfile('manual', '14_scripting.md'), ...
                    '^\| `warmup` \|.*5000', '^\| `sampling` \|.*5000'; ...
                fullfile('reference', '01_running-an-analysis.md'), ...
                    '^\| `warmup` \| 5000', '^\| `sampling` \| 5000'};
            for k = 1:size(tables, 1)
                lines = regexp(fileread(fullfile(root, 'documentation', tables{k,1})), ...
                    '\r?\n', 'split');
                for c = 1:2
                    row = lines(~cellfun('isempty', regexp(lines, tables{k,c+1}, 'once')));
                    testCase.assertNumElements(row, 1, sprintf( ...
                        '%s: expected one row %s', tables{k,1}, tables{k,c+1}));
                    plain = strrep(row{1}, ',', '');
                    testCase.verifyTrue(contains(plain, '15 and 16') && contains(plain, counts{c}), ...
                        sprintf('%s: the row does not give the default of analyses 15 and 16: %s', ...
                        tables{k,1}, row{1}));
                end
            end
        end

        function testOlderCmdStanIsDescribedAsAbsent(testCase)
            % A CmdStan of another version counts as absent, so an automatic
            % scripted run falls back to a native engine
            % (TestV240Pin/anOlderReleaseAloneCountsAsAbsent). Three passages
            % used to say that such a run stops.
            version = psyrat_dependentsversions();
            for f = {'07_processing.md', '14_scripting.md', 'appendix-a_glossary.md'}
                txt = regexprep(fileread(fullfile(testCase.ManualDir, f{1})), '\s+', ' ');
                wrong = regexp(txt, '(older than|below) the (supported )?minimum', 'match');
                testCase.verifyEmpty(wrong, sprintf( ...
                    '%s still describes a minimum CmdStan version', f{1}));
            end
            choosing = strjoin(localParagraphs(testCase.ManualDir, '14_scripting.md', ...
                '## 14.5', '## 14.6'), ' ');
            testCase.verifyTrue(contains(choosing, version.cmdstan), ...
                'Section 14.5 does not name the CmdStan version that PsyRAT accepts');
            testCase.verifyTrue(contains(choosing, 'another version counts as absent'), ...
                'Section 14.5 does not say what happens when only another version is present');
        end

    end
end

% ---- local helpers ----------------------------------------------------------

function entries = localManifestEntries(file)
%Lines of an export manifest, without comments and empty lines.
entries = strtrim(regexp(fileread(file), '\r?\n', 'split'));
entries = entries(~cellfun(@isempty, entries) & ~startsWith(entries, '#'));
end

function tf = localIsExportIgnored(fullpath, root, ignored)
%True when fullpath is covered by one of the .gitattributes export-ignore
% entries: an exact path match, a file under an ignored directory, or a
% wildcard entry such as documentation/*.pdf.
rel = strrep(erase(fullpath, [root filesep]), filesep, '/');
tf = false;
for k = 1:numel(ignored)
    e = ignored{k};
    if strcmp(rel, e) || startsWith(rel, [e '/'])
        tf = true; return
    end
    if contains(e, '*') && ~isempty(regexp(rel, ...
            ['^' regexptranslate('wildcard', e) '$'], 'once'))
        tf = true; return
    end
end
end

function numbers = localAnalysisNumbers(sentence)
%Analysis numbers named in a sentence. "5 to 14" and "1-4" are ranges.
numbers = [];
for tok = regexp(sentence, '(\d+)(?: to |-)(\d+)|(\d+)', 'tokens')
    ends = str2double(tok{1}(~cellfun(@isempty, tok{1})));
    numbers = [numbers, ends(1):ends(end)]; %#ok<AGROW>
end
end

function paragraphs = localParagraphs(folder, file, first, after)
%Paragraphs of a chapter from the heading FIRST to the heading AFTER, each on
% one line. An empty result means that the heading FIRST is missing.
txt = strrep(fileread(fullfile(folder, file)), sprintf('\r\n'), newline);
section = extractBetween(txt, [newline first], [newline after]);
paragraphs = {};
if ~isempty(section)
    parts = regexp(section{1}, '\n\s*\n', 'split');
    paragraphs = strtrim(regexprep(parts, '\s+', ' '));
end
end

function targets = localLinkTargets(txt)
%Extract relative link/image targets from markdown text.
% Matches [label](target) and ![alt](target); drops external schemes and
% pure-anchor links; strips any #fragment from kept targets.
raw = regexp(txt, '!?\[[^\]]*\]\(([^)\s]+)\)', 'tokens');
targets = cellfun(@(c) c{1}, raw, 'UniformOutput', false);
keep = ~cellfun(@(t) startsWith(t, 'http://') || startsWith(t, 'https://') ...
    || startsWith(t, 'mailto:') || startsWith(t, '#'), targets);
targets = targets(keep);
targets = cellfun(@(t) regexprep(t, '#.*$', ''), targets, 'UniformOutput', false);
targets = targets(~cellfun(@isempty, targets));
end
