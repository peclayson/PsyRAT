classdef TestGammaDifftrtFewOccasionNotices < PsyRATTestBase
    %TESTGAMMADIFFTRTFEWOCCASIONNOTICES The one source of the few-occasion
    %logic of the Gamma dynamic two-facet difference analyses 15/16
    %(psyrat_gamma_difftrt_fewocc) and the fit-time console notice
    %(psyrat_gamma_difftrt_fewocc_console). G160, 15/16 portion; adopted
    %instruction of 2026-11-18, decision 6.
    %
    %What the tests establish:
    % - the export-header notice is byte-identical to the committed
    %   implementation (ca1eb77) for every input in a grid on which that
    %   implementation printed it, and the header changes only by the new
    %   unavailable disclosure, exactly where the old one printed nothing
    %   because the count could not be read;
    % - the states, counts, strata and texts the function returns, for valid,
    %   missing and malformed counts, in both input forms;
    % - the console notice: its text at 2 and 4 fitted occasion levels, nothing
    %   at 5, stratum names with two strata, the ungrouped label, nothing and
    %   no error for malformed inputs, one notice per call, and no warning.
    %What they do NOT establish: that five is the right threshold (it is a
    %precautionary disclosure threshold), or anything on screen (see
    %TestGammaDynamicTwoFacetPresentation; the viewer still needs a
    %click-through), or the exported files (TestGammaDifftrtFewOccasionArtifacts).
    %No CmdStan; the console function is called directly, as the two lines
    %inserted in cases 15 and 16 of psyrat_computevarcomp call it.

    methods (Test)

        function testHeaderNoticeMatchesTheCommittedFile(t)
            %A REAL BEFORE/AFTER COMPARISON. The committed
            %psyrat_provenance_lines.m is written by git into a fresh folder
            %and put first on the path; the same grid of results is passed to
            %the working-tree file and to the committed one in this session.
            %No stored baseline is involved.
            %
            %THE BASE IS PINNED to ca1eb772309a238fbedcbbab8c4f28ccf9001a4b
            %(ca1eb77), the commit this unit was built on, which predates every change of this unit, so the comparison stays a
            %before/after comparison after the change is committed.
            %PSYRAT_FEWOCC_BASE_REF overrides it. A later change that
            %legitimately alters a 15/16 provenance header will fail here; the
            %base must then be moved on purpose, never to HEAD by default.
            %
            %WHEN THE BASE CANNOT BE READ (the rule of TestGammaDifftrtSeam).
            % - On a development checkout (marked by .gitattributes), git is
            %   required: the test FAILS when MATLAB cannot run git, when the
            %   base cannot be read, or when the committed copy is identical to
            %   the working file.
            % - In a staged export or the consumer repository (no
            %   .gitattributes, no development history), the committed file is
            %   read from its copy in tests/fixtures/development_checkout. A
            %   development checkout requires that copy to equal the base.
            root = t.projectRoot();
            file = 'subroutines/tables/psyrat_provenance_lines.m';
            ref = getenv('PSYRAT_FEWOCC_BASE_REF'); pinned = isempty(ref);
            if pinned; ref = 'ca1eb772309a238fbedcbbab8c4f28ccf9001a4b'; end
            devcheckout = isfile(fullfile(root,'.gitattributes'));
            stored = fullfile(root,'tests','fixtures','development_checkout', ...
                'psyrat_provenance_lines.m.txt');
            t.assertTrue(isfile(stored),['missing ' stored]);
            t.assertTrue(devcheckout || pinned,'PSYRAT_FEWOCC_BASE_REF needs a development checkout.');
            if devcheckout
                [gitstatus,gitmsg] = system('git --version');
                t.assertEqual(gitstatus,0,sprintf(['MATLAB cannot run git on this development ' ...
                    'checkout (%s), so the header cannot be compared with the committed file.'], ...
                    strtrim(gitmsg)));
                [status,msg] = system(sprintf('git -C "%s" rev-parse --verify --quiet "%s^{commit}"',root,ref));
                t.assertEqual(status,0,sprintf(['The pinned base %s cannot be read in this ' ...
                    'development checkout (%s).'],ref,strtrim(msg)));
            end
            tmp = tempname; mkdir(tmp);
            cleanup = onCleanup(@() localRemoveCopy(tmp)); %#ok<NASGU>
            dest = fullfile(tmp,'psyrat_provenance_lines.m');
            if devcheckout
                [status,msg] = system(sprintf('git -C "%s" show "%s:%s" > "%s"',root,ref,file,dest));
                t.assertEqual(status,0,sprintf('git show failed for %s at %s: %s',file,ref,strtrim(msg)));
                if pinned
                    t.assertTrue(strcmp(fileread(stored),fileread(dest)), ...
                        'The stored copy of psyrat_provenance_lines.m differs from the pinned base.');
                end
            else
                copyfile(stored,dest);
            end
            t.assertFalse(strcmp(fileread(dest),fileread(fullfile(root,file))), sprintf( ...
                ['The file at %s is identical to the working file, so this would compare ' ...
                'it with itself. The base must predate the delegation.'],ref));

            [cases,names] = localGrid();
            after = cell(size(cases)); F = cell(size(cases));
            for k = 1:numel(cases)
                after{k} = psyrat_provenance_lines(cases{k});
                F{k} = psyrat_gamma_difftrt_fewocc(cases{k}.rel);
            end
            addpath(tmp,'-begin');   %PsyRATTestBase restores the path at teardown
            clear('psyrat_provenance_lines');
            [~,leaf] = fileparts(tmp);
            t.assertTrue(contains(which('psyrat_provenance_lines'),leaf), ...
                'psyrat_provenance_lines does not resolve to the committed copy');
            before = cell(size(cases));
            for k = 1:numel(cases)
                before{k} = psyrat_provenance_lines(cases{k});
            end
            rmpath(tmp);
            clear('psyrat_provenance_lines');

            nprinted = 0; nunavailable = 0;
            for k = 1:numel(cases)
                old = before{k}; new = after{k};
                %G183: the measurement line heads the block since 2026-12-24
                added = startsWith(new,'Measurement: ');
                t.assertEqual(nnz(added),1,names{k});
                new(added) = [];
                %The earlier header predates the output-specific G/D study. Compare
                %all other lines verbatim, after checking each new line occurs once.
                evidence = psyrat_gamma_difftrt_output_evidence(cases{k}.rel);
                if ~isempty(evidence)
                    for item = reshape(struct2cell(evidence),1,[])
                        matches = strcmp(new,item{1});
                        t.assertEqual(nnz(matches),1,names{k});
                        new(matches) = [];
                    end
                end
                printed = startsWith(old,'Few occasions');
                t.verifyLessThanOrEqual(nnz(printed),1,names{k});
                %Positive control on the base: the old header has its 15/16
                %block, so a silent result below comes from the count.
                t.verifyTrue(any(startsWith(old,'Gamma dynamic two-facet difference:')),names{k});
                if any(printed)
                    nprinted = nprinted + 1;
                    t.verifyEqual(new,old,[names{k} ': a header that printed the notice changed']);
                    t.verifyEqual(F{k}.header,old{printed},[names{k} ': F.header']);
                    t.verifyEqual(F{k}.state,'below',names{k});
                elseif strcmp(F{k}.state,'unavailable')
                    nunavailable = nunavailable + 1;
                    %exactly one added line, the disclosure, and nothing else moved
                    added = find(~ismember(new,old));
                    t.verifyNumElements(new,numel(old)+1,names{k});
                    t.verifyNumElements(added,1,names{k});
                    if isscalar(added)
                        t.verifyEqual(new{added},F{k}.header_unavailable,names{k});
                        rest = new; rest(added) = [];
                        t.verifyEqual(rest,old,names{k});
                        t.verifyFalse(contains(new{added},'Few occasions'),names{k});
                    end
                else
                    t.verifyEqual(F{k}.state,'none_below',names{k});
                    t.verifyEqual(new,old,[names{k} ': a count of five or more changed the header']);
                end
            end
            %The grid must exercise both changed paths, not pass vacuously.
            t.verifyGreaterThanOrEqual(nprinted,30,'too few grid cases printed the notice');
            t.verifyGreaterThanOrEqual(nunavailable,30,'too few grid cases had an unavailable count');
        end

        function testStatesCountsAndStrata(t)
            F = psyrat_gamma_difftrt_fewocc(struct('out',struct('nocc',2,'glabels',{{'none'}})));
            t.verifyEqual(F.state,'below'); t.verifyTrue(F.available);
            t.verifyEqual(F.counts,2); t.verifyEqual(F.low,1); t.verifyEqual(F.names,{''});
            t.verifyEqual(F.header,PsyRATGammaDifftrtFewOccFixture.notice('2 occasion level(s)'));
            t.verifyEmpty(F.header_unavailable); t.verifyEmpty(F.unavailable);
            t.verifyEqual(F.viewer,PsyRATGammaDifftrtFewOccFixture.viewerLine( ...
                'Few occasions: 2 fitted occasion level(s), fewer than five.'));

            F = psyrat_gamma_difftrt_fewocc(struct('out',struct('nocc',5,'glabels',{{'none'}})));
            t.verifyEqual(F.state,'none_below'); t.verifyTrue(F.available);
            t.verifyEqual(F.counts,5); t.verifyEmpty(F.low);
            for f = {'header','header_unavailable','viewer','unavailable','console'}
                t.verifyEmpty(F.(f{1}),['five: ' f{1}]);
            end

            %two strata of which one is below five: only that one is named
            F = psyrat_gamma_difftrt_fewocc([5 2],{'G1','G2'});
            t.verifyEqual(F.counts,[5 2]); t.verifyEqual(F.low,2); t.verifyEqual(F.names,{'G2'});
            t.verifyEqual(F.header,PsyRATGammaDifftrtFewOccFixture.notice( ...
                '2 occasion level(s) in stratum G2'));
            t.verifyEqual(F.viewer,PsyRATGammaDifftrtFewOccFixture.viewerLine( ...
                'Few occasions: fewer than five fitted occasion levels in stratum G2 (2).'));
            F = psyrat_gamma_difftrt_fewocc([3 4 9 1],{'A','B','C','D'});
            t.verifyEqual(F.low,[1 2 4]); t.verifyEqual(F.names,{'A','B','D'});
            t.verifyEqual(F.viewer,PsyRATGammaDifftrtFewOccFixture.viewerLine(['Few occasions: ' ...
                'fewer than five fitted occasion levels in stratum A (3), stratum B (4), and stratum D (1).']));

            %the two input forms agree
            r = struct('out',struct('nocc',[3 7],'glabels',{{'x','y'}}));
            t.verifyEqual(psyrat_gamma_difftrt_fewocc(r),psyrat_gamma_difftrt_fewocc([3 7],{'x','y'}));
        end

        function testUnavailableCountsAreNeverReadAsEnough(t)
            U = PsyRATGammaDifftrtFewOccFixture.unavailableHeader();
            V = PsyRATGammaDifftrtFewOccFixture.viewerUnavailable();
            bad = {'empty',[]; 'char',char(2); 'NaN',NaN; 'Inf',Inf; 'non-integer',2.5; ...
                'zero',0; 'negative',-1; 'complex',complex(2,1); 'logical',true; 'cell',{2}; ...
                'struct',struct('a',1); 'matrix',[2 4;3 5]; 'one unreadable entry',[2 NaN]; ...
                'three-dimensional',ones(1,1,2)};
            for k = 1:size(bad,1)
                r = struct('out',struct('nocc',[],'glabels',{{'none'}}));
                r.out.nocc = bad{k,2};
                localVerifyUnavailable(t,psyrat_gamma_difftrt_fewocc(r),U,V,bad{k,1});
                localVerifyUnavailable(t,psyrat_gamma_difftrt_fewocc(bad{k,2},{'none'}),U,V,[bad{k,1} ', counts form']);
            end
            what = {'no nocc field','no out field','out not a struct','not a struct', ...
                'count/label mismatch','no input'};
            got = {psyrat_gamma_difftrt_fewocc(struct('out',struct('glabels',{{'none'}}))), ...
                psyrat_gamma_difftrt_fewocc(struct('analysis','ic_diff_dynrel_trt')), ...
                psyrat_gamma_difftrt_fewocc(struct('out',[])), ...
                psyrat_gamma_difftrt_fewocc('text'), ...
                psyrat_gamma_difftrt_fewocc(2,{'G1','G2'}), ...
                psyrat_gamma_difftrt_fewocc()};
            for k = 1:numel(got)
                localVerifyUnavailable(t,got{k},U,V,what{k});
            end
        end

        function testConsoleNoticeFollowsTheFittedCount(t)
            for n = [2 4]
                out = evalc('psyrat_gamma_difftrt_fewocc_console(n,{''none''})');
                t.verifyEqual(out,PsyRATGammaDifftrtFewOccFixture.console( ...
                    sprintf('%d occasion level(s)',n)),sprintf('count %d',n));
                %ungrouped: the 'none' label is not printed as a stratum
                t.verifyFalse(contains(out,'stratum'),sprintf('count %d',n));
            end
            t.verifyEmpty(evalc('psyrat_gamma_difftrt_fewocc_console(5,{''none''})'),'count 5');
            t.verifyEmpty(evalc('psyrat_gamma_difftrt_fewocc_console([5 12],{''G1'',''G2''})'),'counts 5 and 12');
        end

        function testConsoleNoticeNamesOnlyTheStrataBelowFive(t)
            out = evalc('psyrat_gamma_difftrt_fewocc_console([5 2],{''G1'',''G2''})');
            t.verifyEqual(out,PsyRATGammaDifftrtFewOccFixture.console('2 occasion level(s) in stratum G2'));
            t.verifyFalse(contains(out,'stratum G1'));
            out = evalc('psyrat_gamma_difftrt_fewocc_console([3 4],{''G1'',''G2''})');
            t.verifyEqual(out,PsyRATGammaDifftrtFewOccFixture.console( ...
                '3 occasion level(s) in stratum G1; 4 occasion level(s) in stratum G2'));
            %the same strata as the header notice of the stored result
            F = psyrat_gamma_difftrt_fewocc(struct('out',struct('nocc',[3 4],'glabels',{{'G1','G2'}})));
            t.verifySubstring(F.header,'3 occasion level(s) in stratum G1; 4 occasion level(s) in stratum G2');
            %a label with a format character is printed literally
            out = evalc('psyrat_gamma_difftrt_fewocc_console([5 2],{''a'',''50%\n''})');
            t.verifySubstring(out,'in stratum 50%\n.');
            %the stratum labels the fit passes as a row of char (darray.names)
            out = evalc('psyrat_gamma_difftrt_fewocc_console([2 6],{''low'',''high''})');
            t.verifySubstring(out,'2 occasion level(s) in stratum low.');
        end

        function testConsoleNoticeIsSilentAndSafeOnMalformedInput(t)
            calls = {'psyrat_gamma_difftrt_fewocc_console()', ...
                'psyrat_gamma_difftrt_fewocc_console([],{''none''})', ...
                'psyrat_gamma_difftrt_fewocc_console(NaN,{''none''})', ...
                'psyrat_gamma_difftrt_fewocc_console([2 NaN],{''G1'',''G2''})', ...
                'psyrat_gamma_difftrt_fewocc_console(2.5,{''none''})', ...
                'psyrat_gamma_difftrt_fewocc_console(0,{''none''})', ...
                'psyrat_gamma_difftrt_fewocc_console(''2'',{''none''})', ...
                'psyrat_gamma_difftrt_fewocc_console({2},{''none''})', ...
                'psyrat_gamma_difftrt_fewocc_console(complex(2,1),{''none''})', ...
                'psyrat_gamma_difftrt_fewocc_console(struct(''a'',1),{''none''})', ...
                'psyrat_gamma_difftrt_fewocc_console([2 3],{''a'',''b'',''c''})', ...
                'psyrat_gamma_difftrt_fewocc_console(2,{''G1'',''G2''})'};
            for k = 1:numel(calls)
                out = 'not run';
                try
                    out = evalc(calls{k});
                catch err
                    t.verifyFail(sprintf('%s raised %s',calls{k},err.identifier));
                end
                t.verifyEmpty(out,calls{k});
            end
            %labels that are not a cell array are ignored, as in the header
            out = evalc('psyrat_gamma_difftrt_fewocc_console(2,''none'')');
            t.verifyEqual(out,PsyRATGammaDifftrtFewOccFixture.console('2 occasion level(s)'));
        end

        function testConsoleNoticePrintsOncePerCallWithoutWarning(t)
            f = @() evalc(['psyrat_gamma_difftrt_fewocc_console(2,{''none''}); ' ...
                'psyrat_gamma_difftrt_fewocc_console(2,{''none''});']);
            out = t.verifyWarningFree(f);
            t.verifyEqual(numel(strfind(out,'Note: this Gamma analysis 15/16 fit')),2, ...
                'one notice per call: a refit, which calls the estimation again, prints it again');
            src = fileread(which('psyrat_gamma_difftrt_fewocc_console'));
            code = regexprep(src,'%[^\n]*','');   %comments removed
            t.verifyEmpty(regexp(code,'\<warning\s*\(','once'),'the notice uses fprintf, not warning');
        end
    end
end

function localVerifyUnavailable(t,F,U,V,what)
t.verifyEqual(F.state,'unavailable',what);
t.verifyFalse(F.available,what);
t.verifyEmpty(F.counts,what); t.verifyEmpty(F.low,what); t.verifyEmpty(F.names,what);
t.verifyEmpty(F.header,what); t.verifyEmpty(F.console,what);
t.verifyEqual(F.header_unavailable,U,what);
t.verifyEqual(F.unavailable,V,what);
t.verifyEqual(F.viewer,V,what);
end

function [cases,names] = localGrid()
%Analyses 15 and 16, each with a grid of fitted counts and stratum labels:
%valid counts below, at and above five, integer classes, several strata,
%label fallbacks, and every malformed or missing count the header test of
%TestGammaDynamicTwoFacetPresentation uses.
specs = { ...
    'one',1,{'none'}; 'two',2,{'none'}; 'three',3,{'none'}; 'four',4,{'none'}; ...
    'five',5,{'none'}; 'six',6,{'none'}; 'twelve',12,{'none'}; ...
    'int32(3)',int32(3),{'none'}; 'uint8(2)',uint8(2),{'none'}; 'int64(4)',int64(4),{'none'}; ...
    'single(2)',single(2),{'none'}; 'single(7)',single(7),{'none'}; ...
    '[5 2]',[5 2],{'G1','G2'}; '[3 4]',[3 4],{'G1','G2'}; '[5 12]',[5 12],{'G1','G2'}; ...
    '[2;7]',[2;7],{'G1','G2'}; '[1 2]',[1 2],{'G1','G2'}; ...
    '[2 3 4]',[2 3 4],{'A','B','C'}; '[5 2 1]',[5 2 1],{'A','B','C'}; ...
    '[2 2] one label',[2 2],{'none'}; '[5 2] one label',[5 2],{'G1'}; ...
    '[5 2] no labels',[5 2],{}; '[5 2] glabels not a cell',[5 2],'none'; ...
    '[5 2] glabels missing',[5 2],'<rm>'; ...
    'empty label',[5 2],{'G1',''}; 'blank label',[5 2],{'G1','   '}; ...
    'struct label',[5 2],{'G1',struct('a',1)}; 'string label',[5 2],{'G1',"G2"}; ...
    'numeric label',[5 2],{'G1',7}; 'cell label',[5 2],{'G1',{'x'}}; ...
    'two-row label',[5 2],{'G1',["a","b"]}; 'categorical label',[5 2],{'G1',categorical({'cat'})}; ...
    'percent label',[5 2],{'G1','a%b'}; 'label matrix',[2 3 4 5],{'A','B';'C','D'}; ...
    'missing count','<rm>',{'none'}; 'empty',[],{'none'}; 'char',char(2),{'none'}; ...
    'NaN',NaN,{'none'}; 'Inf',Inf,{'none'}; 'non-integer',2.5,{'none'}; 'zero',0,{'none'}; ...
    'negative',-1,{'none'}; 'complex',complex(2,1),{'none'}; 'logical',true,{'none'}; ...
    'cell',{2},{'none'}; 'struct',struct('a',1),{'none'}; 'matrix',[2 4;3 5],{'none'}; ...
    'one unreadable entry',[2 NaN],{'G1','G2'}; 'scalar count, two labels',2,{'G1','G2'}; ...
    'three counts, two labels',[2 3 4],{'G1','G2'}; 'three-dimensional',ones(1,1,2),{'none'}};
cases = {}; names = {};
for subject = [false true]
    for k = 1:size(specs,1)
        pd = PsyRATGammaDifftrtFewOccFixture.base(subject);
        if isequal(specs{k,2},'<rm>')
            pd.rel.out = rmfield(pd.rel.out,'nocc');
        else
            pd.rel.out.nocc = specs{k,2};
        end
        if isequal(specs{k,3},'<rm>')
            pd.rel.out = rmfield(pd.rel.out,'glabels');
        else
            pd.rel.out.glabels = specs{k,3};
        end
        cases{end+1} = pd; %#ok<AGROW>
        names{end+1} = sprintf('%s: %s',pd.rel.analysis,specs{k,1}); %#ok<AGROW>
    end
end
end

function localRemoveCopy(tmp)
if contains(path,tmp); rmpath(tmp); end
clear('psyrat_provenance_lines');
if isfolder(tmp); rmdir(tmp,'s'); end
end
