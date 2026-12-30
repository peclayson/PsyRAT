classdef PsyRATGammaDifftrtFewOccFixture
    %PSYRATGAMMADIFFTRTFEWOCCFIXTURE Results, expected texts and readers for
    %the few-occasion notice tests of the Gamma dynamic two-facet difference
    %analyses 15/16 (TestGammaDifftrtFewOccasionNotices,
    %TestGammaDifftrtFewOccasionArtifacts).
    %
    %RESULTS. base(subject) is a condensed copy of the synthetic result of
    %TestGammaDynamicTwoFacetPresentation (a local function there, so it
    %cannot be called from another class): analysis 15 (subject false) or 16
    %(subject true), one stratum 'none', five draws, a fitted occasion count of
    %4 and a coherent explicit target stamp. withCase applies one of the
    %count cases the tests use; twoStrata duplicates the single stratum into
    %strata G1 and G2, as testObservedOccasionsAreDisclosedByStratum does.
    %No CmdStan, no fit.
    %
    %EXPECTED TEXTS. The expected notices are written out here as literals.
    %They are NOT obtained from psyrat_gamma_difftrt_fewocc or any other
    %writer under test, so a change of wording fails these tests rather than
    %passing them by construction. notice() is the committed text of ruling
    %R3 (psyrat_provenance_lines at ca1eb77).
    %
    %READERS. savedLines reads a saved export back: an XLSX file through
    %readcell (MATLAB's own reader, no Excel needed), every non-empty cell as
    %text; a CSV file through G107ExportFixtures.parseCsv (an independent
    %RFC 4180 reader), each record's fields joined by commas, so a header line
    %reads back the same whether a writer quoted it or split it at its commas.

    methods (Static)

        % ------------------------------------------------------------ results

        function pd = base(subject)
            r = PsyRATGammaDifftrtFewOccFixture.rel(subject);
            r.filename = 'gamma_dynamic_twofacet_presentation.psyrat';
            [~, r.out.gamma_difftrt_target] = psyrat_gamma_difftrt_target(r);
            pd = struct('rel', r, 'ver', 'test', 'proc', struct('savename', r.filename));
        end

        function pd = withCase(subject, name)
            %NAME: 'n2', 'n4', 'n5' (fitted counts), 'two' (strata G1 and G2
            %with counts 5 and 2), 'legacy' (no stored count) or 'malformed'
            %(a count of [2 NaN], which validation refuses as a whole).
            pd = PsyRATGammaDifftrtFewOccFixture.base(subject);
            %Today's default priors, so the header carries the line
            %"Occasion SD prior (both events): ...". psyrat_provenance_lines
            %is its only source, and it prints it inside the same 15/16 gate
            %(if ~isempty(newlines)) as the few-occasion lines, so the artifact
            %tests can use it to show that the gate was entered.
            pd.rel.priors = psyrat_default_priors();
            switch name
                case 'n2', pd.rel.out.nocc = 2;
                case 'n4', pd.rel.out.nocc = 4;
                case 'n5', pd.rel.out.nocc = 5;
                case 'two'
                    pd = PsyRATGammaDifftrtFewOccFixture.twoStrata(pd);
                    pd.rel.out.nocc = [5 2];
                case 'legacy', pd.rel.out = rmfield(pd.rel.out, 'nocc');
                case 'malformed', pd.rel.out.nocc = [2 NaN];
                otherwise
                    error('PsyRATGammaDifftrtFewOccFixture:case', 'Unknown case "%s".', name);
            end
        end

        function pd = twoStrata(pd)
            %Every per-stratum cell slot duplicated; strata G1 and G2.
            fields = fieldnames(pd.rel.out);
            for k = 1:numel(fields)
                value = pd.rel.out.(fields{k});
                if iscell(value); pd.rel.out.(fields{k}) = value(:, [1 1]); end
            end
            pd.rel.out.labels = {'G1', 'G2'}; pd.rel.out.glabels = {'G1', 'G2'};
            pd.rel.out.ntrials = [5 5]; pd.rel.out.ntrials_ev = [3 3; 7 7];
            pd.rel.out.nocc = [4 4];
        end

        % ------------------------------------------------------ expected text

        function s = notice(parts)
            %The full export-header notice; PARTS is e.g. '2 occasion level(s)'
            %or '2 occasion level(s) in stratum G2'.
            s = ['Few occasions (Gamma analyses 15/16 only): this result has ' parts '. ' ...
                'With fewer than five, the occasion SDs, the cross-event occasion correlation, and ' ...
                'the occasion main-effect variance components can be weakly determined by the data. ' ...
                'The occasion SDs, and the coefficients and SEMs that depend on occasion variance ' ...
                '(most of all the absolute-error stability coefficient), can then depend strongly ' ...
                'on the prior for the occasion SDs. See the analyses 15/16 section of ' ...
                'documentation/priors_and_sensitivity.md.'];
        end

        function s = unavailableHeader()
            s = ['Few-occasion check (Gamma analyses 15/16 only): unavailable. ' ...
                'This result does not store a fitted occasion count that can be read and matched to ' ...
                'its strata, so it cannot show whether a fitted stratum had fewer than five occasion levels, and it is ' ...
                'not taken to have had five or more. With fewer than five, the occasion SDs, and the ' ...
                'coefficients and SEMs that depend on occasion variance, can depend strongly on the ' ...
                'prior for the occasion SDs. See the analyses 15/16 section of ' ...
                'documentation/priors_and_sensitivity.md.'];
        end

        function s = viewerLine(lead)
            %The concise viewer line; LEAD is its first sentence, e.g.
            %'Few occasions: 2 fitted occasion level(s), fewer than five.'
            s = [lead ' Occasion SDs, and coefficients and SEMs that depend on occasion ' ...
                'variance, can depend strongly on the occasion-SD prior. Occasions n'' below sets ' ...
                'the D-study projection; it does not change this fitted count. See the export ' ...
                'header and documentation/priors_and_sensitivity.md.'];
        end

        function s = viewerUnavailable()
            s = ['Few-occasion check unavailable: this result does not store a fitted ' ...
                'occasion count that can be read and matched to its strata, so it cannot show whether a stratum had fewer than five ' ...
                'occasion levels. With fewer than five, occasion SDs, and coefficients and SEMs that ' ...
                'depend on occasion variance, can depend strongly on the occasion-SD prior. See ' ...
                'documentation/priors_and_sensitivity.md.'];
        end

        function s = console(parts)
            %The console text as printed: a leading and a trailing newline.
            s = sprintf('\n%s\n', ['Note: this Gamma analysis 15/16 fit has ' parts '. With fewer than ' ...
                'five, the occasion SDs, and the coefficients and SEMs that depend on occasion ' ...
                'variance, can depend strongly on the prior for the occasion SDs ' ...
                '(priors.gamma.dynamic_trt_occ_sd_family and dynamic_trt_occ_sd_scale). The ' ...
                'exported table headers carry the full notice. See the analyses 15/16 section ' ...
                'of documentation/priors_and_sensitivity.md.']);
        end

        % ------------------------------------------------------------ readers

        function lines = savedLines(file)
            %Text read back from a saved export (see the class help).
            [~, ~, ext] = fileparts(file);
            if strcmpi(ext, '.xlsx')
                C = G110WorkbookHarness.content(file);
                C = C(:);
                lines = C(~cellfun(@isempty, C));
            else
                recs = G107ExportFixtures.parseCsv(fileread(file));
                lines = cellfun(@(r) strjoin(r, ','), recs, 'UniformOutput', false);
                lines = lines(:);
            end
        end
    end

    methods (Static, Access = private)
        function r = rel(subject)
            n = 5; rep = @(x) repmat(x, n, 1);
            r = struct('analysis', 'ic_diff_dynrel_trt', 'family', 'gamma', 'gammascale', 2, ...
                'ndim', 1, 'dim_names', {{'dim1'}});
            if subject; r.analysis = 'ic_diff_dynrel_sserrvar_trt'; end
            values = struct('b', rep([1.2 1.0]), 'b_sigma', rep([-.3 -.1]), ...
                'b_dim', rep([.1 -.05]), 'b_sigma_dim', rep([.08 -.02]), ...
                'sd_id', rep([.25 .3 .35 .4]), 'sd_trl', rep([.1 .12]), ...
                'sd_occ', rep([.15 .18]), 'sd_tid', rep([.08 .07]), ...
                'sd_oid', rep([.09 .1]), 'sd_to', rep([.05 .06]), ...
                'cor_t', rep(.3), 'cor_o', rep(.2), 'cor_pt', rep(.15), ...
                'cor_po', rep(-.1), 'cor_ot', rep(.25));
            values.cor_id = repmat(reshape(eye(4), 1, 4, 4), n, 1, 1);
            values.cor_id(:, 1, 2) = .4; values.cor_id(:, 2, 1) = .4;
            r.out = struct();
            f = fieldnames(values);
            for k = 1:numel(f); r.out.(f{k}) = {num2cell(values.(f{k}))}; end
            r.out.labels = {'none'}; r.out.dimz = {[-1; 0; 1]};
            r.out.ntrials = 5; r.out.ntrials_ev = [3; 7]; r.out.nocc = 4;
            r.out.elabels = {'A'; 'B'}; r.out.glabels = {'none'};
            r.out.er_var_ss1 = {num2cell(rep([-.4 -.3 -.2]))};
            r.out.er_var_ss2 = {num2cell(rep([-.2 -.1 0]))};
            r.out.ssinfo = {table((1:3)', [2; 3; 1], [-1; 0; 1], [3; 4; 5], [7; 8; 9], [5; 6; 7], ...
                4*ones(3, 1), 4*ones(3, 1), 'VariableNames', ...
                {'id', 'id2', 'z1', 'trls1', 'trls2', 'trls', 'occs1', 'occs2'})};
        end
    end
end
