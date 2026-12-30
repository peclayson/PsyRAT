classdef TestGammaPairedModeratedResults < PsyRATTestBase
    % What users read for Gamma analyses 17 and 18 (two events from the same trials,
    % with one or two moderators): from the stored draws to the report, against
    % formulas written here from the model. No CmdStan and no data file.
    %
    % The reference shares no code with the toolbox. A score of event e is
    %     exp(alpha_e(z) + sum of Gaussian effects) * W_e,
    % where W_e has a Gamma distribution with mean 1 and shape nu_e(z)/2, and a Gaussian
    % copula with correlation rho_e joins the two W of a trial. Two scores that share a
    % set of facets have the mean product m_a*m_b*exp(sum of the shared effects'
    % covariances). Each variance or covariance component is the inclusion-exclusion sum
    % of these mean products over the subsets of its facets (localComponents).
    %
    % Copyright (C) 2026 Peter E. Clayson
    % SPDX-License-Identifier: GPL-3.0-or-later

    properties (TestParameter)
        Analysis   = {17, 18};
        Moderators = {1, 2};
    end

    methods (Test)
        function testReportAgreesWithTheModel(testCase, Analysis, Moderators)
            % Two groups, all three coefficient types of analysis 18, the fitted number
            % of trials (16.5 is rounded) with 95% intervals, and a chosen projection with
            % 80% intervals.
            [pd,draws] = localResult(Analysis, Moderators);
            types = 1:3; if Analysis == 17, types = 3; end
            names = {'equivalence (occasion fixed)','stability (trial fixed)','equivalence and stability (both random)'};
            for type = types
                for chosen = [false true]
                    args = {}; trials = [17 23]; visits = [1 1]; width = .95;
                    if chosen, args = {'obs',7,'CI',.8}; trials = [7 7]; width = .8; end
                    if chosen && Analysis == 18, args = [args {'nocc',2}]; visits = [2 2]; end %#ok<AGROW>
                    report = psyrat_report(pd,'ngrid',3,'reltype',type,args{:});
                    note = {sprintf('Gamma %d ',Analysis)};
                    if Analysis == 18, note = [note names(type) {sprintf('occasion n''=%d',visits(1))}]; end %#ok<AGROW>
                    for k = 1:numel(note), testCase.verifySubstring(report.estimand_note, note{k}); end
                    for g = 1:2
                        st = report.strata(g); z2 = 0; if Moderators == 2, z2 = st.z2; end
                        for a = 1:numel(st.z1)
                            for c = 1:numel(z2)
                                z = st.z1(a); at = a;
                                if Moderators == 2, z = [z z2(c)]; at = sub2ind(size(st.G.pt),a,c); end
                                want = localModel(draws{g},z,trials(g),visits(g),type);
                                for f = {'G','D','ICCg','ICCd','residual_covariance'}
                                    got = [st.(f{1}).pt(at) st.(f{1}).ll(at) st.(f{1}).ul(at)];
                                    ref = localSummary(want.(f{1}), width);
                                    if Analysis == 17 && strcmp(f{1},'residual_covariance')
                                        testCase.verifyTrue(isnan(got(1)), 'Its mean does not exist.');
                                        got(1) = []; ref(1) = [];
                                    end
                                    testCase.verifyEqual(got, ref, 'RelTol', 1e-9, 'AbsTol', 1e-12, ...
                                        sprintf('analysis %d, type %d, group %d, %s', Analysis, type, g, f{1}));
                                end
                                if Analysis == 18
                                    testCase.verifyEqual(st.sige_pt(at), mean(want.residual_sd), 'RelTol', 1e-9);
                                end
                            end
                        end
                    end
                end
            end
        end

        function testComponentsAtZero(testCase, Moderators)
            % The table of components at moderators of zero. Analysis 17 gives intervals
            % only, analysis 18 gives means as well.
            zero = zeros(1,Moderators);
            [pd,draws] = localResult(17, Moderators);
            T = psyrat_report(pd,'ngrid',3,'obs',7).tables.varcomp; T = T(T.stratum=="g1",:);
            w = localModel(draws{1},zero,7,1,3);
            names = {'sigma^2_p,1(0)','sigma^2_p,2(0)','sigma_p,12(0)','sigma^2_i,1(0)', ...
                'sigma^2_i,2(0)','sigma_i,12(0)','sigma^2_pi,e,1(0)','sigma^2_pi,e,2(0)','sigma_pi,e,12(0)'};
            order = [w.A(:,1) w.B(:,1) w.C(:,1) w.A(:,2) w.B(:,2) w.C(:,2) w.A(:,7) w.B(:,7) w.C(:,7)];
            localVerifyRows(testCase, T, names, order, false);
            localVerifyRows(testCase, T, {'alpha_1(0)','s_p,2','s_i,1','rho_p'}, ...
                [draws{1}.b(:,1) draws{1}.sd(:,2,1) draws{1}.sd(:,1,2) draws{1}.cor(:,1)], true);

            [pd,draws] = localResult(18, Moderators);
            report = psyrat_report(pd,'ngrid',3,'obs',7,'nocc',2,'reltype',3);
            T = report.tables.varcomp; T = T(T.stratum=="g1",:);
            w = localModel(draws{1},zero,7,2,3); facet = {'p','t','v','pt','pv','tv','ptv,e'};
            names = {'Person','Trial','Visit','Person x trial','Person x visit','Trial x visit','Three-way + observation'};
            for k = 1:7
                symbols = strcat({'var_A_','var_B_','cov_AB_','var_diff_'},facet{k});
                localVerifyRows(testCase, T, symbols, ...
                    [w.A(:,k) w.B(:,k) w.C(:,k) w.A(:,k)+w.B(:,k)-2*w.C(:,k)], true);
                [~,at] = ismember(symbols,T.symbol);
                testCase.verifyEqual(cellstr(T.component(at))', strcat(names{k}, {' event A variance', ...
                    ' event B variance',' event covariance',' difference variance'}, ' at z = 0'));
            end
            % The table of components at the first value of every moderator.
            C = report.tables.components; st = report.strata(1); z = st.z1(1);
            keep = C.Stratum=="g1" & C.z1==z;
            if Moderators == 2, z = [z st.z2(1)]; keep = keep & C.z2==z(2); end
            C = C(keep,:); w = localModel(draws{1},z,7,2,3);
            testCase.assertSize(C, [7 width(C)]); testCase.verifyEqual(cellstr(C.Component)', names);
            low = @(x) localColumn(x,2); high = @(x) localColumn(x,3);
            testCase.verifyEqual([C.var_A C.var_B C.cov_AB C.var_difference], ...
                [mean(w.A)' mean(w.B)' mean(w.C)' mean(w.A+w.B-2*w.C)'], 'RelTol', 1e-9);
            testCase.verifyEqual([C.cov_AB_low C.cov_AB_high C.var_B_low C.var_difference_high], ...
                [low(w.C) high(w.C) low(w.B) high(w.A+w.B-2*w.C)], 'RelTol', 1e-9);
        end

        function testSurfaceTableOfSmallScores(testCase, Analysis, Moderators)
            % The table that is exported. Scores 1,000 times smaller: the covariances are of
            % the order of 1e-7 and must not be rounded away.
            [pd,draws] = localResult(Analysis, Moderators);
            pd.rel.out.b{1} = num2cell(draws{1}.b - log(1000)); draws{1}.b = draws{1}.b - log(1000);
            T = psyrat_report(pd,'ngrid',3,'obs',7).tables.surface; T = T(string(T.Stratum)=="g1",:);
            testCase.assertEqual(height(T), 3^Moderators);
            for a = 1:height(T)
                z = T.z1(a); if Moderators == 2, z = [z T.z2(a)]; end %#ok<AGROW>
                model = localModel(draws{1},z,7,1,3); want = localSummary(model.residual_covariance);
                testCase.verifyEqual([T.Generalizability(a) T.GLow(a) T.GHigh(a)], ...
                    localSummary(model.G), 'AbsTol', 6e-5);
                testCase.verifyEqual([T.Dependability(a) T.DLow(a) T.DHigh(a)], ...
                    localSummary(model.D), 'AbsTol', 6e-5);
                testCase.verifyEqual([T.CovarianceLow(a) T.CovarianceHigh(a)], want(2:3), 'RelTol', 6e-4);
                if Analysis == 18
                    testCase.verifyEqual(T.PooledResidualCovariance(a), want(1), 'RelTol', 6e-4);
                end
                icc = matlab.lang.makeValidName({'ICC (rel)','ICC (abs)'});
                testCase.verifyEqual([T.(icc{1})(a) T.(icc{2})(a)], ...
                    [mean(model.ICCg) mean(model.ICCd)], 'AbsTol', 6e-5);
            end
        end

        function testMeansOfAnalysis18NeedTheKnownPriors(testCase)
            % A saved program with another prior for the visit SDs: intervals stay, the
            % means of variances and covariances are withheld, for that group only.
            pd = localResult(18, 1); before = psyrat_report(pd,'ngrid',3);
            code = pd.rel.stan_in{2};
            at = strcmp(strtrim(code),'sd_occ ~ normal(0, 0.35);'); testCase.assertEqual(nnz(at), 1);
            code{at} = '  sd_occ ~ student_t(3, 0, 0.35);'; pd.rel.stan_in{2} = code;
            after = psyrat_report(pd,'ngrid',3);
            testCase.verifyEqual([after.strata.raw_means_verified], [true false]);
            testCase.verifyEqual(after.strata(1), before.strata(1));
            testCase.verifyEqual(after.strata(2).G, before.strata(2).G);
            testCase.verifyTrue(all(isnan(after.strata(2).residual_covariance.pt)));
            testCase.verifyEqual(after.strata(2).residual_covariance.ll, before.strata(2).residual_covariance.ll);
            C = after.tables.components; B = before.tables.components; g = C.Stratum=="g2";
            testCase.verifyTrue(all(isnan([C.var_A(g);C.var_B(g);C.cov_AB(g);C.var_difference(g)])));
            testCase.verifyEqual(C.var_A_high, B.var_A_high);
            testCase.verifyEqual(C(~g,:), B(~g,:));
            % The same in the table at moderators of zero: 28 variances and covariances, and
            % the copula correlation, whose mean does not depend on that prior.
            T = after.tables.varcomp; B = before.tables.varcomp; number = @(v) str2double(string(v));
            g = T.stratum=="g2"; raw = g & startsWith(string(T.symbol),{'var_','cov_'});
            testCase.verifyEqual(nnz(raw), 28); testCase.verifyTrue(all(isnan(number(T.estimate(raw)))));
            testCase.verifyEqual(T.estimate(~raw), B.estimate(~raw));
            testCase.verifyEqual([T.ci_lower T.ci_upper], [B.ci_lower B.ci_upper]);
        end

        function testATinySdIsValid(testCase)
            % The variance of an effect with an SD below about 1e-8 rounds to zero, its
            % covariance with the other event does not. One such draw among thousands
            % must not refuse the result.
            for analysis = [17 18]
                [~,draws] = localResult(analysis, 1);
                for larger = 0:2              % one event a thousand times as large as the other
                    d = draws{1}; if larger, d.b(:,larger) = d.b(:,larger) + log(1000); end
                    for effect = 1:size(d.sd,3)
                        for event = 1:2
                            zero = d; zero.sd(5,event,effect) = 0;
                            want = localProduction(zero);
                            for s = [1e-6 1e-8 1e-9 1e-11 1e-14]
                                tiny = d; tiny.sd(5,event,effect) = s;
                                got = localProduction(tiny);
                                testCase.verifyEqual(got, want, 'AbsTol', 1e-5, sprintf( ...
                                    'analysis %d, effect %d, event %d, SD %g', analysis, effect, event, s));
                            end
                        end
                    end
                end
            end
        end

        function testComponentsOutOfRangeAreRefused(testCase, Analysis)
            % A draw whose variances overflow has no coefficient.
            [~,draws] = localResult(Analysis, 1); d = draws{1}; d.b(5,:) = 400;
            wrong = {'psyrat:gamma17Draws','psyrat:gamma18Moments'};
            testCase.verifyError(@() localProduction(d), wrong{Analysis-16});
        end

        function testLowShapesAreSettledForAllDrawsAtOnce(testCase)
            % nu near 2, as for the power of a single trial. The quantiles of the Gamma
            % distribution with shape 1 are elementary, so the reference needs none of the
            % functions of the toolbox. A rule that takes one draw at a time takes minutes
            % for a surface and must not be needed here.
            n = 400; rho = linspace(-.9,.9,n)'; nu = 2*ones(n,2);
            profile clear; profile on; stop = onCleanup(@() profile('off'));
            q = psyrat_gamma_shared_unitcov(nu, rho);
            info = profile('info'); clear stop;
            testCase.verifyFalse(any(strcmp({info.FunctionTable.FunctionName},'psyrat_gamma_copula_rescov')), ...
                'The one-draw rule was used.');
            for k = [1 50 137 200 266 351 n]
                testCase.verifyEqual(q(k), localUnitCov([2 2],rho(k)), 'AbsTol', 1e-8);
            end
            % Other shapes, compared as a share of the largest possible covariance. For the
            % first one order 24 is wrong by more than 1e-5.
            nu = [.6 .9; 1 1; 1.5 20; 3 2.2; 10 18; 60 5; .1 .1; .2 7];
            rho = [.8; -.5; .3; .9; .6; -.9; .7; .4];
            testCase.verifyLessThan(localUnitCovError(nu, rho), 5e-9);
            % Only draws that have not settled go on: orders 12 and 24 for both events of
            % the first draw, 12, 24 and 48 for those of the second.
            [~,count] = psyrat_gamma_shared_unitcov([36 24; 2 2], [.5; .5]);
            testCase.verifyEqual(count, 10);
        end

        function testVeryLowShapesDoNotStopTheReport(testCase)
            % With two moderators the surface includes the corners, where nu of single draws
            % is far below its value at the center. Order 96 is the last there; each limit
            % is about twice the error that was measured.
            nu = [.05 .05; .05 2; 20 .07; .01 .6; 1e-4 3; 1e-4 1e-4; 1e-7 .2];
            rho = [.6; -.4; .9; .5; -.8; .95; .95];
            testCase.verifyLessThan(localUnitCovError(nu, rho), [8e-8;8e-8;8e-8;6e-6;4e-4;4e-4;4e-3]);
            % One such draw among ordinary ones: G and D are reported and are right.
            for analysis = [17 18]
                [~,draws] = localResult(analysis, 1); d = draws{1}; d.b_nu(5,:) = log([.02 6]);
                want = localModel(d, 0, 20, 1+(analysis==18), 3); G = want.G; D = want.D;
                want = [G D];
                if analysis == 17, G = localSummary(G); D = localSummary(D); want = [G(1) D(1) G(2) D(3)]; end
                testCase.verifyEqual(localProduction(d), want, 'RelTol', 1e-6);
            end
        end

        function testManyDrawsShareOneGridOfShapes(testCase)
            % A surface over two moderators asks for 625 covariances of all draws. The slow
            % part, the quantiles of the Gamma distribution, must not grow with the draws.
            % Small groups of the same draws are computed without the grid.
            rng(12345); n = 6000; rho = 1.9*rand(n,1)-.95;
            for shapes = [9.6 1.1 .1; 19.3 2.4 .9]
                nu = shapes'.*exp(.15*randn(n,2)); bound = 2./sqrt(prod(nu,2));
                [q,count] = psyrat_gamma_shared_unitcov(nu, rho);
                testCase.verifyLessThan(count, n/2);
                for first = 1:60:601
                    k = first:first+59;
                    [few,count] = psyrat_gamma_shared_unitcov(nu(k,:), rho(k));
                    testCase.verifyGreaterThanOrEqual(count, 2*2*60);
                    testCase.verifyLessThan(max(abs(q(k)-few)./bound(k)), 1e-10);
                end
            end
        end

        function testCaptionStartsRightOfTheSaveButton(testCase, Analysis)
            pd = localResult(Analysis, 1);
            psyrat_dynrelplot(psyrat_dynrel_summary(pd.rel,'ngrid',3)); fig = gcf;
            testCase.addTeardown(@() close(fig));
            caption = findall(fig,'Tag','psyrat_shared_pair_caption');
            button = findall(fig,'Style','pushbutton','String','Save figure (PNG/PDF)');
            testCase.assertNumElements(caption, 1); testCase.assertNumElements(button, 1);
            testCase.verifySubstring(char(caption.String), sprintf('Gamma %d', Analysis));
            % At the width that the plot asks for; a new window can report another size.
            right = button.Position(1) + button.Position(3);
            testCase.verifyGreaterThan(caption.Position(1)*950, right);
            testCase.verifyLessThanOrEqual(caption.Position(1)+caption.Position(3), 1);
        end

        function testAColorBarStaysClearOfTheNextPanel(testCase, Analysis)
            % Two moderators, two groups: each panel has a color bar with numbers and a title.
            pd = localResult(Analysis, 2);
            psyrat_dynrelplot(psyrat_dynrel_summary(pd.rel,'ngrid',3)); fig = gcf;
            testCase.addTeardown(@() close(fig)); drawnow;
            axs = findobj(fig,'Type','axes'); bars = findobj(fig,'Type','colorbar');
            testCase.assertNumElements(axs, 2); testCase.assertNumElements(bars, 2);
            [~,k] = sort(arrayfun(@(a) a.Position(1),axs)); axs = axs(k);
            [~,k] = sort(arrayfun(@(b) b.Position(1),bars)); first = bars(k(1)).Position;
            testCase.verifyGreaterThan(axs(2).Position(1)-axs(2).TightInset(1), first(1)+first(3)+.05);
            % The labels below the panels end above the Save button (38 of 520 pixels), and
            % the titles above them inside the window.
            for a = axs'
                testCase.verifyGreaterThan(a.Position(2)-a.TightInset(2), 38/520);
                testCase.verifyLessThanOrEqual(a.Position(2)+a.Position(4)+a.TightInset(4), 1);
                % The toolbar button of the axes would lie on the end of the title.
                testCase.verifyTrue(isempty(a.Toolbar) || ~a.Toolbar.Visible);
            end
        end

        function testAFitIsStoredAsTheReportReadsIt(testCase, Analysis, Moderators)
            % The statement that stores a fit, run on a stand-in with the draws in the
            % shapes of the program (slopes: draws x terms x events). The made-up results
            % above have the form that the report reads: every block present, the slopes of
            % both events of term 1 first, then of term 2, then of the product.
            [~,draws] = localResult(Analysis, Moderators); d = draws{2}; want = localStored(d);
            fit = want; fit.b_dim = d.b_dim; fit.b_nu_dim = d.b_nu_dim;
            lines = localSource(testCase);
            at = find(strcmp(strtrim(lines),'REL.out = psyrat_extract_shared_gamma(fit,REL.out,i, ...'));
            testCase.assertNumElements(at, 2); at = at(Analysis-16);        % analysis 17, then 18
            last = at + find(endsWith(lines(at+1:end),'});'),1);
            store = localHarness(testCase, [{'function out = NAME(fit)'; 'REL.out = struct(); i = 2;'}; ...
                lines(at:last); {'out = REL.out;'; 'end'}; localFunction(testCase, lines, 'psyrat_extract_shared_gamma')]);
            out = store(PsyRATFakeStanFit(fit));
            testCase.verifyEqual(sort(fieldnames(out)), sort(fieldnames(want)));
            for f = intersect(fieldnames(want),fieldnames(out))'
                testCase.verifyEqual(cell2mat(out.(f{1}){1,2}), want.(f{1}), f{1});
            end
        end

        function testConvergenceListOfAnalysis17(testCase)
            % TestConvPrefixCoverage compares list 117 with the program of analysis 17. Here:
            % that program is fitted and checked with that list.
            lines = localSource(testCase);
            mark = find(strcmp(strtrim(lines),'diagCode = 117;')); testCase.assertNumElements(mark, 1);
            first = find(strcmp(lines(1:mark),'            if gamma17'),1,'last');
            last = mark + find(strcmp(lines(mark+1:end),'            end'),1);
            choose = localHarness(testCase, [ ...
                {'function out = NAME(gamma17)'; 'priors = []; threading.enabled = false;'}; lines(first:last); ...
                {'out = {diagCode, stan_in};'; 'end'; ...
                 'function s = psyrat_build_stan_diff_copula_fixnu_chisq(~,~,moderated), if moderated, s = ''Gamma''; end, end'; ...
                 'function s = psyrat_build_stan_diffdynrel_rescor(varargin), s = ''Gaussian''; end'}]);
            testCase.verifyEqual(choose(true), {117, 'Gamma'});
            testCase.verifyEqual(choose(false), {10, 'Gaussian'});
            next = last + find(contains(lines(last+1:end),'psyrat_storeconv(fit,'),1);
            testCase.verifyEqual(strtrim(lines{next}), 'REL.out.conv.data{end+1} = psyrat_storeconv(fit,diagCode);');
        end

        function testSamplerCall(testCase)
            % The settings and start values that reach the sampler. A user's setting wins.
            [err,args] = localRun(testCase, localScores(false), {});
            testCase.assertEqual(err.identifier, 'PsyRAT:emitModelOnly');
            testCase.verifyEqual(args.control.delta, 0.90);
            testCase.verifyTrue(isfile(args.init), 'Analysis 17 starts from a file.');
            start = jsondecode(fileread(args.init)); T = localScores(false);
            testCase.verifyEqual(exp(start.b(:))', [median(T.meas(T.event=="A")) median(T.meas(T.event=="B"))], ...
                'RelTol', 1e-12);
            testCase.verifyEqual(start.rho_e, 0);
            [~,args] = localRun(testCase, localScores(false), {'adapt_delta',0.97,'max_treedepth',13});
            testCase.verifyEqual([args.control.adapt_delta args.control.max_treedepth], [0.97 13]);

            [err,args] = localRun(testCase, localScores(true), {});
            testCase.assertEqual(err.identifier, 'PsyRAT:emitModelOnly');
            testCase.verifyEqual(args.init, 0.1);
            testCase.verifyEqual(args.control, struct('delta',0.92,'max_treedepth',12));
        end

        function testTheOutputFolderMayBeRelativeOrWrittenWithATilde(testCase)
            % Java does not count '~/runs' as an absolute path; the folder is there. The
            % start file of analysis 17 shows the folder that a run of 17 or 18 uses.
            testCase.assumeFalse(ispc, 'A tilde stands for the home folder on macOS and Linux.');
            home = tempname; mkdir(fullfile(home,'runs')); testCase.addTeardown(@() rmdir(home,'s'));
            testCase.addTeardown(@setenv, 'HOME', getenv('HOME')); setenv('HOME', home);
            testCase.addTeardown(@cd, cd(home)); [~,want] = fileattrib(fullfile(home,'runs'));
            for folder = {'~/runs','runs'}
                [err,args] = localRun(testCase, localScores(false), {}, folder{1});
                testCase.assertEqual(err.identifier, 'PsyRAT:emitModelOnly');
                testCase.verifyEqual(fileparts(args.init), want.Name, folder{1});
            end
        end

        function testTheProgramReceivesTheTable(testCase, Analysis, Moderators)
            % Rows in random order: the k-th score of one event in a cell is paired with the
            % k-th score of the other. Moderators are standardized over the participants;
            % two moderators are followed by their product.
            visits = Analysis == 18; T = localScores(visits); person = str2double(extractAfter(T.id,"P"));
            T.dim1 = mod(5*person,14); if Moderators == 2, T.dim2 = person.^2; end
            T = T(RandStream('twister','Seed',7).randperm(height(T)),:);
            [err,~,data] = localRun(testCase, T, {});
            testCase.assertEqual(err.identifier, 'PsyRAT:emitModelOnly');
            n = height(T)/2; testCase.assertEqual(data.NOBS, n);
            cells = [data.ID data.TRL]; if visits, cells = [cells data.OCC]; end
            testCase.verifySize(unique(cells,'rows'), size(cells));
            ids = unique(T.id); value = zeros(numel(ids),0); person = str2double(extractAfter(ids,"P"));
            value(:,1) = mod(5*person,14); if Moderators == 2, value(:,2) = person.^2; end
            value = (value-mean(value))./std(value); if Moderators == 2, value(:,3) = prod(value,2); end
            testCase.verifyEqual(data.KDIM, size(value,2));
            testCase.verifyEqual(reshape(data.Xdim_vec,n,[]), value(data.ID,:), 'AbsTol', 1e-12);
            % Event 1 is the first in the table sorted by participant, for analysis 18 also
            % by visit and event.
            first = "A"; if ~visits, first = T.event(find(T.id==ids(1),1)); end
            want = zeros(n,2);
            for k = 1:n
                in = T.id==ids(data.ID(k)); if visits, in = in & T.time=="V"+data.OCC(k); end
                one = T.meas(in & T.event==first); two = T.meas(in & T.event~=first);
                want(k,:) = [one(data.TRL(k)) two(data.TRL(k))];
            end
            testCase.verifyEqual([data.meas1 data.meas2], want);
        end

        function testAllGroupsShareTheScaleOfAModerator(testCase, Analysis)
            % Two groups with different means of the moderator. It is standardized over all
            % participants, so that a value means the same in every group. The run stops at
            % the sampler call of the first group.
            T = localScores(Analysis == 18); [ids,~,who] = unique(T.id); n = numel(ids);
            value = (1:n)'.^2; T.dim1 = value(who);
            T.group = repmat("g1",height(T),1); T.group(who > n/2) = "g2";
            [err,~,data] = localRun(testCase, T, {});
            testCase.assertEqual(err.identifier, 'PsyRAT:emitModelOnly');
            z = (value-mean(value))/std(value);
            testCase.verifyEqual(unique(data.Xdim_vec), z(1:n/2), 'AbsTol', 1e-12);
        end

        function testStoredCountsAndModerators(testCase, Analysis, Moderators)
            % The median number of trials, per participant for analysis 17 and per
            % participant and visit for analysis 18, the number of visits, and the moderator
            % values of each participant. The statements that store them run here on made-up
            % pairs with unequal counts.
            lines = localSource(testCase); from = @(k,text) k-1+find(contains(lines(k:end),text),1);
            top = from(1, sprintf('diagCode = %d;',Analysis+100)); first = from(top, 'REL.out.ntrials(:,end+1)');
            last = first; if Analysis == 18, last = from(first, 'REL.out.nocc(:,end+1)'); end
            values = from(last, 'if ndim == 1'); done = values-1+find(strcmp(lines(values:end),'            end'),1);
            store = localHarness(testCase, [{'function out = NAME(pairdata,darray,ndim)'; ...
                'i = 2; REL.out = struct(''ntrials'',[],''nocc'',[],''dimz'',{{}});'}; lines([first:last values:done]); ...
                {'out = REL.out;'; 'end'}; localFunction(testCase, lines, 'psyrat_stable_group_index'); ...
                localFunction(testCase, lines, 'psyrat_nobs')]);
            pairs.ID = [1 1 1 1 2 2 2 2 3 3 3 3 3 3]'; pairs.OCC = [1 1 2 2 1 1 1 2 1 1 1 1 1 1]';
            T = table(repelem({'a';'b';'c'},2),repelem([.5;-1;2],2),repelem([3;1;-4],2), ...
                'VariableNames',{'id','Dim1_z','Dim2_z'});
            out = store(pairs, struct('data',{{[],T}}), Moderators);
            want = [4 2]; testCase.verifyEqual(out.ntrials, want(Analysis-16));   % cells of 2, 2, 3, 1 and 6 trials
            if Analysis == 18, testCase.verifyEqual(out.nocc, 2); end
            z = [.5 3;-1 1;2 -4]; testCase.verifyEqual(out.dimz, {z(:,1:Moderators)});
        end

        function testUnsupportedChoicesStopBeforeSampling(testCase)
            for visits = [false true]
                err = localRun(testCase, localScores(visits), {'dispersion',1});
                testCase.verifyEqual(err.identifier, 'varargin:dispersion');
            end
            % Analysis 18 reports means of variances. They need prior scales below 0.5, for
            % each of the six effects.
            for effect = {'u','trl','occ','trlxid','occxid','trlxocc'}
                priors = psyrat_default_priors; priors.gamma.(['sig_' effect{1}]) = 0.5;
                err = localRun(testCase, localScores(true), {'priors',priors});
                testCase.verifyEqual(err.identifier, 'psyrat:gamma18PriorScale', effect{1});
            end
        end

        function testAnIncompletePairStopsBeforeTheFirstGroupIsSampled(testCase)
            % The missing score is in the second group. The emit hook would stop the run
            % at the first group's sampler call, so its error must not appear.
            T = localScores(true);
            T.group = repmat("g1",height(T),1); T.group(ismember(T.id,["P11" "P12" "P13" "P14"])) = "g2";
            T = T([find(T.group=="g1");find(T.group=="g2")],:);
            err = localRun(testCase, T, {});
            testCase.assertEqual(err.identifier, 'PsyRAT:emitModelOnly');
            counts = {'3 scores of A and 4 of B','4 scores of A and 3 of B'};
            for e = 1:2
                gone = find(T.id=="P12" & T.time=="V2" & T.event==char('A'+e-1),1);
                err = localRun(testCase, T([1:gone-1 gone+1:end],:), {});
                testCase.verifyEqual(err.identifier, 'psyrat:gamma18Pairs');
                testCase.verifySubstring(err.message, 'P12'); testCase.verifySubstring(err.message, 'V2');
                testCase.verifySubstring(err.message, counts{e});
            end
        end

        function testDivergencesNameTheSettingToRaise(testCase)
            pd = localResult(17, 1); pd.rel.out.conv.ndivergent = 3;
            pd.rel.out.conv.data{1}{1,4} = 3; pd.rel.out.conv.data{2}{1,4} = 0;
            [text,ask] = psyrat_convergence_notice(pd.rel);
            testCase.verifyTrue(ask); testCase.verifySubstring(text, '3 divergent transition(s)');
            testCase.verifySubstring(text, 'higher Adapt delta than this run used');
            % Without the record of one group the others still count.
            pd.rel.out.conv = struct('data',{pd.rel.out.conv.data(1)});
            testCase.verifySubstring(psyrat_convergence_notice(pd.rel), 'Recorded subtotal across available tables = 3');
        end
    end
end

% ------------------------------------------------------------------ made-up results
function [pd,draws] = localResult(analysis, moderators)
% A stored result with two groups and 60 draws per group around ordinary values.
stream = RandStream('twister','Seed',42); n = 60; terms = 2*moderators-1; % one slope, or two and their product
sd = cat(3,[.35 .28],[.25 .20]); cor = [.45 -.30];                        % person, trial
if analysis == 18
    sd = cat(3,sd,[.17 .21],[.19 .14],[.13 .15],[.11 .18]);                % visit, PT, PV, TV
    cor = [cor -.30 -.25 .40 .35];
end
draws = cell(1,2);
for g = 1:2
    d.b = log([4 7]) + .1*stream.randn(n,2); d.b_nu = log([10 18]) + .1*stream.randn(n,2);
    d.b_dim = .1*stream.randn(n,terms,2) + reshape((1:2*terms)/20,1,terms,2);
    d.b_nu_dim = .1*stream.randn(n,terms,2) - reshape((1:2*terms)/25,1,terms,2);
    d.sd = sd.*exp(.1*stream.randn(n,2,size(sd,3))); d.cor = cor + .1*(stream.rand(n,numel(cor))-.5);
    d.rho_e = .5 + .3*(stream.rand(n,1)-.5);
    draws{g} = d;
end
rel = struct('family','gamma','ndim',moderators,'gammascale',1,'dispersion',2,'engine','cmdstan');
rel.analysis = 'ic_diff_dynrel_rescor'; if analysis == 18, rel.analysis = 'ic_diff_dynrel_trt_rescor'; end
names = {'one','two'}; rel.dim_names = names(1:moderators);
rel.diff_names = {'A';'B'}; rel.events = {'A';'B'}; rel.groups = {'g1','g2'};
for g = 1:2
    s = localStored(draws{g});
    for f = fieldnames(s)', rel.out.(f{1}){1,g} = num2cell(s.(f{1})); end
end
rel.out.labels = {'g1','g2'}; rel.out.glabels = {'g1','g2'}; rel.out.elabels = [rel.diff_names rel.diff_names];
head = [{'name','n_eff','r_hat',0};cell(1,4)];
rel.out.conv = struct('converged',1,'ndivergent',0); rel.out.conv.data = {head,head};
rel.out.ntrials = [16.5 23]; z = [-1.3 .7;-.2 -1.1;.4 .2;1.1 .9]; z = z(:,1:moderators);
rel.out.dimz = {z,z*1.2};
if analysis == 18
    rel.out.nocc = [3 2]; root = fileparts(fileparts(which('TestGammaPairedModeratedResults')));
    code = strsplit(strtrim(fileread(fullfile(root,'tests','golden','stan','gamma18_shared_shape.stan'))),newline);
    rel.stan_in = {code(:),code(:)};
end
pd = struct('rel',rel);
end

function s = localStored(d)
% The draws under the names and in the shapes that a fit stores.
s = struct('b',d.b,'b_nu',d.b_nu,'rho_e',d.rho_e,'sd_id',d.sd(:,:,1),'sd_trl',d.sd(:,:,2));
for f = {'b_dim','b_nu_dim'}
    v = d.(f{1}); w = zeros(size(v,1),2*size(v,2));
    w(:,1:2:end) = v(:,:,1); w(:,2:2:end) = v(:,:,2); s.(f{1}) = w;
end
if size(d.sd,3) == 2
    c = ones(size(d.b,1),2,2); c(:,1,2) = d.cor(:,1); c(:,2,1) = d.cor(:,1);
    s.cor_id = c; s.cor_i = d.cor(:,2);
else
    names = {'occ','tid','oid','to'}; short = {'p','t','o','pt','po','ot'};
    for k = 1:4, s.(['sd_' names{k}]) = d.sd(:,:,k+2); end
    for k = 1:6, s.(['cor_' short{k}]) = d.cor(:,k); end
end
end

function v = localProduction(d)
% G and D at a moderator of zero from the function that evaluates one surface point.
s = localStored(d);
if size(d.sd,3) == 2
    r = psyrat_rel_diffdynrel_gamma('b',s.b,'b_nu',s.b_nu,'b_dim',s.b_dim,'b_nu_dim',s.b_nu_dim, ...
        'sd_id',s.sd_id,'sd_trl',s.sd_trl,'cor_id',s.cor_id,'cor_i',s.cor_i,'rho_e',s.rho_e, ...
        'ndim',1,'z1',0,'obs',20,'CI',.95);
    v = [r.G.pt r.D.pt r.G.ll r.D.ul];
else
    r = psyrat_gamma18_draws(s,0,20,2,3); v = [r.G r.D];
end
end

% ------------------------------------------------------------ reference from the model
function w = localModel(d, z, trials, visits, type)
if numel(z) == 2, z = [z prod(z)]; end
al = d.b; nu = d.b_nu;
for e = 1:2, al(:,e) = al(:,e) + d.b_dim(:,:,e)*z'; nu(:,e) = nu(:,e) + d.b_nu_dim(:,:,e)*z'; end
nu = exp(nu); q = zeros(size(d.rho_e));
for k = 1:numel(q), q(k) = localUnitCov(nu(k,:),d.rho_e(k)); end
m = exp(al + squeeze(sum(d.sd.^2,3))/2); s1 = squeeze(d.sd(:,1,:)); s2 = squeeze(d.sd(:,2,:));
w.A = m(:,1).^2.*localComponents(s1.^2, 2./nu(:,1));
w.B = m(:,2).^2.*localComponents(s2.^2, 2./nu(:,2));
w.C = prod(m,2).*localComponents(d.cor.*s1.*s2, q);
w.residual_covariance = w.C(:,7);
D = w.A + w.B - 2*w.C; w.residual_sd = sqrt(D(:,7));
[w.G,w.D] = localCoefficients(D, trials, visits, type);
[w.ICCg,w.ICCd] = localCoefficients(D, 1, 1, type);
end

function V = localComponents(c, noise)
% Components person, trial, visit, person x trial, person x visit, trial x visit, rest,
% in units of the product of the two means. c: the effects' covariances, in that order
% (two columns for a design without visits). Facets are bits: person 1, trial 2, visit 4.
facets = [1 2 4 3 5 6 7]; full = zeros(size(c,1),7); full(:,1:size(c,2)) = c;
shared = ones(size(c,1),8);                       % shared(:,1+S): mean product given shared set S
for S = 1:7
    inside = bitand(facets(1:6),S) == facets(1:6);
    shared(:,1+S) = exp(sum(full(:,[inside false]),2));
end
V = zeros(size(full));
for k = 1:7
    for S = 0:7
        if bitand(S,facets(k)) == S
            V(:,k) = V(:,k) + (-1)^sum(bitget(facets(k)-S,1:3))*shared(:,1+S);
        end
    end
end
V(:,7) = V(:,7) + shared(:,8).*noise;             % observation part of the same trial
if size(c,2) == 2, V(:,7) = V(:,7) + V(:,4); V(:,4) = 0; end  % one visit: the rest is person x trial
end

function [G,D] = localCoefficients(V, n, o, type)
% type 1: within one set of visits, 2: over visits with the same trials, 3: over both.
u = V(:,1); e = V(:,7)/(n*o); a = V(:,6)/(n*o);
if type == 1, u = u + V(:,5)/o; else, e = e + V(:,5)/o; a = a + V(:,3)/o; end
if type == 2, u = u + V(:,4)/n; else, e = e + V(:,4)/n; a = a + V(:,2)/n; end
G = u./(u+e); D = u./(u+e+a);
end

function q = localUnitCov(nu, rho)
% Covariance of two Gamma variables with mean 1 joined by a Gaussian copula: a direct
% two-dimensional sum over the standard normal scores.
x = (-8.5:.05:8.5)'; h = zeros(numel(x),2); low = x <= 0; p = .5*erfc(abs(x)/sqrt(2));
for e = 1:2
    k = nu(e)/2;
    if k == 1
        h(:,e) = -log(.5*erfc(x/sqrt(2))) - 1;    % exponential distribution
    else
        h(low,e) = gammaincinv(p(low),k)/k - 1; h(~low,e) = gammaincinv(p(~low),k,'upper')/k - 1;
    end
end
W = exp(-(x.^2 - 2*rho*x.*x' + x'.^2)/(2*(1-rho^2)))/(2*pi*sqrt(1-rho^2))*.05^2;
q = h(:,1)'*W*h(:,2);
end

function e = localUnitCovError(nu, rho)
% Errors of the toolbox function as shares of the largest possible covariance.
q = psyrat_gamma_shared_unitcov(nu, rho); e = zeros(size(rho));
for k = 1:numel(rho), e(k) = abs(q(k)-localUnitCov(nu(k,:),rho(k)))*sqrt(prod(nu(k,:)))/2; end
end

function s = localSummary(x, width)
% Mean and equal-tail limits, 95% by default, interpolated between the draws at (i-.5)/n.
if nargin < 2, width = .95; end
x = sort(x); n = numel(x); at = @(p) min(max(n*p+.5,1),n);
limit = @(h) x(floor(h)) + (h-floor(h))*(x(ceil(h))-x(floor(h)));
s = [mean(x) limit(at((1-width)/2)) limit(at((1+width)/2))];
end

function v = localColumn(x, which)
v = zeros(size(x,2),1);
for k = 1:size(x,2), s = localSummary(x(:,k)); v(k) = s(which); end
end

function localVerifyRows(testCase, T, symbols, draws, withMean)
% The table prints numbers as text, so compare to its precision.
number = @(v) str2double(string(v));
for k = 1:numel(symbols)
    row = T(string(T.symbol)==symbols{k},:); testCase.assertSize(row, [1 width(T)], symbols{k});
    want = localSummary(draws(:,k)); got = [number(row.estimate) number(row.ci_lower) number(row.ci_upper)];
    if ~withMean
        testCase.verifyTrue(isnan(got(1)), symbols{k}); got(1) = []; want(1) = [];
    end
    testCase.verifyEqual(got, want, 'RelTol', 1e-3, 'AbsTol', 6e-4, symbols{k});
end
end

% ------------------------------------------------------------- runs up to the sampler
function T = localScores(visits)
% Fourteen made-up participants, four trials, two events, and two visits if asked.
[trial,person,event,visit] = ndgrid(1:4,1:14,1:2,1:1+visits); label = ["A" "B"];
T = table(compose("P%02d",person(:)), label(event(:))', ...
    3+.1*trial(:)+.2*person(:)+event(:)+.3*visit(:), (person(:)-7.5)/4, ...
    'VariableNames',{'id','event','meas','dim1'});
if visits, T.time = compose("V%d",visit(:)); end
end

function [err,args,data] = localRun(testCase, T, options, output)
% Run psyrat_computevarcomp until the hook stops it at the sampler call. args holds the
% name-value pairs of that call, data what the program would read.
folder = tempname; mkdir(folder); testCase.addTeardown(@() rmdir(folder,'s'));
if nargin<4, output = folder; end
names = {'PSYRAT_EMIT_MODEL_FILE','PSYRAT_EMIT_ARGS_FILE','PSYRAT_EMIT_DATA_FILE'};
files = {fullfile(folder,'model.stan'),fullfile(folder,'args.mat'),fullfile(folder,'data.mat')};
old = cellfun(@getenv,names,'UniformOutput',false);
restore = onCleanup(@() cellfun(@setenv,names,old)); %#ok<NASGU>
cellfun(@setenv,names,files); err = []; args = struct(); data = struct();
for f = T.Properties.VariableNames
    if isstring(T.(f{1})), T.(f{1}) = cellstr(T.(f{1})); end
end
try
    evalc(['psyrat_computevarcomp(''data'',T,''chains'',1,''warmup'',1,''sampling'',1,''seed'',12345,' ...
        '''showgui'',0,''verbose'',1,''cmdstanoutdir'',output,''family'',''gamma'',''sserrvar'',1,' ...
        '''diffest'',2,''diffwpcov'',2,''diffrescor'',2,''dynrel'',2,options{:})']);
catch err
end
if isfile(files{2})
    s = load(files{2}); args = cell2struct(s.sampler_args(2:2:end),s.sampler_args(1:2:end),2);
end
if isfile(files{3}), data = load(files{3}).stan_data; end
end

function lines = localSource(testCase)
file = fullfile(testCase.projectRoot(),'subroutines','estimation','psyrat_computevarcomp.m');
lines = strsplit(fileread(file),newline)';
end

function text = localFunction(testCase, lines, name)
first = find(startsWith(lines,'function ') & contains(lines,[' ' name '('])); testCase.assertNumElements(first, 1);
text = lines(first:first-1+find(startsWith([lines(first+1:end);{'function '}],'function '),1));
end

function handle = localHarness(testCase, lines)
% Write the lines as a function in a temporary folder and return its handle.
folder = tempname; [~,tail] = fileparts(folder); name = matlab.lang.makeValidName(['h' tail]);
mkdir(folder); testCase.addTeardown(@() rmdir(folder,'s'));
writelines(string(strrep(lines,'NAME(',[name '('])), fullfile(folder,[name '.m']));
addpath(folder); testCase.addTeardown(@() rmpath(folder)); handle = str2func(name);
end
