classdef TestGamma29Reporting < PsyRATTestBase
    % Deterministic reporting checks, no fit or recovery claim.
    methods (Test)
        function testMeansAndQuantilesByDefinition(t)
            R = fixture(1);
            [args,ssargs] = inputs(R);
            kinds = {'ce','cs','ces'};
            for rt = 1:3
                [T,d] = psyrat_ssrel_dodiffdynrel_trt_gamma_ls(args{:},ssargs{:}, ...
                    'nprime',[12 15 10 13],'nprime_o',2*ones(1,4),'reltype',rt);
                surf = psyrat_rel_dodiffdynrel_trt_gamma_ls(args{:},'z1',0, ...
                    'obs',[12 15 10 13],'nocc',2*ones(1,4),'reltype',rt);
                t.verifyTrue(all(isnan([surf.G.pt surf.D.pt surf.sige_pt])));
                t.verifyTrue(all(isfinite([surf.G.ll surf.D.ul surf.ICCg.pt surf.ICCd.pt])));
                t.verifyEqual(surf.gd_mean_status,"withheld (unequal counts)");
                t.verifyEqual(isnan(T.gen_pt),[true;false;true]);
                t.verifyEqual(isnan(T.dep_pt),[true;false;true]);
                t.verifyTrue(all(isnan([T.gen_pt_std;T.dep_pt_std])));
                checkWithheld(t,T);
                % Audit outputs continue to expose every draw. The middle
                % participant has common counts, z=0 and zero person effects.
                kind = kinds{rt};
                G = d.(['G_' kind]);
                D = d.(['D_' kind]);
                t.verifyEqual(T.gen_pt(2),mean(G(:,2)),'AbsTol',1e-12);
                t.verifyEqual(T.dep_pt(2),mean(D(:,2)),'AbsTol',1e-12);
                t.verifyEqual(T.iccg_pt,mean(d.(['iccg_' kind]),1)','AbsTol',1e-12);
                t.verifyEqual(T.iccd_pt,mean(d.(['iccd_' kind]),1)','AbsTol',1e-12);
                t.verifyEqual([T.gen_ll T.gen_ul],quantile(G,[.025 .975],1)','AbsTol',1e-12);
                t.verifyEqual([T.dep_ll T.dep_ul],quantile(D,[.025 .975],1)','AbsTol',1e-12);
                t.verifyEqual([T.sem_gen_ll T.sem_gen_ul], ...
                    quantile(sqrt(d.(['rel_' kind])),[.025 .975],1)','AbsTol',1e-12);
                t.verifyEqual([T.sem_dep_ll T.sem_dep_ul], ...
                    quantile(sqrt(d.(['abs_' kind])),[.025 .975],1)','AbsTol',1e-12);
                t.verifyEqual([T.gen_ll_std(2) T.gen_ul_std(2)], ...
                    [surf.G.ll surf.G.ul],'AbsTol',1e-12);
                t.verifyTrue(all(isfinite(d.nu_person(:))));
                t.verifyTrue(all(isfinite(d.expected_pop(:))));
                t.verifyTrue(all(isfinite(d.expected_person(:))));
                t.verifyTrue(all(isfinite(d.sigma_person(:))));
            end
        end

        function testIndependentMatchedAndProjectedCounts(t)
            R = fixture(1);
            baseline = R;
            for rt = 1:3
                S = psyrat_dynrel_summary(R,'obs',10,'nocc',2,'ngrid',3,'reltype',rt);
                st = S.strata;
                T = st.ssrel_table;
                t.verifyEqual(st.obs,10);
                t.verifyEqual(st.nocc,2);
                t.verifyTrue(all(isfinite([st.G.pt st.D.pt])));
                t.verifyTrue(all(isnan(st.sige_pt)));
                t.verifyEqual(T.gen_pt_std(2),st.G.pt(2),'AbsTol',1e-12);
                t.verifyEqual(T.dep_pt_std(2),st.D.pt(2),'AbsTol',1e-12);
                t.verifyTrue(all(isfinite([T.gen_pt_std;T.dep_pt_std])));
                t.verifyEqual(isnan(T.gen_pt),[true;false;true]);
                checkWithheld(t,T);
                t.verifyEqual(st.varcomp.estimate(5),mean(exp(cell2mat(R.out.b_sigma{1}(:,1))).^2), ...
                    'AbsTol',1e-12);
                t.verifyTrue(all(isfinite(st.varcomp.estimate)));
                for visits = {[1 2 3 4],[4 3 2 1]}
                    V = psyrat_dynrel_summary(R,'obs',10,'nocc',visits{1},'ngrid',3,'reltype',rt);
                    v = V.strata;
                    t.verifyTrue(isnan(v.nocc));
                    t.verifyEqual(v.nocc_ev,visits{1});
                    t.verifyTrue(all(isnan([v.G.pt v.D.pt])));
                    t.verifyEqual(v.ICCg,st.ICCg);
                    t.verifyEqual(v.ICCd,st.ICCd);
                    t.verifyTrue(isequaln(v.ssrel_table.gen_pt,T.gen_pt));
                    t.verifyTrue(all(isnan(v.ssrel_table.gen_pt_std)));
                    t.verifyTrue(all(isfinite(v.ssrel_table.sem_dep_ll_std)));
                end
            end
            t.verifyEqual(R,baseline);
            t.verifyFalse(psyrat_gamma29_means([2 2 4 5],[1 1 2 3],[1 -1 0 0]));
            % Equal products cannot cancel unequal per-facet scaling.
            t.verifyTrue(psyrat_gamma29_means([2 3 2 3],[3 2 3 2],[1 -1 -1 1]));
        end

        function testGridFlagsWithoutParticipantFlags(t)
            R = poleFixture();
            r = psyrat_report(struct('rel',R),'ngrid',3,'nocc',2);
            st = r.strata;
            t.verifyEqual(st.invalid_frac,[0 1 0]);
            t.verifyEqual(st.dod_flags.n_invalid,0);
            t.verifyEqual(st.dod_flags.n_invalid_std,0);
            t.verifyEqual(st.G.n_excluded,[0 1 0]);
            t.verifyGreaterThan(st.G.ul(2),100);
            t.verifyTrue(all(isnan(st.G.pt)));
            t.verifyEqual(r.tables.surface.invalid_frac,[0;1;0]);
            t.verifyEqual(r.tables.surface.gen_n_excluded,[0;1;0]);
            t.verifySubstring(r.estimand_note,'Grid flags at 1/3');
            t.verifyEqual(unique(r.tables.varcomp.surface_invalid_points),1);
        end

        function testSeparateStrataAndReopenedExports(t)
            R = fixture(1);
            for k = reshape(fieldnames(R.out),1,[])
                x = R.out.(k{1});
                if iscell(x); R.out.(k{1}) = x(:,[1 1]); end
            end
            R.out.labels = {'First','Second'};
            R.out.ntrials = [12 10;15 10;10 10;13 10];
            R.out.nocc = [1 3;2 3;3 3;4 3];
            R.out = rmfield(R.out,'dod_labels');
            folder = tempFolder(t);
            file = fullfile(folder,'synthetic.psyrat');
            pd = struct('rel',R);
            psyrat_save_result(file,pd);
            A = load(file,'-mat');
            t.verifyEqual(A.psyrat_data,pd);
            fresh = psyrat_report(pd,'ngrid',3,'nocc','observed');
            for ext = {'.csv','.xlsx'}
                rep = psyrat_report(A.psyrat_data,'ngrid',3,'nocc','observed', ...
                    'outdir',folder,'format',ext{1});
                t.verifyTrue(isequaln(fresh.tables,rep.tables));
                surf = rep.tables.surface;
                t.verifyTrue(all(isnan(surf.Generalizability(1:3))));
                t.verifyTrue(all(isfinite(surf.Generalizability(4:6))));
                t.verifyEqual(surf.nOccasionsCell4,[4;4;4;3;3;3]);
                t.verifyEqual(rep.tables.ssrel.occs1_std,[1;1;1;3;3;3]);
                t.verifyEqual(unique(rep.tables.varcomp.n_occasions_cell4),[3;4]);
                t.verifySubstring(rep.estimand_note,'lacks estimand labels');
                t.verifyNumElements(rep.files,3);
                for i = 1:numel(rep.files)
                    if strcmp(ext{1},'.csv')
                        body = fileread(rep.files{i});
                    else
                        raw = readcell(rep.files{i});
                        body = strjoin(string(raw(cellfun(@ischar,raw))),' ');
                    end
                    t.verifySubstring(body,'visits [1 2 3 4]');
                    t.verifySubstring(body,'visits [3 3 3 3]');
                    t.verifySubstring(body,'withheld');
                    t.verifySubstring(body,'Grid flags');
                end
            end
        end

        function testMissingAndLegacyInput(t)
            R = fixture(1);
            R.out.ssinfo{1}.occs2(2) = 0;
            R.out.ssinfo{1}.trls3(1) = 0;
            S = psyrat_dynrel_summary(R,'ngrid',3);
            T = psyrat_dynrel_ssrel_concat(S);
            t.verifyEqual(T.occs2(2),0);
            t.verifyEqual(T.n_floored_occ,[0;1;0]);
            t.verifyEqual(T.n_floored,[1;0;0]);
            t.verifyTrue(all(isnan(T.gen_pt)));
            damaged = R;
            damaged.out.nocc(2) = NaN;
            t.verifyError(@() psyrat_dynrel_summary(damaged,'nocc','observed'),'dynrel:dodnocc');
            t.verifyError(@() psyrat_dynrel_summary(rmfield(R,'gammascale')),'dynrel:dodgammals');
            old = rmfield(S,'gamma29');
            old.strata = rmfield(old.strata,{'nocc_ev','invalid_frac','gd_mean_status'});
            old.strata.G.pt(:) = .73;
            old.strata.ssrel_table.gen_pt(:) = .74;
            for f = {@psyrat_dynrelplot,@psyrat_dynrel_ssrel_concat,@psyrat_dynrel_varcomp_concat}
                t.verifyError(@() f{1}(old),'dynrel:gamma29StaleSummary');
            end
            S.strata.ssrel_table.uni_pt(:) = 123;
            t.verifyError(@() psyrat_dynrel_ssrel_concat(S),'dynrel:gamma29StaleSummary');
        end

        function testPlotAndCachedViewerFromSavedFit(t)
            R = fixture(1);
            R.out = rmfield(R.out,'dod_labels');
            file = fullfile(tempFolder(t),'legacy.psyrat');
            psyrat_save_result(file,struct('rel',R));
            psyrat_startview('file',file);
            viewer = findall(groot,'Tag','psyrat_gui_dynrelview');
            t.assertNumElements(viewer,1);
            plotFig = click(t,viewer,'Plot reliability surface');
            verifyPlot(t,plotFig);
            participants = click(t,viewer,'Show per-participant table');
            tab = findall(participants,'Type','uitable');
            names = string(tab.ColumnName);
            t.verifyEqual(tab.Data{1,names=="G mean"},'Withheld');
            t.verifyTrue(isfinite(tab.Data{2,names=="G mean"}));
            t.verifyEqual(tab.Data{2,names=="Std D mean"},'Withheld');
            t.verifyEqual(tab.Data{2,names=="Std visits 1-4"},'1/1/1/1');
            t.verifyTrue(all(ismember(["Flagged","Std flagged","Visit floors"],names)));
            note = findall(participants,'Tag','psyrat_dynrel_subject_target_note');
            t.verifySubstring(note.String,'Grid flags');
            variance = click(t,viewer,'Show variance components');
            note = findall(variance,'Tag','psyrat_dynrel_varcomp_note');
            t.verifySubstring(note.String,'Grid flags');
            t.verifySubstring(note.String,'visits [1 1 1 1]');
        end

        function testTwoDimensionalReportAndPlot(t)
            R = fixture(2);
            S = psyrat_dynrel_summary(R,'nocc',[1 2 3 4],'ngrid',3);
            rep = psyrat_report(struct('rel',R),'nocc',[1 2 3 4],'ngrid',3);
            t.verifyEqual(height(rep.tables.surface),9);
            t.verifyEqual(rep.tables.surface.invalid_frac,reshape(S.strata.invalid_frac',[],1));
            fig = psyrat_dynrelplot(S,'gcoeff',1);
            verifyPlot(t,fig);
            t.verifyEmpty(findall(fig,'Type','contour'));
            t.verifyEqual(fig.UserData.dynrel.strata.nocc_ev,[1 2 3 4]);
        end

        function testStoredTrialMediansBeforeRounding(t)
            R = fixture(1);
            R.out.ntrials = [-1;1;1;1];
            file = fullfile(tempFolder(t),'damaged.psyrat');
            psyrat_save_result(file,struct('rel',R));
            saved = load(file,'-mat');
            pd = saved.psyrat_data;
            t.verifyError(@() psyrat_dynrel_summary(pd.rel,'ngrid',3),'dynrel:dodobs');
            t.verifyError(@() psyrat_report(pd,'ngrid',3),'dynrel:dodobs');
            % An explicit projection has no dependency on the faulty medians.
            S = psyrat_dynrel_summary(pd.rel,'ngrid',3,'obs',7);
            T = psyrat_dynrel_ssrel_concat(S);
            t.verifyEqual(S.strata.obs_ev,7*ones(1,4));
            t.verifyTrue(all(isfinite([S.strata.G.pt S.strata.D.pt])));
            t.verifyTrue(all(isfinite([T.gen_pt_std;T.dep_pt_std])));
            t.verifyEqual(isnan(T.gen_pt),[true;false;true]);
            t.verifyError(@() psyrat_dynrel_summary(pd.rel,'obs',[-1 1 1 1]),'dynrel:dodobs');
            t.verifyError(@() psyrat_dynrel_summary(pd.rel,'obs',7,'nocc',-1),'dynrel:dodnocc');
            for bad = {[1 2 3 4],ones(4,2),[1;NaN;1;1],[Inf;1;1;1],[1i;1;1;1],'1111'}
                R.out.ntrials = bad{1};
                t.verifyError(@() psyrat_dynrel_summary(R,'ngrid',3),'dynrel:dodobs');
            end
            R.out = rmfield(R.out,'ntrials');
            t.verifyError(@() psyrat_dynrel_summary(R,'ngrid',3),'dynrel:dodobs');
            R.out.ntrials = [10.5;10.2;11;0];
            S = psyrat_dynrel_summary(R,'ngrid',3);
            t.verifyEqual(S.strata.obs_ev,[11 10 11 1]);
            t.verifyTrue(all(isnan([S.strata.G.pt S.strata.D.pt])));
        end

        function testMixedGridsAndRowsRefusedBeforeDisplay(t)
            R = fixture(1);
            S = psyrat_dynrel_summary(R,'ngrid',3,'obs',7,'reltype',3);
            U = psyrat_dynrel_summary(R,'ngrid',3,'reltype',3);
            % Simulate the historical unequal grid in a matched shell.
            A = S;
            A.strata.G = struct('pt',.73*ones(1,3),'ll',U.strata.G.ll,'ul',U.strata.G.ul);
            refuseBeforeDisplay(t,A);
            A = S;
            A.strata.D = rmfield(A.strata.D,'n_excluded');
            refuseBeforeDisplay(t,A);
            for bad = {[0 1],[0 NaN 0],[0 4 0],[0 .5 0],[0 1 0]}
                A = S;
                A.strata.G.n_excluded = bad{1};
                refuseBeforeDisplay(t,A);
            end
            B = psyrat_dynrel_summary(R,'ngrid',3,'obs',8,'reltype',3);
            A = S;
            A.strata.G = B.strata.G;
            refuseBeforeDisplay(t,A);
            B = psyrat_dynrel_summary(R,'ngrid',3,'obs',7,'reltype',1);
            A = S;
            A.strata.D = B.strata.D;
            refuseBeforeDisplay(t,A);
            A = S;
            A.strata.ssrel_table = B.strata.ssrel_table;
            refuseBeforeDisplay(t,A);
            for name = {'n_draws','invalid_frac','invalid_frac_std','n_floored','n_floored_occ'}
                A = S;
                v = A.strata.ssrel_table.(name{1});
                v(2) = v(2)+1;
                A.strata.ssrel_table.(name{1}) = v;
                refuseBeforeDisplay(t,A);
            end
            A = S;
            A.strata.dod_flags.n_evals = 1;
            refuseBeforeDisplay(t,A);
            A = S;
            A.strata.ssrel_table.invalid_frac(1) = .01;
            refuseBeforeDisplay(t,A);
        end

        function testAnalyticDecompositionsAfterZeroSubstitution(t)
            % First row remains unequal. The other two are matched only
            % after the empty trial or visit cell is replaced for scoring.
            R = diagonalFixture();
            trials = [12 15 0 13;1 1 0 1;10 10 10 10];
            visits = [0 2 2 2;2 2 2 2;0 1 1 1];
            T = R.out.ssinfo{1};
            T{:,{'trls1','trls2','trls3','trls4'}} = trials;
            T{:,{'occs1','occs2','occs3','occs4'}} = visits;
            R.out.ssinfo{1} = T;
            trials(trials == 0) = 1;
            visits(visits == 0) = 1;
            C = R;
            C.out.ssinfo{1}{:,{'trls1','trls2','trls3','trls4'}} = trials;
            C.out.ssinfo{1}{:,{'occs1','occs2','occs3','occs4'}} = visits;
            [args,ssargs] = inputs(R);
            [~,control] = inputs(C);
            options = {'nprime',7*ones(1,4),'nprime_o',3*ones(1,4)};
            [~,explicit] = psyrat_ssrel_dodiffdynrel_trt_gamma_ls( ...
                args{:},control{:},options{:},'reltype',3);
            standardized = diagonalReference(7*ones(1,4),3*ones(1,4));
            singleUnit = diagonalReference(ones(1,4),ones(1,4));
            kinds = {'ce','cs','ces'};
            for rt = 1:3
                [tab,d] = psyrat_ssrel_dodiffdynrel_trt_gamma_ls( ...
                    args{:},ssargs{:},options{:},'reltype',rt);
                t.verifyEqual(d,explicit);
                t.verifyEqual(tab.trls3,[0;0;10]);
                t.verifyEqual(tab.occs1,[0;2;0]);
                t.verifyEqual(tab.n_floored,[1;1;0]);
                t.verifyEqual(tab.n_floored_occ,[1;0;1]);
                t.verifyEqual([tab.invalid_frac tab.invalid_frac_std],zeros(3,2));
                t.verifyEqual([d.invalid d.invalid_std],zeros(3,6));
                t.verifyEqual(isnan([tab.gen_pt tab.dep_pt]),logical([1 1;0 0;0 0]));
                checkWithheld(t,tab);
                kind = kinds{rt};
                for row = 1:3
                    ref = diagonalReference(trials(row,:),visits(row,:));
                    for field = {'u','rel','abs','G','D'}
                        v = d.([field{1} '_' kind]);
                        expected = ref.(field{1});
                        t.verifyEqual(v(:,row),expected(:,rt),'AbsTol',1e-12);
                    end
                    t.verifyEqual([tab.gen_ll(row) tab.gen_ul(row) tab.dep_ll(row) tab.dep_ul(row)], ...
                        [min(ref.G(:,rt)) max(ref.G(:,rt)) min(ref.D(:,rt)) max(ref.D(:,rt))], ...
                        'AbsTol',1e-12);
                    t.verifyEqual([tab.sem_gen_ll(row) tab.sem_dep_ul(row)], ...
                        sqrt([min(ref.rel(:,rt)) max(ref.abs(:,rt))]),'AbsTol',1e-12);
                    if row > 1
                        t.verifyEqual([tab.gen_pt(row) tab.dep_pt(row)], ...
                            mean([ref.G(:,rt) ref.D(:,rt)]),'AbsTol',1e-12);
                    end
                end
                t.verifyEqual(d.(['G_' kind '_std']),repmat(standardized.G(:,rt),1,3),'AbsTol',1e-12);
                t.verifyEqual(d.(['D_' kind '_std']),repmat(standardized.D(:,rt),1,3),'AbsTol',1e-12);
                t.verifyEqual(d.(['iccg_' kind]),repmat(singleUnit.G(:,rt),1,3),'AbsTol',1e-12);
                t.verifyEqual(d.(['iccd_' kind]),repmat(singleUnit.D(:,rt),1,3),'AbsTol',1e-12);
                S = psyrat_dynrel_summary(R,'ngrid',3,'obs',7,'nocc',3,'reltype',rt);
                st = S.strata;
                out = psyrat_dynrel_ssrel_concat(S);
                target = mean([standardized.G(:,rt) standardized.D(:,rt) ...
                    singleUnit.G(:,rt) singleUnit.D(:,rt)]);
                t.verifyEqual([st.G.pt' st.D.pt' st.ICCg.pt' st.ICCd.pt'], ...
                    repmat(target,3,1),'AbsTol',1e-12);
                t.verifyEqual([out.gen_pt_std out.dep_pt_std out.iccg_pt out.iccd_pt], ...
                    repmat(target,3,1),'AbsTol',1e-12);
                t.verifyEqual([out.gen_pt(2:3) out.dep_pt(2:3)], ...
                    [tab.gen_pt(2:3) tab.dep_pt(2:3)],'AbsTol',1e-12);
            end
            % Check the count dependence directly on finite universes.
            t.verifyTrue(all(d.u_ce(:,2) < d.u_ce(:,3)));
            t.verifyTrue(all(d.u_cs(:,2) > d.u_cs(:,3)));
            t.verifyEqual(d.u_ces(:,2),d.u_ces(:,3),'AbsTol',1e-12);
        end

        function testSeparatePositiveActualAndStandardizedFlags(t)
            R = poleFixture();
            R.out.ssinfo{1}.z1(1) = 0;
            R.out.dimz{1}(1) = 0;
            % Only the first person's actual score crosses the CES pole.
            S = psyrat_dynrel_summary(R,'obs',10,'nocc',2,'ngrid',3,'reltype',3);
            T = psyrat_dynrel_ssrel_concat(S);
            flags = S.strata.dod_flags;
            t.verifyEqual([flags.n_invalid flags.n_invalid_std flags.n_evals],[3 0 6]);
            t.verifyEqual([T.invalid_frac T.invalid_frac_std],[1 0;0 0]);
            t.verifyEqual([T.gen_n_excluded T.gen_n_excluded_std],[1 0;0 0]);
            t.verifyTrue(isnan(T.gen_pt(1)));
            t.verifyTrue(isfinite(T.gen_pt_std(1)));
            t.verifyGreaterThan(T.gen_ul(1),100);
            % Change both scoring requests so the standardized score
            % crosses the same pole and the actual score becomes eligible.
            R.out.ssinfo{1}{1,{'trls1','trls2','trls3','trls4'}} = 10*ones(1,4);
            S = psyrat_dynrel_summary(R,'nocc',2,'ngrid',3,'reltype',3);
            T = psyrat_dynrel_ssrel_concat(S);
            flags = S.strata.dod_flags;
            t.verifyEqual([flags.n_invalid flags.n_invalid_std flags.n_evals],[0 3 6]);
            t.verifyEqual([T.invalid_frac T.invalid_frac_std],[0 1;0 0]);
            t.verifyEqual([T.gen_n_excluded T.gen_n_excluded_std],[0 1;0 0]);
            t.verifyTrue(isfinite(T.gen_pt(1)));
            t.verifyTrue(isnan(T.gen_pt_std(1)));
            t.verifyGreaterThan(T.gen_ul_std(1),100);
        end

        function testMixedBoundSegmentsNeverBridgeUndefinedPoints(t)
            R = poleFixture();
            % Move all three variances to the undefined side of the pole
            % at zero and keep distinct, valid bounds on either side.
            first = cell2mat(R.out.b_sigma{1}(1,:));
            R.out.b_sigma{1} = num2cell(first-[0;.00001;.00002]);
            for n = [5 3]
                S = psyrat_dynrel_summary(R,'nocc',2,'ngrid',n,'reltype',3);
                st = S.strata;
                hole = st.z1(:)' == 0;
                t.assertEqual(nnz(hole),1);
                t.assertEqual(st.G.n_excluded,3*hole);
                t.assertEqual(isnan(st.G.ll) | isnan(st.G.ul),hole);
                fig = psyrat_dynrelplot(S,'gcoeff',2);
                runs = findall(fig,'Tag','psyrat_gamma29_interval');
                t.assertNumElements(runs,2);
                x = [];
                for k = 1:2
                    xx = runs(k).XData(:);
                    yy = runs(k).YData(:);
                    x = [x;xx]; %#ok<AGROW>
                    t.verifyTrue(all(xx < 0) || all(xx > 0));
                    t.verifyTrue(all(isfinite(yy)));
                    if n == 5
                        t.verifyEqual(runs(k).Type,'patch');
                    else
                        t.verifyEqual(runs(k).Type,'line');
                    end
                end
                z = st.z1(:);
                t.verifyEqual(unique(x),z(~hole));
            end
        end

        function testSaveButtonClearsTicksAndDimensionLabels(t)
            % Both displayed D projections clipped the first tick. Include
            % the G band and a two-dimensional panel with a colorbar.
            % Rows give dimension count, coefficient and matched-count flag.
            cases = [1 1 0; 1 1 1; 1 2 0; 2 1 0];
            for i = 1:size(cases,1)
                R = fixture(cases(i,1));
                R.dim_names{1} = 'Participant_score';
                args = {'ngrid',5,'nocc','observed','reltype',3};
                if cases(i,3); args = [args {'obs',10}]; end
                S = psyrat_dynrel_summary(R,args{:});
                fig = psyrat_dynrelplot(S,'gcoeff',cases(i,2));
                drawnow('nocallbacks');
                btn = findobj(fig,'Style','pushbutton','String','Save figure (PNG/PDF)');
                t.assertNumElements(btn,1);
                t.verifyTrue(strcmp(btn.Visible,'on'));
                button = getpixelposition(btn);
                ax = findobj(fig,'Type','axes');
                t.assertNumElements(ax,1);
                units = ax.Units;
                ax.Units = 'pixels';
                labelBottom = ax.Position(2) - ax.TightInset(2);
                ax.Units = units;
                t.verifyGreaterThanOrEqual(labelBottom,button(2)+button(4)+4);
                t.verifyNumElements(findall(fig,'Tag','psyrat_gamma29_caption'),1);
                t.verifyEqual(string(ax.XLabel.String),"Participant_score (standardized)");
                delete(fig);
            end
        end

        function testGaussianAndOneFacetKeepTheirOwnPaths(t)
            R = fixture(1);
            R.family = 'gaussian';
            R.out = rmfield(R.out,'dod_labels');
            s = psyrat_dynrel_summary(R,'ngrid',3);
            t.verifyFalse(isfield(s,'gamma29'));
            t.verifyTrue(all(isfinite(s.strata.G.pt)));
            a = psyrat_dynrel_ssrel_concat(s);
            t.verifyTrue(all(isfinite(a.sem_gen_pt)));
            R.family = 'gamma';
            R.analysis = 'ic_dodiff_dynrel_sserrvar';
            R.out.ssinfo{1}(:,{'occs1','occs2','occs3','occs4'}) = [];
            s = psyrat_dynrel_summary(R,'ngrid',3);
            t.verifyFalse(isfield(s,'gamma29'));
            a = psyrat_dynrel_ssrel_concat(s);
            t.verifyTrue(all(isfinite(a.gen_pt)));
            t.verifyTrue(all(isfinite(s.strata.sige_pt)));
        end
    end
end

function refuseBeforeDisplay(t,S)
before = findall(groot,'Type','figure');
for f = {@psyrat_dynrelplot,@psyrat_dynrel_ssrel_concat,@psyrat_dynrel_varcomp_concat}
    t.verifyError(@() f{1}(S),'dynrel:gamma29StaleSummary');
    t.verifyEqual(findall(groot,'Type','figure'),before);
end
end

function checkWithheld(t,T)
names = {'sem_gen_pt','sem_dep_pt','sem_gen_pt_std','sem_dep_pt_std', ...
    'uni_pt','uni_pt_std','relerr_pt','abserr_pt','relerr_pt_std','abserr_pt_std', ...
    'expected_dod_pop_pt','expected_dod_person_pt','residual_var_dod_person_pt', ...
    'nu1_pt','nu2_pt','nu3_pt','nu4_pt','ressd1_pt','ressd2_pt','ressd3_pt','ressd4_pt'};
t.verifyTrue(all(isnan(T{:,names}),'all'));
t.verifyTrue(all(contains(T.moment_status,'withheld')));
end

function folder = tempFolder(t)
folder = tempname;
mkdir(folder);
t.addTeardown(@() rmdir(folder,'s'));
end

function fig = click(t,viewer,label)
before = findall(groot,'Tag','psyrat_output');
button = findall(viewer,'Style','pushbutton','String',label);
t.assertNumElements(button,1);
callback = button.Callback;
callback(button,[]);
fig = setdiff(findall(groot,'Tag','psyrat_output'),before);
t.assertNumElements(fig,1);
end

function verifyPlot(t,fig)
points = findall(fig,'Type','scatter');
t.assertNumElements(points,1);
t.verifyEqual(points.XData,0);
caption = findall(fig,'Tag','psyrat_gamma29_caption');
t.assertNumElements(caption,1);
words = strjoin(string(caption.String),' ');
t.verifySubstring(words,'withheld (unequal counts)');
t.verifySubstring(words,'Grid flags');
t.verifySubstring(words,'Withheld 2/3');
end

function [args,ssargs] = inputs(R)
args = {'ndim',R.ndim,'CI',.95};
o = R.out;
for f = {'b','b_sigma','b_dim','b_sigma_dim','sd_id','cor_id','sd_trl','cor_trl', ...
        'sd_occ','cor_occ','sd_tid','cor_tid','sd_oid','cor_oid','sd_to','cor_to'}
    args = [args {f{1},cell2mat(o.(f{1}){1})}]; %#ok<AGROW>
end
ssargs = {'idtable',o.ssinfo{1}};
for k = 1:4
    ssargs = [ssargs {sprintf('mu_ss%d',k),cell2mat(o.(sprintf('mu_ss%d',k)){1}), ...
        sprintf('er_ss%d',k),cell2mat(o.(sprintf('er_var_ss%d',k)){1})}]; %#ok<AGROW>
end
end

function R = fixture(ndim)
R.analysis = 'ic_dodiff_dynrel_sserrvar_trt';
R.family = 'gamma';
R.gammascale = 2;
R.filename = 'synthetic.psyrat';
R.ndim = ndim;
R.dim_names = {'x'};
R.dod_map = {'E1','E2','E3','E4'};
o.labels = {'none'};
o.dod_labels = struct('inference_framework','synthetic');
o.ntrials = [12;15;10;13];
o.nocc = 2*ones(4,1);
z = [-1;0;1];
o.dimz = {z};
T = table(["P1";"P2";"P3"],(1:3)',z,'VariableNames',{'id','id2','z1'});
if ndim == 2
    R.dim_names = {'x','y'};
    T.z2 = [1;-1;0];
    o.dimz = {[z T.z2]};
end
n = 3;
x.b = repmat(log([2 3 4 5]),n,1);
x.b_sigma = log([1;2;3]*[1 .9 .8 .7]);
x.b_dim = .03*ones(n,4,2*ndim-1);
x.b_sigma_dim = .01*ones(n,4,2*ndim-1);
x.sd_id = repmat([.2 .3 .4 .5 .1 .2 .3 .4],n,1);
x.cor_id = repmat(reshape(eye(8),1,8,8),n,1,1);
for f = {'trl','occ','tid','oid','to'}
    x.(['sd_' f{1}]) = repmat([.05 .1 .15 .2],n,1);
    x.(['cor_' f{1}]) = repmat(reshape(eye(4),1,4,4),n,1,1);
end
for k = 1:4
    T.(sprintf('trls%d',k)) = [o.ntrials(k);10;10];
    T.(sprintf('occs%d',k)) = [2;2;k];
    x.(sprintf('mu_ss%d',k)) = repmat(x.b(:,k),1,3);
    x.(sprintf('er_var_ss%d',k)) = repmat(x.b_sigma(:,k),1,3);
end
o.ssinfo = {T};
for f = reshape(fieldnames(x),1,[])
    o.(f{1}) = {num2cell(x.(f{1}))};
end
R.out = o;
end

function R = diagonalFixture()
% Independent cells, no covariate or participant effects. Choose log
% variances so exponentiating gives six simple multiplicative factors.
R = fixture(1);
o = R.out;
v = log1p([.20 .10 .05 .04 .03 .015]);
b = repmat(log([2 3 4 5])-sum(v)/2,3,1);
o.b = {num2cell(b)};
o.b_dim = {num2cell(zeros(3,4))};
o.b_sigma_dim = {num2cell(zeros(3,4))};
o.sd_id{1}(:,1:4) = num2cell(repmat(sqrt(v(1)),3,4));
roles = {'sd_trl','sd_occ','sd_tid','sd_oid','sd_to'};
for k = 1:numel(roles)
    o.(roles{k}) = {num2cell(repmat(sqrt(v(k+1)),3,4))};
end
for k = 1:4
    o.(sprintf('mu_ss%d',k)) = {num2cell(repmat(b(:,k),1,3))};
end
R.out = o;
end

function a = diagonalReference(ni,no)
% Independent scalar calculation. All off-diagonal covariances vanish,
% so each signed cell contributes its squared mean times the factor,
% divided only by the counts for that term. Columns are CE, CS, CES.
m2 = [4 9 16 25];
p = .2; i = .1; o = .05;
pi_ = 1.2*1.1*1.04-1-p-i;
po = 1.2*1.05*1.03-1-p-o;
io = 1.1*1.05*1.015-1-i-o;
pio = 1.2*1.1*1.05*1.04*1.03*1.015-1-p-i-o-pi_-po-io;
U = p*sum(m2);
I = i*sum(m2./ni);
O = o*sum(m2./no);
PI = pi_*sum(m2./ni);
PO = po*sum(m2./no);
IO = io*sum(m2./(ni.*no));
noise = [1;4;9]*[1 .81 .64 .49];
residual = sum((pio*m2+noise)./(ni.*no),2);
a.u = repmat([U+PO U+PI U],3,1);
a.rel = residual + [PI PO PI+PO];
a.abs = a.rel + IO + [I O I+O];
a.G = a.u./(a.u+a.rel);
a.D = a.u./(a.u+a.abs);
end

function R = poleFixture()
% Positive and negative sides of the reviewed CES G pole. Shift the first
% cell's log mean at z = +/-1 so the participant rows avoid the crossing.
% The error covariances are zero in this design, so the one negative term is
% the trial x person covariance of cells 1 and 2 at unequal trial counts. The
% three residual variances put the CES denominator at z = 0 at -1e-8, 1e-8 and
% 1e-10 for 12, 15, 10 and 13 trials and two visits.
R = fixture(1);
o = R.out;
T = o.ssinfo{1}([1 3],:);
T.id2 = [1;2];
o.ssinfo = {T};
o.dimz = {T.z1};
n = 3;
x.sd_id = repmat([1e-4 1e-4 sqrt(.0001) 1e-4 .1 .1 .1 .1],n,1);
v = x.sd_id(:,1:4).^2;
for f = {'trl','occ','tid','oid','to'}
    sd = 1e-4*ones(n,4);
    cor = repmat(reshape(eye(4),1,4,4),n,1,1);
    if strcmp(f{1},'tid')
        sd(:,1:2) = sqrt(.1);
        cor(:,1,2) = .99995;
        cor(:,2,1) = .99995;
    end
    x.(['sd_' f{1}]) = sd;
    x.(['cor_' f{1}]) = cor;
    v = v + sd.^2;
end
x.b = log([1 1.125 1 1])-v/2;
x.b_dim = repmat([.8 0 0 0],n,1);
x.b_sigma = .5*log([5.2300876136991493e-05;5.2423229078167964e-05;5.2362664372285611e-05]*ones(1,4));
x.b_sigma_dim = zeros(n,4);
for k = 1:4
    x.(sprintf('mu_ss%d',k)) = repmat(x.b(:,k),1,2);
    x.(sprintf('er_var_ss%d',k)) = repmat(x.b_sigma(:,k),1,2);
end
for f = reshape(fieldnames(x),1,[])
    o.(f{1}) = {num2cell(x.(f{1}))};
end
R.out = o;
end
